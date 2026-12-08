from protein_background01_control import *
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
RS='C:/Program Files/R/R-4.6.1/bin/Rscript.exe'
E=os.environ.copy();E.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',LANG='',LC_ALL='')
def prepare():
 old=ROOT/'results/HUMAN_GSE314596_ADT_RNA_01_v1'
 c=json.loads((old/'config.json').read_text());c.update(task='HUMAN-CD8-PROTEIN-BACKGROUND-01',core_ADT=dict(CD45RA='CD45RA',CD45RO='CD45RO',CCR7='CCR7.1'),reference_ADT=dict(CD3='CD3D.1',CD14='CD14.1',CD19='CD19.1',CD45RA='CD45RA'))
 put(W/'config.json',c)
 s=(old/'code/adt_patient.R').read_text(encoding='utf8')
 s=s.replace("fd<-read.csv(gzfile(file.path(out,'fit_population_CLR.csv.gz')),check.names=FALSE)","fd<-read.csv(gzfile(file.path(run,'remote/export02/fit_CLR.csv.gz')),check.names=FALSE);fd<-fd[fd$sampleID==unique(cells$sampleID),]")
 s=s.replace('names(c(cfg$core_ADT,cfg$reference_ADT))','unique(names(c(cfg$core_ADT,cfg$reference_ADT)))')
 s=s.replace('raw_ADT_exact=TRUE,raw_RNA_total_exact=TRUE,CLR_exact=TRUE,barcode_exact=TRUE,programs=length(cfg$old_programs)+length(cfg$discovery_programs),','')
 (W/'code/gate_patient.R').write_text(s,encoding='utf8')
 s=(old/'code/adt_preflight.R').read_text(encoding='utf8');(W/'code/adt_preflight.R').write_text(s,encoding='utf8')
 plan=dict(primary='TR_Tcm: CCR7+ CD45RA- CD45RO+',secondary='TR_naive: CCR7+ CD45RA+ CD45RO-',sensitivities=['TR_CCR7: CCR7+ broad homing background; not naive/Tcm identity','Vallejo_Tcm: CCR7+ CD45RA- CD45RO+ using weighted-intersection method','TR_Tcm_depth: same primary cells, patient-centered log2 median cell UMI only'],threshold='TR native BIC eligible k2 mean+3SD else eligible k3 mean+3SD; valid interior only; no forced gate, no quantile fallback',fit_population='All original nonzero ADT cells per patient, same as frozen ADT implementation',comparison='Frozen full-entry A+B versus all nonAB (C+U) within each protein background; no RNA cluster restriction',coverage='symmetric >=5 cells each patient arm; full rank and residual df >=5; no relaxation',RNA='full 33538 count features; filterByExpr frozen defaults; expressed definition genes retained for TMM/fit, 25 definition genes excluded from testing and full-logFC ranking',BH='all testable nondefinition genes separately per branch; all eligible fixed41 sets separately per branch; no across-branch pooled BH',programs='fixed41; actual IFN target HALLMARK_INTERFERON_GAMMA_RESPONSE (200 members)',fgsea=dict(seed=25390341,nperm=10000,minSize=5,maxSize=500,scoreType='std',gseaParam=1),resources=dict(gating_workers=2,inner_threads=1,RNA_workers=1,RNA_memory_GiB=8),no_RNA_group_effects_inspected=True)
 put(W/'inputs/gating_analysis_lock.json',plan)
 put(W/'receipts/protected_input_manifest.json',[dict(path=str(p),sha256=sha(p),bytes=p.stat().st_size) for p in [old/'config.json',old/'inputs/frozen_cells.csv',old/'remote/prepare01/panel_presence.csv',W/'inputs/gating_analysis_lock.json',W/'inputs/cells.csv',W/'inputs/definition.csv',W/'inputs/gene_sets41.json',W/'code/original_edgeR.R']])
def preflight():
 with (W/'logs/adt_preflight.log').open('xb') as h:r=subprocess.run([RS,'--vanilla',str(W/'code/adt_preflight.R'),str(W)],env=E,stdout=h,stderr=subprocess.STDOUT)
 print('ADT_PREFLIGHT',r.returncode);assert r.returncode==0
def gate():
 d=pd.read_csv(W/'remote/export02/target_CLR.csv.gz');cfg=json.loads((W/'config.json').read_text());f=pd.read_csv(W/'inputs/cells.csv');assert set(d.cell_key)==set(f.cell_key)
 assert d.merge(f[['cell_key','patient_unit']],on='cell_key',validate='one_to_one').eval('patient_unit_x==patient_unit_y').all()
 for pt in cfg['patients']:
  o=W/'patients'/pt;o.mkdir(exist_ok=True);d[d.patient_unit==pt].to_csv(o/'cell_values_scores.csv.gz',index=False)
 put(W/'receipts/gating_started.json',dict(pid=os.getpid(),workers=2,threads=1))
 def run(i):
  with (W/'logs'/f'gate_{i}.log').open('xb') as h:r=subprocess.run([RS,'--vanilla',str(W/'code/gate_patient.R'),str(i),str(W)],env=E,stdout=h,stderr=subprocess.STDOUT)
  print(i,r.returncode,flush=True);return dict(i=i,exit=r.returncode)
 with ThreadPoolExecutor(max_workers=2) as ex:r=list(ex.map(run,range(1,27)))
 put(W/'receipts/gating_exits.json',r);assert all(z['exit']==0 for z in r)
def rna():
 phase=sys.argv[2]
 with (W/'logs'/f'RNA_{phase}.log').open('xb') as h:r=subprocess.run([RS,'--vanilla',str(ROOT/'scripts/protein_background01_analysis.R'),str(W),phase],env=E,stdout=h,stderr=subprocess.STDOUT)
 put(W/'receipts'/f'RNA_{phase}_exit.json',dict(exit=r.returncode));print('RNA',phase,r.returncode);assert r.returncode==0
if __name__=='__main__':globals()[sys.argv[1]]()
