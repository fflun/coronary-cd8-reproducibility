from pathlib import Path
import json,csv,base64,sys
import g314596_adt_control as c
W=c.W
def configure():
 cfg=json.loads((W/'inputs/old_ADT_config.json').read_text(encoding='utf8'))
 rows=list(csv.DictReader((W/'inputs/frozen_cells.csv').open(encoding='utf-8-sig')))
 panel=[r['feature'] for r in csv.DictReader((W/'remote/inventory/nonRNA_feature_panels.csv').open())]
 cfg.update(task='HUMAN-GSE314596-ADT-RNA-01',ADT_assay='ADT',patients=sorted({r['patient_unit'] for r in rows}),isotype_features=[x for x in panel if x.startswith(('Rat.IgG','Mouse.IgG','Hamster.IgG'))],nonprotein_features=[],core_ADT=dict(PD1='PDCD1.1',CD127='IL7R.1',CD38='CD38.1',CD95='FAS.1'),reference_ADT=dict(CD3='CD3D.1',CD14='CD14.1',CD19='CD19.1',CD45RA='CD45RA'),RNA_counts_sha256='71ada4d6337d1cf3a6a776e3df36c33808754fe282eb33606a7b8da03b07746f')
 cfg['expected']=[sum(r['patient_unit']==p for r in rows) for p in cfg['patients']]
 cfg['adaptation']={'normalization':'One CLR from raw counts excluding nine isotypes, as original CAI02; native all-panel CLR audited separately. Never CLR of data.','score_reference':'Each patient full frozen CD8; same gene sets and empirical midrank algorithm.','fit_population':'All original integrated-object cells within each sample with nonzero ADT, no newly applied biological filter.','gates':'Both scopes use full CD8 operational gates; cluster6 never refitted.'}
 c.put(W/'config.json',cfg)
 old=(W/'code/old_adt02_patient.R').read_text(encoding='utf8')
 head=old[:old.index("base<-file.path")]
 head=head.replace("run<-file.path(root,'results/HUMAN_CD8_ADT_CAI_02_v1')","run<-normalizePath(commandArgs(TRUE)[2])")
 tail=old[old.index('bic<-calculateBIC'):]
 tail=tail.replace('target=sum(mask)','target=nrow(cells)').replace('old_score_max_abs_diff=oldmax,','').replace('programs=length(programs)','programs=length(cfg$old_programs)+length(cfg$discovery_programs)')
 middle="cells<-read.csv(gzfile(file.path(out,'cell_values_scores.csv.gz')),check.names=FALSE)\nfd<-read.csv(gzfile(file.path(out,'fit_population_CLR.csv.gz')),check.names=FALSE)\nfitdata<-fd[,names(c(cfg$core_ADT,cfg$reference_ADT)),drop=FALSE]\nstopifnot(nrow(cells)==cfg$expected[i])\n"
 (W/'code/adt_patient.R').write_text(head+middle+tail,encoding='utf8')
 print('CONFIG',len(rows),len(cfg['patients']),cfg['isotype_features'])
def launch():
 phase=sys.argv[2];script=sys.argv[3];label=sys.argv[4]
 rows=[dict(name=n,data=base64.b64encode(p.read_bytes()).decode(),sha256=c.sha(p)) for p,n in [(W/'config.json','config.json'),(W/'inputs/frozen_cells.csv','frozen_cells.csv'),(W/'code'/script,script)]]
 payload='root='+repr(c.REMOTE)+'\nphase='+repr(phase)+'\nscript='+repr(script)+'\nrows='+repr(rows)+'\n'+r'''
import os,json,base64,hashlib,subprocess
from pathlib import Path
w=Path(root)/phase;w.mkdir(exist_ok=False)
for x in rows:
 b=base64.b64decode(x['data']);assert hashlib.sha256(b).hexdigest()==x['sha256'];(w/x['name']).write_bytes(b)
s=w/'supervisor.py';s.write_text("import os,subprocess,json,time\nfrom pathlib import Path\nw=Path(__file__).resolve().parent\ne=os.environ.copy();e.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')\nwith (w/'stdout.log').open('xb') as o,(w/'stderr.log').open('xb') as er:\n p=subprocess.Popen(['/usr/local/bin/Rscript','--vanilla',str(w/"+repr(script)+"),str(w)],env=e,stdout=o,stderr=er)\n (w/'pid.json').write_text(json.dumps(dict(pid=p.pid,time=time.time())))\n rc=p.wait()\n(w/'exit.json').write_text(json.dumps(dict(exit=rc,time=time.time())))\n")
with (w/'supervisor.stdout').open('xb') as o,(w/'supervisor.stderr').open('xb') as er:p=subprocess.Popen(['python3',str(s)],stdout=o,stderr=er,start_new_session=True)
print(json.dumps(dict(status='STARTED',supervisor_pid=p.pid,root=str(w))))
'''
 z=json.loads(c.t.request(label,payload));c.put(W/'receipts'/(label+'.json'),z);print(z)
if __name__=='__main__':globals()[sys.argv[1]]()
