"""Local paired member descriptions; adapted from PAIRED_UP32_CONTEXT_01.py.
No IFN score, GSEA, DE, p/q, cell-level inferential N, new aliases or new cutoffs.
"""
import os,sys,json,hashlib,shutil,subprocess,time,traceback,ctypes
from pathlib import Path
from datetime import datetime,timezone
os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/HUMAN_GSE159677_PAIRED_IFN_CONTEXT_01_v1'
sys.path.insert(0,str(ROOT/'results/HUMAN_GSE247238_GSE294291_PAIRED_CD8_FEASIBILITY_01_v1/private_packages'))
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import psutil
PAT=['Patient_1','Patient_2','Patient_3']
STATES=['all_CD8','CD8_TEM','CD8_TEFF']
SOURCE=ROOT/'results/HUMAN_GSE159677_PAIRED_CD8_MEASURABILITY_01_v1/run01/sources/GSE159677_filtered_batch_corrected_clustered_annotated.rds'
SETS_SOURCE=ROOT/'results/HUMAN_CD8_RNA_IFN_SIXSET_01_v1/inputs/FROZEN_SIX_SETS.json'
RSCRIPT=Path(shutil.which('Rscript'))
RCODE=Path(__file__).with_suffix('.R')
def now():return datetime.now(timezone.utc).isoformat()
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
 return h.hexdigest()
def meta(p):return dict(path=Path(p).relative_to(ROOT).as_posix(),bytes=Path(p).stat().st_size,sha256=sha(p))
def js(x,path):
 (OUT/path).write_text(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def log(event,**kw):
 with (OUT/'logs/execution.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(dict(time=now(),event=event,**kw),ensure_ascii=False)+'\n')
def table(name,rows):
 d=rows if isinstance(rows,pd.DataFrame) else pd.DataFrame(rows)
 p=OUT/'tables'/f'{name}.csv'
 if p.exists():raise FileExistsError(p)
 d.to_csv(p,index=False,na_rep='NA',encoding='utf-8-sig')
 return d
def run_r(action):
 prefix=OUT/'logs'/f'R_{action}'
 if prefix.with_suffix('.receipt.json').exists():
  previous=json.loads(prefix.with_suffix('.receipt.json').read_text())
  if action!='preflight' or previous['exit_code']==0:raise RuntimeError('Existing R receipt; inspect before any retry')
  prefix=OUT/'logs'/'R_preflight_attempt02'
  if prefix.with_suffix('.receipt.json').exists():raise RuntimeError('Second preflight receipt exists')
 started=now();peak=0;peak_vms=0;budget=28*1024**3
 child_env=os.environ.copy();child_env.update(R_LIBS_USER='C:/Users/CYZ20/AppData/Local/R/win-library/4.6',LC_ALL='C',LANG='C')
 with prefix.with_suffix('.stdout.txt').open('w',encoding='utf-8') as so,prefix.with_suffix('.stderr.txt').open('w',encoding='utf-8') as se:
  proc=subprocess.Popen([str(RSCRIPT),'--vanilla',str(RCODE),action],cwd=ROOT,env=child_env,stdout=so,stderr=se,creationflags=subprocess.CREATE_NO_WINDOW)
  observed=psutil.Process(proc.pid)
  with (OUT/'logs'/f'R_{action}_memory.csv').open('w',encoding='utf-8') as mf:
   mf.write('utc,rss_bytes,vms_bytes,available_physical_bytes\n')
   killed=False
   while proc.poll() is None:
    try:
     m=observed.memory_info();peak=max(peak,m.rss);peak_vms=max(peak_vms,m.vms)
     mf.write(f'{now()},{m.rss},{m.vms},{psutil.virtual_memory().available}\n');mf.flush()
     if m.rss>budget or m.vms>budget:
      proc.terminate();killed=True;break
    except psutil.NoSuchProcess:break
    time.sleep(1)
   code=proc.wait()
 receipt=dict(action=action,start=started,end=now(),exit_code=code,pid=proc.pid,peak_rss_bytes=peak,peak_vms_bytes=peak_vms,budget_bytes=budget,budget_terminated=killed,command=[str(RSCRIPT),'--vanilla',str(RCODE),action],R_LIBS_USER=child_env['R_LIBS_USER'],network=False)
 prefix.with_suffix('.receipt.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8')
 log('R_process_complete',**receipt)
 if code or killed:raise RuntimeError(f'R {action} failed; inspect logs, do not reread automatically')
def prepare():
 if OUT.exists() and sys.argv[1]!='resume_prepare':raise RuntimeError('New task root already exists')
 if (OUT/'inputs/RUN_CONFIG.json').exists() or (OUT/'receipts/EXTRACTION.json').exists():raise RuntimeError('Preparation already complete or scientific outputs exist')
 for n in ['inputs','tables','figures','reports','receipts','logs','code','administrative_before']:(OUT/n).mkdir(parents=True,exist_ok=True)
 # Actual dependency and arithmetic checks use synthetic data only.
 a=np.array([[0.,0.],[1.,0.],[2.,4.]])
 v=np.log1p(a/np.array([100,100,200])[:,None]*10000)
 assert v[1,0]==np.log1p(100) and v[0].sum()==0
 assert np.median([0,1,2,3])==1.5
 assert np.mean([1,-2,4])==1 and np.mean([1,-2,4])!=np.average([1,-2,4],weights=[1,2,10])
 assert 20>=20 and not 19>=20
 p=pd.DataFrame({'patient':['p2','p1'],'PA':[1,2],'AC':[3,5]}).set_index('patient');assert p.loc['p1','AC']-p.loc['p1','PA']==3
 assert np.isnan(np.nan) and np.nan!=0
 fig,ax=plt.subplots();ax.plot([0,1],[0,1]);fig.savefig(OUT/'receipts/synthetic_plot.png');plt.close(fig)
 js(dict(status='PASS',time=now(),python=sys.version,executable=sys.executable,modules={m.__name__:dict(version=m.__version__,path=m.__file__) for m in [np,pd,matplotlib,psutil]},new_installations=False,synthetic_only=True,workers=1,threads=1),'receipts/PYTHON_PREFLIGHT.json')
 if not (OUT/'receipts/R_PREFLIGHT.json').exists():run_r('preflight')
 sets=json.loads(SETS_SOURCE.read_text());assert [len(x) for x in sets.values()]==[200,97,73,127,24,196]
 assert set(sets['shared_gamma_alpha'])==set(sets['gamma_full'])&set(sets['alpha_full'])
 assert set(sets['gamma_not_alpha'])==set(sets['gamma_full'])-set(sets['alpha_full'])
 assert set(sets['alpha_not_gamma'])==set(sets['alpha_full'])-set(sets['gamma_full'])
 assert len(set().union(*map(set,sets.values())))==224
 shutil.copy2(SETS_SOURCE,OUT/'inputs/FROZEN_SIX_SETS.json')
 for n in ['PROJECT_CURRENT.md','STATUS.md']:shutil.copy2(ROOT/n,OUT/'administrative_before'/n)
 source_record=meta(SOURCE)
 assert source_record['bytes']==1096772855 and source_record['sha256']=='6fc61d6efd470465146ac18de8d3ac5f77fea38ef35a7330bf953ae7d88999b9'
 protected={SOURCE,SETS_SOURCE}
 for n in ['HUMAN_CD8_IFN_FUNCTION_FIGURES_01_v1','HUMAN_CD8_FIVE_ADT_DESCRIPTIVE_01_v1','HUMAN_GSE314596_CLINICAL_REGRESSION_01_v1','HUMAN_GSE159677_PAIRED_UP32_CONTEXT_01_v1','HUMAN_GSE159677_PAIRED_MEMORY_PROGRAM_01_v1']:
  protected.update(p for p in (ROOT/'results'/n).rglob('*') if p.is_file())
 protected.update(p for p in (ROOT/'results/tables').glob('*GSE159677*') if p.is_file())
 origins=['scripts/governance/HUMAN_GSE159677_PAIRED_CD8_MEASURABILITY_01.R','scripts/governance/HUMAN_GSE159677_PAIRED_UP32_CONTEXT_01.py','reports/HUMAN-GSE159677-PAIRED-CD8-MEASURABILITY-01_completion_v1.md']
 protected.update(ROOT/p for p in origins)
 js([source_record if p==SOURCE else meta(p) for p in sorted(protected)],'inputs/PROTECTED_PRE.json')
 mem=psutil.virtual_memory()
 class MemoryStatus(ctypes.Structure):
  _fields_=[('length',ctypes.c_ulong),('load',ctypes.c_ulong)]+[(n,ctypes.c_ulonglong) for n in ['totalPhysical','availablePhysical','totalPageFile','availablePageFile','totalVirtual','availableVirtual','availableExtendedVirtual']]
 ms=MemoryStatus();ms.length=ctypes.sizeof(ms)
 assert ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(ms))
 assert ms.availablePageFile>=24*1024**3,'Insufficient commit headroom for one full object read'
 config=dict(task='HUMAN-GSE159677-PAIRED-IFN-CONTEXT-01',time=now(),authorized=True,
  authorization='用户：那我们直接用现有的代码完成第二条路。父任务明确限定完整计数接入、固定IFN成员、3患者配对描述，禁止新评分/模型/显著性检验。',
  comparison='AC minus PA within patient',source=source_record,sets=meta(SETS_SOURCE),primary='gamma_full members; no program score',other_sets='frozen membership explanation only',
  retained_labels=['CD8_TEM','CD8_TEFF'],states=STATES,patients=PAT,
  scale='natural log1p(raw_count / whole_gene_cell_total * 10000)',summaries=['median_primary','mean_existing_descriptive_companion','fraction_detected'],
  pair_eligibility='both tissues >=20 cells, reused from PAIRED_UP32_CONTEXT_01; preserve all tissue readouts; ineligible pair delta NA',
  gene_mapping='exact gene_name, unique only; absent/ambiguous NA; no aliases',direction='exact >0,<0,==0; no new near-zero threshold',
  missing='not zero; zero count or exact zero difference retained',group_summary='equal-patient mean per member only when all 3 eligible; no pooling cells across patients',
  prohibitions=['new IFN score','GSEA','DE','P/q','new depth model or restriction','new gates or labels','AB contrast','TCR','ATAC','clinical models'],
  resource=dict(workers=1,threads=1,read_once=True,expected_peak_GiB=22,budget_GiB=28,physical_available_bytes=mem.available,physical_total_bytes=mem.total,available_commit_bytes=ms.availablePageFile,reason='Full serialized object has two unused dense assays; one read then release; no parallel duplicated objects. Summaries fit <1GB; parallel overhead not useful.'),
  provenance='Project I/O and summary code reused; no new author algorithm executed or claim of author code reproduction; source author/Zenodo provenance retained in original report.')
 js(config,'inputs/RUN_CONFIG.json')
 for p in [Path(__file__),RCODE]:shutil.copy2(p,OUT/'code'/p.name)
 table('code_reuse_and_changes',[
  dict(source=origins[0],retained='stored S4/raw_counts access; suffix GSM map; author labels; whole-gene totals; exact symbols; integer checks',changed='replace fixed8 extraction with 224 frozen IFN-union members; add old-ledger exact closure; gzip reusable small table; isolate outputs',role='local project adapter, not reimplementation of author algorithm'),
  dict(source=origins[1],retained='log1p(CP10K); patient/tissue grouping; all_CD8/TEM/TEFF; median and mean; >=20 paired coverage; equal-patient summaries',changed='summarize each frozen member instead of computing UP32 score; omit score/depth/LOO routes; complete paired member plots and coverage',role='descriptive arithmetic reused'),
  dict(source=SETS_SOURCE.relative_to(ROOT).as_posix(),retained='all six exact frozen lists and symbols',changed='none; use membership annotations and coverage, not six tests',role='frozen input')])
 log('PREPARED',real_expression_read=False,protected_files=len(protected))
 print('PREPARED',OUT)
def extract():
 assert json.loads((OUT/'receipts/PYTHON_PREFLIGHT.json').read_text())['status']=='PASS'
 assert json.loads((OUT/'receipts/R_PREFLIGHT.json').read_text())['status']=='PASS'
 # No reread after any successful or uncertain extraction invocation.
 if (OUT/'logs/R_extract.receipt.json').exists() or (OUT/'receipts/EXTRACTION.json').exists():raise RuntimeError('Existing extraction; inspect and reuse')
 run_r('extract')
 print((OUT/'receipts/EXTRACTION.json').read_text())
def describe():
 if (OUT/'receipts/DESCRIPTION.json').exists():raise RuntimeError('Description already complete')
 sets=json.loads((OUT/'inputs/FROZEN_SIX_SETS.json').read_text())
 genes=sorted(set().union(*map(set,sets.values())))
 d=pd.read_csv(OUT/'tables/cell_IFN_raw_counts.csv.gz');mapping=pd.read_csv(OUT/'tables/gene_mapping.csv').set_index('gene')
 assert len(d)==6450 and d.barcode.is_unique
 expected={(PAT[0],'PA'):122,(PAT[0],'AC'):1312,(PAT[1],'PA'):882,(PAT[1],'AC'):2904,(PAT[2],'PA'):188,(PAT[2],'AC'):1042}
 assert d.groupby(['patient','tissue']).size().to_dict()==expected
 raw=d[genes].to_numpy(float);total=d.counts_total.to_numpy(float)
 available=np.array([mapping.loc[g,'status']=='EXACT_UNIQUE' for g in genes])
 assert np.isfinite(raw[:,available]).all() and (raw[:,available]>=0).all()
 assert np.equal(raw[:,available],np.floor(raw[:,available])).all()
 assert np.isnan(raw[:,~available]).all() and (total>0).all()
 values=np.log1p(raw/total[:,None]*10000)
 membership=pd.DataFrame([dict(set_name=s,defined_n=len(gs),gene=g,mapping_status=mapping.loc[g,'status']) for s,gs in sets.items() for g in gs])
 table('frozen_set_members',membership)
 coverage=[];tissue=[];access=[]
 for state in STATES:
  for patient in PAT:
   for t in ['PA','AC']:
    mask=(d.patient==patient)&(d.tissue==t)
    if state!='all_CD8':mask &= d.final_low_level_celltypes==state
    x=values[mask];r=raw[mask];n=int(mask.sum())
    alln=int(((d.patient==patient)&(d.tissue==t)).sum())
    access.append(dict(state=state,patient=patient,tissue=t,n_cells=n,total_author_CD8=alln,state_fraction=n/alln,median_counts=float(np.median(total[mask])) if n else np.nan,median_nFeature=float(d.loc[mask,'nFeature'].median()) if n else np.nan,eligible_tissue=n>=20))
    for i,g in enumerate(genes):
     valid=bool(available[i] and n>0)
     tissue.append(dict(state=state,patient=patient,tissue=t,gene=g,n_cells=n,mapping_status=mapping.loc[g,'status'],count_sum=float(r[:,i].sum()) if valid else np.nan,detected_cells=int((r[:,i]>0).sum()) if valid else np.nan,detected_fraction=float((r[:,i]>0).mean()) if valid else np.nan,median=float(np.median(x[:,i])) if valid else np.nan,mean=float(np.mean(x[:,i])) if valid else np.nan,q25=float(np.quantile(x[:,i],.25)) if valid else np.nan,q75=float(np.quantile(x[:,i],.75)) if valid else np.nan))
    for s,gs in sets.items():
     ix=[genes.index(g) for g in gs];av=available[ix]
     det=np.array([(r[:,i]>0).any() if available[i] and n else False for i in ix])
     coverage.append(dict(state=state,patient=patient,tissue=t,set_name=s,defined_n=len(gs),unique_mapped=int(av.sum()),absent_or_ambiguous=int((~av).sum()),detected_at_least_one_cell=int(det.sum()),mapped_allzero=int((av & ~det).sum()),n_cells=n,missing_symbols=';'.join(g for g in gs if mapping.loc[g,'status']!='EXACT_UNIQUE')))
 access=table('data_access_and_composition',access);tissue=table('tissue_member_expression',tissue);table('set_coverage_by_tissue',coverage)
 lookup=tissue.set_index(['state','patient','tissue','gene'])
 rows=[]
 for state in STATES:
  for patient in PAT:
   for g in genes:
    pa=lookup.loc[(state,patient,'PA',g)];ac=lookup.loc[(state,patient,'AC',g)]
    eligible=pa.n_cells>=20 and ac.n_cells>=20 and mapping.loc[g,'status']=='EXACT_UNIQUE'
    reason='evaluable' if eligible else ('missing_or_ambiguous_gene' if mapping.loc[g,'status']!='EXACT_UNIQUE' else 'at_least_one_tissue_below_20')
    r=dict(state=state,patient=patient,gene=g,PA_n=int(pa.n_cells),AC_n=int(ac.n_cells),eligible=bool(eligible),reason=reason)
    for metric in ['median','mean','detected_fraction']:
     r['PA_'+metric]=pa[metric];r['AC_'+metric]=ac[metric];r['D_'+metric]=ac[metric]-pa[metric] if eligible else np.nan
    rows.append(r)
 pairs=table('paired_patient_members',rows)
 directions=[]
 for (state,g),a in pairs.groupby(['state','gene'],sort=False):
  for metric in ['median','mean','detected_fraction']:
   v=a.loc[a.eligible,'D_'+metric];full=len(v)==3
   directions.append(dict(state=state,gene=g,metric=metric,n_eligible_patients=len(v),up=int((v>0).sum()),down=int((v<0).sum()),zero=int((v==0).sum()),equal_patient_mean_D=v.mean() if full else np.nan,min_D=v.min() if full else np.nan,max_D=v.max() if full else np.nan,status='three_pairs' if full else 'incomplete_no_group_summary'))
 directions=table('member_direction_consistency',directions)
 rows=[]
 for state in STATES:
  for patient in PAT:
   p=pairs[(pairs.state==state)&(pairs.patient==patient)].set_index('gene')
   for s,gs in sets.items():
    a=p.loc[gs]
    for metric in ['median','mean']:
     v=a['D_'+metric]
     rows.append(dict(state=state,patient=patient,set_name=s,metric=metric,defined_n=len(gs),evaluable_members=int(v.notna().sum()),positive=int((v>0).sum()),negative=int((v<0).sum()),exact_zero=int((v==0).sum()),unavailable=int(v.isna().sum()),role='member tally, not score or independent tests'))
 table('set_member_direction_tallies',rows)
 unioncov=[]
 for s,gs in sets.items():
  ix=[genes.index(g) for g in gs];av=available[ix];det=np.array([(raw[:,i]>0).any() if available[i] else False for i in ix])
  unioncov.append(dict(set_name=s,defined_n=len(gs),unique_mapped=int(av.sum()),detected_CD8=int(det.sum()),mapped_allzero=int((av & ~det).sum()),missing=';'.join(g for g in gs if mapping.loc[g,'status']!='EXACT_UNIQUE')))
 table('set_coverage_overall',unioncov)
 js(dict(status='DESCRIPTIVE_TABLES_COMPLETE',time=now(),patients=3,cells=6450,union_members=224,tissue_member_rows=len(tissue),paired_member_rows=len(pairs),statistical_tests=0,new_scores=0,new_models=0,depth_restriction=False),'receipts/DESCRIPTION.json')
 log('DESCRIPTIONS_COMPLETE',paired_rows=len(pairs))
 print(pd.DataFrame(unioncov).to_string(index=False));print(access.to_string(index=False))
def figures():
 if (OUT/'receipts/FIGURES.json').exists():
  if sys.argv[1]!='figures_layout_repair':raise RuntimeError('Figures already generated')
  backup=OUT/'logs/figures_layout_before'
  if backup.exists():raise RuntimeError('Layout backup already exists')
  backup.mkdir()
  for f in (OUT/'figures').iterdir():shutil.copy2(f,backup/f.name)
  shutil.copy2(OUT/'receipts/FIGURES.json',backup/'FIGURES.json')
 sets=json.loads((OUT/'inputs/FROZEN_SIX_SETS.json').read_text());pairs=pd.read_csv(OUT/'tables/paired_patient_members.csv')
 access=pd.read_csv(OUT/'tables/data_access_and_composition.csv')
 plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False})
 files=[]
 for metric in ['median','mean']:
  fig,axs=plt.subplots(3,3,figsize=(11,10))
  a=pairs[pairs.gene.isin(sets['gamma_full'])]
  lim=max(a['PA_'+metric].max(),a['AC_'+metric].max())*1.04
  for i,state in enumerate(STATES):
   for j,patient in enumerate(PAT):
    ax=axs[i,j];p=a[(a.state==state)&(a.patient==patient)]
    good=p[p.eligible]; ax.plot([0,lim],[0,lim],color='#999',lw=.8)
    ax.scatter(good['PA_'+metric],good['AC_'+metric],s=12,alpha=.5,color='#276E9B')
    ax.set_xlim(-.1,lim);ax.set_ylim(-.1,lim);ax.set_aspect('equal')
    ax.set_title(f'{state} | P{j+1} | n={int(p.PA_n.iloc[0])}/{int(p.AC_n.iloc[0])}')
    ax.set_xlabel('PA '+metric);ax.set_ylabel('AC '+metric)
  fig.suptitle('GSE159677 | paired IFN-gamma member expression',y=.995)
  fig.text(.04,.015,f'197/200 fixed gamma members mapped; 3 unavailable. Each point = one member; coincident zeros overlap.\nWithin-patient {metric} of cell log1p(CP10K), full-gene UMI denominator; existing author CD8 labels.\nPA adjacent / AC core; no score or significance test. v1 | 2026-10-20',fontsize=9)
  fig.tight_layout(rect=[0,.07,1,.97])
  for ext in ['png','pdf']:
   name=f'gamma200_paired_{metric}.{ext}';fig.savefig(OUT/'figures'/name,dpi=180);files.append(name)
  plt.close(fig)
 # Complete union; alphabetical pagination fixed independently of effects.
 genes=sorted(pairs.gene.unique());columns=[(s,p) for s in STATES for p in PAT]
 for metric in ['median','mean']:
  matrix=pairs.pivot(index='gene',columns=['state','patient'],values='D_'+metric).reindex(index=genes,columns=pd.MultiIndex.from_tuples(columns))
  vmax=float(np.nanmax(np.abs(matrix.to_numpy())));vmax=vmax if vmax>0 else 1
  name=f'all224_member_deltas_{metric}.pdf'
  with PdfPages(OUT/'figures'/name) as pdf:
   for page,start in enumerate(range(0,len(genes),56),1):
    block=matrix.iloc[start:start+56];fig,ax=plt.subplots(figsize=(10,13.5))
    cmap=plt.get_cmap('RdBu_r').copy();cmap.set_bad('#D0D0D0')
    im=ax.imshow(block.to_numpy(),aspect='auto',cmap=cmap,vmin=-vmax,vmax=vmax,interpolation='nearest')
    labels=[g+(' [shared]' if g in sets['shared_gamma_alpha'] else ' [gamma]' if g in sets['gamma_full'] else ' [alpha]') for g in block.index]
    ax.set_yticks(range(len(block)),labels,fontsize=8)
    ax.set_xticks(range(9),[s.replace('CD8_','')+' P'+p[-1] for s,p in columns],rotation=45,ha='right')
    ax.axvline(2.5,color='black',lw=.8);ax.axvline(5.5,color='black',lw=.8)
    ax.set_title(f'GSE159677 | AC - PA {metric} expression | page {page}/4')
    fig.colorbar(im,ax=ax,shrink=.6,label='Delta of tissue '+metric+' log1p(CP10K)')
    fig.text(.03,.015,'All 224 frozen union members, alphabetical order. Grey = unavailable; white = exact zero / near zero on continuous scale.\nPatient pairs are the biological units (N=3). Fixed labels and >=20 cells/tissue eligibility. No tests or program scores. v1',fontsize=8)
    fig.tight_layout(rect=[.02,.05,1,1]);pdf.savefig(fig)
    png=f'all224_member_deltas_{metric}_page{page}.png';fig.savefig(OUT/'figures'/png,dpi=160);files.append(png);plt.close(fig)
  files.append(name)
 fig,axs=plt.subplots(1,2,figsize=(11,4.8));colors={'CD8_TEM':'#3A7CA5','CD8_TEFF':'#D69F4C'}
 ordered=[(p,t) for p in PAT for t in ['PA','AC']]
 for ax,metric,label in zip(axs,['n_cells','state_fraction'],['Cells','Fraction of author CD8']):
  bottom=np.zeros(6)
  for state in STATES[1:]:
   a=access[access.state==state].set_index(['patient','tissue']);v=np.array([a.loc[k,metric] for k in ordered])
   ax.bar(range(6),v,bottom=bottom,label=state,color=colors[state]);bottom+=v
  ax.set_xticks(range(6),[p[-1]+' '+t for p,t in ordered]);ax.set_ylabel(label)
 axs[1].legend(frameon=False,loc='upper center',bbox_to_anchor=(.5,1.13),ncol=2);fig.suptitle('GSE159677 | existing TEM / TEFF composition')
 fig.text(.03,.02,'3 paired patients; no relabelling or cell inclusion changes. PA adjacent artery / AC calcified core. Descriptive only. v1',fontsize=9)
 fig.tight_layout(rect=[0,.07,1,.90])
 for ext in ['png','pdf']:
  name=f'tissue_composition.{ext}';fig.savefig(OUT/'figures'/name,dpi=180);files.append(name)
 plt.close(fig);js(dict(status='RENDERED_AWAITING_VISUAL_REVIEW',files=files),'receipts/FIGURES.json')
 print('FIGURES',len(files))
if __name__=='__main__':
 try:
  action=sys.argv[1];{'prepare':prepare,'resume_prepare':prepare,'extract':extract,'describe':describe,'figures':figures,'figures_layout_repair':figures}[action]()
 except Exception:
  if (OUT/'logs').exists():log('ERROR',traceback=traceback.format_exc())
  raise
