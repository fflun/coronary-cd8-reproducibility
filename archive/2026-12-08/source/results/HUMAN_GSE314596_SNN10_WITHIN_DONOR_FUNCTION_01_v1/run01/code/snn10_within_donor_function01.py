"""Frozen within-donor comparison: only pre-existing small summaries; no expression/scoring."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[k]='1'
import sys,json,csv,hashlib,datetime,subprocess,shutil,statistics as st
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'results/HUMAN_GSE246315_MODULE_VALIDATION_01_v1/run01/private_packages'))
import numpy as np
import pandas as pd
import scipy
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image
ROOT=Path(__file__).resolve().parents[2]
B=ROOT/'results/HUMAN_GSE314596_SNN10_WITHIN_DONOR_FUNCTION_01_v1/run01'
F=ROOT/'reports/tasks/HUMAN-GSE314596-SNN10-WITHIN-DONOR-FUNCTION-01_freeze_v1.json'
RS=ROOT/'scripts/atlas/snn10_within_donor_function01_stats.R'
R=Path('C:/Program Files/R/R-4.6.1/bin/x64/Rscript.exe')
PROGS=['memory_preserving_candidate','GZMK_transitional','cytotoxic_terminal']
LABELS=['Memory-preserving','GZMK-related effector','Cytotoxic / terminal-related']
REFS=[6,0,3]
MAIN={'WashU1','WashU2','sample10','sample20','sample22','sample25','sample36','sample37','sample38','sample43','sample44','sample46','sample47','sample50'}
WIDE=MAIN|{'sample16','sample18','sample23','sample24'}
now=lambda:datetime.datetime.now(datetime.timezone.utc).isoformat()
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def dump(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
def log(event,**kw):
 with (B/'logs/execution.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(dict(time=now(),event=event,**kw),ensure_ascii=False)+'\n')
def save(df,n):df.to_csv(B/'tables'/n,index=False,float_format='%.17g',na_rep='NA')
def read(n):return pd.read_csv(B/'tables'/n,float_precision='round_trip')
def hashes():
 f=json.loads(F.read_text(encoding='utf-8-sig'));rows=[]
 for r in [f['taskbook']]+f['inputs']+[f['administrative_freeze_script']]:
  p=Path(r['path']);ok=p.stat().st_size==r['bytes'] and sha(p)==r['sha256']
  rows.append(dict(**r,verified=ok));assert ok,str(p)
 return rows
def run_r(mode,out):
 env=os.environ.copy();env.update(LC_ALL='C',LANG='C')
 command=[str(R),'--vanilla',RS.relative_to(ROOT).as_posix(),mode,out.relative_to(ROOT).as_posix()]
 start=now();p=subprocess.run(command,cwd=ROOT,env=env,capture_output=True)
 n=1+len(list((B/'logs').glob(f'R_{mode}_*.stdout')))
 (B/'logs'/f'R_{mode}_{n}.stdout').write_bytes(p.stdout);(B/'logs'/f'R_{mode}_{n}.stderr').write_bytes(p.stderr)
 log('R_'+mode,start=start,end=now(),exit=p.returncode,command=command)
 if p.returncode:raise RuntimeError(p.stderr.decode(errors='replace'))
def effect(d):
 d=np.asarray(d,float);assert np.isfinite(d).all() and len(d)
 z=d[d!=0];r=stats.rankdata(abs(z),method='average')
 return dict(n=len(d),n_nonzero=len(z),positive=int(sum(d>0)),zero=int(sum(d==0)),negative=int(sum(d<0)),median_delta=float(np.median(d)),q25=float(np.quantile(d,.25)),q75=float(np.quantile(d,.75)),V=float(sum(r[z>0])),rank_biserial=float(sum(np.sign(z)*r)/sum(r)) if len(z) else 0.)
def holm(p):
 p=np.asarray(p,float);i=np.argsort(p);a=np.empty(len(p));a[i]=np.minimum(1,np.maximum.accumulate(p[i]*np.arange(len(p),0,-1)));return a
def preflight():
 assert not (B/'receipts/preflight.json').exists(),'Do not restart passed preflight'
 for n in ['receipts','tables','figures','reports','logs','code','inputs','administrative_before']:(B/n).mkdir(parents=True,exist_ok=True)
 log('AUTHORIZED',scope='Latest user execution authorization; original frozen design retained; no disease/HLAII rerun',resources='local 1 process, internal threads 1, budget 1GB')
 for n in ['PROJECT_CURRENT.md','STATUS.md']:
  if not (B/'administrative_before'/n).exists():shutil.copy2(ROOT/n,B/'administrative_before'/n)
 dump(B/'receipts/input_pre_integrity.json',hashes())
 shutil.copy2(F,B/'inputs'/F.name)
 f=json.loads(F.read_text(encoding='utf-8-sig'));shutil.copy2(f['taskbook']['path'],B/'inputs'/Path(f['taskbook']['path']).name)
 syn=B/'receipts/synthetic';syn.mkdir(exist_ok=True);run_r('preflight',syn)
 rr=pd.read_csv(syn/'synthetic_R.csv');fixtures=[[-3,-2,-1,0,1,2,2,4],[0,0,0,0],[1,1,2,3,4],[-1,-1,-2,-3,-4]]
 for i,d in enumerate(fixtures):
  e=effect(d)
  for k,v in e.items():assert np.isclose(v,rr.iloc[i][k],rtol=1e-12,atol=1e-14),(i,k)
  p=1 if not np.any(d) else stats.wilcoxon(d,zero_method='wilcox',correction=True,alternative='two-sided',method='approx').pvalue
  assert np.isclose(p,rr.iloc[i].p,rtol=1e-12,atol=1e-14)
 hh=pd.read_csv(syn/'synthetic_holm.csv');assert np.allclose(holm(hh.p),hh.holm)
 assert np.isnan(np.array([np.nan])[0]);assert [(n>=5,n>=3) for n in [0,2,3,4,5]]==[(False,False),(False,False),(False,True),(False,True),(True,True)]
 a=pd.DataFrame({'sample':['a','b','c'],'d':[1,-1,3]});assert all(len(a[a['sample']!=s])==2 for s in a['sample'])
 fig,ax=plt.subplots();ax.scatter([0,1],[0,1]);fig.savefig(syn/'plot.png');plt.close(fig)
 with Image.open(syn/'plot.png') as im:im.verify()
 code=[dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)) for p in [Path(__file__).resolve(),RS]]
 dump(B/'inputs/execution_code_freeze.json',code)
 dump(B/'receipts/preflight.json',dict(status='PASS',time=now(),real_expression_read=False,real_summary_parsed=False,python=sys.version,executable=sys.executable,package_paths={x.__name__:x.__file__ for x in [np,pd,scipy,matplotlib]},versions={x.__name__:x.__version__ for x in [np,pd,scipy,matplotlib]},R=str(R),tests=['paired direction','ties and zeros','all-zero special case','R NA rejection','threshold boundaries','fixed nine Holm','LOO fixed eligibility','PNG']))
 print('PREFLIGHT PASS; synthetic only')
def prepare():
 assert (B/'receipts/preflight.json').exists() and not (B/'receipts/input_ready.json').exists()
 hashes()
 src=ROOT/'results/CD8_SNN10_EXISTING_CODETECTION_20261021/by_sample_group.csv'
 cols=['dataset','sample_batch','working_cluster','n']+[f'score_{p}_median' for p in PROGS]+['nFeature_RNA_median','nCount_RNA_median']
 s=pd.read_csv(src,usecols=cols,float_precision='round_trip');s=s[s.dataset.eq('GSE314596')].copy()
 s['sample']=s.sample_batch.str.removeprefix('GSE314596_');s['cluster']=s.working_cluster.str.removeprefix('SNN_WORK_').astype(int)
 assert not s.duplicated(['sample','cluster']).any();assert set(s.cluster)=={0,3,6,10,13}
 c=pd.read_csv(ROOT/'results/HUMAN_GSE314596_CLINICAL_01_v1/inputs/clinical.csv',usecols=['Seurat sampleID','Label','in_frozen_CD8','match_status'])
 c=c[c.in_frozen_CD8.astype(str).str.upper().eq('TRUE')].rename(columns={'Seurat sampleID':'sample','Label':'patient'})
 assert len(c)==26 and c['sample'].is_unique and c.patient.is_unique and c.match_status.eq('EXACT_AUTHOR_SAMPLEID_MATCH').all()
 cc=pd.read_csv(ROOT/'results/HUMAN_GSE314596_SNN10_CLINICAL_CONTEXT_01_v1/tables/eligibility_and_coverage.csv',usecols=['sample','patient','n_CD8','n10','n6','n0','n3']+[f'eligible{t}_{r}' for t in [5,3] for r in REFS])
 assert len(cc)==26 and cc['sample'].is_unique and set(cc['sample'])==set(c['sample'])
 check=c.merge(cc[['sample','patient']],on='sample',validate='one_to_one');assert check.patient_x.eq(check.patient_y).all()
 assert cc.n_CD8.sum()==13330 and cc.n10.sum()==240
 # Protection only: no score reaggregation from cells. Current membership metadata closes the input counts.
 f=json.loads(F.read_text(encoding='utf-8-sig'));mp=next(Path(x['path']) for x in f['inputs'] if Path(x['path']).name=='cell_context.csv')
 m=pd.read_csv(mp,usecols=['barcode','dataset','sample_id','working_cluster','in_candidate127','in_supporting473'])
 assert len(m)==16323 and m.barcode.is_unique
 ca=m.in_candidate127.astype(str).str.upper().eq('TRUE');su=m.in_supporting473.astype(str).str.upper().eq('TRUE')
 assert ca.sum()==127 and su.sum()==473 and not (ca&su).any()
 m=m[m.dataset.eq('GSE314596')];assert len(m)==13330
 nmap=m.groupby(['sample_id','working_cluster']).size();idx=s.set_index(['sample','cluster'])
 for row in cc.itertuples():
  for g in [10,6,0,3]:
   n=int(nmap.get((row.sample,f'SNN_WORK_{g}'),0));assert n==getattr(row,f'n{g}')
   assert n==(int(idx.loc[(row.sample,g),'n']) if (row.sample,g) in idx.index else 0)
 for g,total in [(10,240),(6,1233),(0,2338),(3,1713)]:assert cc[f'n{g}'].sum()==total
 for r in REFS:
  for t,expected in [(5,MAIN),(3,WIDE)]:
   actual=(cc.n10>=t)&(cc[f'n{r}']>=t)
   old=cc[f'eligible{t}_{r}'].astype(str).str.upper().eq('TRUE');assert actual.equals(old)
   assert set(cc.loc[actual,'sample'])==expected
   cc[f'eligible{t}_{r}']=actual
  cc[f'reason_{r}']=np.where(cc[f'eligible5_{r}'],'PRIMARY',np.where(cc[f'eligible3_{r}'],'SENSITIVITY_ONLY','INSUFFICIENT_CELLS'))
 save(cc,'donor_group_coverage.csv')
 dic=pd.read_csv(ROOT/'results/tables/atlas_CD8_state01_marker_program_dictionary.csv');dic=dic[dic.program.isin(PROGS)]
 assert dic.groupby('program').size().to_dict()=={'GZMK_transitional':6,'cytotoxic_terminal':10,'memory_preserving_candidate':7}
 save(dic,'program_dictionary_reused.csv')
 rows=[]
 for row in cc.itertuples():
  for ref in REFS:
   for prog in PROGS:
    field=f'score_{prog}_median';a=float(idx.loc[(row.sample,10),field]) if row.n10 else np.nan
    b=float(idx.loc[(row.sample,ref),field]) if getattr(row,f'n{ref}') else np.nan
    assert (np.isfinite(a) if row.n10 else np.isnan(a)) and np.isfinite(b)
    rows.append(dict(sample=row.sample,patient=row.patient,reference=ref,program=prog,n10=row.n10,nref=getattr(row,f'n{ref}'),score10=a,score_ref=b,delta=a-b,eligible5=getattr(row,f'eligible5_{ref}'),eligible3=getattr(row,f'eligible3_{ref}'),status='EVALUABLE' if row.n10 else 'NA_NO_GROUP10'))
 p=pd.DataFrame(rows);assert len(p)==234 and len(p[p.eligible5])==126 and len(p[p.eligible3])==162
 assert p[p['sample'].eq('sample37')].n10.eq(107).all();save(p,'paired_program_values.csv')
 dep=pd.read_csv(ROOT/'results/HUMAN_GSE314596_SNN10_CLINICAL_CONTEXT_01_v1/tables/depth_by_donor_group.csv',usecols=['sample','cluster','n']+[f'{v}_{q}' for v in ['nFeature_RNA','nCount_RNA'] for q in ['q25','median','q75']],float_precision='round_trip').set_index(['sample','cluster'])
 dr=[]
 for row in cc.itertuples():
  if not row.n10:continue
  for ref in REFS:
   aa=dep.loc[(row.sample,10)];bb=dep.loc[(row.sample,ref)]
   rr=dict(sample=row.sample,patient=row.patient,reference=ref,eligible5=getattr(row,f'eligible5_{ref}'),eligible3=getattr(row,f'eligible3_{ref}'))
   for v in ['nFeature_RNA','nCount_RNA']:
    for q in ['q25','median','q75']:rr[f'{v}_{q}_10']=aa[f'{v}_{q}'];rr[f'{v}_{q}_ref']=bb[f'{v}_{q}']
    rr[f'{v}_IQR_overlap']=bool(max(aa[f'{v}_q25'],bb[f'{v}_q25'])<=min(aa[f'{v}_q75'],bb[f'{v}_q75']))
   dr.append(rr)
 save(pd.DataFrame(dr),'depth_context.csv')
 dump(B/'receipts/input_ready.json',dict(status='PASS',time=now(),cells=13330,atlas_cells=16323,candidate=127,supporting=473,donors=26,main=14,sensitivity=18,comparisons=9,score_recalculation=False,HLAII_loaded_for_computation=False,disease_labels_loaded=False))
 log('INPUT_READY',main=14,sensitivity=18,candidate=127,supporting=473);print('INPUT PASS; 14 main /18 sensitivity')
def compute():
 assert (B/'receipts/input_ready.json').exists() and not (B/'tables/primary_9_comparisons.csv').exists()
 run_r('run',B/'tables');p=read('paired_program_values.csv');rows=[];loo=[]
 for prog in PROGS:
  for ref in REFS:
   q=p[(p.program==prog)&(p.reference==ref)]
   main=q[q.eligible5];wide=q[q.eligible3]
   rows.append(dict(program=prog,reference=ref,**effect(wide.delta)))
   full=effect(main.delta)
   for sample in main['sample']:
    e=effect(main.loc[main['sample']!=sample,'delta'])
    loo.append(dict(program=prog,reference=ref,omitted=sample,**e,main_median_delta=full['median_delta'],same_median_direction=bool(np.sign(e['median_delta'])==np.sign(full['median_delta']))))
 save(pd.DataFrame(rows),'ge3_sensitivity_no_tests.csv');save(pd.DataFrame(loo),'primary_leave_one_donor_out.csv')
 log('COMPUTE_COMPLETE',paired_tests=9,LOO=len(loo),sensitivity_tests=0)
def validate():
 p=read('paired_program_values.csv');r=read('primary_9_comparisons.csv');l=read('primary_leave_one_donor_out.csv');s=read('ge3_sensitivity_no_tests.csv');checks=[]
 def ck(n,ok):
  checks.append(dict(check=n,PASS=bool(ok)))
  assert ok,n
 ck('9_main',len(r)==9);ck('9_ge3',len(s)==9);ck('126_LOO',len(l)==126)
 for row in r.itertuples():
  q=p[(p.program==row.program)&(p.reference==row.reference)&p.eligible5]
  d=q.delta.to_numpy();w=stats.wilcoxon(d,zero_method='wilcox',correction=True,alternative='two-sided',method='approx') if np.any(d) else None
  ck(f'{row.program}_{row.reference}_p',np.isclose(w.pvalue if w else 1,row.p,rtol=1e-10,atol=1e-14))
  for k,v in effect(d).items():ck(f'{row.program}_{row.reference}_{k}',np.isclose(v,getattr(row,k),rtol=1e-12,atol=1e-14))
 ck('Holm9_independent',np.allclose(holm(r.p),r.holm_m9,rtol=1e-12,atol=1e-14))
 # Independent CSV dictionary extraction (no pandas aggregation) verifies original stored values, deltas, medians and signed-rank effects.
 with (ROOT/'results/CD8_SNN10_EXISTING_CODETECTION_20261021/by_sample_group.csv').open(encoding='utf-8-sig',newline='') as f:
  original={(x['sample_batch'].removeprefix('GSE314596_'),int(x['working_cluster'].removeprefix('SNN_WORK_'))):x for x in csv.DictReader(f) if x['dataset']=='GSE314596'}
 for row in p.itertuples():
  x=original.get((row.sample,10));y=original[(row.sample,row.reference)];field=f'score_{row.program}_median'
  ck(f'original_{row.sample}_{row.reference}_{row.program}',row.score_ref==float(y[field]) and (row.score10==float(x[field]) and row.delta==float(x[field])-float(y[field]) if x else pd.isna(row.score10) and pd.isna(row.delta)))
 for row in s.itertuples():
  q=p[(p.program==row.program)&(p.reference==row.reference)&p.eligible3]
  ck(f'ge3_{row.program}_{row.reference}',np.isclose(st.median(q.delta),row.median_delta,atol=1e-14) and row.n==18)
 for row in l.itertuples():
  q=p[(p.program==row.program)&(p.reference==row.reference)&p.eligible5&(p['sample']!=row.omitted)]
  ck(f'loo_{row.program}_{row.reference}_{row.omitted}',np.isclose(st.median(q.delta),row.median_delta,atol=1e-14) and len(q)==13)
 for row in r.itertuples():
  q=p[(p.program==row.program)&(p.reference==row.reference)&p.eligible5];v=[float(x) for x in q.delta if x!=0]
  ranks=[1+sum(abs(y)<abs(x) for y in v)+(sum(abs(y)==abs(x) for y in v)-1)/2 for x in v]
  rb=sum((1 if x>0 else -1)*rank for x,rank in zip(v,ranks))/sum(ranks) if ranks else 0
  ck(f'python_pairwise_ranks_{row.program}_{row.reference}',np.isclose(rb,row.rank_biserial,atol=1e-14))
 ck('sample37_retained_9',len(p[p['sample'].eq('sample37')&p.eligible5])==9)
 post=hashes();dump(B/'receipts/input_post_integrity.json',post)
 for x in json.loads((B/'inputs/execution_code_freeze.json').read_text(encoding='utf-8')):ck('code_'+Path(x['path']).name,sha(Path(x['path']))==x['sha256'])
 save(pd.DataFrame(checks),'numeric_checks.csv')
 interpretation=[]
 for row in r.itertuples():
  ll=l[(l.program==row.program)&(l.reference==row.reference)];ss=s[(s.program==row.program)&(s.reference==row.reference)].iloc[0]
  interpretation.append(dict(program=row.program,reference=row.reference,main_median=row.median_delta,positive=row.positive,zero=row.zero,negative=row.negative,holm=row.holm_m9,ge3_median=ss.median_delta,ge3_positive=ss.positive,ge3_negative=ss.negative,LOO_min=ll.median_delta.min(),LOO_max=ll.median_delta.max(),LOO_same_direction=int(ll.same_median_direction.sum()),without_sample37=ll[ll.omitted.eq('sample37')].median_delta.iloc[0],coverage_direction_same=bool(np.sign(ss.median_delta)==np.sign(row.median_delta)),evidence='WITHIN_SOURCE_SAME_RNA_EXPLORATORY_DESCRIPTION_NOT_IDENTITY_PROOF'))
 save(pd.DataFrame(interpretation),'interpretation_matrix.csv')
 dump(B/'receipts/numeric_validation.json',dict(status='PASS',checks=len(checks),time=now(),independent='R versus SciPy signed rank; CSV/stdlib medians; pairwise rank definition'))
 log('VALIDATION_PASS',checks=len(checks));print(pd.DataFrame(interpretation).to_string(index=False))
def figures():
 assert (B/'receipts/numeric_validation.json').exists()
 p=read('paired_program_values.csv');r=read('primary_9_comparisons.csv');i=read('interpretation_matrix.csv')
 plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
 fig,axes=plt.subplots(3,3,figsize=(12,9),sharey=True)
 for a,prog in enumerate(PROGS):
  for b,ref in enumerate(REFS):
   ax=axes[a,b];q=p[(p.program==prog)&(p.reference==ref)&p.eligible5].sort_values('sample');row=r[(r.program==prog)&(r.reference==ref)].iloc[0]
   xs=np.linspace(-.22,.22,len(q));ax.scatter(xs,q.delta,s=30,c='#356CA1');ax.axhline(0,c='#666',lw=.8,ls='--');ax.hlines(row.median_delta,-.3,.3,color='black',lw=1.7)
   for x,rr in zip(xs,q.itertuples()):
    if rr.sample=='sample37':ax.scatter([x],[rr.delta],s=85,facecolors='none',edgecolors='#B56524',lw=1.5)
   ax.set_xlim(-.6,.6);ax.set_xticks([]);ax.grid(axis='y',alpha=.17)
   ax.set_title(f'Group 10 minus {ref}\nn=14; Holm P={row.holm_m9:.3g}',fontsize=10)
   if b==0:ax.set_ylabel(LABELS[a]+'\nWithin-donor score difference')
 fig.suptitle('GSE314596 | Fixed-state within-donor program comparison',fontsize=14)
 fig.text(.04,.015,'One point = one author-linked donor; black line = median; outlined point = sample37 (retained).\nEach state >=5 cells; nine two-sided paired Wilcoxon tests, Holm family=9. Existing scores; no disease comparison. v1',fontsize=9)
 fig.tight_layout(rect=(0,.07,1,.95))
 for ext in ['png','pdf']:fig.savefig(B/f'figures/01_donor_differences.{ext}',dpi=180)
 plt.close(fig)
 fig,axes=plt.subplots(1,3,figsize=(13,5),sharex=True)
 for ax,prog,label in zip(axes,PROGS,LABELS):
  for y,ref in enumerate(REFS):
   rr=i[(i.program==prog)&(i.reference==ref)].iloc[0]
   ax.hlines(y,rr.LOO_min,rr.LOO_max,color='#777',lw=3,label='Leave-one-donor-out range' if y==0 else None)
   ax.scatter(rr.main_median,y,s=60,color='#356CA1',label='Main >=5 (n=14)' if y==0 else None,zorder=3)
   ax.scatter(rr.ge3_median,y+.17,s=60,marker='D',facecolors='none',edgecolors='#B56524',label='Sensitivity >=3 (n=18)' if y==0 else None,zorder=3)
  ax.axvline(0,color='#555',ls='--',lw=.8);ax.set_yticks(range(3),[f'10 minus {x}' for x in REFS]);ax.invert_yaxis();ax.set_ylim(2.6,-.6);ax.set_title(label);ax.set_xlabel('Median within-donor difference');ax.grid(axis='x',alpha=.18)
 handles,labels=axes[0].get_legend_handles_labels();fig.legend(handles,labels,loc='lower center',bbox_to_anchor=(.5,.07),ncol=3,frameon=False,fontsize=9)
 fig.suptitle('GSE314596 | Coverage and donor-influence sensitivity',fontsize=14)
 fig.text(.04,.015,'Bars are leave-one-donor-out ranges, NOT confidence intervals. No additional P values. All three references retained. v1',fontsize=9)
 fig.tight_layout(rect=(0,.18,1,.93))
 for ext in ['png','pdf']:fig.savefig(B/f'figures/02_sensitivity.{ext}',dpi=180)
 plt.close(fig);log('FIGURES_RENDERED',count=2,formats=['PNG','PDF'])
if __name__=='__main__':
 mode=sys.argv[1]
 try:{'preflight':preflight,'prepare':prepare,'compute':compute,'validate':validate,'figures':figures}[mode]()
 except Exception as e:
  if (B/'logs').exists():log('ERROR',stage=mode,type=type(e).__name__,message=str(e))
  raise
