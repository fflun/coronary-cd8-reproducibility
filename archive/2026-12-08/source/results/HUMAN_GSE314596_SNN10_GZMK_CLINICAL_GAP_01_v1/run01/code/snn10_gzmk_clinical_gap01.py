"""Authorized fixed single-program disease-gap task; no expression or rescoring."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'): os.environ[k]='1'
import sys,json,csv,hashlib,datetime,subprocess,shutil,statistics,traceback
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
TASK='HUMAN-GSE314596-SNN10-GZMK-CLINICAL-GAP-01'
B=ROOT/'results/HUMAN_GSE314596_SNN10_GZMK_CLINICAL_GAP_01_v1/run01'
F=ROOT/f'reports/tasks/{TASK}_freeze_v1.json'
RS=ROOT/'scripts/atlas/snn10_gzmk_clinical_gap01_stats.R'
R=Path('C:/Program Files/R/R-4.6.1/bin/x64/Rscript.exe')
OLD=ROOT/'results/HUMAN_GSE314596_SNN10_WITHIN_DONOR_FUNCTION_01_v1/run01/tables'
CL=ROOT/'results/HUMAN_GSE314596_SNN10_CLINICAL_CONTEXT_01_v1/tables'
MAIN={'WashU2','sample20','sample37','sample46','sample47','sample50','WashU1','sample10','sample22','sample25','sample36','sample44'}
WIDE=MAIN|{'sample16','sample18','sample23','sample24'}
now=lambda:datetime.datetime.now(datetime.timezone.utc).isoformat()
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
checks=[]
def dump(p,x): p.write_text(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def log(event,**kw):
 with (B/'logs/execution.jsonl').open('a',encoding='utf-8') as f: f.write(json.dumps(dict(time=now(),event=event,**kw),ensure_ascii=False)+'\n')
def ck(name,ok):
 checks.append(dict(check=name,passed=bool(ok)))
 if not ok: raise AssertionError(name)
def read(p,**kw):return pd.read_csv(p,float_precision='round_trip',**kw)
def save(d,n):d.to_csv(B/'tables'/n,index=False,float_format='%.17g',na_rep='NA')
def hashes():
 f=json.loads(F.read_text(encoding='utf-8-sig')); rows=[]
 for a in [f['taskbook']]+f['inputs']:
  p=Path(a['path']); ok=p.stat().st_size==a['bytes'] and sha(p)==a['sha256']
  rows.append(dict(**a,verified=ok)); assert ok,str(p)
 return rows
def rr(mode,out):
 env=os.environ.copy();env.update(LC_ALL='C',LANG='C')
 command=[str(R),'--vanilla',RS.relative_to(ROOT).as_posix(),mode,out.relative_to(ROOT).as_posix()]
 start=now();p=subprocess.run(command,cwd=ROOT,env=env,capture_output=True)
 n=len(list((B/'logs').glob(f'R_{mode}_*.stdout')))+1
 (B/'logs'/f'R_{mode}_{n}.stdout').write_bytes(p.stdout);(B/'logs'/f'R_{mode}_{n}.stderr').write_bytes(p.stderr)
 log('R_'+mode,start=start,end=now(),exit_code=p.returncode,command=command)
 if p.returncode:raise RuntimeError(p.stderr.decode(errors='replace'))
def eff(x,y):
 x=np.asarray(x,float);y=np.asarray(y,float)
 assert len(x)>1 and len(y)>1 and np.isfinite(x).all() and np.isfinite(y).all()
 u=float(stats.rankdata(np.r_[x,y],method='average')[:len(x)].sum()-len(x)*(len(x)+1)/2)
 a=dict(n_ICM=len(x),n_NICM=len(y),median_ICM=float(np.median(x)),median_NICM=float(np.median(y)),median_difference=float(np.median(x)-np.median(y)),U=u,rank_biserial=2*u/(len(x)*len(y))-1)
 for label,v in [('ICM',x),('NICM',y)]:
  a.update({f'{label}_q25':float(np.quantile(v,.25)),f'{label}_q75':float(np.quantile(v,.75)),f'{label}_min':float(min(v)),f'{label}_max':float(max(v))})
 return a
def overlap(a,b):return max(a[0],b[0])<=min(a[1],b[1])
def preflight():
 assert not B.exists(),'Existing run: inspect, do not restart'
 for s in ['inputs','code','tables','figures','reports','logs','receipts','administrative_before']:(B/s).mkdir(parents=True)
 log('USER_EXECUTION_AUTHORIZATION',task=TASK,scope='One frozen GZMK clinical gap; local one process, internal threads one; no server')
 for n in ['PROJECT_CURRENT.md','STATUS.md']:shutil.copy2(ROOT/n,B/'administrative_before'/n)
 dump(B/'receipts/input_pre_integrity.json',hashes())
 for p in [F,Path(json.loads(F.read_text(encoding='utf-8'))['taskbook']['path'])]:shutil.copy2(p,B/'inputs'/p.name)
 for p in [Path(__file__).resolve(),RS]:shutil.copy2(p,B/'code'/p.name)
 dump(B/'inputs/execution_code_freeze.json',[dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)) for p in [Path(__file__).resolve(),RS]])
 syn=B/'receipts/synthetic';syn.mkdir();rr('preflight',syn)
 fixture=[([1,2,2,4,6],[2,3,3,5]),([0,0,1],[0,0,2]),([1,1,1],[1,1,1]),([3,4,5],[0,1,2])]
 tab=read(syn/'synthetic_R.csv')
 for i,(x,y) in enumerate(fixture):
  e=eff(x,y)
  for k in ['median_ICM','median_NICM','median_difference','U','rank_biserial']:ck(f'synthetic_{i}_{k}',np.isclose(e[k],tab.iloc[i][k],atol=1e-14))
  p=stats.mannwhitneyu(x,y,alternative='two-sided',method='asymptotic',use_continuity=True).pvalue
  ck(f'synthetic_{i}_p',np.isclose(p,tab.iloc[i].p,atol=1e-14))
 ck('threshold_boundaries',[(n>=5,n>=3) for n in [0,2,3,4,5]]==[(False,False),(False,False),(False,True),(False,True),(True,True)])
 ck('depth_touching_boundary',overlap((1,2),(2,3)) and not overlap((1,2),(3,4)))
 ck('LOO_fixed_membership',all(len(MAIN-{s})==11 for s in MAIN))
 try:eff([1,np.nan],[2,3]);na_rejected=False
 except AssertionError:na_rejected=True
 ck('NA_not_zero',na_rejected)
 ck('equal_donor_weights',np.median([1,2,9])==2)
 fig,ax=plt.subplots();ax.scatter([0,1],[0,1]);fig.savefig(syn/'plot.png');plt.close(fig)
 with Image.open(syn/'plot.png') as im:im.verify()
 dump(B/'receipts/preflight.json',dict(status='PASS',time=now(),python=sys.version,executable=sys.executable,R=str(R),versions={m.__name__:m.__version__ for m in [np,pd,scipy,matplotlib]},package_paths={m.__name__:m.__file__ for m in [np,pd,scipy,matplotlib]},checks=checks,real_summary_read=False,expression_read=False,resource_budget='1 CPU / 1GB; no server'))
 print('ENVIRONMENT / SYNTHETIC PREFLIGHT PASS')
def run():
 assert (B/'receipts/preflight.json').exists() and not (B/'receipts/input_ready.json').exists(),'Do not restart existing science'
 hashes();log('SCIENCE_START',program='GZMK_transitional',reference=6)
 c=read(ROOT/'results/HUMAN_GSE314596_CLINICAL_01_v1/inputs/clinical.csv',usecols=['Seurat sampleID','Label','HF etiology','in_frozen_CD8','match_status'])
 c=c[c.in_frozen_CD8.astype(str).str.upper().eq('TRUE')].rename(columns={'Seurat sampleID':'sample','Label':'patient','HF etiology':'HF'})
 cov=read(CL/'eligibility_and_coverage.csv',usecols=['sample','patient','HF','n_CD8','n10','n6','eligible5_6','eligible3_6'])
 ck('26_unique_bridge',len(c)==26 and c['sample'].is_unique and c.patient.is_unique and c.match_status.eq('EXACT_AUTHOR_SAMPLEID_MATCH').all())
 ck('coverage_exact_bridge',cov[['sample','patient','HF']].sort_values('sample').reset_index(drop=True).equals(c[['sample','patient','HF']].sort_values('sample').reset_index(drop=True)))
 ck('frozen_counts',cov.n_CD8.sum()==13330 and cov.n10.sum()==240 and cov.n6.sum()==1233)
 ck('disease_counts',cov.HF.value_counts().to_dict()=={'ICM':12,'NICM':9,'Donor':5})
 src=read(OLD/'paired_program_values.csv');q=src[(src.reference==6)&src.program.eq('GZMK_transitional')].copy()
 ck('one_record_per_donor',q['sample'].is_unique and q.patient.is_unique and set(q['sample'])<=set(c['sample']))
 d=cov.merge(q[['sample','patient','n10','nref','score10','score_ref','delta','eligible5','eligible3']],on='sample',how='left',suffixes=('','_saved'),validate='one_to_one')
 summary=read(ROOT/'results/CD8_SNN10_EXISTING_CODETECTION_20261021/by_sample_group.csv',usecols=['dataset','sample_batch','working_cluster','n','score_GZMK_transitional_median'])
 summary=summary[summary.dataset.eq('GSE314596')].copy();summary['sample']=summary.sample_batch.str.removeprefix('GSE314596_');summary['cluster']=summary.working_cluster.str.removeprefix('SNN_WORK_').astype(int)
 ck('summary_unique_keys',not summary.duplicated(['sample','cluster']).any())
 for row in d.itertuples():
  exists=pd.notna(row.delta)
  if exists:
   ck(f'{row.sample}_bridge_count',row.patient==row.patient_saved and row.n10==row.n10_saved and row.n6==row.nref)
   ck(f'{row.sample}_saved_delta',np.isclose(row.delta,row.score10-row.score_ref,rtol=0,atol=1e-14))
   for g,col in [(10,'score10'),(6,'score_ref')]:
    z=summary[(summary['sample']==row.sample)&(summary.cluster==g)]
    ck(f'{row.sample}_{g}_original_score',len(z)==1 and np.isclose(z.iloc[0].score_GZMK_transitional_median,getattr(row,col),rtol=0,atol=1e-14))
  ck(f'{row.sample}_main_eligibility',bool(row.eligible5_6)==(row.n10>=5 and row.n6>=5))
  ck(f'{row.sample}_wide_eligibility',bool(row.eligible3_6)==(row.n10>=3 and row.n6>=3))
  if row.eligible3_6:ck(f'{row.sample}_scores_present',exists and np.isfinite(row.score10) and np.isfinite(row.score_ref))
 d['eligible5']=d.eligible5_6 & d.HF.isin(['ICM','NICM']);d['eligible3']=d.eligible3_6 & d.HF.isin(['ICM','NICM'])
 d['reason']=np.where(d.HF.eq('Donor'),'BACKGROUND_NOT_HEALTHY_COMPARATOR',np.where(d.eligible5,'PRIMARY',np.where(d.eligible3,'SENSITIVITY_ONLY','INSUFFICIENT_CELLS')))
 ck('main_exact',set(d.loc[d.eligible5,'sample'])==MAIN);ck('wide_exact',set(d.loc[d.eligible3,'sample'])==WIDE)
 ck('sample37_retained',d.loc[d['sample'].eq('sample37'),'eligible5'].item())
 for t,n in [(5,6),(3,8)]:ck(f'group_counts_{t}',d[d[f'eligible{t}']].HF.value_counts().to_dict()=={'ICM':n,'NICM':n})
 save(d[['sample','patient','HF','n_CD8','n10','n6','eligible5','eligible3','reason']],'donor_coverage.csv')
 save(d[['sample','patient','HF','n10','n6','score10','score_ref','delta','eligible5','eligible3','reason']],'donor_gzmk_gap.csv')
 dump(B/'receipts/input_ready.json',dict(status='PASS',time=now(),checks=checks,expression_read=False))
 rr('run',B/'tables')
 primary=read(B/'tables/primary_comparison.csv').iloc[0]
 subsets={t:d[d[f'eligible{t}']].copy() for t in [5,3]}
 rows=[]
 for t,z in subsets.items():
  x=z.loc[z.HF.eq('ICM'),'delta'];y=z.loc[z.HF.eq('NICM'),'delta'];e=eff(x,y)
  rows.append(dict(threshold=t,**e))
  if t==5:
   for k in ['median_ICM','median_NICM','median_difference','U','rank_biserial']:ck('R_primary_'+k,np.isclose(e[k],primary[k],rtol=1e-12,atol=1e-14))
   ck('R_vs_Scipy_primary_p',np.isclose(primary.p,stats.mannwhitneyu(x,y,alternative='two-sided',method='asymptotic',use_continuity=True).pvalue,rtol=1e-12,atol=1e-14))
 save(pd.DataFrame(rows),'group_gap_distributions.csv');save(pd.DataFrame(rows[1:]),'ge3_sensitivity.csv')
 side=[]
 for t,z in subsets.items():
  for hf in ['ICM','NICM']:
   w=z[z.HF.eq(hf)]
   for col in ['score10','score_ref']:side.append(dict(threshold=t,HF=hf,score=col,n=len(w),median=w[col].median(),q25=w[col].quantile(.25),q75=w[col].quantile(.75),min=w[col].min(),max=w[col].max()))
 save(pd.DataFrame(side),'state_score_context_no_tests.csv')
 loo=[];z=subsets[5]
 for s in z['sample']:
  w=z[z['sample'].ne(s)];e=eff(w.loc[w.HF.eq('ICM'),'delta'],w.loc[w.HF.eq('NICM'),'delta'])
  loo.append(dict(omitted_sample=s,**e,same_direction=np.sign(e['median_difference'])==np.sign(primary.median_difference)))
 save(pd.DataFrame(loo),'primary_leave_one_donor_out.csv');ck('12_fixed_LOO',len(loo)==12)
 dep=read(CL/'depth_by_donor_group.csv');dep=dep[dep.cluster.isin([10,6])]
 ck('depth_unique_keys',not dep.duplicated(['sample','cluster']).any())
 dr=[]
 for row in subsets[3].itertuples():
  for metric in ['nFeature_RNA','nCount_RNA']:
   a=dep[(dep['sample']==row.sample)&dep.cluster.eq(10)];b=dep[(dep['sample']==row.sample)&dep.cluster.eq(6)]
   ck(f'{row.sample}_{metric}_depth_counts',len(a)==len(b)==1 and a.iloc[0]['n']==row.n10 and b.iloc[0]['n']==row.n6 and a.iloc[0].HF==row.HF and b.iloc[0].HF==row.HF)
   x=a.iloc[0];y=b.iloc[0];v=[x[f'{metric}_{k}'] for k in ['q25','median','q75']]+[y[f'{metric}_{k}'] for k in ['q25','median','q75']]
   ok=np.isfinite(v).all()
   dr.append(dict(sample=row.sample,patient=row.patient,HF=row.HF,eligible5=row.eligible5,metric=metric,score_delta=row.delta,group10_q25=v[0],group10_median=v[1],group10_q75=v[2],group6_q25=v[3],group6_median=v[4],group6_q75=v[5],depth_difference=v[1]-v[4] if ok else np.nan,IQR_overlap=overlap((v[0],v[2]),(v[3],v[5])) if ok else None,status='EVALUABLE' if ok else 'MISSING_DEPTH'))
 depout=pd.DataFrame(dr);save(depout,'depth_context.csv');ag=[]
 for t in [5,3]:
  w=depout[depout.eligible5] if t==5 else depout
  for (hf,m),x in w.groupby(['HF','metric']):
   e=x[x.status.eq('EVALUABLE')];ag.append(dict(threshold=t,HF=hf,metric=m,n_total=len(x),n_evaluable=len(e),IQR_overlap=int(e.IQR_overlap.sum()),depth_diff_median=e.depth_difference.median(),depth_diff_min=e.depth_difference.min(),depth_diff_max=e.depth_difference.max(),group10_depth_median=e.group10_median.median(),group6_depth_median=e.group6_median.median()))
 save(pd.DataFrame(ag),'depth_group_summary.csv')
 # Independent stdlib readback: do not validate solely against pandas helpers.
 with (B/'tables/donor_gzmk_gap.csv').open(encoding='utf-8') as f:raw=list(csv.DictReader(f))
 for t,expect in zip([5,3],rows):
  z=[r for r in raw if r[f'eligible{t}']=='True'];x=[float(r['delta']) for r in z if r['HF']=='ICM'];y=[float(r['delta']) for r in z if r['HF']=='NICM']
  u=sum(1 if a>b else .5 if a==b else 0 for a in x for b in y)
  ck(f'independent_{t}_median',abs(statistics.median(x)-statistics.median(y)-expect['median_difference'])<1e-14)
  ck(f'independent_{t}_U',u==expect['U'])
  if t==5:
   for lr in loo:
    q=[r for r in z if r['sample']!=lr['omitted_sample']];a=[float(r['delta']) for r in q if r['HF']=='ICM'];b=[float(r['delta']) for r in q if r['HF']=='NICM']
    ck('independent_LOO_'+lr['omitted_sample'],abs(statistics.median(a)-statistics.median(b)-lr['median_difference'])<1e-14)
 save(pd.DataFrame(checks),'numeric_checks.csv');dump(B/'receipts/input_post_integrity.json',hashes())
 dump(B/'receipts/numeric_complete.json',dict(time=now(),status='NUMERIC QA PASS',checks=len(checks),primary=primary.to_dict(),ge3=rows[1],LOO_range=[min(r['median_difference'] for r in loo),max(r['median_difference'] for r in loo)],LOO_same_direction=int(sum(r['same_direction'] for r in loo)),science_parameters_unchanged=True))
 log('NUMERIC_COMPLETE',checks=len(checks),scope='One primary test; no sensitivity P values');print(json.dumps(primary.to_dict(),ensure_ascii=False))
def figures():
 assert (B/'receipts/numeric_complete.json').exists()
 d=read(B/'tables/donor_gzmk_gap.csv');p=read(B/'tables/primary_comparison.csv').iloc[0];loo=read(B/'tables/primary_leave_one_donor_out.csv');dep=read(B/'tables/depth_context.csv')
 plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
 colors={'ICM':'#BA7028','NICM':'#3978A8'};markers={'ICM':'o','NICM':'s'}
 fig,axes=plt.subplots(1,2,figsize=(11,5.5),sharey=True)
 for ax,t in zip(axes,[5,3]):
  z=d[d[f'eligible{t}']]
  for j,hf in enumerate(['ICM','NICM']):
   w=z[z.HF.eq(hf)].sort_values('sample');xs=j+np.linspace(-.11,.11,len(w))
   ax.scatter(xs,w.delta,c=colors[hf],marker=markers[hf],s=44,zorder=3)
   ax.hlines(w.delta.median(),j-.2,j+.2,color='black',lw=1.6)
   for x,r in zip(xs,w.itertuples()):
    if r.sample=='sample37':ax.scatter([x],[r.delta],facecolors='none',edgecolors='black',s=105,zorder=4);ax.annotate('sample37',(x,r.delta),xytext=(8,-18),textcoords='offset points',fontsize=9)
  ax.axhline(0,color='grey',ls=':',lw=.8);ax.set_xticks([0,1],[f'{h}\nn={sum(z.HF==h)}' for h in ['ICM','NICM']]);ax.set_xlim(-.45,1.45)
  ax.set_title(f'Each state >= {t} cells | '+('primary' if t==5 else 'sensitivity; no new P'))
  e=eff(z.loc[z.HF.eq('ICM'),'delta'],z.loc[z.HF.eq('NICM'),'delta'])
  ax.text(.03,.96,f"ICM - NICM = {e['median_difference']:+.5f}"+(f'\nTwo-sided P = {p.p:.4f}' if t==5 else ''),transform=ax.transAxes,va='top')
 axes[0].set_ylabel('Within-donor GZMK program gap: group 10 minus group 6')
 fig.suptitle('GSE314596 | Fixed GZMK state gap by disease background',fontsize=14)
 fig.text(.08,.045,'One point = one author-linked donor; black line = median; sample37 retained.\nRank-percentile program scores, not fold changes. ICM/NICM etiology; exploratory, not plaque stage or Tpex identity.',fontsize=9)
 fig.tight_layout(rect=(0,.12,1,.94));export(fig,'01_primary_and_ge3')
 fig,axes=plt.subplots(1,3,figsize=(15,6))
 ax=axes[0];yy=np.arange(len(loo));ax.scatter(loo.median_difference,yy,color='#3978A8');ax.set_yticks(yy,loo.omitted_sample);ax.axvline(p.median_difference,color='black',ls='--',label='Full primary');ax.axvline(0,color='grey',lw=.8);ax.set_title('Leave one primary donor out');ax.set_xlabel('ICM - NICM gap difference');ax.invert_yaxis();ax.legend(fontsize=9)
 for ax,m in zip(axes[1:],['nFeature_RNA','nCount_RNA']):
  z=dep[dep.metric.eq(m)]
  for hf in ['ICM','NICM']:
   for main in [True,False]:
    w=z[z.HF.eq(hf)&z.eligible5.eq(main)]
    ax.scatter(w.depth_difference,w.score_delta,marker=markers[hf],s=47,facecolors=colors[hf] if main else 'none',edgecolors=colors[hf],label=hf+(' main' if main else ' >=3 only'))
  row=z[z['sample'].eq('sample37')].iloc[0];ax.annotate('sample37',(row.depth_difference,row.score_delta),xytext=(7,-18),textcoords='offset points',fontsize=9)
  ax.axvline(0,color='grey',ls=':',lw=.8);ax.axhline(0,color='grey',ls=':',lw=.8);ax.set_title(m+' depth context');ax.set_xlabel('Group 10 - group 6 median depth');ax.set_ylabel('GZMK program gap');ax.legend(fontsize=8,loc='best')
 fig.suptitle('GSE314596 | Donor influence and depth context',fontsize=14)
 fig.text(.07,.035,'LOO uses fixed primary eligibility; no new P values. Depth panels show all >=3 eligible donors.\nNo depth-based exclusion, adjustment or matching; overlap does not eliminate confounding. Existing scores and membership unchanged. v1',fontsize=9)
 fig.tight_layout(rect=(0,.11,1,.94));export(fig,'02_LOO_and_depth')
 log('FIGURES_RENDERED',count=2)
def export(fig,name):
 for ext in ['png','pdf']:fig.savefig(B/'figures'/f'{name}.{ext}',dpi=170,bbox_inches='tight')
 plt.close(fig)
 with Image.open(B/'figures'/f'{name}.png') as im:im.verify()
if __name__=='__main__':
 try:{'preflight':preflight,'run':run,'figures':figures}[sys.argv[1]]()
 except Exception:
  if (B/'logs').exists():log('ERROR',traceback=traceback.format_exc())
  raise
