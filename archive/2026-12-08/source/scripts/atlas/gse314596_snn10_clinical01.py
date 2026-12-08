"""Frozen SNN10 clinical exploration. Single local process, existing scores only."""
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
 os.environ[key]='1'
import sys,json,hashlib,datetime,subprocess,shutil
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
BASE=ROOT/'results/HUMAN_GSE314596_SNN10_CLINICAL_CONTEXT_01_v1'
REPAIR=Path('C:/Users/CYZ20/Documents/Codex/2026-10-11/task/review_snapshot_20261011_v4/repair/output')
R=Path('C:/Program Files/R/R-4.6.1/bin/x64/Rscript.exe')
RS=ROOT/'scripts/atlas/gse314596_snn10_clinical01_stats.R'
SOURCES={'design':ROOT/'reports/tasks/HUMAN-GSE314596-SNN10-CLINICAL-CONTEXT-01_design_v1.md',
 'clinical':ROOT/'results/HUMAN_GSE314596_CLINICAL_01_v1/inputs/clinical.csv',
 'membership':REPAIR/'annotation_v2/cell_context.csv',
 'scores':ROOT/'results/tables/atlas_CD8_state01_cell_program_scores.csv',
 'score_dictionary':ROOT/'results/tables/atlas_CD8_state01_marker_program_dictionary.csv',
 'prior_coverage':ROOT/'results/CD8_SNN10_EXISTING_CODETECTION_20261021/by_sample_group.csv',
 'executor_python':Path(__file__).resolve(),'executor_R':RS}
now=lambda:datetime.datetime.now(datetime.timezone.utc).isoformat()
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def dump(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
def log(event,**kw):
 with (BASE/'logs/execution.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(dict(time=now(),event=event,**kw),ensure_ascii=False)+'\n')
def save(x,n):x.to_csv(BASE/'tables'/n,index=False,float_format='%.17g',na_rep='NA')
def run_r(mode,out):
 env=os.environ.copy();env.update(LC_ALL='C',LANG='C')
 command=[str(R),'--vanilla',RS.relative_to(ROOT).as_posix(),mode,out.relative_to(ROOT).as_posix()]
 start=now();p=subprocess.run(command,cwd=ROOT,env=env,capture_output=True)
 attempt=1+len(list((BASE/'logs').glob(f'R_{mode}_*.stdout')))
 (BASE/'logs'/f'R_{mode}_{attempt:02d}.stdout').write_bytes(p.stdout)
 (BASE/'logs'/f'R_{mode}_{attempt:02d}.stderr').write_bytes(p.stderr)
 log('R_'+mode,start=start,end=now(),exit=p.returncode,command=command)
 if p.returncode:raise RuntimeError(p.stderr.decode(errors='replace'))
def effect(x,y):
 x=np.asarray(x,float);y=np.asarray(y,float)
 # Pairwise ordering calculates U without another significance test.
 u=float(((x[:,None]>y).sum()+.5*(x[:,None]==y).sum()))
 return dict(n_ICM=len(x),n_NICM=len(y),median_ICM=np.median(x),median_NICM=np.median(y),
 median_difference=np.median(x)-np.median(y),rank_biserial=2*u/(len(x)*len(y))-1)
def preflight():
 assert not (BASE/'receipts/preflight.json').exists() and not (BASE/'receipts/input_ready.json').exists(),'Do not restart a passed stage'
 for d in ['receipts','tables','figures','reports','logs','inputs','administrative_before']:(BASE/d).mkdir(parents=True,exist_ok=True)
 log('AUTHORIZED',scope='Execute frozen SNN10 design; user latest authorization supersedes design-only administrative status; scientific parameters unchanged')
 for n in ['PROJECT_CURRENT.md','STATUS.md']:
  if not (BASE/'administrative_before'/n).exists():shutil.copy2(ROOT/n,BASE/'administrative_before'/n)
 if (BASE/'inputs/freeze.json').exists():
  attempt=1+len(list((BASE/'inputs').glob('freeze_preflight_attempt*.json')))
  shutil.copy2(BASE/'inputs/freeze.json',BASE/f'inputs/freeze_preflight_attempt{attempt}.json')
 log('ENVIRONMENT_ADAPTATION',note='Initial bundled Python lacked matplotlib; reuse previously verified Python312. Synthetic rank-biserial CSV roundtrip equality uses numeric tolerance, no scientific parameter changes.')
 dump(BASE/'inputs/freeze.json',dict(time=now(),authorization='latest user execution request in controller chat',
  primary_endpoints=['pct10','D10_6_ge5'],reference_description=[0,3],thresholds=[5,3],
  stats='R wilcox.test two.sided paired=FALSE exact=FALSE correct=TRUE; Holm m=2',
  sensitivity='effects only, no P; all eligible leave-one-donor-out',
  score='existing score_activation_HLAII, donor by group median',resources='1 local process; internal threads 1; <1GB expected',
  inputs=[dict(name=k,path=str(p),bytes=p.stat().st_size,sha256=sha(p)) for k,p in SOURCES.items()]))
 syn=BASE/'receipts'/f'synthetic{1+len(list((BASE/"receipts").glob("synthetic*")))}';syn.mkdir();run_r('preflight',syn)
 rr=pd.read_csv(syn/'synthetic.csv')
 for i,(x,y) in enumerate([([1,2,2,4,6],[2,3,3,5]),([0,0,1],[0,0,2])]):
  w=stats.mannwhitneyu(x,y,method='asymptotic',use_continuity=True)
  assert np.isclose(w.pvalue,rr.iloc[i].p,rtol=1e-12,atol=1e-14)
  assert w.statistic==rr.iloc[i].U
  assert np.isclose(effect(x,y)['rank_biserial'],rr.iloc[i].rank_biserial,rtol=1e-12,atol=1e-14)
 assert np.allclose(pd.read_csv(syn/'synthetic_holm.csv').adjusted,[.03,.02])
 # Synthetic joins, median-of-groups (not pooled difference), boundary, and empty-state NA.
 a=pd.DataFrame({'sample':['a','a','a','b'],'group':[10,10,6,6],'score':[.2,.6,.1,.3]})
 pivot=a.groupby(['sample','group']).score.median().unstack()
 assert np.isclose(pivot.loc['a',10]-pivot.loc['a',6],.3) and pd.isna(pivot.loc['b',10])
 assert [(n>=5,n>=3) for n in [0,2,3,4,5]]==[(False,False),(False,False),(False,True),(False,True),(True,True)]
 fig,ax=plt.subplots();ax.scatter([0,1],[1,2]);fig.savefig(syn/'plot.png');plt.close(fig)
 with Image.open(syn/'plot.png') as im:im.verify()
 dump(BASE/'receipts/preflight.json',dict(status='PASS',time=now(),scientific_computation_started=False,
  real_objects_read=False,python=sys.version,versions={x.__name__:x.__version__ for x in [np,pd,scipy,matplotlib]},
  tests=['R tied/zero rank tests crosschecked SciPy','Holm','median aggregation','NA versus zero','>=5/>=3 boundary','PNG'],R=str(R)))
 print('PREFLIGHT PASS')
def prepare():
 assert (BASE/'receipts/preflight.json').exists() and not (BASE/'tables/donor_analysis_input.csv').exists()
 c=pd.read_csv(SOURCES['clinical']);c=c[c.in_frozen_CD8.eq(True)].copy()
 m=pd.read_csv(SOURCES['membership']);s=pd.read_csv(SOURCES['scores'])
 assert len(m)==16323 and m.barcode.is_unique and s.barcode.is_unique and set(m.barcode)==set(s.barcode)
 assert m.in_candidate127.sum()==127 and m.in_supporting473.sum()==473 and not (m.in_candidate127&m.in_supporting473).any()
 assert len(c)==26 and c.Label.is_unique and c['Seurat sampleID'].is_unique
 assert c.match_status.eq('EXACT_AUTHOR_SAMPLEID_MATCH').all()
 assert c['HF etiology'].value_counts().to_dict()=={'ICM':12,'NICM':9,'Donor':5}
 m=m[m.dataset.eq('GSE314596')][['barcode','working_cluster','sample_id','sample_batch']].copy()
 assert len(m)==13330 and set(m.sample_id)==set(c['Seurat sampleID'])
 z=m.merge(s[['barcode','score_activation_HLAII','nFeature_RNA','nCount_RNA']],validate='one_to_one')
 assert z.iloc[:,4:].notna().all().all()
 z['cluster']=z.working_cluster.str.replace('SNN_WORK_','',regex=False).astype(int)
 totals=z.groupby('sample_id').size();cc=c.set_index('Seurat sampleID')
 assert (totals==cc.n_frozen_CD8.reindex(totals.index)).all()
 d=c[['Seurat sampleID','Label','HF etiology']].rename(columns={'Seurat sampleID':'sample','Label':'patient','HF etiology':'HF'}).copy()
 d['n_CD8']=d['sample'].map(totals)
 depth=[]
 for g in [10,6,0,3]:
  zz=z[z.cluster.eq(g)];cnt=zz.groupby('sample_id').size();med=zz.groupby('sample_id').score_activation_HLAII.median()
  d[f'n{g}']=d['sample'].map(cnt).fillna(0).astype(int)
  d[f'pct{g}']=100*d[f'n{g}']/d.n_CD8;d[f'score{g}']=d['sample'].map(med)
  for sample,q in zz.groupby('sample_id'):
   r=dict(sample=sample,cluster=g,n=len(q),HF=cc.loc[sample,'HF etiology'])
   for v in ['nFeature_RNA','nCount_RNA']:
    for quant,suff in [(.25,'q25'),(.5,'median'),(.75,'q75')]:r[v+'_'+suff]=q[v].quantile(quant)
   depth.append(r)
 for g in [6,0,3]:
  d[f'D10_{g}']=d.score10-d[f'score{g}']
  for t in [5,3]:d[f'eligible{t}_{g}']=(d.n10>=t)&(d[f'n{g}']>=t)
 assert d.n10.sum()==240
 assert set(d.loc[d.n10.eq(0),'sample'])=={'sample14','sample26','sample35','sample40','sample48'}
 for g in [6,0,3]:
  for t,n in [(5,6),(3,8)]:
   counts=d[d[f'eligible{t}_{g}']].HF.value_counts().to_dict()
   assert counts=={'NICM':n,'ICM':n,'Donor':2} or counts=={'ICM':n,'NICM':n,'Donor':2}
 assert d.loc[d['sample'].eq('sample26'),'HF'].iloc[0]=='ICM'
 prior=pd.read_csv(SOURCES['prior_coverage']);prior=prior[prior.dataset.eq('GSE314596')]
 for _,r in prior[prior.working_cluster.isin(['SNN_WORK_10','SNN_WORK_6','SNN_WORK_0','SNN_WORK_3'])].iterrows():
  sample=r.sample_batch.removeprefix('GSE314596_');g=int(r.working_cluster.removeprefix('SNN_WORK_'))
  assert d.set_index('sample').loc[sample,f'n{g}']==r.n
 save(d,'donor_analysis_input.csv');save(pd.DataFrame(depth),'depth_by_donor_group.csv')
 save(z,'reused_cell_scores.csv')
 keys=['sample','patient','HF','n_CD8','n10','n6','n0','n3']+[f'eligible{t}_{g}' for t in [5,3] for g in [6,0,3]]
 save(d[keys],'eligibility_and_coverage.csv')
 dic=pd.read_csv(SOURCES['score_dictionary']);save(dic[dic.program.eq('activation_HLAII')],'reused_program_definition.csv')
 log('INPUT_CLOSURE_PASS',cells=13330,author_labels=26,g10=240,threshold5='6/6',threshold3='8/8',candidate=127,supporting=473)
 dump(BASE/'receipts/input_ready.json',dict(status='PASS',time=now(),new_scores=False))
 print('INPUT READY; 26 donors; ge5=6/6, ge3=8/8')
def statistics():
 assert (BASE/'receipts/input_ready.json').exists() and not (BASE/'tables/primary_tests.csv').exists()
 run_r('run',BASE/'tables')
 d=pd.read_csv(BASE/'tables/donor_analysis_input.csv');dd=d[d.HF.isin(['ICM','NICM'])]
 rows=[];loo=[]
 specs=[('group10_percent_all_CD8','pct10',dd,0)]+[(f'HLAII_D10_minus_{g}_ge{t}',f'D10_{g}',dd[dd[f'eligible{t}_{g}']],t) for t in [5,3] for g in [6,0,3]]
 for name,col,q,t in specs:
  r=effect(q.loc[q.HF.eq('ICM'),col],q.loc[q.HF.eq('NICM'),col]);r.update(endpoint=name,threshold=t);rows.append(r)
  if col not in ['pct10','D10_6']:continue
  for sample in q['sample']:
   zz=q[q['sample'].ne(sample)];v=effect(zz.loc[zz.HF.eq('ICM'),col],zz.loc[zz.HF.eq('NICM'),col]);v.update(endpoint=name,omitted=sample,
    main_median_difference=r['median_difference'],same_median_direction=bool(np.sign(v['median_difference'])==np.sign(r['median_difference'])),
    same_rank_direction=bool(np.sign(v['rank_biserial'])==np.sign(r['rank_biserial'])));loo.append(v)
 save(pd.DataFrame(rows),'all_effects_no_extra_tests.csv');save(pd.DataFrame(loo),'leave_one_donor_out.csv')
 depth=pd.read_csv(BASE/'tables/depth_by_donor_group.csv');pairs=[]
 for g in [6,0,3]:
  a=depth[depth.cluster.eq(10)].merge(depth[depth.cluster.eq(g)],on=['sample','HF'],suffixes=('_10','_ref'),validate='one_to_one')
  for _,r in a.iterrows():
   rr=dict(sample=r['sample'],HF=r.HF,reference=g,n10=r.n_10,nref=r.n_ref,ge5=r.n_10>=5 and r.n_ref>=5,ge3=r.n_10>=3 and r.n_ref>=3)
   for v in ['nFeature_RNA','nCount_RNA']:
    rr[v+'_median10']=r[v+'_median_10'];rr[v+'_median_ref']=r[v+'_median_ref']
    rr[v+'_IQR_overlap']=bool(max(r[v+'_q25_10'],r[v+'_q25_ref'])<=min(r[v+'_q75_10'],r[v+'_q75_ref']))
   pairs.append(rr)
 save(pd.DataFrame(pairs),'depth_pair_overlap_descriptive.csv')
 log('STATISTICS_COMPLETE',formal_tests=2,sensitivity_P=0,LOO=len(loo))
def validate():
 d=pd.read_csv(BASE/'tables/donor_analysis_input.csv');r=pd.read_csv(BASE/'tables/primary_tests.csv');checks=[]
 def check(name,passed):
  checks.append(dict(check=name,PASS=bool(passed)))
  if not passed:raise AssertionError(name)
 for _,row in r.iterrows():
  prop=row.endpoint=='group10_percent_all_CD8';q=d if prop else d[d.eligible5_6];col='pct10' if prop else 'D10_6'
  x=q.loc[q.HF.eq('ICM'),col].to_numpy();y=q.loc[q.HF.eq('NICM'),col].to_numpy()
  w=stats.mannwhitneyu(x,y,alternative='two-sided',method='asymptotic',use_continuity=True)
  check(row.endpoint+'_R_scipy_p',np.isclose(w.pvalue,row.p,rtol=2e-12,atol=1e-14))
  check(row.endpoint+'_U',w.statistic==row.U)
  for k,v in effect(x,y).items():check(row.endpoint+'_'+k,np.isclose(v,row[k],atol=1e-14))
 order=np.argsort(r.p.to_numpy());q=np.empty(2);q[order]=np.minimum(1,np.maximum.accumulate(r.p.to_numpy()[order]*[2,1]))
 check('Holm_independent',np.allclose(q,r.holm_m2,atol=1e-14))
 # Independent barcode aggregation via Python dictionaries and standard-library median.
 import statistics as st
 m=pd.read_csv(SOURCES['membership']);s=pd.read_csv(SOURCES['scores']).set_index('barcode');counts={};groups={}
 for row in m[m.dataset.eq('GSE314596')].itertuples():
  counts[row.sample_id]=counts.get(row.sample_id,0)+1
  k=(row.sample_id,int(row.working_cluster.removeprefix('SNN_WORK_')))
  groups.setdefault(k,[]).append(float(s.loc[row.barcode,'score_activation_HLAII']))
 for row in d.itertuples():
  check(row.sample+'_total',counts[row.sample]==row.n_CD8)
  for g in [10,6,0,3]:
   a=groups.get((row.sample,g),[]);check(row.sample+f'_g{g}_n',len(a)==getattr(row,f'n{g}'))
   observed=getattr(row,f'score{g}');check(row.sample+f'_g{g}_median',np.isclose(st.median(a),observed,atol=1e-14) if a else pd.isna(observed))
  check(row.sample+'_proportion',np.isclose(row.pct10,100*row.n10/counts[row.sample],atol=1e-14))
  for g in [6,0,3]:
   x=getattr(row,f'score{g}');v=getattr(row,f'D10_{g}');check(row.sample+f'_D{g}',np.isclose(v,row.score10-x,atol=1e-14) if row.n10 else pd.isna(v))
 l=pd.read_csv(BASE/'tables/leave_one_donor_out.csv');check('LOO_complete_49',len(l)==49)
 check('sample37_in_all_primary',d.loc[d['sample'].eq('sample37'),'eligible5_6'].iloc[0])
 for row in l.itertuples():
  if row.endpoint=='group10_percent_all_CD8':ss=d[d.HF.isin(['ICM','NICM'])];col='pct10'
  else:
   t=int(row.endpoint[-1]);ss=d[d.HF.isin(['ICM','NICM']) & d[f'eligible{t}_6']];col='D10_6'
  ss=ss[ss['sample'].ne(row.omitted)]
  check('LOO_'+row.endpoint+'_'+row.omitted,np.isclose(st.median(ss.loc[ss.HF.eq('ICM'),col])-st.median(ss.loc[ss.HF.eq('NICM'),col]),row.median_difference,atol=1e-14))
 freeze=json.loads((BASE/'inputs/freeze.json').read_text(encoding='utf-8'))
 integ=[]
 for v in freeze['inputs']:
  ok=sha(Path(v['path']))==v['sha256'];check('input_hash_'+v['name'],ok);integ.append({**v,'post_same':ok})
 save(pd.DataFrame(checks),'independent_checks.csv');dump(BASE/'receipts/input_integrity.json',integ)
 dump(BASE/'receipts/numeric_validation.json',dict(status='PASS',checks=len(checks),time=now()))
 log('NUMERIC_VALIDATION_PASS',checks=len(checks));print(r.to_string(index=False))
 print(pd.read_csv(BASE/'tables/all_effects_no_extra_tests.csv').to_string(index=False))
 print(l.groupby('endpoint').agg(n=('omitted','size'),min_delta=('median_difference','min'),max_delta=('median_difference','max'),same=('same_median_direction','sum')).to_string())
def figures():
 assert (BASE/'receipts/numeric_validation.json').exists()
 d=pd.read_csv(BASE/'tables/donor_analysis_input.csv');t=pd.read_csv(BASE/'tables/primary_tests.csv')
 plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
 colors={'ICM':'#C87534','NICM':'#356CA1','Donor':'#777777'}
 def points(ax,q,col,groups):
  for i,hf in enumerate(groups):
   z=q[q.HF.eq(hf)].sort_values('sample');xs=i+np.linspace(-.12,.12,len(z))
   ax.scatter(xs,z[col],color=colors[hf],s=32,alpha=.9)
   if len(z):ax.hlines(z[col].median(),i-.23,i+.23,color='black',lw=1.6)
   for xx,(_,rr) in zip(xs,z.iterrows()):
    if rr['sample']=='sample37':ax.scatter([xx],[rr[col]],s=90,facecolors='none',edgecolors='black');ax.annotate('sample37',(xx,rr[col]),xytext=(5,5),textcoords='offset points',fontsize=8)
  ax.set_xticks(range(len(groups)),[f'{g}\nn={sum(q.HF.eq(g))}' for g in groups]);ax.grid(axis='y',alpha=.18);ax.set_axisbelow(True)
 fig,axes=plt.subplots(2,2,figsize=(10,7));fig.suptitle('GSE314596 | Frozen CD8 state composition | SNN15',fontsize=14)
 for ax,g in zip(axes.flat,[10,6,0,3]):
  points(ax,d,f'pct{g}',['ICM','NICM','Donor']);ax.set_ylabel('Cells / donor total CD8 (%)');ax.set_ylim(bottom=0)
  ax.set_title(f'Group {g}'+(' | primary' if g==10 else ' | descriptive'))
  if g==10:ax.text(.45,.97,f'ICM vs NICM: P={t.iloc[0].p:.3g}; Holm={t.iloc[0].holm_m2:.3g}',transform=ax.transAxes,va='top',fontsize=9)
 fig.text(.03,.015,'One point = one author-linked donor; black line = median; all zeros and sample37 retained.\nDonor group is contextual, not a strict healthy control. Two-sided Wilcoxon; Holm family = 2. Version 1.',fontsize=9)
 fig.tight_layout(rect=(0,.08,1,.94))
 for ext in ['png','pdf']:fig.savefig(BASE/f'figures/01_composition.{ext}',dpi=180)
 plt.close(fig)
 fig,axes=plt.subplots(2,3,figsize=(13,8),sharey=True);fig.suptitle('GSE314596 | Within-donor HLA-II program differences | Existing scores',fontsize=14)
 for i,threshold in enumerate([5,3]):
  for j,g in enumerate([6,0,3]):
   ax=axes[i,j];q=d[d[f'eligible{threshold}_{g}'] & d.HF.isin(['ICM','NICM'])]
   points(ax,q,f'D10_{g}',['ICM','NICM']);ax.axhline(0,color='#555',lw=.8,ls='--')
   ax.set_title(f'Group 10 minus {g} | each >= {threshold} cells')
   if j==0:ax.set_ylabel('Difference of donor-group median scores')
   if i==0 and j==0:ax.text(.52,.98,f'P={t.iloc[1].p:.3g}; Holm={t.iloc[1].holm_m2:.3g}',transform=ax.transAxes,va='top',fontsize=9)
 fig.text(.03,.015,'Top-left: prespecified secondary test. Other panels: descriptive effects only, no extra tests.\nFrozen global-rank program scale; differences are not protein fold changes. Sample37 retained; depth remains a limitation. Version 1.',fontsize=10)
 fig.tight_layout(rect=(0,.08,1,.94))
 for ext in ['png','pdf']:fig.savefig(BASE/f'figures/02_HLAII_state_gap.{ext}',dpi=180)
 plt.close(fig)
 log('FIGURES_RENDERED',figures=2,formats=['png','pdf']);print('FIGURES_READY_FOR_VISUAL_QA')
if __name__=='__main__':
 mode=sys.argv[1]
 try:{'preflight':preflight,'prepare':prepare,'statistics':statistics,'validate':validate,'figures':figures}[mode]()
 except Exception as e:
  if (BASE/'logs').exists():log('ERROR',stage=mode,type=type(e).__name__,message=str(e))
  raise
