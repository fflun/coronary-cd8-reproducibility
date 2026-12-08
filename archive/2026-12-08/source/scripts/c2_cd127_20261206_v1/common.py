from pathlib import Path
import os,sys,json,hashlib,math,datetime
os.environ.setdefault('OMP_NUM_THREADS','2')
os.environ.setdefault('OPENBLAS_NUM_THREADS','2')
os.environ.setdefault('MKL_NUM_THREADS','2')
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
ROOT=Path(__file__).resolve().parents[2]
TAG='C2_CD127_STATE_SPECIFICITY_20261206_v1'
RUN=ROOT/'results'/TAG/'run01'
TAB=ROOT/'results/tables'/TAG
FIG=ROOT/'results/figures'/TAG
REP=ROOT/'reports/C2_CD127患者级对照_20261206_v1'
for p in [RUN,TAB,FIG,REP,RUN/'logs',RUN/'source_snapshot']:p.mkdir(parents=True,exist_ok=True)
SEED=20261206
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(2**20),b''):h.update(b)
 return h.hexdigest()
def dump(p,x): Path(p).write_text(json.dumps(x,ensure_ascii=False,indent=2,default=str,allow_nan=False),encoding='utf-8')
def csv(df,name):df.to_csv(TAB/name,index=False,encoding='utf-8-sig')
def clean(x):
 if isinstance(x,dict):return {k:clean(v) for k,v in x.items()}
 if isinstance(x,list):return [clean(v) for v in x]
 if isinstance(x,(float,np.floating)) and not np.isfinite(x):return None
 if isinstance(x,np.generic):return x.item()
 return x
def tstat(a,b,axis=0):
 return (np.mean(a,axis=axis)-np.mean(b,axis=axis))/np.sqrt(np.var(a,axis=axis,ddof=1)/a.shape[axis]+np.var(b,axis=axis,ddof=1)/b.shape[axis])
def compare(frame,column,exact=False,bootstrap=False):
 d=frame.dropna(subset=[column,'HF']).copy()
 a=d.loc[d.HF==1,column].to_numpy(float);b=d.loc[d.HF==0,column].to_numpy(float)
 r={'endpoint':column,'n_HF':len(a),'n_Donor':len(b),'mean_HF':np.mean(a) if len(a) else np.nan,'mean_Donor':np.mean(b) if len(b) else np.nan}
 if min(len(a),len(b))<2:return r|{'status':'INSUFFICIENT_INDEPENDENT_SAMPLES'}
 tt=stats.ttest_ind(a,b,equal_var=False);ci=tt.confidence_interval()
 r.update(status='OK',delta_HF_minus_Donor=np.mean(a)-np.mean(b),median_HF=np.median(a),median_Donor=np.median(b),ci_low=ci.low,ci_high=ci.high,p_welch=tt.pvalue,welch_df=tt.df,p_mwu_exact=stats.mannwhitneyu(a,b,alternative='two-sided',method='exact').pvalue)
 if len(np.unique(np.concatenate((a,b))))<len(a)+len(b):
  r['p_mwu_exact']=np.nan
  r['p_mwu_tie_corrected_asymptotic']=stats.mannwhitneyu(a,b,alternative='two-sided',method='asymptotic').pvalue
  r['rank_test_note']='Ties present; exact uncorrected rank test not reported'
 if exact:
  nperm=math.comb(len(a)+len(b),len(b))
  pt=stats.permutation_test((a,b),tstat,permutation_type='independent',vectorized=True,n_resamples=np.inf if nperm<=1000000 else 19999,batch=512,alternative='two-sided',rng=np.random.default_rng(SEED))
  r.update(p_studentized_permutation=pt.pvalue,permutation_count=len(pt.null_distribution),permutation_exact=nperm<=1000000)
 if bootstrap:
  bt=stats.bootstrap((a,b),lambda a,b,axis:np.mean(a,axis=axis)-np.mean(b,axis=axis),vectorized=True,paired=False,n_resamples=10000,batch=512,method='BCa',rng=np.random.default_rng(SEED))
  r.update(bca_low=bt.confidence_interval.low,bca_high=bt.confidence_interval.high)
 return r
def fit_adjusted(frame,column,columns,label):
 d=frame.dropna(subset=[column]+columns).copy()
 x=pd.get_dummies(d[columns],drop_first=True,dtype=float)
 x=sm.add_constant(x.astype(float),has_constant='add')
 rank=np.linalg.matrix_rank(x.to_numpy());record={'endpoint':column,'model':label,'n':len(d),'n_Donor':int((d.HF==0).sum()),'n_HF':int((d.HF==1).sum()),'parameters':','.join(x.columns),'rank':int(rank),'n_parameters':x.shape[1]}
 if rank<x.shape[1] or len(d)-rank<5 or min((d.HF==0).sum(),(d.HF==1).sum())<2:
  return record|{'status':'NOT_ESTIMABLE_OR_INSUFFICIENT'},None
 fit=sm.OLS(d[column].astype(float),x).fit(cov_type='HC3',use_t=True)
 ci=fit.conf_int().loc['HF']
 return record|{'status':'OK','beta_HF':fit.params['HF'],'ci_low':ci.iloc[0],'ci_high':ci.iloc[1],'p_HC3':fit.pvalues['HF'],'df_resid':fit.df_resid,'condition_number':fit.condition_number},fit
def aggregate(cells):
 z=cells.copy()
 z['state']=np.select([z.new_cluster.eq('LUO_V1_C2'),z.refined_6state.str.startswith('GZMK'),z.refined_6state.str.startswith('PRF1'),z.refined_6state.str.startswith('Proliferating'),z.refined_6state.str.startswith('ISG')],['C2','GZMK','Cytotoxic','Proliferating','ISG'],default='Other')
 cols=[c for c in z if c.startswith('ADT_') or c in ['nCount_RNA','nFeature_RNA','percent.mt','library_size_14275','nCount_ADT']]
 means=z.groupby(['sample_batch','state'])[cols].mean().reset_index()
 counts=z.groupby(['sample_batch','state']).size().rename('n_cells').reset_index()
 med=z.groupby(['sample_batch','state'])['ADT_IL7R.1'].median().rename('CD127_median').reset_index()
 return z,means.merge(counts,validate='one_to_one').merge(med,validate='one_to_one').rename(columns={'ADT_IL7R.1':'CD127_mean'})
