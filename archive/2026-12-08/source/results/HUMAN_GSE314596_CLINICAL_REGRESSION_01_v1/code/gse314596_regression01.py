"""Fixed authorized 24-model analysis. No expression access or model selection."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import sys,json,hashlib,subprocess,datetime,shutil,platform
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'results/HUMAN_GSE246315_MODULE_VALIDATION_01_v1/run01/private_packages'))
import numpy as np
import pandas as pd
import scipy
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
B=ROOT/'results/HUMAN_GSE314596_CLINICAL_REGRESSION_01_v1'
OLD=ROOT/'results/HUMAN_GSE314596_CLINICAL_01_v1'
R=Path('C:/Program Files/R/R-4.6.1/bin/x64/Rscript.exe')
MET=['A_pct','B_pct','D_memory_progenitor_associated','D_cytotoxic','D_exhaustion_associated','D_MYC','D_central_memory','D_Tpex']
LABEL=['A / CD8','B / CD8','Memory/progenitor','Cytotoxic','Exhaustion-associated','MYC','Central memory','Tpex']
FAMILIES=['disease21_age_sex','disease21_age_sex_etiology','all26_age_sex_diagnosis']
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def dump(p,x):Path(p).write_text(json.dumps(x,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
def log(event,**kw):
 with (B/'logs/execution.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(dict(time=now(),event=event,**kw),ensure_ascii=False)+'\n')
def runr(mode,out):
 env=os.environ.copy();env.update(LC_ALL='C',LANG='C');start=now()
 r=subprocess.run([str(R),'--vanilla','scripts/gse314596_regression01.R',mode,Path(out).relative_to(ROOT).as_posix()],cwd=ROOT,env=env,capture_output=True)
 attempt=1+len(list((B/'logs').glob(f'{mode}_*.stdout')))
 (B/'logs'/f'{mode}_{attempt:02d}.stdout').write_bytes(r.stdout);(B/'logs'/f'{mode}_{attempt:02d}.stderr').write_bytes(r.stderr)
 log('R_'+mode,start=start,end=now(),exit=r.returncode,command=f'Rscript --vanilla scripts/gse314596_regression01.R {mode}')
 if r.returncode:raise RuntimeError(r.stderr.decode(errors='replace'))
def numerical(x,y):
 # Independent NumPy SVD solution and SciPy t distribution, not R lm.
 n,p=x.shape;b=np.linalg.lstsq(x,y,rcond=None)[0];res=y-x@b;df=n-p;s2=res@res/df
 q,rr=np.linalg.qr(x,mode='reduced');iv=np.linalg.solve(rr,np.eye(p));cov=s2*iv@iv.T
 se=np.sqrt(np.diag(cov));t=b/se;pv=2*stats.t.sf(abs(t),df);ci=np.column_stack([b-stats.t.ppf(.975,df)*se,b+stats.t.ppf(.975,df)*se])
 h=np.sum(q*q,axis=1);std=res/np.sqrt(s2*(1-h));cook=(std**2/p)*h/(1-h)
 stud=res/np.sqrt(((res@res-res**2/(1-h))/(df-1))*(1-h))
 return dict(beta=b,se=se,t=t,p=pv,ci=ci,residual=res,fitted=x@b,leverage=h,cook=cook,standardized=std,studentized=stud,sigma=np.sqrt(s2))
def preflight():
 for n in ['inputs','tables','designs','figures','reports','receipts','logs','code','communication','administrative_before']:(B/n).mkdir(parents=True,exist_ok=True)
 assert not (B/'receipts/preflight.json').exists()
 out=B/'receipts/synthetic';out.mkdir(exist_ok=True);runr('preflight',out)
 d=pd.read_csv(out/'synthetic_input.csv');xx=pd.read_csv(out/'synthetic_design.csv');co=pd.read_csv(out/'synthetic_coefficients.csv');cols=[x for x in xx if x not in ['model_id','patient']]
 z=numerical(xx[cols].to_numpy(),d.EF_percent.to_numpy())
 for k in ['beta','se','t','p']:assert np.allclose(z[k],co[k],atol=1e-10,rtol=1e-9),k
 assert np.allclose(z['ci'],co[['ci_low','ci_high']],atol=1e-9,rtol=1e-9)
 dg=pd.read_csv(out/'synthetic_diagnostics.csv')
 for k in ['residual','fitted','leverage','cook','standardized','studentized']:assert np.allclose(z[k],dg[k],atol=1e-10,rtol=1e-9),k
 bb=pd.read_csv(out/'synthetic_BH.csv');assert np.allclose(bh(bb.p),bb.q,atol=1e-14)
 plt.plot([0,1],[0,1]);plt.savefig(out/'synthetic_plot.png');plt.close()
 pd.DataFrame({'test':['合成路径','ASCII']}).to_csv(out/'utf8.csv',index=False)
 assert pd.read_csv(out/'utf8.csv').iloc[0,0]=='合成路径'
 dump(B/'receipts/preflight.json',dict(status='PASS',time=now(),python=sys.version,numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__,matplotlib=matplotlib.__version__,R_executable=str(R),private_scipy_path=sys.path[0],installations='none',synthetic_checks='coefficients, CI, P, BH, diagnostics, plotting, UTF8',real_inputs_read=False,workers=1,reason='24 tiny fits; parallel startup overhead exceeds gain; internal threads 1'))
 print('Synthetic preflight PASS; no real study input read.')
def bh(p):
 p=np.asarray(p);o=np.argsort(p);s=p[o];out=np.empty(len(p))
 for j in range(len(p)):out[o[j]]=min(1,min(s[k]*len(p)/(k+1) for k in range(j,len(p))))
 return out
def prepare():
 assert json.loads((B/'receipts/preflight.json').read_text())['status']=='PASS'
 assert not (B/'receipts/prepared.json').exists()
 src={'donor_table':OLD/'tables/donor_analysis_input.csv','clinical':OLD/'inputs/clinical.csv','author_clinical':OLD/'inputs/author_clinical.csv','prior_config':OLD/'inputs/config.json','prior_seal':OLD/'FINAL_SEAL.json','prior_manifest':OLD/'DELIVERY_MANIFEST.csv','paper_xml':ROOT/'reports/sources/HUMAN-TPEX-METHOD-COMPARISON-01_v1/PMC12520982.xml'}
 # Verify the full prior delivery manifest before deriving an input overlay.
 for v in pd.read_csv(OLD/'DELIVERY_MANIFEST.csv').to_dict('records'):assert sha(OLD/v['path'])==v['sha256'],v['path']
 a=pd.read_csv(src['donor_table']);c=pd.read_csv(src['clinical']);c=c[c.in_frozen_CD8.eq(True)]
 d=a.merge(c[['Seurat sampleID','Label','Age','Sex','HF etiology']],left_on=['sampleID','patient'],right_on=['Seurat sampleID','Label'],validate='one_to_one')
 assert len(d)==26 and d.patient.nunique()==26 and (d.HF==d['HF etiology']).all()
 assert d[['Age','Sex','EF_percent']+MET].notna().all().all() and set(d.Sex)=={'M','F'}
 d['Age']=pd.to_numeric(d.Age);d=d.drop(columns=['Seurat sampleID','Label','HF etiology'])
 assert d.HF.value_counts().to_dict()=={'ICM':12,'NICM':9,'Donor':5}
 d.to_csv(B/'inputs/regression_input.csv',index=False,float_format='%.17g')
 man=[]
 for k,p in src.items():
  man.append(dict(key=k,path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p)))
  shutil.copy2(p,B/'inputs'/(k+p.suffix))
 dump(B/'inputs/source_manifest.json',man)
 dump(B/'inputs/config.json',dict(task='HUMAN-GSE314596-CLINICAL-REGRESSION-01',frozen_at=now(),metrics=MET,families=FAMILIES,models=24,EF='percent, no log transform',reference_sex='M',reference_diagnosis='NICM',intercept=True,weights='none; equal donors',method='R stats::lm OLS; classical homoskedastic standard errors; two-sided Student t coefficient tests; confint.lm 95% t CI',increments={'A_pct':5,'B_pct':5,'all_six_programs':.01},BH='8 cell_metric P values separately per tier; no covariate P in family',diagnostic_flags={'leverage':'2p/n','cook':'4/n','studentized':'abs>3','action':'record only; retain every donor'},heteroscedasticity='residual and scale-location plots; no additional auxiliary regression or method switch',method_source='Tpex2025 Extended Data Fig8g methodology reimplemented in R; original SPSS syntax not located',no_extra_models=True,no_outcome_based_selection=True,resource='local 1 process, 1 internal thread; small tabular inputs'))
 for n in ['PROJECT_CURRENT.md','STATUS.md']:shutil.copy2(ROOT/n,B/'administrative_before'/n)
 for n in ['gse314596_regression01.R','gse314596_regression01.py']:shutil.copy2(ROOT/'scripts'/n,B/'code'/n)
 dump(B/'receipts/prepared.json',dict(status='PASS',time=now(),donors=26,disease=21,all8_complete=True,prior_manifest_verified=65))
 log('INPUT_FROZEN',n=26)
 print('Input prepared, 26 unique donors, 8 complete metrics, prior 65 hashes verified.')
def run():
 assert (B/'receipts/prepared.json').exists() and not (B/'tables/all_24_indicator_effects.csv').exists()
 runr('run',B/'tables');dump(B/'receipts/statistics.json',dict(status='PASS',time=now(),models=24,formal_run_count=1))
 print(pd.read_csv(B/'tables/all_24_indicator_effects.csv')[['family','metric','effect','effect_ci_low','effect_ci_high','p','q']].to_string(index=False))
def verify():
 d=pd.read_csv(B/'inputs/regression_input.csv');co=pd.read_csv(B/'tables/all_coefficients.csv');tt=pd.read_csv(B/'tables/all_24_indicator_effects.csv');dg=pd.read_csv(B/'tables/observation_diagnostics.csv');checks=[]
 def ck(name,a,b,atol=1e-8,rtol=1e-8):
  aa=np.asarray(a,float);bb=np.asarray(b,float);ok=np.allclose(aa,bb,atol=atol,rtol=rtol);err=float(np.max(abs(aa-bb)))
  checks.append(dict(check=name,pass_check=bool(ok),max_absolute_error=err));assert ok,(name,err)
 assert len(tt)==24 and tt.groupby('family').size().to_dict()==dict.fromkeys(FAMILIES,8)
 original=pd.read_csv(OLD/'tables/donor_analysis_input.csv').set_index('patient').loc[d.patient]
 clinical=pd.read_csv(OLD/'inputs/clinical.csv').set_index('Label').loc[d.patient]
 assert d.patient.is_unique and d.sampleID.tolist()==original.sampleID.tolist()
 assert d.HF.tolist()==original.HF.tolist() and d.Sex.tolist()==clinical.Sex.tolist()
 ck('frozen 8 metrics and EF unchanged',d[MET+['EF_percent']].to_numpy(),original[MET+['EF_percent']].to_numpy(),1e-13,1e-13)
 ck('age exact clinical mapping',d.Age.to_numpy(),clinical.Age.to_numpy(),0,0)
 for row in tt.itertuples():
  s=d[d.HF!='Donor'].copy() if row.family.startswith('disease') else d.copy()
  cols=['(Intercept)','cell_metric','Age','SexF'];arr=[np.ones(len(s)),s[row.metric],s.Age,(s.Sex=='F').astype(int)]
  if row.family!=FAMILIES[0]:cols+=['diagnosisICM'];arr+=[(s.HF=='ICM').astype(int)]
  if row.family==FAMILIES[2]:cols+=['diagnosisDonor'];arr+=[(s.HF=='Donor').astype(int)]
  x=np.column_stack(arr);y=s.EF_percent.to_numpy();z=numerical(x,y);id=row.model_id
  dx=pd.read_csv(B/'designs'/(id+'.csv'));assert dx.patient.tolist()==s.patient.tolist()
  ck(id+' design',x,dx[cols].to_numpy(),atol=1e-12,rtol=1e-12)
  ck(id+' N/rank/df',[len(s),np.linalg.matrix_rank(x),len(s)-x.shape[1]],[row.n,row.rank,row.df_residual],0,0)
  c=co[co.model_id==id].set_index('term').loc[cols]
  for k in ['beta','se','t']:ck(id+' '+k,z[k],c[k].to_numpy(),atol=1e-9,rtol=1e-8)
  ck(id+' all-coefficient P',z['p'],c.p.to_numpy(),1e-12,1e-10)
  ck(id+' CI',z['ci'],c[['ci_low','ci_high']].to_numpy())
  scale=5 if row.metric in MET[:2] else .01
  ck(id+' target raw beta/se/t/CI',[z['beta'][1],z['se'][1],z['t'][1],*list(z['ci'][1])],[row.beta,row.se,row.t,row.ci_low,row.ci_high])
  ck(id+' target P',z['p'][1],row.p,1e-12,1e-10)
  ck(id+' scale',scale,row.increment,0,0)
  ck(id+' scaled',[z['beta'][1]*scale,*list(z['ci'][1]*scale)],[row.effect,row.effect_ci_low,row.effect_ci_high])
  dd=dg[dg.model_id==id];assert dd.patient.tolist()==s.patient.tolist()
  for k in ['fitted','residual','leverage','cook','standardized','studentized']:ck(id+' '+k,z[k],dd[k].to_numpy())
 for f in FAMILIES:
  t=tt[tt.family==f];ck(f+' BH',bh(t.p.to_numpy()),t.q.to_numpy(),1e-13,1e-12)
 for v in json.loads((B/'inputs/source_manifest.json').read_text(encoding='utf-8')):assert sha(ROOT/v['path'])==v['sha256']
 pd.DataFrame(checks).to_csv(B/'tables/independent_checks.csv',index=False)
 dump(B/'receipts/independent_QC.json',dict(status='PASS',checks=len(checks),max_absolute_error=max(x['max_absolute_error'] for x in checks),method='NumPy SVD coefficients, independent QR covariance/leverage, SciPy t tails/quantiles and direct BH; all 24 matrices rebuilt from frozen inputs',time=now()))
 print('Independent checks PASS',len(checks),'maxerror',max(x['max_absolute_error'] for x in checks))
def render():
 t=pd.read_csv(B/'tables/all_24_indicator_effects.csv');obs=pd.read_csv(B/'tables/observation_diagnostics.csv');ms=pd.read_csv(B/'tables/model_diagnostics.csv')
 colors=['#256c9b','#bc6a36','#43856a'];titles=['Disease 21: age + sex','Disease 21: age + sex + etiology','All 26: age + sex + diagnosis']
 for f,col,title in zip(FAMILIES,colors,titles):
  q=t[t.family==f].set_index('metric').loc[MET];fig,ax=plt.subplots(figsize=(13,6.8));fig.subplots_adjust(left=.20,right=.62,top=.84,bottom=.20)
  y=np.arange(8);ax.errorbar(q.effect,y,xerr=[q.effect-q.effect_ci_low,q.effect_ci_high-q.effect],fmt='o',color=col,capsize=4)
  ax.axvline(0,color='#777777',lw=.8);ax.set_yticks(y,LABEL);ax.invert_yaxis();ax.set_xlabel('EF difference (percentage points), 95% CI');ax.grid(axis='x',alpha=.2)
  ax.text(1.04,1.06,'Effect [95% CI]       P       BH q',transform=ax.transAxes,fontsize=10)
  for i,r in enumerate(q.itertuples()):ax.text(1.04,i,f'{r.effect:+.2f} [{r.effect_ci_low:.2f}, {r.effect_ci_high:.2f}]   {r.p:.4f}   {r.q:.4f}',transform=ax.get_yaxis_transform(),va='center',fontsize=9)
  fig.suptitle('GSE314596 | '+title,fontsize=16)
  fig.text(.05,.065,'A/B: +5 percentage points; six programs: +0.01 frozen A+B mean score. Each row is a separate model.\nSource: frozen GSE314596 donor table + author clinical metadata; one unit = one donor; all retained.\nR 4.6.1 stats::lm, classical two-sided t / 95% CI; BH family = 8 indicator tests. Python '+platform.python_version()+' / Matplotlib '+matplotlib.__version__,fontsize=9)
  for ext in ['png','svg']:fig.savefig(B/'figures'/('forest_'+f+'.'+ext),dpi=170)
  plt.close(fig)
 inventory=[]
 for k in range(6):
  chunk=t.iloc[k*4:(k+1)*4];fig,axes=plt.subplots(4,5,figsize=(20,14));fig.subplots_adjust(hspace=.65,wspace=.4,bottom=.075,top=.94)
  for rowno,r in enumerate(chunk.itertuples()):
   dd=obs[obs.model_id==r.model_id];sm=ms[ms.model_id==r.model_id].iloc[0];a=axes[rowno];prefix=LABEL[MET.index(r.metric)]+' | '+r.family
   a[0].scatter(dd.fitted,dd.residual,s=16);a[0].axhline(0,color='grey',lw=.8);a[0].set(xlabel='Fitted EF',ylabel='Residual',title=prefix+'\nResidual vs fitted')
   theo=stats.norm.ppf((np.arange(len(dd))+.5)/len(dd));sr=np.sort(dd.standardized);a[1].scatter(theo,sr,s=16);a[1].plot([-2.5,2.5],[-2.5,2.5],color='grey',lw=.8);a[1].set(xlabel='Normal quantile',ylabel='Standardized residual',title='Q-Q (reference y=x)')
   a[2].scatter(dd.fitted,np.sqrt(abs(dd.standardized)),s=16);a[2].set(xlabel='Fitted EF',ylabel='sqrt(|standardized residual|)',title='Scale-location')
   a[3].scatter(dd.leverage,dd.standardized,s=20+80*np.minimum(dd.cook,1));a[3].axvline(sm.leverage_threshold,color='orange',ls='--');a[3].axhline(0,color='grey',lw=.8);a[3].set(xlabel='Leverage',ylabel='Standardized residual',title='Leverage (line=2p/n; size=Cook)')
   a[4].stem(dd['index'],dd.cook,basefmt=' ');a[4].axhline(sm.cook_threshold,color='orange',ls='--');a[4].set(xlabel='Donor index (local table order)',ylabel="Cook's distance",title='Influence (line=4/n)')
   for aa in a:aa.tick_params(labelsize=8);aa.title.set_fontsize(9)
  fig.suptitle(f'GSE314596 | regression diagnostics {k+1}/6 | all observations retained',fontsize=16)
  fig.text(.03,.022,'Source: frozen donor inputs; R 4.6.1 lm residual/hat/Cook; Python '+platform.python_version()+' / Matplotlib '+matplotlib.__version__+'. Descriptive flags only; no removal or alternative models.\nOne dot = one donor. Index resolves to patient/sampleID in observation_diagnostics.csv. No auxiliary heteroscedasticity regression performed.',fontsize=10)
  name=f'diagnostics_{k+1:02d}.png';fig.savefig(B/'figures'/name,dpi=125);plt.close(fig);inventory.append(dict(file=name,models=4,panels=20))
 pd.DataFrame(inventory).to_csv(B/'tables/diagnostic_figure_inventory.csv',index=False)
 print('3 forests and 6 diagnostic sheets (120 panels) rendered.')
if __name__=='__main__':{'preflight':preflight,'prepare':prepare,'run':run,'verify':verify,'render':render}[sys.argv[1]]()
