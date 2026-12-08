from common import *
import numpy as np,pandas as pd
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
assert json.loads((RUN/'extraction_done.json').read_text())['status']=='PASS'
assert not (RUN/'analysis_done.json').exists(),'Do not repeat completed statistics'
cfg=json.loads((RUN/'plan.json').read_text());rng=np.random.default_rng(cfg['seed'])
def csv(d,n):d.to_csv(TAB/n,index=False,encoding='utf-8-sig')
def clean(x):
 if isinstance(x,dict):return {k:clean(v) for k,v in x.items()}
 if isinstance(x,list):return [clean(v) for v in x]
 if isinstance(x,(float,np.floating)) and not np.isfinite(x):return None
 if isinstance(x,np.generic):return x.item()
 return x
protein=pd.read_csv(ROOT/'results/tables/C2_CD127_STATE_SPECIFICITY_20261206_v1/T02_patient_comparison_and_eligibility.csv')
rna=pd.read_csv(TAB/'T02_patient_RNA_programs_all26.csv')
old=pd.read_csv(ROOT/'results/tables/LUO_DISCOVERY_REFINEMENT_v1/M1_donor26_C2a_C2b_clinical_multimodal.csv')
allp=protein.merge(rna,on='sample_batch',validate='one_to_one')
assert len(allp)==26 and allp.n_C2.sum()==2153
assert np.array_equal(allp.n_C2,allp.C2_n_cells)
ref=allp.merge(old[['sample_batch','C2b_TrStem_cells','pure_C2_cells']],on='sample_batch',suffixes=('','_old'),validate='one_to_one')
assert np.max(abs(ref.C2b_fraction-ref.C2b_TrStem_cells/ref.pure_C2_cells))<1e-12
allp['analysis_included']=allp.primary_eligible
csv(allp,'T05_patient_joint_table_all26.csv')
d=allp[allp.analysis_included].copy().reset_index(drop=True)
assert len(d)==25 and d.HF.sum()==20 and d.donor_label.is_unique
endpoints=['score_'+p for p in cfg['primary_endpoints']]
assert not d[endpoints+['C2_CD127_mean','D_mean']].isna().any().any()
csv(d,'T06_patient_joint_table_primary25.csv')

def association(frame,xcol,ycol,ci=True):
 z=frame[[xcol,ycol,'HF']].dropna();x=z[xcol].to_numpy(float);y=z[ycol].to_numpy(float)
 r=stats.spearmanr(x,y)
 out={'predictor':xcol,'endpoint':ycol,'n':len(z),'rho':r.statistic,'p_spearman':r.pvalue,'p_method':'SciPy two-sided conventional asymptotic t approximation'}
 if ci:
  ix=np.concatenate([rng.choice(np.where(z.HF.to_numpy()==g)[0],(cfg['bootstraps'],int(sum(z.HF==g))),replace=True) for g in [0,1]],axis=1)
  rr=stats.pearsonr(stats.rankdata(x[ix],axis=1),stats.rankdata(y[ix],axis=1),axis=1).statistic
  good=rr[np.isfinite(rr)];lo,hi=np.quantile(good,[.025,.975])
  out.update(ci_low=lo,ci_high=hi,valid_bootstraps=len(good),ci_method='stratified patient paired-resampling percentile; preserves5/20')
 return out

main=[];loo=[];models=[]
def model(frame,xcol,ycol,covs,label):
 z=frame[[xcol,ycol]+covs].dropna().copy();x=(z[xcol]-z[xcol].mean())/z[xcol].std(ddof=1);y=(z[ycol]-z[ycol].mean())/z[ycol].std(ddof=1)
 xx=pd.DataFrame({'CD127_z':x})
 for c in covs:xx[c]=z[c] if c=='HF' else (z[c]-z[c].mean())/z[c].std(ddof=1)
 xx=sm.add_constant(xx,has_constant='add')
 rec={'predictor':xcol,'endpoint':ycol,'model':label,'n':len(z),'covariates':','.join(covs)}
 if not np.isfinite(xx.to_numpy()).all() or np.linalg.matrix_rank(xx)<xx.shape[1]:return rec|{'status':'NOT_ESTIMABLE'}
 fit=sm.OLS(y,xx).fit(cov_type='HC3',use_t=True);ci=fit.conf_int().loc['CD127_z']
 return rec|{'status':'OK','standardized_beta':fit.params['CD127_z'],'ci_low':ci.iloc[0],'ci_high':ci.iloc[1],'p_HC3':fit.pvalues['CD127_z'],'residual_df':fit.df_resid,'condition_number':fit.condition_number}

for xcol,family in [('C2_CD127_mean','primary_C2'),('D_mean','companion_C2_minus_GZMK')]:
 rr=[]
 for ycol in endpoints:
  a=association(d,xcol,ycol)|{'family':family};rr.append(a)
  for i in range(len(d)):
   z=association(d.drop(index=i),xcol,ycol,False);loo.append(z|{'removed_sample':d.loc[i,'sample_batch'],'removed_group':d.loc[i,'HF_group'],'family':family,'same_direction_as_full':np.sign(z['rho'])==np.sign(a['rho'])})
  for covs,label in [([], 'unadjusted'),(['HF'],'HF_adjusted'),(['HF','C2b_fraction'],'HF_plus_composition'),(['HF','log10_counts'],'HF_plus_RNA_depth')]:models.append(model(d,xcol,ycol,covs,label))
 qs=multipletests([r['p_spearman'] for r in rr],method='fdr_bh')[1]
 for r,q in zip(rr,qs):r['BH_q']=q
 main.extend(rr)
csv(pd.DataFrame(main),'T07_continuous_association_primary_and_companion.csv')
csv(pd.DataFrame(models),'T08_explanatory_HC3_models.csv')
csv(pd.DataFrame(loo),'T09_leave_one_patient_out.csv')
l=pd.DataFrame(loo);ls=l.groupby(['family','predictor','endpoint']).agg(n_runs=('rho','size'),same_direction=('same_direction_as_full','sum'),rho_min=('rho','min'),rho_max=('rho','max'),nominal_p_lt05=('p_spearman',lambda x:int(sum(x<.05)))).reset_index()
csv(ls,'T10_leave_one_summary.csv')

aux=[]
for ycol in ['RNA_BCL2','RNA_IL7R','OXPHOS_Core']:
 aux.append(association(d,'C2_CD127_mean',ycol)|{'family':'auxiliary3_not_independent_program_validation'})
for r,q in zip(aux,multipletests([a['p_spearman'] for a in aux],method='fdr_bh')[1]):r['BH_q']=q
csv(pd.DataFrame(aux),'T11_auxiliary_measured_RNA_associations.csv')
diagn=[]
for v in ['log10_counts','C2b_fraction','C2_log10_ADT_UMI','C2_CLR_denominator','C2_QC_percent.mt','C2_QC_scrublet_score']:
 for x in ['C2_CD127_mean','D_mean']:
  rr=association(d,x,v,False);rr['role']='descriptive explanatory context, not new discovery family';diagn.append(rr)
csv(pd.DataFrame(diagn),'T12_depth_composition_and_existing_QC_context.csv')

# Program group directions contextualize the association; no repeated clinical protein test.
group=[]
for y in endpoints:
 a=d.loc[d.HF==1,y];b=d.loc[d.HF==0,y];tt=stats.ttest_ind(a,b,equal_var=False);ci=tt.confidence_interval()
 group.append({'endpoint':y,'n_HF':len(a),'n_Donor':len(b),'HF_mean':a.mean(),'Donor_mean':b.mean(),'delta_HF_minus_Donor':a.mean()-b.mean(),'ci_low':ci.low,'ci_high':ci.high,'p_welch':tt.pvalue})
for r,q in zip(group,multipletests([a['p_welch'] for a in group],method='fdr_bh')[1]):r['BH_q']=q
csv(pd.DataFrame(group),'T13_program_disease_context_not_replication.csv')
dump(RUN/'analysis_done.json',clean({'status':'PASS','patients':len(d),'primary':main[:3],'auxiliary':aux,'all_outputs_complete':True,'old_clinical_protein_tests_recomputed':False}))
print(pd.DataFrame(main)[['family','endpoint','rho','ci_low','ci_high','p_spearman','BH_q']].to_string(index=False))
print('PATIENT-LEVEL CONTINUOUS ANALYSIS COMPLETE')
