from common import *
assert json.loads((RUN/'prepared.json').read_text())['status']=='PASS'
assert not (RUN/'analysis_done.json').exists(),'Use completed result; no duplicate computation'
p=pd.read_csv(TAB/'T02_patient_comparison_and_eligibility.csv')
ag=pd.read_csv(TAB/'T01_patient_state_protein_summary.csv')
cells=pd.read_csv(RUN/'prepared_cells.csv.gz')
main=p[p.primary_eligible].copy()
primary=[]
for col in ['C2_CD127_mean','GZMK_CD127_mean','D_mean']:
 primary.append(compare(main,col,True,True))
pr=pd.DataFrame(primary);csv(pr,'T05_primary_effects_and_direct_interaction.csv')
assert abs(pr.loc[pr.endpoint=='C2_CD127_mean','p_mwu_exact'].iloc[0]-.042348955392433656)<1e-10
print('PRIMARY',pr[['endpoint','delta_HF_minus_Donor','ci_low','ci_high','p_welch','p_studentized_permutation']].to_json(orient='records'),flush=True)
# Distinct secondary reference states; one BH family of direct interactions.
sec=[];secpoints=[]
for state in ['Cytotoxic','Proliferating','ISG','NonC2_pooled']:
 if state=='NonC2_pooled':
  z=cells[cells.state!='C2'].groupby('sample_batch')['ADT_IL7R.1'].agg(['mean','count']).reset_index()
 else:z=ag[ag.state==state][['sample_batch','CD127_mean','n_cells']].rename(columns={'CD127_mean':'mean','n_cells':'count'})
 q=main.merge(z,on='sample_batch',validate='one_to_one');q=q[q['count']>=8].copy()
 q['contrast']=q.C2_CD127_mean-q['mean'];q['reference_state']=state
 sec.append(compare(q,'contrast')|{'reference_state':state})
 secpoints.append(q[['sample_batch','HF','reference_state','contrast','mean','count']])
sec=pd.DataFrame(sec)
if 'p_welch' in sec:
 v=sec.p_welch.notna();sec.loc[v,'BH_q_direct_interactions']=multipletests(sec.loc[v,'p_welch'],method='fdr_bh')[1]
csv(sec,'T06_secondary_direct_interactions_BH.csv');csv(pd.concat(secpoints),'T06b_secondary_patient_values.csv')
# Covariate models: no model selection based on significance.
models=[]
model_specs=[('HF only',['HF']),('Age and sex',['HF','Age','Sex']),('Source proxy',['HF','source_proxy']),('Age sex source',['HF','Age','Sex','source_proxy']),('Age sex diabetes',['HF','Age','Sex','DM']),('ADT depth contrast',['HF','D_log10_ADT_UMI']),('CLR denominator contrast',['HF','D_CLR_denominator']),('Mitochondrial contrast',['HF','D_QC_percent.mt'])]
for endpoint in ['D_mean','C2_CD127_mean']:
 for name,cols in model_specs:
  r,fit=fit_adjusted(main,endpoint,cols,name);models.append(r)
csv(pd.DataFrame(models),'T07_prespecified_HC3_covariate_models.csv')
# Direct interaction equivalence check: patient fixed effects with all paired state rows.
long=[]
for row in main.itertuples():
 for state,value in [('C2',row.C2_CD127_mean),('GZMK',row.GZMK_CD127_mean)]:long.append({'sample_batch':row.sample_batch,'HF':row.HF,'is_C2':int(state=='C2'),'value':value})
long=pd.DataFrame(long);xx=pd.get_dummies(long[['sample_batch']],drop_first=True,dtype=float)
xx['is_C2']=long.is_C2;xx['HF_x_C2']=long.HF*long.is_C2;xx=sm.add_constant(xx)
pairfit=sm.OLS(long.value,xx.astype(float)).fit()
direct=float(pr.loc[pr.endpoint=='D_mean','delta_HF_minus_Donor'].iloc[0])
assert abs(pairfit.params['HF_x_C2']-direct)<1e-12
dump(RUN/'paired_model_identity_check.json',{'patient_fixed_effect_HF_x_C2':pairfit.params['HF_x_C2'],'difference_of_patient_contrasts':direct,'note':'coefficient equality only; primary uncertainty uses patient-level Welch, not this OLS residual p'})
# Leave-one-patient-out: keep same frozen estimand. All removals reported.
loo=[]
for row in main.itertuples():
 q=main[main.sample_batch!=row.sample_batch]
 for col in ['D_mean','C2_CD127_mean']:
  loo.append(compare(q,col)|{'removed_sample':row.sample_batch,'removed_group':row.HF_group})
csv(pd.DataFrame(loo),'T08_leave_one_patient_out.csv')
sens=[]
for threshold in [5,8,10,20,30,50]:
 q=p[(p.C2_n_cells>=threshold)&(p.GZMK_n_cells>=threshold)]
 for col in ['D_mean','C2_CD127_mean']:sens.append(compare(q,col)|{'analysis':f'minimum {threshold} cells per state'})
for name,q,col in [('patient-state medians',main,'D_median'),('unambiguous clinical mapping',main[main.unique_clinical],'D_mean'),('exclude WashU named',main[main.source_proxy=='sample_named'],'D_mean'),('ICM vs Donor',main[main.HF_group.isin(['ICM','Donor'])],'D_mean'),('NICM vs Donor',main[main.HF_group.isin(['NICM','Donor'])],'D_mean')]:
 sens.append(compare(q,col,True)|{'analysis':name})
csv(pd.DataFrame(sens),'T09_fixed_sensitivity_analyses.csv')
# Composition: only existing label, and never use CD127 to define subgroups.
c2=cells[cells.state=='C2'].copy();c2['subtype']=np.where(c2.c2_3way.str.startswith('C2b_'),'C2b','C2a_remaining')
cs=c2.groupby(['sample_batch','subtype'])['ADT_IL7R.1'].agg(['mean','count']).reset_index()
csv(cs,'T10_C2_substate_patient_values.csv')
wide=cs.pivot(index='sample_batch',columns='subtype',values=['mean','count']);wide.columns=[f'{s}_{m}' for m,s in wide.columns]
cp=main.merge(wide.reset_index(),on='sample_batch',validate='one_to_one')
cp['C2b_fraction']=cp.C2b_count/(cp.C2b_count+cp.C2a_remaining_count)
assert np.max(abs((cp.C2b_mean*cp.C2b_count+cp.C2a_remaining_mean*cp.C2a_remaining_count)/(cp.C2b_count+cp.C2a_remaining_count)-cp.C2_CD127_mean))<1e-12
cp=cp[(cp.C2b_count>=5)&(cp.C2a_remaining_count>=5)].copy()
weight=float(cp.C2b_fraction.mean())
cp['C2_standardized']=weight*cp.C2b_mean+(1-weight)*cp.C2a_remaining_mean
cp['D_standardized']=cp.C2_standardized-cp.GZMK_CD127_mean
cp['composition_residual']=cp.C2_CD127_mean-cp.C2_standardized
compstats=[compare(cp,col,True) for col in ['C2_CD127_mean','C2_standardized','D_mean','D_standardized','C2b_mean','C2a_remaining_mean','C2b_fraction','composition_residual']]
csv(cp,'T11_common_patient_C2_composition_standardization.csv');csv(pd.DataFrame(compstats),'T12_composition_sensitivity_effects.csv')
csv(c2.groupby(['sample_batch','c2_3way'])['ADT_IL7R.1'].agg(['mean','median','count']).reset_index(),'T13_three_frozen_substates_descriptive.csv')
# Technical diagnostics are donor-level, not cell-level p-values.
diagn=[]
for col in ['C2_log10_ADT_UMI','GZMK_log10_ADT_UMI','D_log10_ADT_UMI','D_CLR_denominator','D_QC_percent.mt','D_QC_scrublet_score','Age','EF_pct']:
 r=compare(main,col)
 co=stats.spearmanr(main.D_mean,main[col],nan_policy='omit')
 diagn.append(r|{'rho_with_primary_contrast':co.statistic,'p_spearman_exploratory':co.pvalue})
csv(pd.DataFrame(diagn),'T14_technical_covariate_diagnostics.csv')
csv(pd.crosstab(main.source_proxy,main.HF_group).reset_index(),'T15_source_group_crosstab.csv')
csv(main.groupby('HF_group')[['Age','EF_pct']].agg(['min','median','max']).reset_index(),'T15b_age_EF_overlap.csv')
# Other ADTs: diagnostic family only; these are not inert negative controls.
other=[]
for col in [x for x in ag if x.startswith('ADT_') and x!='ADT_UMI']:
 w=ag.pivot(index='sample_batch',columns='state',values=col)
 q=main[['sample_batch','HF']].merge((w.C2-w.GZMK).rename('value').reset_index(),on='sample_batch')
 other.append(compare(q,'value')|{'marker':col})
other=pd.DataFrame(other);other['q_exploratory']=multipletests(other.p_welch,method='fdr_bh')[1]
csv(other,'T16_other_protein_contrasts_diagnostic.csv')
# Equal cell count sensitivity (no cell-level inference, no gate changes).
rng=np.random.default_rng(SEED);draws=[]
arrays={(s,st):g['ADT_IL7R.1'].to_numpy() for (s,st),g in cells[cells.state.isin(['C2','GZMK'])].groupby(['sample_batch','state'])}
for rep in range(200):
 values=[]
 for row in main.itertuples():
  a=arrays[(row.sample_batch,'C2')];b=arrays[(row.sample_batch,'GZMK')];n=min(len(a),len(b),50)
  values.append({'HF':row.HF,'value':rng.choice(a,n,replace=False).mean()-rng.choice(b,n,replace=False).mean()})
 z=pd.DataFrame(values);draws.append({'iteration':rep,'delta_HF_minus_Donor':z.loc[z.HF==1,'value'].mean()-z.loc[z.HF==0,'value'].mean()})
csv(pd.DataFrame(draws),'T17_equal_cell_count_effect_sensitivity.csv')
# Patient roles and flow, preserving all input cells.
csv(main[['sample_batch','HF_group','donor_label','C2_n_cells','GZMK_n_cells','source_proxy','unique_clinical']],'T18_primary_patient_flow.csv')
summary={'status':'COMPLETE','primary':primary,'paired_coefficient_agreement':True,'composition_reference_C2b_weight':weight,'composition_patients':len(cp),'composition_results':compstats,'equal_cell_draws':{'n':200,'negative_count':int(sum(d['delta_HF_minus_Donor']<0 for d in draws)),'effect_q025':float(np.quantile([d['delta_HF_minus_Donor'] for d in draws],.025)),'effect_q975':float(np.quantile([d['delta_HF_minus_Donor'] for d in draws],.975))},'normalization':'original279 CLR, preserved','functional_experiment':'not performed; conditional next-stage design only','execution':'local, private dependencies, no server connection, no new cohort'}
dump(RUN/'analysis_done.json',clean(summary))
print('ANALYSIS_COMPLETE',json.dumps(clean(summary),ensure_ascii=False),flush=True)
