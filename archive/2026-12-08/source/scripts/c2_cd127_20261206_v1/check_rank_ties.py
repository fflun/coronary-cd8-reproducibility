from common import *
import shutil
receipt=RUN/'rank_test_audit.json'
assert not receipt.exists()
# Minimal synthetic API check of this bounded correction, no new scientific run.
toy=pd.DataFrame({'HF':[0,0,0,1,1,1],'value':[0,0,1,0,1,2]})
r=compare(toy,'value');assert np.isnan(r['p_mwu_exact']) and 0<=r['p_mwu_tie_corrected_asymptotic']<=1
toy.value=[.1,.2,.3,.7,.8,.9];assert np.isfinite(compare(toy,'value')['p_mwu_exact'])
p=pd.read_csv(TAB/'T02_patient_comparison_and_eligibility.csv');main=p[p.primary_eligible]
ag=pd.read_csv(TAB/'T01_patient_state_protein_summary.csv')
cp=pd.read_csv(TAB/'T11_common_patient_C2_composition_standardization.csv')
sec=pd.read_csv(TAB/'T06b_secondary_patient_values.csv')
checked=[];fixed=[]
def audit(name,frame_for):
 t=pd.read_csv(TAB/name);changed=False
 for i,row in t.iterrows():
  q,col=frame_for(row)
  q=q.dropna(subset=[col,'HF'])
  vals=q[col].to_numpy(float);ties=len(np.unique(vals))<len(vals)
  checked.append({'table':name,'row':int(i),'endpoint':str(row.endpoint),'ties':bool(ties)})
  if ties and min((q.HF==0).sum(),(q.HF==1).sum())>=2:
   changed=True;t.loc[i,'p_mwu_exact']=np.nan
   t.loc[i,'p_mwu_tie_corrected_asymptotic']=stats.mannwhitneyu(q.loc[q.HF==1,col],q.loc[q.HF==0,col],method='asymptotic').pvalue
   t.loc[i,'rank_test_note']='Ties present; exact uncorrected rank test not reported'
   fixed.append({'table':name,'row':int(i),'endpoint':str(row.endpoint)})
 if changed:
  shutil.copy2(TAB/name,RUN/'source_snapshot'/('before_rank_audit_'+name));csv(t,name)
audit('T05_primary_effects_and_direct_interaction.csv',lambda r:(main,r.endpoint))
audit('T06_secondary_direct_interactions_BH.csv',lambda r:(sec[sec.reference_state==r.reference_state],r.endpoint))
audit('T08_leave_one_patient_out.csv',lambda r:(main[main.sample_batch!=r.removed_sample],r.endpoint))
def sensitivity(r):
 name=r.analysis
 if name.startswith('minimum '):
  n=int(name.split()[1]);q=p[(p.C2_n_cells>=n)&(p.GZMK_n_cells>=n)]
 elif name=='patient-state medians':q=main
 elif name=='unambiguous clinical mapping':q=main[main.unique_clinical]
 elif name=='exclude WashU named':q=main[main.source_proxy=='sample_named']
 elif name=='ICM vs Donor':q=main[main.HF_group.isin(['ICM','Donor'])]
 elif name=='NICM vs Donor':q=main[main.HF_group.isin(['NICM','Donor'])]
 else:raise ValueError(name)
 return q,r.endpoint
audit('T09_fixed_sensitivity_analyses.csv',sensitivity)
audit('T12_composition_sensitivity_effects.csv',lambda r:(cp,r.endpoint))
audit('T14_technical_covariate_diagnostics.csv',lambda r:(main,r.endpoint))
def protein(r):
 w=ag.pivot(index='sample_batch',columns='state',values=r.marker)
 q=main[['sample_batch','HF']].merge((w.C2-w.GZMK).rename('value').reset_index(),on='sample_batch')
 return q,'value'
audit('T16_other_protein_contrasts_diagnostic.csv',protein)
dump(receipt,{'status':'PASS','synthetic_tied_and_untied_api':'PASS','checked_rows':checked,'corrected_rows':fixed,'scope':'Only optional Mann-Whitney diagnostic p-values with tied values; no primary, Welch, HC3, permutation, or effect size changed','common_sha256_after_correction':sha(Path(__file__).with_name('common.py')),'primary_sha256':sha(TAB/'T05_primary_effects_and_direct_interaction.csv')})
print('Rank-test audit:',len(checked),'checked;',fixed,'corrected')
