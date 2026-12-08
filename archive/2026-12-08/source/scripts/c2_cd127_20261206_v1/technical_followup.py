from common import *
import shutil
assert (RUN/'analysis_done.json').exists()
assert not (RUN/'technical_followup_done.json').exists()
cells=pd.read_csv(RUN/'prepared_cells.csv.gz');p=pd.read_csv(TAB/'T02_patient_comparison_and_eligibility.csv');main=p[p.primary_eligible].copy()
ag=pd.read_csv(TAB/'T01_patient_state_protein_summary.csv')
# Correct an export selection bug: ADT_UMI is depth, not an antibody endpoint.
# Preserve the initial table; recompute only the affected diagnostic family.
old=TAB/'T16_other_protein_contrasts_diagnostic.csv'
shutil.copy2(old,RUN/'source_snapshot/T16_before_depth_column_correction.csv')
other=[]
for col in [x for x in ag if x.startswith('ADT_') and x!='ADT_UMI']:
 w=ag.pivot(index='sample_batch',columns='state',values=col)
 q=main[['sample_batch','HF']].merge((w.C2-w.GZMK).rename('value').reset_index(),on='sample_batch')
 other.append(compare(q,'value')|{'marker':col})
other=pd.DataFrame(other);other['q_exploratory']=multipletests(other.p_welch,method='fdr_bh')[1];csv(other,old.name)
# Archived per-sample negative control summaries and full-source 270-antigen CLR
# were located after initial analysis. These are transparently secondary checks.
base=ROOT/'results/HUMAN_GSE314596_ADT_RNA_01_v1/remote/prepare01'
inputs=[];frames=[];iso=[]
for f in sorted(base.glob('*_fit_population_CLR.csv.gz')):
 inputs.append({'path':str(f),'sha256':sha(f),'bytes':f.stat().st_size})
 d=pd.read_csv(f,usecols=['patient','barcode','CD127']);z=cells[['raw_id','sample_batch']].merge(d,left_on='raw_id',right_on='barcode',how='inner',validate='one_to_one')
 assert z.sample_batch.nunique()==1
 frames.append(z[['raw_id','CD127']]);sample=z.sample_batch.iloc[0]
 fiso=f.with_name(f.name.replace('_fit_population_CLR.csv.gz','_isotype_diagnostics.csv'))
 inputs.append({'path':str(fiso),'sha256':sha(fiso),'bytes':fiso.stat().st_size})
 j=pd.read_csv(fiso);j['sample_batch']=sample;iso.append(j)
alt=pd.concat(frames);assert len(alt)==15973 and alt.raw_id.is_unique
joined=cells.merge(alt,on='raw_id',validate='one_to_one')
altag=joined.groupby(['sample_batch','state']).CD127.mean().unstack()
z=main.merge(altag[['C2','GZMK']].rename(columns={'C2':'C2_270','GZMK':'GZMK_270'}).reset_index(),on='sample_batch',validate='one_to_one')
z['D_270']=z.C2_270-z.GZMK_270
csv(z[['sample_batch','HF','C2_CD127_mean','GZMK_CD127_mean','D_mean','C2_270','GZMK_270','D_270']],'T19_archived_CLR270_comparison.csv')
isotab=pd.concat(iso);csv(isotab,'T20_archived_isotype_summaries_not_C2_specific.csv')
q=isotab.groupby('sample_batch')[['all_median','target_median','target_q95']].mean().add_prefix('isotype_').reset_index()
z=z.merge(q,on='sample_batch',validate='one_to_one')
csv(z[['sample_batch','HF','D_mean','isotype_all_median','isotype_target_median','isotype_target_q95']],'T21_patient_background_diagnostics.csv')
st=[compare(z,'D_270',True),compare(z,'C2_270',True)]
for col in ['isotype_all_median','isotype_target_median','isotype_target_q95']:
 summary=compare(z,col)
 values=z[col].to_numpy(float)
 if len(np.unique(values))<len(values):
  summary['p_mwu_exact']=np.nan
  summary['p_mwu_tie_corrected_asymptotic']=stats.mannwhitneyu(z.loc[z.HF==1,col],z.loc[z.HF==0,col],method='asymptotic').pvalue
  summary['rank_test_note']='Ties present; exact uncorrected rank test not reported'
 if np.ptp(values)==0:summary['status']='CONSTANT_BACKGROUND_NOT_INFORMATIVE'
 st.append(summary)
 r,_=fit_adjusted(z,'D_mean',['HF',col],'archived '+col);st.append(r)
csv(pd.DataFrame(st),'T22_archived_normalization_and_background_checks.csv')
dump(RUN/'additional_input_manifest.json',inputs)
dump(RUN/'technical_followup_done.json',{'status':'COMPLETE','timestamp':datetime.datetime.now(datetime.timezone.utc).isoformat(),'post_primary_diagnostic':True,'coverage_cells':len(joined),'normalization_270_vs279_max_abs_cell_difference':float(np.max(abs(joined.CD127-joined['ADT_IL7R.1']))),'negative_control_scope':'whole-source cells median and historical frozen CD8 q95, not current C2-specific per-cell background','cell_matching':'raw_id exact join, no clinical label guessed from filename','technical_fix':'ADT_UMI removed from exploratory other-protein BH family (11 to 10); all primary and other analyses unchanged','primary_unchanged_sha256':sha(TAB/'T05_primary_effects_and_direct_interaction.csv')})
print(pd.DataFrame(st).to_string(index=False),flush=True)
