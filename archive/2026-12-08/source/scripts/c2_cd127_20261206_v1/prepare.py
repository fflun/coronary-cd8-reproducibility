from common import *
import shutil
assert json.loads((RUN/'environment_preflight.json').read_text())['status']=='PASS'
assert not (RUN/'prepared.json').exists(),'Preparation already completed'
paths={
 'cells':ROOT/'results/tables/LUO_DISCOVERY_REFINEMENT_v1/M1_pure_cells_6state_DPT_and_FACS.csv.gz',
 'clinical':ROOT/'results/tables/LUO_DISCOVERY_REFINEMENT_v1/M1_donor26_C2a_C2b_clinical_multimodal.csv',
 'parent_metadata':ROOT/'results/LUO_DISCOVERY_REFINEMENT_v1/run01/cells_g314_16657.csv.gz',
 'adt_depth':ROOT/'results/HUMAN_GSE314596_ADT_RNA_01_v1/remote/prepare01/all_ADT_depth_denominator.csv.gz',
 'sample_metadata':ROOT/'results/tables/GSE314596_sample_metadata_summary.csv',
 'old_preview':ROOT/'results/tables/冠脉CD127病变对照预览_20261202_v1/逐样本蛋白差值.csv',
 'old_analysis_source':ROOT/'scripts/luo_discovery_refinement_v1/r_server_m1_m2.R',
 'old_adt_evidence':ROOT/'results/HUMAN_GSE314596_ADT_RNA_01_v1/reports/01_ADT_PANEL_AND_MATCHING.md',
 'antibody_panel':ROOT/'results/HUMAN_GSE314596_ADT_RNA_01_v1/remote/prepare01/panel_presence.csv'}
manifest=[{'role':k,'path':str(p),'bytes':p.stat().st_size,'sha256':sha(p)} for k,p in paths.items()]
dump(RUN/'input_manifest_before.json',manifest)
cells=pd.read_csv(paths['cells']);clin=pd.read_csv(paths['clinical']);parent=pd.read_csv(paths['parent_metadata'])
assert len(cells)==15973 and cells.barcode.is_unique and len(clin)==26 and clin.sample_batch.is_unique
assert cells.new_cluster.eq('LUO_V1_C2').sum()==2153
assert clin.donor_label.is_unique,'Need explicit patient independence adjudication'
pc=['barcode','raw_id','QC_scrublet_score','QC_doublet_call','QC_percent.mt','ADT_UMI']
cells=cells.merge(parent[pc],on='barcode',how='left',validate='one_to_one')
assert cells.raw_id.notna().all()
depth=pd.read_csv(paths['adt_depth'])
assert depth.source_cell_key.is_unique
cells=cells.merge(depth[['source_cell_key','CLR_denominator']],left_on='raw_id',right_on='source_cell_key',how='left',validate='one_to_one')
assert cells.CLR_denominator.notna().all()
cells,ag=aggregate(cells)
assert not cells.state.eq('Other').any()
clin['HF']=clin.HF_group.ne('Donor').astype(int)
clin['source_proxy']=np.where(clin.sample_batch.str.contains('WashU'),'WashU_named','sample_named')
clin['unique_clinical']=clin.composite_unique_22.astype(str).str.lower().eq('true')
clinical_cols=['sample_batch','donor_label','HF_group','HF','Age','Sex','DM','MI','EF_pct','source_proxy','unique_clinical','pure_C2_cells','pure_CD8_cells']
ag=ag.merge(clin[clinical_cols],on='sample_batch',validate='many_to_one')
c2=ag[ag.state=='C2'].copy()
valid=clin.loc[clin.C2pure_ADT_IL7R_1.notna()] if 'C2pure_ADT_IL7R_1' in clin else clin.loc[clin['C2pure_ADT_IL7R.1'].notna()]
check=c2.merge(valid[['sample_batch','C2pure_ADT_IL7R.1']],on='sample_batch')
err=float(np.max(abs(check.CD127_mean-check['C2pure_ADT_IL7R.1'])))
assert err<1e-12 and len(check)==25
piv=ag.pivot(index='sample_batch',columns='state',values=['CD127_mean','CD127_median','n_cells'])
piv.columns=[f'{st}_{metric}' for metric,st in piv.columns]
patients=clin[clinical_cols].merge(piv.reset_index(),on='sample_batch',validate='one_to_one')
patients['D_mean']=patients.C2_CD127_mean-patients.GZMK_CD127_mean
patients['D_median']=patients.C2_CD127_median-patients.GZMK_CD127_median
patients['primary_eligible']=(patients.C2_n_cells>=8)&(patients.GZMK_n_cells>=8)
patients['eligibility_reason']=np.where(patients.primary_eligible,'eligible','fewer than 8 cells in C2 or GZMK; cells retained')
primary=patients[patients.primary_eligible]
assert len(primary)==25 and (primary.HF==0).sum()==5
tech=cells.assign(log10_ADT_UMI=np.log10(cells.ADT_UMI+1)).groupby(['sample_batch','state'])[['log10_ADT_UMI','CLR_denominator','QC_percent.mt','QC_scrublet_score']].mean().reset_index()
tech=tech.merge(clin[clinical_cols],on='sample_batch',validate='many_to_one')
for k in ['log10_ADT_UMI','CLR_denominator','QC_percent.mt','QC_scrublet_score']:
 t=tech.pivot(index='sample_batch',columns='state',values=k)
 patients=patients.merge(t[['C2','GZMK']].rename(columns={'C2':'C2_'+k,'GZMK':'GZMK_'+k}).reset_index(),on='sample_batch',validate='one_to_one')
 patients['D_'+k]=patients['C2_'+k]-patients['GZMK_'+k]
csv(ag,'T01_patient_state_protein_summary.csv');csv(patients,'T02_patient_comparison_and_eligibility.csv');csv(tech,'T03_patient_state_technical_summary.csv')
cells.to_csv(RUN/'prepared_cells.csv.gz',index=False)
csv(cells.groupby(['sample_batch','c2_3way']).size().rename('cells').reset_index(),'T04_frozen_substate_counts.csv')
dump(RUN/'prepared.json',{'status':'PASS','cells':len(cells),'C2_cells':int(cells.state.eq('C2').sum()),'patients':26,'primary_patients':25,'n_Donor':5,'n_HF':20,'legacy_C2_mean_max_abs_error':err,'frozen_substates':sorted(cells.c2_3way.unique().tolist()),'technical_available':['ADT_UMI','nonisotype CLR denominator (270 antigen proxy; endpoint uses original279 normalization)','RNA mitochondrial fraction','Scrublet score'],'technical_unavailable':['per-cell 9 isotype background for complete frozen15973 local export','confirmed staining plate/library batch identifier'],'source_proxy_warning':'WashU/sample filename grouping is a provenance proxy, not confirmed staining batch','normalization':'Frozen original source ADT data:279-feature Seurat CLR margin2 per cell; not old auxiliary270-CLR and not GSE190570 margin1'})
print((RUN/'prepared.json').read_text(),flush=True)
print('SOURCE_BY_HF',pd.crosstab(patients.source_proxy,patients.HF_group).to_dict(),flush=True)
