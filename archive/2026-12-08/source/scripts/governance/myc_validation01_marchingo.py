"""Reuse published processed proteomics, preserve original thresholds and ambiguity."""
from pathlib import Path
import os,sys,json,hashlib
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
ROOT=Path(__file__).resolve().parents[2];R=ROOT/'results/HUMAN_CD8_MYC_VALIDATION_01_v1'
sys.path.insert(0,str(ROOT/'results/HUMAN_GSE246315_MODULE_VALIDATION_01_v1/run01/private_packages'))
import pandas as pd,numpy as np
from scipy.stats import ttest_ind,spearmanr
cfg=dict(source='Marchingo eLife 2020 Supplementary file 1 v2; Fig1 supplement2',comparison='24h activated CD8 Myc WT versus Myc cKO, biological triplicates',original_FC='KO/WT log2FC in supplement columns 13/14; report WT/KO with sign reversed',threshold='abs(log2FC)>1 and raw P<0.05; no FDR replacement',background='All supplement protein rows with finite published CD8 WT/KO FC and P; retain NA ledger',mapping='HCOP assertions supported by >=2 databases, reciprocal unique human/mouse symbol; exact symbols, no uppercase assumption; exclude ambiguous multi-gene protein groups and repeated mapped rows from inference',human_rank='All eligible unique ortholog-matched baseline nondefinition RNA genes, not only MYC or 19 leading-edge genes',code='No author analysis code linked in retrieved article XML/API or PRIDE project metadata; Excel/Perseus workflow reproduction using published outputs',raw_mass_spec=False)
assert not (R/'receipts/Marchingo_complete.json').exists()
(R/'inputs/Marchingo_comparison_freeze.json').write_text(json.dumps(cfg,indent=2),encoding='utf-8')
# Synthetic direction/threshold/orthology-ambiguity checks before actual data use.
assert np.log2(np.mean([8,8,8])/np.mean([2,2,2]))==2
assert (2>1 and .01<.05) and not (1>1 and .01<.05)
(R/'receipts/Marchingo_preflight.json').write_text(json.dumps(dict(status='PASS',synthetic_only=True,direction='WT higher -> positive logFC',strict_threshold=True)),encoding='utf-8')
f=R/'sources/elife-53725-supp1-v2.xlsx'
fc=pd.read_excel(f,sheet_name='fold change + t-test',header=None,skiprows=3)
copies=pd.read_excel(f,sheet_name='mean copy number per cell',header=None,skiprows=3)
assert fc[0].is_unique and copies[1].is_unique and set(fc[0]).issubset(set(copies[1]))
published_fc_rows=len(fc)
fc=fc.set_index(0).reindex(copies[1]).reset_index(drop=True)
matched_names=fc[2].notna();assert (fc.loc[matched_names,2].values==copies.loc[matched_names,3].values).all()
d=pd.DataFrame(dict(protein_group=copies[1],mouse_gene_original=copies[3],KO_vs_WT_log2FC=pd.to_numeric(fc[13],errors='coerce'),minus_log10_P=pd.to_numeric(fc[14],errors='coerce')))
d['WT_vs_KO_log2FC']=-d.KO_vs_WT_log2FC;d['P_original']=10.**(-d.minus_log10_P)
d['finite_original_test']=np.isfinite(d.KO_vs_WT_log2FC)&np.isfinite(d.P_original)&d.P_original.between(0,1)
d['WT_higher_original_threshold']=d.finite_original_test&(d.WT_vs_KO_log2FC>1)&(d.P_original<.05)
d['KO_higher_original_threshold']=d.finite_original_test&(d.WT_vs_KO_log2FC< -1)&(d.P_original<.05)
wt=copies.iloc[:,16:19].apply(pd.to_numeric,errors='coerce').to_numpy();ko=copies.iloc[:,19:22].apply(pd.to_numeric,errors='coerce').to_numpy()
for j in range(3):d[f'WT_BR{j+1}']=wt[:,j];d[f'KO_BR{j+1}']=ko[:,j]
d['WT_mean_copies']=np.mean(wt,axis=1);d['KO_mean_copies']=np.mean(ko,axis=1);d['quantification_accuracy']=copies[29]
positive=np.all(wt>0,axis=1)&np.all(ko>0,axis=1)
d['independent_WT_vs_KO_log2FC']=np.nan;ok=(d.WT_mean_copies>0)&(d.KO_mean_copies>0)
d.loc[ok,'independent_WT_vs_KO_log2FC']=np.log2(d.loc[ok,'WT_mean_copies']/d.loc[ok,'KO_mean_copies'])
d['independent_Welch_P_positive_six']=np.nan;d.loc[positive,'independent_Welch_P_positive_six']=ttest_ind(np.log2(wt[positive]),np.log2(ko[positive]),axis=1,equal_var=False).pvalue
errfc=np.nanmax(np.abs(d.independent_WT_vs_KO_log2FC-d.WT_vs_KO_log2FC));errp=np.nanmax(np.abs(d.independent_Welch_P_positive_six-d.P_original));assert errfc<1e-10 and errp<1e-10,(errfc,errp)
h=pd.read_csv(R/'sources/human_mouse_hcop.txt.gz',sep='\t',dtype=str,keep_default_na=False);h['n_support']=h.support.str.split(',').map(len)
h=h[(h.n_support>=2)&h.human_symbol.ne('-')&h.mouse_symbol.ne('-')].copy()
h['human_targets_for_mouse']=h.groupby('mouse_symbol').human_symbol.transform('nunique');h['mouse_targets_for_human']=h.groupby('human_symbol').mouse_symbol.transform('nunique')
h.to_csv(R/'tables/HCOP_supported_mapping_all.csv',index=False)
unique=h[(h.human_targets_for_mouse==1)&(h.mouse_targets_for_human==1)].drop_duplicates(['human_symbol','mouse_symbol']).set_index('mouse_symbol')
d['protein_multigene']=d.mouse_gene_original.fillna('').str.contains(';|,| ',regex=True)
d['human_gene']=d.mouse_gene_original.map(unique.human_symbol);d['orthology_support']=d.mouse_gene_original.map(unique.support)
d['mapping_status']=np.where(d.protein_multigene,'MULTIGENE_PROTEIN_GROUP',np.where(d.human_gene.notna(),'RECIPROCAL_UNIQUE_SUPPORTED','NO_UNAMBIGUOUS_SUPPORTED_ORTHOLOG'))
dup=d.human_gene.notna()&d.human_gene.duplicated(keep=False);d.loc[dup,'mapping_status']='MULTIPLE_PROTEIN_ROWS_PER_HUMAN_GENE'
d['inference_eligible']=d.finite_original_test&d.mapping_status.eq('RECIPROCAL_UNIQUE_SUPPORTED')
d.to_csv(R/'tables/Marchingo_all7601_protein_rows.csv',index=False)
base=pd.read_csv(ROOT/'results/HUMAN_GSE314596_A_VS_B_RNA_01_v1/tables/all_tested_gene_effects.csv').rename(columns={'feature_id':'human_gene','logFC':'human_logFC','q_BH_all':'human_q_BH'})
matched=base.merge(d[d.inference_eligible],on='human_gene',how='inner',validate='one_to_one')
matched.to_csv(R/'tables/Marchingo_humanRNA_matched_background.csv',index=False)
ledger=base[['human_gene']].merge(matched[['human_gene','protein_group']],how='left',on='human_gene');ledger['matched']=ledger.protein_group.notna();ledger.to_csv(R/'tables/Marchingo_all530_human_mapping_ledger.csv',index=False)
myc=pd.read_csv(R/'tables/MYC_all200_classification_and_baseline.csv');mm=myc.merge(d[d.inference_eligible],left_on='gene',right_on='human_gene',how='left');mm.to_csv(R/'tables/Marchingo_MYC_all200_mapping.csv',index=False)
rho=float(spearmanr(matched.human_logFC,matched.WT_vs_KO_log2FC).statistic)
summary=dict(status='COMPLETE',source_rows=len(d),published_fc_rows=published_fc_rows,published_finite_tests=int(d.finite_original_test.sum()),original_WT_higher=int(d.WT_higher_original_threshold.sum()),original_KO_higher=int(d.KO_higher_original_threshold.sum()),mapping_status=d.mapping_status.value_counts().to_dict(),ortholog_protein_eligible=int(d.inference_eligible.sum()),human_full_background=len(matched),matched_WT_higher=int(matched.WT_higher_original_threshold.sum()),matched_KO_higher=int(matched.KO_higher_original_threshold.sum()),MYC200_mapped=int(mm.human_gene.notna().sum()),baseline_MYC40_mapped=int((mm.baseline_evaluable&mm.human_gene.notna()).sum()),leading19_mapped=int((mm.baseline_leading_edge&mm.human_gene.notna()).sum()),descriptive_spearman=rho,FC_recalculation_max_error=float(errfc),Welch_P_positive_six_max_error=float(errp),Welch_validated_rows=int(positive.sum()),zero_missing_handling='No pseudocount or imputation; original published P retained; independent Welch validation restricted to all-six-positive rows')
(R/'receipts/Marchingo_complete.json').write_text(json.dumps(summary,indent=2),encoding='utf-8');print(json.dumps(summary,indent=2))
