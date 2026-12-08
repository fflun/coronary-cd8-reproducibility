"""Create an evidence-only CD8 entry review and explicit candidate manifests."""
from pathlib import Path
import hashlib
import json
import platform
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / 'results/LUO_GSE155512_ENTRY_AUDIT_v1/run01'
PARENT = ROOT / 'results/LUO_GSE155512_AUTHOR_v1/run01/exports'
TABLES = ROOT / 'results/tables/LUO_GSE155512_ENTRY_AUDIT_v1'
TABLES.mkdir(parents=True, exist_ok=True)
assert not (RUN / 'audit_done.json').exists(), 'Reuse a completed audit'

T_GENES = ['CD3D','CD3E','CD3G','TRAC']
CD8_GENES = ['CD8A','CD8B']
GD_GENES = ['TRDC','TRGC1','TRGC2']
MODULES = {
    'B_core': ['CD79A','CD79B','BANK1'],
    'myeloid_core': ['LYZ','CSF1R','S100A8','S100A9'],
    'endothelial': ['PECAM1','VWF','CLDN5'],
    'SMC': ['ACTA2','MYH11','TAGLN'],
    'matrix': ['COL1A1','DCN','LUM'],
    'mast': ['TPSAB1','CPA3','KIT','MS4A2'],
}

def calculate(frame):
    review = pd.DataFrame(index=frame.index)
    review['T_hits'] = frame[T_GENES].gt(0).sum(axis=1)
    review['T_UMI'] = frame[T_GENES].sum(axis=1, min_count=1)
    review['CD8_hits'] = frame[CD8_GENES].gt(0).sum(axis=1)
    review['CD8_UMI'] = frame[CD8_GENES].sum(axis=1, min_count=1)
    review['CD8B_available'] = frame.CD8B.notna()
    review['both_CD8_available'] = frame[CD8_GENES].notna().all(axis=1)
    review['CD4_RNA_detected'] = frame.CD4.gt(0)
    review['GD_hits'] = frame[GD_GENES].gt(0).sum(axis=1)
    review['GD_available_genes'] = frame[GD_GENES].notna().sum(axis=1)
    review['GD_multigene'] = review.GD_hits.ge(2)
    review['MAIT_related_coexpression'] = frame.KLRB1.gt(0) & frame.ZBTB16.gt(0)
    for module, genes in MODULES.items():
        review[module + '_hits'] = frame[genes].gt(0).sum(axis=1)
        review[module + '_UMI'] = frame[genes].sum(axis=1, min_count=1)
        review[module + '_flag'] = review[module + '_hits'].ge(2) & review[module + '_UMI'].ge(3)
    flags = [module + '_flag' for module in MODULES]
    review['competing_core_flag'] = review[flags].any(axis=1)
    nk_hits = frame[['KLRD1','GNLY','FCER1G']].gt(0).sum(axis=1)
    review['NK_like_T_weak'] = frame.NKG7.gt(0) & nk_hits.ge(2) & review.T_hits.le(1) & ~frame.CD8B.gt(0)
    review['direct_T_CD8_support'] = review.T_hits.ge(2) & review.CD8_hits.ge(1)
    clean_observed = ~review.CD4_RNA_detected & review.GD_hits.eq(0) & ~review.competing_core_flag & ~review.MAIT_related_coexpression
    review['A_core_candidate'] = review.T_hits.ge(2) & review.CD8_hits.eq(2) & clean_observed
    review['B_extended_candidate'] = review.A_core_candidate | (review.T_hits.ge(3) & review.CD8_hits.ge(1) & clean_observed)
    review['category'] = '待定_T或CD8证据不足'
    review.loc[review.NK_like_T_weak, 'category'] = '主入口不优先_NK样且T证据弱'
    review.loc[review.CD4_RNA_detected, 'category'] = '待定_CD4伴随信号'
    review.loc[review.CD4_RNA_detected & review.CD8_hits.ge(1), 'category'] = '待定_CD4及CD8共同检出'
    review.loc[review.GD_hits.eq(1), 'category'] = '待定_单γδ相关基因'
    review.loc[review.GD_multigene, 'category'] = '常规CD8主入口不优先_多γδ证据'
    review.loc[review.MAIT_related_coexpression, 'category'] = '待定_MAIT相关共表达'
    review.loc[review.competing_core_flag, 'category'] = '待定_异谱系核心共表达'
    review.loc[review.B_extended_candidate & ~review.A_core_candidate, 'category'] = '扩展候选_单CD8加多T证据'
    review.loc[review.A_core_candidate, 'category'] = '核心候选_T及双CD8证据'
    review['action'] = 'EVIDENCE_PREVIEW_ONLY'
    return review

# Explicit missingness and precedence regression fixtures, without real data.
genes = list(dict.fromkeys(T_GENES + CD8_GENES + GD_GENES + ['CD4','KLRB1','ZBTB16','NKG7','KLRD1','GNLY','FCER1G'] + [g for group in MODULES.values() for g in group]))
fixture = pd.DataFrame(0.0,index=['dual','missingB','gamma','NK','CD4','CD4_CD8','foreign'],columns=genes)
fixture.loc[['dual','missingB','gamma','CD4','CD4_CD8','foreign'],T_GENES] = 1
fixture.loc[['dual','gamma','CD4_CD8','foreign'],CD8_GENES] = 1
fixture.loc['missingB','CD8A'] = 2
fixture.loc['missingB','CD8B'] = np.nan
fixture.loc['gamma',['TRDC','TRGC2']] = 1
fixture.loc['NK',['NKG7','KLRD1','GNLY']] = 2
fixture.loc[['CD4','CD4_CD8'],'CD4'] = 1
fixture.loc['foreign',['CD79A','CD79B']] = 2
trial = calculate(fixture)
assert trial.loc['dual','A_core_candidate']
assert trial.loc['missingB','B_extended_candidate'] and not trial.loc['missingB','A_core_candidate']
assert trial.loc['gamma','GD_multigene'] and not trial.loc['gamma','B_extended_candidate']
assert trial.loc['NK','NK_like_T_weak'] and not trial.loc['NK','direct_T_CD8_support']
assert trial.loc['foreign','competing_core_flag']
(RUN/'local_preflight.json').write_text(json.dumps(dict(status='PASS',synthetic_only=True,python=platform.python_version(),pandas=pd.__version__,missing_and_precedence_verified=True),indent=2))

inputs = [RUN/'expanded_marker_counts.csv.gz',RUN/'marker_availability.json',PARENT/'metadata.csv',PARENT/'marker_counts.csv.gz',PARENT/'embedding.csv',PARENT/'done.json',ROOT/'scripts/atlas/06_cd8_gate.R',ROOT/'scripts/audit/freeze_cd8_entry_reviewed_v1.R']
def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
before = {str(path.relative_to(ROOT)): sha(path) for path in inputs}
counts = pd.read_csv(RUN/'expanded_marker_counts.csv.gz').set_index('barcode',verify_integrity=True)
embedding = pd.read_csv(PARENT/'embedding.csv').set_index('barcode',verify_integrity=True)
md = pd.read_csv(PARENT/'metadata.csv',dtype={'orig.ident':str}).set_index('barcode',verify_integrity=True).loc[counts.index]
md['sample'] = md['orig.ident'].str.zfill(3)
old = pd.read_csv(PARENT/'marker_counts.csv.gz').set_index('barcode',verify_integrity=True).loc[counts.index]
assert len(counts) == 727 and (embedding.loc[counts.index,'cluster']==6).all()
common = counts.columns.intersection(old.columns)
mask = counts[common].notna()
assert np.array_equal(counts[common].where(mask,0).to_numpy(),old[common].where(mask,0).to_numpy())
availability = pd.read_json(RUN/'marker_availability.json')
availability['sample'] = availability['sample'].astype(str).str.zfill(3)
for row in availability.itertuples():
    selected = md['sample'].eq(row.sample)
    assert counts.loc[selected,row.gene].isna().all() if not row.available else counts.loc[selected,row.gene].notna().all()
review = calculate(counts)
review['sample'] = md['sample']
review['nCount_RNA'] = md.nCount_RNA
review['nFeature_RNA'] = md.nFeature_RNA
review['percent_mito'] = md.percent_mito
review['C8B_input_missing'] = counts.CD8B.isna()
review['CCR7_input_missing'] = counts.CCR7.isna()
review['MAIT_resolving_genes_missing'] = counts[['TRAV1-2','SLC4A10','IL23R']].isna().all(axis=1)
review['FOXP3_input_missing'] = counts.FOXP3.isna()
review['competing_modules'] = review.apply(lambda row: ','.join(module for module in MODULES if row[module+'_flag']),axis=1)
review['supported_T_markers'] = counts[T_GENES].apply(lambda row: ','.join(row.index[row.gt(0)]),axis=1)
review['observed_CD8_markers'] = counts[CD8_GENES].apply(lambda row: ','.join(row.index[row.gt(0)]),axis=1)
review['observed_GD_markers'] = counts[GD_GENES].apply(lambda row: ','.join(row.index[row.gt(0)]),axis=1)
for gene in counts:
    review['UMI_'+gene] = counts[gene]
assert (review.A_core_candidate <= review.B_extended_candidate).all()
review.to_csv(TABLES/'all727_cell_evidence_PREVIEW.csv.gz')
for name, selected in [('A_core',review.A_core_candidate),('B_extended',review.B_extended_candidate),('B_minus_A',review.B_extended_candidate & ~review.A_core_candidate)]:
    review.loc[selected].to_csv(TABLES/(name+'_candidate_PREVIEW_ONLY.csv'),encoding='utf-8-sig')
pd.crosstab(review['sample'],review.category).to_csv(TABLES/'sample_category_flow.csv')
flow = review.groupby('sample').agg(TNK_cells=('sample','size'),T_hits_ge2=('T_hits',lambda values:int(values.ge(2).sum())),T_CD8_supported=('direct_T_CD8_support','sum'),CD4_detected=('CD4_RNA_detected','sum'),GD_any=('GD_hits',lambda values:int(values.gt(0).sum())),GD_multigene=('GD_multigene','sum'),NK_like_T_weak=('NK_like_T_weak','sum'),competing_core=('competing_core_flag','sum'),A_core=('A_core_candidate','sum'),B_extended=('B_extended_candidate','sum'))
flow.to_csv(TABLES/'sample_entry_evidence_summary.csv')
availability.to_csv(TABLES/'source_marker_availability.csv',index=False)
flags = ['CD4_RNA_detected','GD_multigene','MAIT_related_coexpression','competing_core_flag','NK_like_T_weak']
pd.DataFrame([{**dict(zip(flags,combination)), 'cells':int(len(group))} for combination,group in review.groupby(flags)]).to_csv(TABLES/'overlapping_conflicts.csv',index=False)
marker_rows = []
for (sample,category), group in review.groupby(['sample','category']):
    for gene in counts:
        values = counts.loc[group.index,gene]
        marker_rows.append(dict(sample=sample,category=category,cells=len(group),gene=gene,available=values.notna().any(),detected_cells=int(values.gt(0).sum()),detected_fraction=float(values.gt(0).mean()) if values.notna().all() else np.nan,total_UMI=float(values.sum()) if values.notna().any() else np.nan))
pd.DataFrame(marker_rows).to_csv(TABLES/'marker_support_by_sample_category.csv',index=False)
rules = dict(status='UNAPPROVED_CANDIDATE_PROPOSAL',unit='observed RNA UMI; no protein or TCR confirmation',T_core=T_GENES,T_strong_ge=2,T_singleCD8_support_ge=3,A='T_hits>=2 and both CD8A/B detected; no observed CD4, gamma, MAIT coexpression or competing core flag',B='A plus one CD8 detected with T_hits>=3 under same observed-conflict screen',GD='2+ of TRDC/TRGC1/TRGC2 is multigene flag; single-gene signals retained as separate pending category',NK='NKG7 plus 2+ of KLRD1/GNLY/FCER1G; T_hits<=1 and CD8B not detected; evidence flag only',competing_core='2+ genes and summed UMI>=3 in each listed module; not a doublet algorithm',competing_modules=MODULES,MAIT='KLRB1+ZBTB16 is a review flag; TRAV1-2/SLC4A10/IL23R missing prevents resolution',CD4='any observed CD4 is a pending signal, not proof of CD4 identity',TCF7_used_for_entry=False,author_human_thresholds_known=False,missing_policy='NA retained; RPE004 CD8B and gamma panel unavailable; B candidates there remain coverage-limited',limits=['A/B are conservative sensitivity candidates, not a complete or author-exact classifier','CD4 or gamma zero conditions may omit true CD8 cells','single gamma transcript and foreign RNA can reflect noise or ambient RNA','MAIT and doublets cannot be ruled out with available material'])
(RUN/'candidate_rules_PROPOSAL.json').write_text(json.dumps(rules,ensure_ascii=False,indent=2),encoding='utf-8')
assert before == {str(path.relative_to(ROOT)):sha(path) for path in inputs}
(RUN/'input_manifest.json').write_text(json.dumps(before,ensure_ascii=False,indent=2),encoding='utf-8')
result = dict(status='EVIDENCE_AUDIT_COMPLETE',cells=727,T_hits_ge2=int(review.T_hits.ge(2).sum()),T_CD8_support=int(review.direct_T_CD8_support.sum()),CD8_dual_observed=int(review.CD8_hits.eq(2).sum()),CD8_single_observed=int(review.CD8_hits.eq(1).sum()),CD8_no_observed=int(review.CD8_hits.eq(0).sum()),CD4_detected=int(review.CD4_RNA_detected.sum()),gamma_any=int(review.GD_hits.gt(0).sum()),gamma_multigene=int(review.GD_multigene.sum()),NK_like_T_weak=int(review.NK_like_T_weak.sum()),MAIT_coexpression=int(review.MAIT_related_coexpression.sum()),competing_core=int(review.competing_core_flag.sum()),A_core=int(review.A_core_candidate.sum()),B_extended=int(review.B_extended_candidate.sum()),B_minus_A=int((review.B_extended_candidate & ~review.A_core_candidate).sum()),categories=review.category.value_counts().to_dict(),shared_count_values_verified=int(mask.sum().sum()),inputs_unchanged=True,new_fit=False,formal_entry_changed=False)
(RUN/'audit_done.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(result,ensure_ascii=False,indent=2))
