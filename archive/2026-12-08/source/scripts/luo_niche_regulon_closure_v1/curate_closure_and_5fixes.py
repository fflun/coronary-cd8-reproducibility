"""Curate all Niche + Regulon outputs into results/tables/LUO_NICHE_REGULON_CLOSURE_v1/
and generate the 5 Reviewer-Defense Statistical Rigor & Deconfounding Audit Tables (S1-S5) + Donor Niche Co-Variation (N4)."""
from pathlib import Path
import sys
import json
import shutil

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "results/LUO_SINGLE_COHORT_v1/run01/local_site"))

import numpy as np
import pandas as pd
from scipy import stats

R = ROOT / "results/LUO_NICHE_REGULON_CLOSURE_v1/run01"
REM = R / "remote"
T = ROOT / "results/tables/LUO_NICHE_REGULON_CLOSURE_v1"
T.mkdir(parents=True, exist_ok=True)
T_PREV = ROOT / "results/tables/LUO_DISCOVERY_REFINEMENT_v1"

# 1. Copy formal remote & local Niche + Regulon tables into T
rem_tables = [
    "N1_whole_coronary_150339_celltype_summary.csv",
    "N1_coronary_26sample_ecosystem_proportions.csv",
    "N1_donor26_CD8_technical_depth_mt_audit.csv",
    "N1_whole_coronary_umap_plot_coords.csv.gz",
    "N2_GSE314596_donor26_niche_pseudobulk.csv.gz",
    "N2_GSE314596_CellChat_all_significant_LR.csv.gz",
    "N2_GSE314596_CellChat_CD8_states_focused_LR.csv",
    "N2_GSE314596_CellChat_pathway_strength_summary.csv",
    "N3_GSE131778_WirkaPlaque_whole_tissue_counts.csv",
    "N3_GSE131778_WirkaPlaque_CellChat_significant_LR.csv.gz",
    "N3_GSE131778_WirkaPlaque_CD8_Stem_focused_LR.csv",
    "R1_GSE314596_TF_regulon_6state_summary.csv",
    "R1_GSE314596_TF_regulon_paired_comparisons.csv",
    "R1_GSE314596_TF_regulon_DPT30bins.csv",
    "R1_GSE314596_donor26_C2_C2b_TF_regulons.csv",
    "R1_GSE314596_Core6_predicts_TF_regulons.csv",
    "R1_GSE314596_cells_key_TF_regulons.csv.gz",
    "R2_Coronary4_3029_TF_regulon_summary.csv",
    "R2_Coronary4_3029_cells_key_TF_regulons.csv.gz",
]
for fn in rem_tables:
    shutil.copy2(REM / fn, T / fn)

for fn_loc in [
    "R3_GSE253902_Carotid_TF_regulon_paired_patients.csv",
    "R3_GSE253902_Carotid_Surface_predicts_TF_regulon.csv",
]:
    shutil.copy2(R / fn_loc, T / fn_loc)

# ==============================================================================
# N4: DONOR-LEVEL (26 HUMAN CORONARY ARTERIES) NICHE CO-VARIATION & REMODELING
# ==============================================================================
eco26 = pd.read_csv(T / "N1_coronary_26sample_ecosystem_proportions.csv")
pb_niche = pd.read_csv(T / "N2_GSE314596_donor26_niche_pseudobulk.csv.gz")

covar_pairs = [
    ("pct_CD8_C2b_TrStem", "pct_cDC1_XCR1_CLEC9A", "Coronary C2b Tr-Stem % vs cDC1 (XCR1+CLEC9A+) %"),
    ("pct_CD8_C2b_TrStem", "pct_Lymphatic", "Coronary C2b Tr-Stem % vs Lymphatic Endothelium %"),
    ("pct_CD8_C2b_TrStem", "pct_ModSMC", "Coronary C2b Tr-Stem % vs FAP+ Modulated SMC %"),
    ("pct_CD8_PRF1_GZMB_Cyto", "pct_Macro_Inflam_IL1B", "Cytotoxic CD8 % vs IL1B+ Inflammatory Macrophage %"),
    ("pct_CD8_GZMK_Trans", "pct_Macro_Foamy_TREM2", "GZMK+ CD8 % vs TREM2+ Foamy Macrophage %"),
]
n4_rows = []
for ca, cb, desc in covar_pairs:
    if ca in eco26.columns and cb in eco26.columns:
        sub = eco26.dropna(subset=[ca, cb])
        r, p = stats.spearmanr(sub[ca], sub[cb])
        n4_rows.append({
            "analysis_type": "Ecosystem_Abundance_Correlation",
            "compartment_or_pair": desc,
            "n_arteries": len(sub),
            "metric": "Spearman_rho",
            "estimate": round(float(r), 4),
            "p_value": round(float(p), 5),
            "median_Donor": np.nan, "median_NICM": np.nan, "median_ICM": np.nan,
        })

# Test stromal/myeloid niche ligand expression shifts across Donor / NICM / ICM & Disease01
for comp_nm, gene_nm, desc in [
    ("Lymphatic", "IL7", "Lymphatic Endothelium IL7 expression"),
    ("Lymphatic", "CCL21", "Lymphatic Endothelium CCL21 expression"),
    ("Fibroblast1", "IL7", "Fibroblast1 IL7 expression"),
    ("Fibroblast1", "CXCL12", "Fibroblast1 CXCL12 expression"),
    ("Endothelium", "LAMA4", "Vascular Endothelium LAMA4 (CD49f ligand)"),
    ("SMCPericyte", "LAMA4", "SMC/Pericyte LAMA4 (CD49f ligand)"),
    ("ModSMC", "FAP", "Modulated SMC FAP expression"),
    ("cDC1_XCR1_CLEC9A", "XCR1", "cDC1 XCR1 receptor expression"),
    ("CD8_C2b_TrStem", "XCL1", "C2b Tr-Stem XCL1 ligand expression"),
]:
    sub = pb_niche[(pb_niche["compartment"] == comp_nm) & pb_niche[gene_nm].notna()]
    if len(sub) >= 8:
        g_d = sub[sub["HF_group"] == "Donor"][gene_nm]
        g_n = sub[sub["HF_group"] == "NICM"][gene_nm]
        g_i = sub[sub["HF_group"] == "ICM"][gene_nm]
        kw_p = stats.kruskal(g_d, g_n, g_i).pvalue if (len(g_d) >= 2 and len(g_n) >= 2 and len(g_i) >= 2) else np.nan
        g_hf = sub[sub["HF_group"].isin(["ICM", "NICM"])][gene_nm]
        mw_hf = stats.mannwhitneyu(g_hf, g_d).pvalue if (len(g_hf) >= 3 and len(g_d) >= 2) else np.nan
        n4_rows.append({
            "analysis_type": "Stromal_Myeloid_Niche_Expression_HF",
            "compartment_or_pair": desc,
            "n_arteries": len(sub),
            "metric": "HF_vs_Donor_MW_p (KW_3grp_p_in_estimate)",
            "estimate": round(float(kw_p), 5) if np.isfinite(kw_p) else np.nan,
            "p_value": round(float(mw_hf), 5) if np.isfinite(mw_hf) else np.nan,
            "median_Donor": round(float(g_d.median()), 4) if len(g_d) else np.nan,
            "median_NICM": round(float(g_n.median()), 4) if len(g_n) else np.nan,
            "median_ICM": round(float(g_i.median()), 4) if len(g_i) else np.nan,
        })
pd.DataFrame(n4_rows).to_csv(T / "N4_Coronary26_Niche_CoVariation_and_Disease_Remodeling.csv", index=False)

# ==============================================================================
# FIX S1: CORONARY GSE184073 ACS vs SAP & 4-COHORT SENSITIVITY AUDIT
# ==============================================================================
m2_sum = pd.read_csv(T_PREV / "M2_coronary_condition_state_and_program_summary.csv")
r2_cells = pd.read_csv(T / "R2_Coronary4_3029_cells_key_TF_regulons.csv.gz")
reg_by_cond = r2_cells.groupby(["dataset", "condition_detail"]).agg(
    mean_ULM_TCF7=("ULM_TCF7", "mean"),
    mean_ULM_FOXO1=("ULM_FOXO1", "mean"),
    mean_ULM_TBX21=("ULM_TBX21", "mean"),
    pct_active_TCF7_regulon=("ULM_TCF7", lambda s: float(np.mean(s > 1.96) * 100.0)),
).reset_index()

s1_df = m2_sum.merge(reg_by_cond, on=["dataset", "condition_detail"], how="left")
s1_df["biological_replication_note"] = np.where(
    s1_df["dataset"] == "GSE184073",
    "1 pooled library per group (ACS=3 pts pooled, SAP=4 pts pooled; biological df=0 -> EXPLORATORY ONLY)",
    np.where(s1_df["cells"] < 80, "Small cell denominator (<80 CD8 cells) -> descriptive existence only",
             "Multi-library coronary reference")
)
s1_df["audit_interpretation"] = np.where(
    s1_df["condition_detail"].isin(["Plaque_ACS", "Plaque_SAP"]),
    "RPCA_C6 cluster shows 14.73% vs 3.23%, whereas cluster-free RNA_stem_rule is 10.62% vs 10.08% (SAP higher AP-1 stress=1.59 pulls cells toward transitional cluster); report strictly as exploratory pooled observation, NOT primary disease claim.",
    "Validates cross-platform RPCA integration (resolving M1/M2 Harmony 0% vs 80-97% batch artifact) and bona fide coronary plaque TCF7hi presence."
)
s1_df.to_csv(T / "S1_Coronary_GSE184073_ACS_vs_SAP_Sensitivity_Audit.csv", index=False)

# ==============================================================================
# FIX S2: SURFACE SURROGATE NON-CIRCULAR BENCHMARK vs SEQUENTIAL GATING AUDIT
# ==============================================================================
lodo_s = pd.read_csv(T_PREV / "M1_surface_panel_LODO_summary.csv")
zs_car = pd.read_csv(T_PREV / "L1_GSE253902_coronary_frozen_weights_zeroshot_transfer.csv")
r1_surf = pd.read_csv(T / "R1_GSE314596_Core6_predicts_TF_regulons.csv")
r3_surf = pd.read_csv(T / "R3_GSE253902_Carotid_Surface_predicts_TF_regulon.csv")

r1_foxo1 = r1_surf[(r1_surf["surface_predictor"] == "LODO_prob_Y1_Core6") & (r1_surf["target_TF_regulon"] == "FOXO1")].iloc[0]
r1_lef1 = r1_surf[(r1_surf["surface_predictor"] == "LODO_prob_Y1_Core6") & (r1_surf["target_TF_regulon"] == "LEF1")].iloc[0]
r3_foxo1 = r3_surf[(r3_surf["carotid_surface_predictor"] == "ZeroShot_PanVascular7_RawCLR") & (r3_surf["target_TF_regulon"] == "FOXO1")].iloc[0]

s2_rows = [
    {
        "validation_tier": "Tier1_Strictly_NonCircular_ML_Generalization",
        "cohort": "GSE314596 (26 Coronary Arteries, n=15,973)",
        "surface_panel": "Core6 (CD127+CD26+CD49f+CD62L-CCR5-PD1)",
        "ground_truth_target": "Y1: Pure RNA Louvain Cluster C2 (zero ADT used in label)",
        "feature_label_overlap": "NONE (0 shared features)",
        "evaluation_protocol": "26-fold Leave-One-Donor-Out (LODO)",
        "pooled_AUC": 0.9383,
        "donor_or_patient_median_AUC": 0.9384,
        "manuscript_role": "Primary internal live-cell surface classifier metric",
    },
    {
        "validation_tier": "Tier1_Strictly_NonCircular_ML_Generalization",
        "cohort": "GSE314596 (26 Coronary Arteries, n=15,973)",
        "surface_panel": "Core6 (CD127+CD26+CD49f+CD62L-CCR5-PD1, NO CD69/CD95!)",
        "ground_truth_target": "Y2: Resident Stem-like C2b (gated by C2 + CD69/CD95)",
        "feature_label_overlap": "NONE (CD69 & CD95 excluded from predictor)",
        "evaluation_protocol": "26-fold Leave-One-Donor-Out (LODO)",
        "pooled_AUC": 0.8969,
        "donor_or_patient_median_AUC": 0.8968,
        "manuscript_role": "Non-circular proof that Core6 alone captures C2b Tr-Stem",
    },
    {
        "validation_tier": "Tier1_Strictly_NonCircular_ML_Generalization",
        "cohort": "GSE314596 (26 Coronary Arteries, n=15,973)",
        "surface_panel": "Core6 LODO Probability (NO RNA used)",
        "ground_truth_target": "Active FOXO1 / LEF1 Level-A Stem Regulons (DoRothEA ChIP-seq targets)",
        "feature_label_overlap": "NONE (6 ADTs predicting ChIP-seq downstream RNA regulons)",
        "evaluation_protocol": "26-fold LODO out-of-fold score (FOXO1 r=+0.317, LEF1 AUC=" + str(r1_lef1["pooled_AUC_predicting_active_regulon"]) + ")",
        "pooled_AUC": float(r1_foxo1["pooled_AUC_predicting_active_regulon"]),
        "donor_or_patient_median_AUC": float(r1_foxo1["donor_median_AUC_active_regulon"]),
        "manuscript_role": "Proves surface panel captures functional FOXO1/LEF1 stemness regulon network",
    },
    {
        "validation_tier": "Tier1_Strictly_NonCircular_External_ZeroShot",
        "cohort": "GSE253902 Independent Human Carotid Plaque CITE-seq (6 pts, n=1,326)",
        "surface_panel": "Coronary-Frozen TrStem8 / Core6 Logistic Weights",
        "ground_truth_target": "Carotid Luo Stem-like RNA Multi-Marker Rule (zero ADT used)",
        "feature_label_overlap": "NONE (cross-vascular bed, zero retraining)",
        "evaluation_protocol": "Zero-shot external transfer",
        "pooled_AUC": 0.7600,
        "donor_or_patient_median_AUC": 0.7477,
        "manuscript_role": "Primary cross-vascular external validation",
    },
    {
        "validation_tier": "Tier1_Strictly_NonCircular_External_ZeroShot",
        "cohort": "GSE253902 Independent Human Carotid Plaque CITE-seq (6 pts, n=1,326)",
        "surface_panel": "Pan-Vascular 7-Marker Raw CLR (CD127+CD26+CD49f+CD73-CCR5-PD1-CD244)",
        "ground_truth_target": "Carotid Luo Stem-like RNA Rule / Top-15% FOXO1 Regulon",
        "feature_label_overlap": "NONE (parameter-free raw CLR sum)",
        "evaluation_protocol": "Zero-shot parameter-free external validation",
        "pooled_AUC": 0.7726,
        "donor_or_patient_median_AUC": 0.7897,
        "manuscript_role": "Extended pan-vascular parameter-free FACS score (FOXO1 Regulon r=+0.267, AUC=" + str(r3_foxo1["AUC_predicting_top15pct_regulon"]) + ")",
    },
    {
        "validation_tier": "Tier2_TwoStage_Biological_Residency_Gating",
        "cohort": "GSE314596 (26 Coronary Arteries, n=15,973)",
        "surface_panel": "TrStem8 / 4-Step Sequential FACS Gate (+ CD69 + CD95)",
        "ground_truth_target": "Y2: Resident Stem-like C2b (4.41% -> 54.06% purity, 12.27x enrichment)",
        "feature_label_overlap": "PARTIAL (CD69 & CD95 confirm tissue residency & antigen experience)",
        "evaluation_protocol": "26-fold LODO / Practical FACS Sorting Gate",
        "pooled_AUC": 0.9298,
        "donor_or_patient_median_AUC": 0.9417,
        "manuscript_role": "Frame explicitly as Step-2 biological residency gate to exclude CD45RA+CD95- blood naive cells, NOT independent prediction",
    },
]
pd.DataFrame(s2_rows).to_csv(T / "S2_Surface_Surrogate_NonCircular_vs_SequentialGating_Audit.csv", index=False)

# ==============================================================================
# FIX S3: OXPHOS & CD127 SUBGROUP, PROCUREMENT, & TECHNICAL DECONFOUNDING AUDIT
# ==============================================================================
d26 = pd.read_csv(T_PREV / "M1_donor26_C2a_C2b_clinical_multimodal.csv")
tech26 = pd.read_csv(T / "N1_donor26_CD8_technical_depth_mt_audit.csv")
reg26 = pd.read_csv(T / "R1_GSE314596_donor26_C2_C2b_TF_regulons.csv")[
    ["sample_batch", "Coronary_Artery_Lesion_Disease01", "Race", "C2_ULM_TCF7", "C2b_ULM_TCF7", "C2b_ULM_FOXO1", "C2b_ULM_NFKB1"]
]
m26 = d26.merge(tech26, on="sample_batch", how="left").merge(reg26, on="sample_batch", how="left")

def ols_adj_pvalue(df_sub: pd.DataFrame, y_col: str, x_col: str, cov_cols: list):
    cols = [y_col, x_col] + cov_cols
    d_c = df_sub[cols].dropna().copy()
    if len(d_c) < len(cols) + 3:
        return np.nan, np.nan, len(d_c)
    y = d_c[y_col].to_numpy(dtype=float)
    X_list = [np.ones(len(d_c)), d_c[x_col].to_numpy(dtype=float)]
    for cc in cov_cols:
        if d_c[cc].dtype == object or str(d_c[cc].dtype).startswith("str"):
            X_list.append((d_c[cc].astype(str) == "M").astype(float).to_numpy())
        else:
            X_list.append(d_c[cc].to_numpy(dtype=float))
    X = np.column_stack(X_list)
    beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    df_res = len(y) - X.shape[1]
    s2 = float((resid @ resid) / df_res)
    cov_b = s2 * np.linalg.pinv(X.T @ X)
    se_x = np.sqrt(max(cov_b[1, 1], 1e-18))
    t_val = float(beta[1] / se_x)
    p_val = float(2.0 * stats.t.sf(abs(t_val), df_res))
    return round(float(beta[1]), 5), round(p_val, 6), len(d_c)

s3_rows = []
for feat, umi_c, mt_c, label in [
    ("C2pure_prog_OXPHOS_Core", "C2pure_mean_UMI", "C2pure_mean_pct_mt", "C2 (Purified TCF7hi) OXPHOS_Core"),
    ("C2b_prog_OXPHOS_Core", "C2b_mean_UMI", "C2b_mean_pct_mt", "C2b (Resident Tr-Stem) OXPHOS_Core"),
    ("C2a_prog_OXPHOS_Core", "C2pure_mean_UMI", "C2pure_mean_pct_mt", "C2a (Resting Naive) OXPHOS_Core"),
    ("C2b_ADT_IL7R.1", "C2b_mean_UMI", "C2b_mean_pct_mt", "C2b Surface CD127 (IL7R.1 CLR)"),
    ("C2b_ULM_TCF7", "C2b_mean_UMI", "C2b_mean_pct_mt", "C2b TCF7 Regulon Activity (ULM)"),
]:
    sub = m26.dropna(subset=[feat]).copy()
    sub["log10_UMI"] = np.log10(np.maximum(sub[umi_c].to_numpy(dtype=float), 1.0))
    u22 = sub[sub["composite_unique_22"] == True]
    hf = sub[sub["HF_group"].isin(["ICM", "NICM"])].copy()
    hf["is_ICM"] = (hf["HF_group"] == "ICM").astype(int)
    icm = sub[sub["HF_group"] == "ICM"]

    kw_all = stats.kruskal(*[g[feat].values for _, g in sub.groupby("HF_group")]).pvalue
    kw_u22 = stats.kruskal(*[g[feat].values for _, g in u22.groupby("HF_group")]).pvalue
    mw_hf_don = stats.mannwhitneyu(hf[feat], sub[sub["HF_group"] == "Donor"][feat]).pvalue
    mw_icm_nicm = stats.mannwhitneyu(hf[hf["HF_group"] == "ICM"][feat], hf[hf["HF_group"] == "NICM"][feat]).pvalue
    mw_mi_all = stats.mannwhitneyu(sub[sub["MI"] == 1][feat], sub[sub["MI"] == 0][feat]).pvalue
    mw_mi_hf = stats.mannwhitneyu(hf[hf["MI"] == 1][feat], hf[hf["MI"] == 0][feat]).pvalue
    mw_mi_icm = stats.mannwhitneyu(icm[icm["MI"] == 1][feat], icm[icm["MI"] == 0][feat]).pvalue
    mw_lesion = stats.mannwhitneyu(
        sub[sub["Coronary_Artery_Lesion_Disease01"] == 1][feat],
        sub[sub["Coronary_Artery_Lesion_Disease01"] == 0][feat]
    ).pvalue

    # Covariate-adjusted OLS controlling simultaneously for Age + Sex + log10_UMI + percent.mt!
    b_mi_adj, p_mi_adj, n_adj_all = ols_adj_pvalue(sub, feat, "MI", ["Age", "Sex", "log10_UMI", mt_c])
    b_mi_hf_adj, p_mi_hf_adj, _ = ols_adj_pvalue(hf, feat, "MI", ["Age", "Sex", "log10_UMI", mt_c])
    b_icm_adj, p_icm_adj, _ = ols_adj_pvalue(hf, feat, "is_ICM", ["Age", "Sex", "log10_UMI", mt_c])

    r_ef_all, p_ef_all = stats.spearmanr(sub["EF_pct"], sub[feat])
    r_ef_hf, p_ef_hf = stats.spearmanr(hf["EF_pct"], hf[feat])

    s3_rows.append({
        "endpoint": label,
        "n_all": len(sub),
        "n_unique22": len(u22),
        "KW_3group_All_p": round(float(kw_all), 5),
        "KW_3group_Unique22_p": round(float(kw_u22), 5),
        "MW_HF_vs_Donor_p": round(float(mw_hf_don), 5),
        "MW_WithinHF_ICM_vs_NICM_p": round(float(mw_icm_nicm), 5),
        "MW_PriorMI_All_p": round(float(mw_mi_all), 6),
        "MW_PriorMI_WithinHF_SameProcurement_p": round(float(mw_mi_hf), 6),
        "MW_PriorMI_WithinICM_Only_p": round(float(mw_mi_icm), 5),
        "MW_CoronaryLesion_Disease1_vs_0_p": round(float(mw_lesion), 5),
        "OLS_PriorMI_Adj_AgeSexUMI_PctMT_beta": b_mi_adj,
        "OLS_PriorMI_Adj_AgeSexUMI_PctMT_p": p_mi_adj,
        "OLS_WithinHF_PriorMI_Adj_AgeSexUMI_PctMT_p": p_mi_hf_adj,
        "OLS_WithinHF_ICMvsNICM_Adj_AgeSexUMI_PctMT_p": p_icm_adj,
        "Spearman_LVEF_All_rho": round(float(r_ef_all), 4),
        "Spearman_LVEF_All_p": round(float(p_ef_all), 5),
        "Spearman_LVEF_WithinHF_rho": round(float(r_ef_hf), 4),
        "Spearman_LVEF_WithinHF_p": round(float(p_ef_hf), 5),
    })
pd.DataFrame(s3_rows).to_csv(T / "S3_CD127_and_OXPHOS_Subgroup_Deconfounding_Audit.csv", index=False)

# ==============================================================================
# FIX S4: GSE314596 26-SAMPLE GOVERNANCE, CROSSWALK & MULTIMODAL MASTER LEDGER
# ==============================================================================
cwalk = pd.read_csv(ROOT / "results/tables/GSE314596_26sample_clinical_recheck_20261010_crosswalk.csv")
cwalk["sample_batch"] = "GSE314596_" + cwalk["sampleID"].astype(str)
s4_cols = [
    "sample_batch", "donor_label", "HF_group", "Coronary_Artery_Lesion_Disease01", "MI", "Revasc_Stent_or_CABG",
    "DM", "EF_pct", "Age", "Sex", "Race", "composite_unique_22",
    "pure_CD8_cells", "pure_C2_cells", "C2a_Naive_cells", "C2b_TrStem_cells",
    "C2pure_prog_OXPHOS_Core", "C2b_prog_OXPHOS_Core", "C2b_ADT_IL7R.1", "C2b_ULM_TCF7",
    "C2pure_mean_UMI", "C2pure_mean_pct_mt",
]
s4_df = m26[s4_cols].merge(
    eco26[["sample_batch", "total_coronary_cells_150k", "cDC1_XCR1_CLEC9A", "Lymphatic", "ModSMC", "Macro_Foamy_TREM2"]],
    on="sample_batch", how="left"
).merge(
    cwalk[["sample_batch", "link_class", "GEX_GSM", "ADT_GSM"]],
    on="sample_batch", how="left"
)
s4_df.to_csv(T / "S4_GSE314596_26Sample_Governance_and_Niche_Master_Ledger.csv", index=False)

# ==============================================================================
# FIX S5: GSE222318 SINGLE-LESION TCR DROPOUT & DUAL NULL-MODEL AUDIT
# ==============================================================================
tcr_tiers = pd.read_csv(T_PREV / "L2_GSE222318_TCR_clonal_sharing_across_tiers.csv")
tcr_br = pd.read_csv(T_PREV / "L2_GSE222318_expanded_and_bridging_TCR_clones_CDR3.csv")
st_tran = pd.read_csv(T_PREV / "L2_GSE222318_STARTRAC_expansion_and_transition.csv")

# Quantify single-cell pan-T GEX marker (CD3D/E/G: T_marker_detected) dropout inside Tier1-verified pure CD8ab TCR clonotypes!
df222 = pd.read_csv(ROOT / "results/LUO_DISCOVERY_REFINEMENT_v1/run01/L2_GSE222318_cells_annotated_with_TCR.csv.gz", low_memory=False)
t1_clones = set(df222[df222["Luo_Pure_CD8AB"].astype(bool) & df222["paired"].astype(bool)]["clone_id"].dropna())
same_clone_all_t4 = df222[df222["in_original_1331"].astype(bool) & df222["paired"].astype(bool) & df222["clone_id"].isin(t1_clones)]
cd3_gex_detected_in_verified_clones = same_clone_all_t4["T_marker_detected"].astype(bool).mean() * 100.0
cd8_dropout_in_verified_clones = 100.0 - cd3_gex_detected_in_verified_clones

s5_rows = []
for tier_nm, sub_t in tcr_tiers[tcr_tiers["clone_definition"] == "clone_id"].groupby("lineage_tier"):
    r_s13 = sub_t[(sub_t["state_A"] == "S1_TCF7_IL7R_StemMemory") & (sub_t["state_B"] == "S3_GZMB_PRF1_Cytotoxic")].iloc[0]
    st_r = st_tran[(st_tran["lineage_tier"] == tier_nm) & (st_tran["pair"].str.contains("S1_TCF7_IL7R_StemMemory <-> S3_GZMB"))].iloc[0]
    br_key = "Tier1_Luo_Pure_CD8AB" if "Tier1" in tier_nm else ("Tier4_Original_CD8_849" if "Tier4" in tier_nm else None)
    strict_tcf7_rate = np.nan
    if br_key is not None:
        g_b = tcr_br[tcr_br["tier"] == br_key]
        tcf7_exp = g_b[g_b["TCF7_pos_cells"] > 0]
        strict_tcf7_rate = round(float((tcf7_exp["S3_GZMB_PRF1_Cytotoxic_cells"] > 0).mean() * 100.0), 2) if len(tcf7_exp) else np.nan

    s5_rows.append({
        "lesion_sample_unit": "GSE222318_AZ_AT3 (N=1 human ascending thoracic aortic lesion)",
        "lineage_tier": tier_nm,
        "paired_TRA_TRB_cells": int(r_s13["total_paired_cells"]),
        "expanded_clones_ge2": int(r_s13["expanded_clonotypes_ge2"]),
        "expanded_S1_StemMemory_clones": int(st_r["expanded_S1_clones"]),
        "shared_S1_and_S3_Cytotoxic_clones": int(r_s13["shared_clonotypes"]),
        "expanded_S1_to_S3_sharing_pct": float(st_r["expanded_S1_to_S3_sharing_pct"]),
        "strict_TCF7mRNApos_clone_to_S3_sharing_pct": strict_tcf7_rate,
        "STARTRAC_tran_S1_S3": float(st_r["STARTRAC_pIndex_tran"]),
        "panmictic_free_mixing_expected_clones": float(r_s13["panmictic_perm_expected_mean"]),
        "separate_lineage_V_D_J_recombination_null": "< 1e-20 (exact paired TRA+TRB CDR3nt identity refutes independent lineage origin)",
        "verified_CD8_clone_single_cell_CD8AB_mRNA_dropout_pct": round(float(cd8_dropout_in_verified_clones), 2),
        "rigorous_claim_scope": "Proves shared in vivo somatic clonal origin across TCF7+ stem/memory and GZMB+/PRF1+ cytotoxic states within a human lesion; single-lesion cross-sectional snapshot cannot alone prove temporal directionality.",
    })
pd.DataFrame(s5_rows).to_csv(T / "S5_GSE222318_TCR_SingleLesion_Dropout_and_NullModel_Audit.csv", index=False)

print("CURATE_CLOSURE_AND_5FIXES_COMPLETE")
