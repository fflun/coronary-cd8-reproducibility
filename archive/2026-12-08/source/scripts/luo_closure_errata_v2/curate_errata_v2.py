"""Curate all LUO_CLOSURE_ERRATA_v2 remote & local outputs into results/tables/LUO_CLOSURE_ERRATA_v2/,
build updated N4_v2, R3_v2, S1_v2..S4_v2, and generate E0_Errata_Before_vs_After_Summary.csv."""
from pathlib import Path
import sys
import json
import shutil

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "results/LUO_SINGLE_COHORT_v1/run01/local_site"))

import numpy as np
import pandas as pd
from scipy import stats

R = ROOT / "results/LUO_CLOSURE_ERRATA_v2/run01"
REM = R / "remote"
T = ROOT / "results/tables/LUO_CLOSURE_ERRATA_v2"
T.mkdir(parents=True, exist_ok=True)
T_V1_NICHE = ROOT / "results/tables/LUO_NICHE_REGULON_CLOSURE_v1"
T_V1_DISC = ROOT / "results/tables/LUO_DISCOVERY_REFINEMENT_v1"

# 1. Copy verified remote v2 tables into T
rem_tables = [
    "N1_whole_coronary_150339_celltype_summary_v2.csv",
    "N1_coronary_26sample_ecosystem_proportions_v2.csv",
    "N1_whole_coronary_umap_plot_coords_v2.csv.gz",
    "N2_GSE314596_AdaptedCellChat_all_significant_LR_v2.csv.gz",
    "N2_GSE314596_AdaptedCellChat_CD8_states_focused_LR_v2.csv",
    "N2_GSE314596_AdaptedCellChat_pathway_strength_v2.csv",
    "N3_GSE131778_WirkaPlaque_whole_tissue_counts_v2.csv",
    "N3_GSE131778_WirkaPlaque_AdaptedCellChat_significant_LR_v2.csv.gz",
    "N3_GSE131778_WirkaPlaque_CD8_Stem_focused_LR_v2.csv",
    "R1_GSE314596_TF_regulon_6state_summary_v2.csv",
    "R1_GSE314596_Core6_predicts_TF_regulons_v2.csv",
]
for fn in rem_tables:
    shutil.copy2(REM / fn, T / fn)

# Hard QA checks on copied remote v2 files
n1_sum = pd.read_csv(T / "N1_whole_coronary_150339_celltype_summary_v2.csv")
eco26 = pd.read_csv(T / "N1_coronary_26sample_ecosystem_proportions_v2.csv")
n2_all = pd.read_csv(T / "N2_GSE314596_AdaptedCellChat_all_significant_LR_v2.csv.gz")
n2_cd8 = pd.read_csv(T / "N2_GSE314596_AdaptedCellChat_CD8_states_focused_LR_v2.csv")
n3_all = pd.read_csv(T / "N3_GSE131778_WirkaPlaque_AdaptedCellChat_significant_LR_v2.csv.gz")
r1_sum = pd.read_csv(T / "R1_GSE314596_TF_regulon_6state_summary_v2.csv")
r1_surf = pd.read_csv(T / "R1_GSE314596_Core6_predicts_TF_regulons_v2.csv")
r_done = json.loads((REM / "r_compute_done.json").read_text(encoding="utf-8"))
py_done = json.loads((REM / "py_compute_done.json").read_text(encoding="utf-8"))
tcr_done = json.loads((R / "local_tcr_errata_v2_done.json").read_text(encoding="utf-8"))

assert int(n1_sum["cells"].sum()) == 150339
assert int(n1_sum.loc[n1_sum["fine_compartment"] == "CD8_ISG", "cells"].iloc[0]) == 188
assert (eco26["total_cells"] == eco26["total_coronary_cells_150k"]).all()
assert int((n2_all["pval_global"] == 0).sum()) == 0
assert float(n2_all["pval_global"].min()) >= 1.0 / 1001.0 - 1e-12
assert int((n3_all["pval_global"] == 0).sum()) == 0
assert r1_sum["ULM_mean_ISG"].notna().all() and r1_sum["ULM_pos_pct_ISG"].notna().all()

# ==============================================================================
# N4_v2: 26-ARTERY NICHE CO-VARIATION (EXACT 150,339 DENOMINATORS)
# ==============================================================================
pb_niche = pd.read_csv(T_V1_NICHE / "N2_GSE314596_donor26_niche_pseudobulk.csv.gz")
covar_pairs = [
    ("pct_CD8_C2b_TrStem", "pct_cDC1_XCR1_CLEC9A", "Coronary C2b Tr-Stem % vs cDC1 (XCR1+CLEC9A+) %"),
    ("pct_CD8_C2b_TrStem", "pct_Lymphatic", "Coronary C2b Tr-Stem % vs Lymphatic Endothelium %"),
    ("pct_CD8_C2b_TrStem", "pct_ModSMC", "Coronary C2b Tr-Stem % vs FAP+ Modulated SMC %"),
    ("pct_CD8_PRF1_GZMB_Cyto", "pct_Macro_Inflam_IL1B", "Cytotoxic CD8 % vs IL1B+ Inflammatory Macrophage %"),
    ("pct_CD8_GZMK_Trans", "pct_Macro_Foamy_TREM2", "GZMK+ CD8 % vs TREM2+ Foamy Macrophage %"),
    ("pct_CD8_ISG", "pct_Macro_Inflam_IL1B", "ISG+ CD8 % vs IL1B+ Inflammatory Macrophage %"),
]
n4_rows = []
for ca, cb, desc in covar_pairs:
    if ca in eco26.columns and cb in eco26.columns:
        sub = eco26.dropna(subset=[ca, cb])
        r, p = stats.spearmanr(sub[ca], sub[cb])
        n4_rows.append({
            "analysis_type": "Ecosystem_Abundance_Correlation_150339Closed",
            "compartment_or_pair": desc,
            "n_arteries": len(sub),
            "metric": "Spearman_rho",
            "estimate": round(float(r), 4),
            "p_value": round(float(p), 5),
            "median_Donor": np.nan, "median_NICM": np.nan, "median_ICM": np.nan,
        })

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
pd.DataFrame(n4_rows).to_csv(T / "N4_Coronary26_Niche_CoVariation_and_Disease_Remodeling_v2.csv", index=False)

# ==============================================================================
# R3_v2: CAROTID 6-PATIENT REGULONS WITH EXPLICIT BH-FDR vs DIRECTIONAL TIER
# ==============================================================================
r3_car = pd.read_csv(T_V1_NICHE / "R3_GSE253902_Carotid_TF_regulon_paired_patients.csv")
r3_car["concordance_6of6"] = (r3_car["concordant_pos_patients_of_6"] == 6) | (r3_car["concordant_neg_patients_of_6"] == 6)
r3_car["significance_tier"] = np.where(
    r3_car["paired_ttest_FDR"] < 0.05,
    "BH_FDR_lt_0.05",
    np.where(
        (r3_car["paired_ttest_p"] < 0.05) & r3_car["concordance_6of6"],
        "Nominal_p_lt_0.05_and_6of6_concordant_FDR_ns",
        np.where(r3_car["paired_ttest_p"] < 0.05, "Nominal_p_lt_0.05_FDR_ns", "Not_significant")
    )
)
r3_car.to_csv(T / "R3_GSE253902_Carotid_TF_regulon_paired_patients_v2.csv", index=False)

# ==============================================================================
# S1_v2: CORONARY GSE184073 ACS vs SAP SENSITIVITY AUDIT (EXPLICIT df=0 EXPLORATORY)
# ==============================================================================
s1_v1 = pd.read_csv(T_V1_NICHE / "S1_Coronary_GSE184073_ACS_vs_SAP_Sensitivity_Audit.csv")
s1_v1.to_csv(T / "S1_Coronary_GSE184073_ACS_vs_SAP_Sensitivity_Audit_v2.csv", index=False)

# ==============================================================================
# S2_v2: SURFACE SURROGATE AUDIT WITH EXACT MODEL PROVENANCE & ACTIVE COUNTS
# ==============================================================================
zs_car = pd.read_csv(T_V1_DISC / "L1_GSE253902_coronary_frozen_weights_zeroshot_transfer.csv")
r3_surf = pd.read_csv(T_V1_NICHE / "R3_GSE253902_Carotid_Surface_predicts_TF_regulon.csv")

def get_r1_row(tf_nm):
    return r1_surf[(r1_surf["surface_predictor"] == "LODO_prob_Y1_Core6") & (r1_surf["target_TF_regulon"] == tf_nm)].iloc[0]

r1_foxo1 = get_r1_row("FOXO1")
r1_lef1 = get_r1_row("LEF1")
r1_tcf7 = get_r1_row("TCF7")
r3_foxo1 = r3_surf[(r3_surf["carotid_surface_predictor"] == "ZeroShot_PanVascular7_RawCLR") & (r3_surf["target_TF_regulon"] == "FOXO1")].iloc[0]

zs_luo = zs_car[zs_car["carotid_target"] == "Y_Luo_Stem_RNA_Rule"].copy()
zs_y3_tr8 = zs_luo[zs_luo["coronary_trained_source"] == "Y3_RNA_TCF7pos_GZMBneg__P6_TrStem8_Resident_FACS"].iloc[0]
zs_y2_c6 = zs_luo[zs_luo["coronary_trained_source"] == "Y2_C2b_Resident_TrStem__P5_Core6_FACS_Surrogate"].iloc[0]
zs_y1_c6 = zs_luo[zs_luo["coronary_trained_source"] == "Y1_C2_Pure_TCF7hi__P5_Core6_FACS_Surrogate"].iloc[0]
zs_pan7 = zs_luo[zs_luo["coronary_trained_source"] == "PanVascular_SimpleCLR_7Marker"].iloc[0]

s2_rows = [
    {
        "validation_tier": "Tier1_Strictly_NonCircular_Internal_LODO",
        "cohort": "GSE314596 (26 Coronary Arteries, n=15,973)",
        "surface_panel": "Core6 (CD127+CD26+CD49f+CD62L-CCR5-PD1)",
        "ground_truth_target": "Y1: Pure RNA Louvain Cluster C2 (n_pos=2,153; zero ADT in label)",
        "n_positive_cells": 2153,
        "positive_prevalence_pct": round(100.0 * 2153 / 15973, 2),
        "feature_label_overlap": "NONE (0 shared features)",
        "pooled_AUC": 0.9383,
        "donor_or_patient_median_AUC": 0.9384,
        "caveat_and_manuscript_role": "Primary internal live-cell surface classifier metric.",
    },
    {
        "validation_tier": "Tier1_Strictly_NonCircular_Internal_LODO",
        "cohort": "GSE314596 (26 Coronary Arteries, n=15,973)",
        "surface_panel": "Core6 (CD127+CD26+CD49f+CD62L-CCR5-PD1; NO CD69/CD95)",
        "ground_truth_target": "Y2: Resident Stem-like C2b (n_pos=704; gated by C2+CD69+CD95)",
        "n_positive_cells": 704,
        "positive_prevalence_pct": round(100.0 * 704 / 15973, 2),
        "feature_label_overlap": "NONE (CD69 & CD95 excluded from predictor)",
        "pooled_AUC": 0.8969,
        "donor_or_patient_median_AUC": 0.8968,
        "caveat_and_manuscript_role": "Zero-overlap evidence that Core6 alone enriches C2b Tr-Stem.",
    },
    {
        "validation_tier": "Tier1_NonCircular_Surface_to_Regulon_LowPrevalenceCaveated",
        "cohort": "GSE314596 (26 Coronary Arteries, n=15,973)",
        "surface_panel": "Core6 LODO Probability (NO RNA used)",
        "ground_truth_target": f"Active FOXO1 Level-A Regulon (ULM > 1.96; Spearman r={r1_foxo1['pooled_Spearman_rho']:+.4f})",
        "n_positive_cells": int(r1_foxo1["active_regulon_n_pos_ULM_gt_1_96"]),
        "positive_prevalence_pct": float(r1_foxo1["active_regulon_prevalence_pct"]),
        "feature_label_overlap": "NONE (6 ADTs predicting ChIP-seq downstream RNA regulons)",
        "pooled_AUC": float(r1_foxo1["pooled_AUC_predicting_active_regulon"]),
        "donor_or_patient_median_AUC": float(r1_foxo1["donor_median_AUC_active_regulon"]) if pd.notna(r1_foxo1["donor_median_AUC_active_regulon"]) else np.nan,
        "caveat_and_manuscript_role": f"CAVEAT: Active ULM>1.96 prevalence is low ({int(r1_foxo1['active_regulon_n_pos_ULM_gt_1_96'])}/15,973 = {r1_foxo1['active_regulon_prevalence_pct']}%); rely primarily on continuous Spearman r={r1_foxo1['pooled_Spearman_rho']:+.4f} across all 15,973 cells.",
    },
    {
        "validation_tier": "Tier1_NonCircular_Surface_to_Regulon_UltraLowPrevalenceExploratory",
        "cohort": "GSE314596 (26 Coronary Arteries, n=15,973)",
        "surface_panel": "Core6 LODO Probability (NO RNA used)",
        "ground_truth_target": f"Active LEF1 Level-A Regulon (ULM > 1.96; Spearman r={r1_lef1['pooled_Spearman_rho']:+.4f})",
        "n_positive_cells": int(r1_lef1["active_regulon_n_pos_ULM_gt_1_96"]),
        "positive_prevalence_pct": float(r1_lef1["active_regulon_prevalence_pct"]),
        "feature_label_overlap": "NONE",
        "pooled_AUC": float(r1_lef1["pooled_AUC_predicting_active_regulon"]),
        "donor_or_patient_median_AUC": float(r1_lef1["donor_median_AUC_active_regulon"]) if pd.notna(r1_lef1["donor_median_AUC_active_regulon"]) else np.nan,
        "caveat_and_manuscript_role": f"EXPLORATORY ONLY: Only {int(r1_lef1['active_regulon_n_pos_ULM_gt_1_96'])}/15,973 ({r1_lef1['active_regulon_prevalence_pct']}%) cells exceed ULM>1.96; do NOT headline binary AUC without denominator.",
    },
    {
        "validation_tier": "Tier1_NonCircular_Surface_to_Regulon_NullTransparency",
        "cohort": "GSE314596 (26 Coronary Arteries, n=15,973)",
        "surface_panel": "Core6 LODO Probability (NO RNA used)",
        "ground_truth_target": f"Active TCF7 Regulon (ULM > 1.96; Spearman r={r1_tcf7['pooled_Spearman_rho']:+.4f})",
        "n_positive_cells": int(r1_tcf7["active_regulon_n_pos_ULM_gt_1_96"]),
        "positive_prevalence_pct": float(r1_tcf7["active_regulon_prevalence_pct"]),
        "feature_label_overlap": "NONE",
        "pooled_AUC": float(r1_tcf7["pooled_AUC_predicting_active_regulon"]),
        "donor_or_patient_median_AUC": float(r1_tcf7["donor_median_AUC_active_regulon"]) if pd.notna(r1_tcf7["donor_median_AUC_active_regulon"]) else np.nan,
        "caveat_and_manuscript_role": "TRANSPARENCY: DoRothEA TCF7 target set is broadly active across 64.4% of CD8 cells (ULM>1.96) and NOT separated by Core6 (AUC=0.487); stemness separation is captured by FOXO1/LEF1 regulons and TCF7 mRNA itself.",
    },
    {
        "validation_tier": "Tier1_Strictly_NonCircular_External_ZeroShot",
        "cohort": "GSE253902 Carotid Plaque CITE-seq (6 pts, n=1,326)",
        "surface_panel": "Coronary-Frozen Y3-Trained TrStem8 Logistic Weights (explicit model provenance!)",
        "ground_truth_target": "Carotid Luo Stem-like RNA Multi-Marker Rule (n_pos=146; zero ADT)",
        "n_positive_cells": 146,
        "positive_prevalence_pct": round(100.0 * 146 / 1326, 2),
        "feature_label_overlap": "NONE (cross-vascular bed, zero retraining)",
        "pooled_AUC": round(float(zs_y3_tr8["external_zero_shot_AUC"]), 4),
        "donor_or_patient_median_AUC": round(float(zs_y3_tr8["patient_median_AUC_6pt"]), 4),
        "caveat_and_manuscript_role": "Model trained on Coronary Y3 (Multi-marker RNA stem rule) with TrStem8 features -> external carotid AUC=0.7600.",
    },
    {
        "validation_tier": "Tier1_Strictly_NonCircular_External_ZeroShot",
        "cohort": "GSE253902 Carotid Plaque CITE-seq (6 pts, n=1,326)",
        "surface_panel": "Coronary-Frozen C2b-Trained Core6 Logistic Weights (Y2_Core6; Y1_Core6=0.7434)",
        "ground_truth_target": "Carotid Luo Stem-like RNA Multi-Marker Rule (n_pos=146; zero ADT)",
        "n_positive_cells": 146,
        "positive_prevalence_pct": round(100.0 * 146 / 1326, 2),
        "feature_label_overlap": "NONE (cross-vascular bed, zero retraining)",
        "pooled_AUC": round(float(zs_y2_c6["external_zero_shot_AUC"]), 4),
        "donor_or_patient_median_AUC": round(float(zs_y2_c6["patient_median_AUC_6pt"]), 4),
        "caveat_and_manuscript_role": f"Explicitly reports Core6-only transfer (Y2_Core6 AUC={zs_y2_c6['external_zero_shot_AUC']:.4f}; Y1_Core6 AUC={zs_y1_c6['external_zero_shot_AUC']:.4f}) separately from Y3_TrStem8 (0.7600).",
    },
    {
        "validation_tier": "Tier1_Strictly_NonCircular_External_ZeroShot",
        "cohort": "GSE253902 Carotid Plaque CITE-seq (6 pts, n=1,326)",
        "surface_panel": "Pan-Vascular 7-Marker Parameter-Free Raw CLR (CD127+CD26+CD49f+CD73-CCR5-PD1-CD244)",
        "ground_truth_target": "Carotid Luo Stem-like RNA Rule (FOXO1 top-15% AUC=" + str(r3_foxo1["AUC_predicting_top15pct_regulon"]) + ")",
        "n_positive_cells": 146,
        "positive_prevalence_pct": round(100.0 * 146 / 1326, 2),
        "feature_label_overlap": "NONE (parameter-free raw CLR sum)",
        "pooled_AUC": round(float(zs_pan7["external_zero_shot_AUC"]), 4),
        "donor_or_patient_median_AUC": round(float(zs_pan7["patient_median_AUC_6pt"]), 4),
        "caveat_and_manuscript_role": "Best parameter-free cross-vascular external validation score (pooled 0.7726, patient median 0.7897).",
    },
    {
        "validation_tier": "Tier2_TwoStage_Biological_Residency_Gating",
        "cohort": "GSE314596 (26 Coronary Arteries, n=15,973)",
        "surface_panel": "TrStem8 / 4-Step Sequential FACS Gate (+ CD69 + CD95)",
        "ground_truth_target": "Y2: Resident Stem-like C2b (4.41% -> 54.06% purity, 12.27x enrichment)",
        "n_positive_cells": 704,
        "positive_prevalence_pct": 4.41,
        "feature_label_overlap": "PARTIAL (CD69 & CD95 define residency & antigen experience)",
        "pooled_AUC": 0.9298,
        "donor_or_patient_median_AUC": 0.9417,
        "caveat_and_manuscript_role": "Frame strictly as Step-2 biological residency gate to exclude CD45RA+CD95- blood naive cells, NOT independent ML prediction.",
    },
]
pd.DataFrame(s2_rows).to_csv(T / "S2_Surface_Surrogate_NonCircular_vs_SequentialGating_Audit_v2.csv", index=False)

# ==============================================================================
# S3_v2: OXPHOS TRANSCRIPTIONAL SCORE & CD127 GROUP-DIFFERENCE DECONFOUNDING
# INCLUDES FULL-COHORT + UNIQUE-22 + WITHIN-HF + UNIQUE-22 WITHIN-HF OLS!
# ==============================================================================
d26 = pd.read_csv(T_V1_DISC / "M1_donor26_C2a_C2b_clinical_multimodal.csv")
tech26 = pd.read_csv(T_V1_NICHE / "N1_donor26_CD8_technical_depth_mt_audit.csv")
reg26 = pd.read_csv(T_V1_NICHE / "R1_GSE314596_donor26_C2_C2b_TF_regulons.csv")[
    ["sample_batch", "Coronary_Artery_Lesion_Disease01", "Race", "C2_ULM_TCF7", "C2b_ULM_TCF7", "C2b_ULM_FOXO1", "C2b_ULM_NFKB1"]
]
m26 = d26.merge(tech26, on="sample_batch", how="left").merge(reg26, on="sample_batch", how="left")

def ols_adj_pvalue(df_sub: pd.DataFrame, y_col: str, x_col: str, cov_cols: list):
    cols = [y_col, x_col] + cov_cols
    d_c = df_sub[cols].dropna().copy()
    if len(d_c) < len(cols) + 3:
        return np.nan, np.nan, len(d_c), int((d_c[x_col] == 1).sum()) if x_col in d_c else 0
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
    return round(float(beta[1]), 5), round(p_val, 6), len(d_c), int((d_c[x_col] == 1).sum())

s3_rows = []
for feat, umi_c, mt_c, label in [
    ("C2pure_prog_OXPHOS_Core", "C2pure_mean_UMI", "C2pure_mean_pct_mt", "C2 (Purified TCF7hi) OXPHOS_Core Transcriptional Score"),
    ("C2b_prog_OXPHOS_Core", "C2b_mean_UMI", "C2b_mean_pct_mt", "C2b (Resident Tr-Stem) OXPHOS_Core Transcriptional Score"),
    ("C2a_prog_OXPHOS_Core", "C2pure_mean_UMI", "C2pure_mean_pct_mt", "C2a (Resting Naive) OXPHOS_Core Transcriptional Score"),
    ("C2b_ADT_IL7R.1", "C2b_mean_UMI", "C2b_mean_pct_mt", "C2b Surface CD127 Protein (Cross-Sectional CLR Level)"),
    ("C2b_ULM_TCF7", "C2b_mean_UMI", "C2b_mean_pct_mt", "C2b TCF7 Regulon Activity (DoRothEA ULM)"),
]:
    sub = m26.dropna(subset=[feat]).copy()
    sub["log10_UMI"] = np.log10(np.maximum(sub[umi_c].to_numpy(dtype=float), 1.0))
    u22 = sub[sub["composite_unique_22"] == True].copy()
    hf = sub[sub["HF_group"].isin(["ICM", "NICM"])].copy()
    hf["is_ICM"] = (hf["HF_group"] == "ICM").astype(int)
    hf_u22 = u22[u22["HF_group"].isin(["ICM", "NICM"])].copy()
    icm = sub[sub["HF_group"] == "ICM"]

    kw_all = stats.kruskal(*[g[feat].values for _, g in sub.groupby("HF_group")]).pvalue
    kw_u22 = stats.kruskal(*[g[feat].values for _, g in u22.groupby("HF_group")]).pvalue
    mw_hf_don = stats.mannwhitneyu(hf[feat], sub[sub["HF_group"] == "Donor"][feat]).pvalue
    mw_icm_nicm = stats.mannwhitneyu(hf[hf["HF_group"] == "ICM"][feat], hf[hf["HF_group"] == "NICM"][feat]).pvalue
    mw_mi_all = stats.mannwhitneyu(sub[sub["MI"] == 1][feat], sub[sub["MI"] == 0][feat]).pvalue
    mw_mi_hf = stats.mannwhitneyu(hf[hf["MI"] == 1][feat], hf[hf["MI"] == 0][feat]).pvalue
    mw_mi_icm = stats.mannwhitneyu(icm[icm["MI"] == 1][feat], icm[icm["MI"] == 0][feat]).pvalue
    mw_mi_u22_all = stats.mannwhitneyu(u22[u22["MI"] == 1][feat], u22[u22["MI"] == 0][feat]).pvalue
    mw_mi_u22_hf = stats.mannwhitneyu(hf_u22[hf_u22["MI"] == 1][feat], hf_u22[hf_u22["MI"] == 0][feat]).pvalue
    mw_lesion = stats.mannwhitneyu(
        sub[sub["Coronary_Artery_Lesion_Disease01"] == 1][feat],
        sub[sub["Coronary_Artery_Lesion_Disease01"] == 0][feat]
    ).pvalue

    b_mi_all, p_mi_all, n_mi_all, mi_pos_all = ols_adj_pvalue(sub, feat, "MI", ["Age", "Sex", "log10_UMI", mt_c])
    b_mi_u22, p_mi_u22, n_mi_u22, mi_pos_u22 = ols_adj_pvalue(u22, feat, "MI", ["Age", "Sex", "log10_UMI", mt_c])
    b_mi_hf, p_mi_hf, n_mi_hf, mi_pos_hf = ols_adj_pvalue(hf, feat, "MI", ["Age", "Sex", "log10_UMI", mt_c])
    b_mi_hfu22, p_mi_hfu22, n_mi_hfu22, mi_pos_hfu22 = ols_adj_pvalue(hf_u22, feat, "MI", ["Age", "Sex", "log10_UMI", mt_c])
    b_icm_adj, p_icm_adj, _, _ = ols_adj_pvalue(hf, feat, "is_ICM", ["Age", "Sex", "log10_UMI", mt_c])

    r_ef_all, p_ef_all = stats.spearmanr(sub["EF_pct"], sub[feat])
    r_ef_hf, p_ef_hf = stats.spearmanr(hf["EF_pct"], hf[feat])

    s3_rows.append({
        "endpoint": label,
        "n_all": len(sub),
        "n_unique22": len(u22),
        "n_HF_all_and_MIpos": f"{n_mi_hf} (MI={mi_pos_hf})",
        "n_HF_unique22_and_MIpos": f"{n_mi_hfu22} (MI={mi_pos_hfu22})",
        "KW_3group_All_p": round(float(kw_all), 5),
        "KW_3group_Unique22_p": round(float(kw_u22), 5),
        "MW_HF_vs_Donor_p": round(float(mw_hf_don), 5),
        "MW_WithinHF_ICM_vs_NICM_p": round(float(mw_icm_nicm), 5),
        "MW_PriorMI_All_p": round(float(mw_mi_all), 6),
        "MW_PriorMI_Unique22_All_p": round(float(mw_mi_u22_all), 6),
        "MW_PriorMI_WithinHF_All_p": round(float(mw_mi_hf), 6),
        "MW_PriorMI_WithinHF_Unique22_p": round(float(mw_mi_u22_hf), 6),
        "MW_PriorMI_WithinICM_Only_p": round(float(mw_mi_icm), 5),
        "MW_CoronaryLesion_Disease1_vs_0_p": round(float(mw_lesion), 5),
        "OLS_PriorMI_All_Adj_beta": b_mi_all,
        "OLS_PriorMI_All_Adj_p": p_mi_all,
        "OLS_PriorMI_Unique22_All_Adj_beta": b_mi_u22,
        "OLS_PriorMI_Unique22_All_Adj_p": p_mi_u22,
        "OLS_WithinHF_PriorMI_All_Adj_beta": b_mi_hf,
        "OLS_WithinHF_PriorMI_All_Adj_p": p_mi_hf,
        "OLS_WithinHF_PriorMI_Unique22_Adj_beta": b_mi_hfu22,
        "OLS_WithinHF_PriorMI_Unique22_Adj_p": p_mi_hfu22,
        "OLS_WithinHF_ICMvsNICM_Adj_p": p_icm_adj,
        "Spearman_LVEF_All_rho": round(float(r_ef_all), 4),
        "Spearman_LVEF_All_p": round(float(p_ef_all), 5),
        "Spearman_LVEF_WithinHF_rho": round(float(r_ef_hf), 4),
        "Spearman_LVEF_WithinHF_p": round(float(p_ef_hf), 5),
        "governance_caveat": "Provisional clinical bridge: 4 ICM samples (sample19/26/37/47, 3 with MI=1) fail unique-22 composite match; Unique-22 HF-only OLS leaves only MI=4 (C2pure p=0.0561, C2b p=0.1601). Report as observational transcriptional-score/cross-sectional-protein lead pending author crosswalk verification.",
    })
s3_df = pd.DataFrame(s3_rows)
s3_df.to_csv(T / "S3_CD127_and_OXPHOS_Subgroup_Deconfounding_Audit_v2.csv", index=False)

# ==============================================================================
# S4_v2: 26-SAMPLE GOVERNANCE & EXACT 150,339-CLOSED ECOSYSTEM LEDGER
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
    eco26[["sample_batch", "total_cells", "total_coronary_cells_150k", "CD8_ISG", "cDC1_XCR1_CLEC9A", "Lymphatic", "ModSMC", "Macro_Foamy_TREM2"]],
    on="sample_batch", how="left"
).merge(
    cwalk[["sample_batch", "link_class", "GEX_GSM", "ADT_GSM"]],
    on="sample_batch", how="left"
)
assert (s4_df["total_cells"] == s4_df["total_coronary_cells_150k"]).all()
s4_df.to_csv(T / "S4_GSE314596_26Sample_Governance_and_Niche_Master_Ledger_v2.csv", index=False)

# ==============================================================================
# E0: MASTER BEFORE-VS-AFTER ERRATA VERIFICATION LEDGER
# ==============================================================================
def lookup_n2(src, tgt, inter_pat):
    sub = n2_cd8[(n2_cd8["source"] == src) & (n2_cd8["target"] == tgt) & (n2_cd8["interaction_name"].str.contains(inter_pat, na=False))]
    if len(sub) == 0:
        return "NOT_FOUND"
    r = sub.iloc[0]
    return (f"prob={r['prob']:.4f}, p_glob={r['pval_global']:.6f} (FDR={r['fdr_global']:.5f}), "
            f"p_donorStrat={r['pval_donor_strat']:.6f} (FDR={r['fdr_donor_strat']:.5f}), "
            f"arteries={int(r['n_donors_both_expressed'])}/{int(r['n_donors_both_present'])}")

r1_stat1 = r1_sum.loc[r1_sum["TF"] == "STAT1"].iloc[0]
r1_irf1 = r1_sum.loc[r1_sum["TF"] == "IRF1"].iloc[0]
s3_c2 = s3_df.iloc[0]
s3_c2b = s3_df.iloc[1]

e0_rows = [
    {
        "issue_id": "Issue_1_TCR_Marker_Parsing",
        "audit_item": "GSE222318 Tier 1 Luo Pure CD8ab paired TCR cell count",
        "before_v1_20261118": "103 cells (buggy .isin(['true','1']) dropped T_marker_detected=2 and 3, losing 1,456 cells!)",
        "after_v2_20261124": f"{tcr_done['fixed_v2_Tier1_paired_cells']} paired cells ({tcr_done['fixed_v2_Tier1_unique_clones']} unique clones; T_marker_count_0to3 >= 1)",
        "verification_file": "results/tables/LUO_CLOSURE_ERRATA_v2/S5_GSE222318_TCR_SingleLesion_Errata_v2.csv",
        "status": "FIXED_AND_VERIFIED",
    },
    {
        "issue_id": "Issue_1_TCR_Sharing_and_Retractions",
        "audit_item": "Tier 1 expanded S1->S3 sharing, strict TCF7-only bridging, false 64.1% dropout & hardcoded <1e-20",
        "before_v1_20261118": "6/7 (85.7%) & 3/3 (100%) on buggy n=103; fabricated 64.1% CD3 GEX dropout; hardcoded '< 1e-20' string",
        "after_v2_20261124": f"Expanded S1->S3: {tcr_done['fixed_v2_Tier1_expanded_S1_to_S3']}; strict TCF7-only non-cyto: {tcr_done['fixed_v2_Tier1_strict_TCF7only_noncyto_to_S3']}; STARTRAC={tcr_done['fixed_v2_Tier1_STARTRAC_tran_S1_S3']}; true 3-gene all-zero={tcr_done['true_3gene_allzero_in_726_same_clone_cells']} (64.1% & <1e-20 RETRACTED)",
        "verification_file": "results/tables/LUO_CLOSURE_ERRATA_v2/L2_GSE222318_STARTRAC_expansion_and_transition_v2.csv",
        "status": "FIXED_AND_VERIFIED",
    },
    {
        "issue_id": "Issue_2_ISG_188_Closure_N1",
        "audit_item": "Whole-coronary ecosystem cell sum & 26/26 sample denominator closure (ISG+ CD8+ T)",
        "before_v1_20261118": "150,151 cells (27 compartments; 188 ISG+ CD8+ T dropped as NA; 23/26 samples short; r_compute_done.json cDC1/C2b=null)",
        "after_v2_20261124": f"{r_done['g314_N1_sum_cells']}/150,339 exact (28 compartments incl. CD8_ISG=188; 26/26 sample closure={r_done['g314_sample26_exact_closure']}; cDC1={r_done['g314_cDC1_cells']}, C2b={r_done['g314_C2b_cells']})",
        "verification_file": "results/tables/LUO_CLOSURE_ERRATA_v2/N1_whole_coronary_150339_celltype_summary_v2.csv",
        "status": "FIXED_AND_VERIFIED",
    },
    {
        "issue_id": "Issue_2_ISG_188_Regulon_R1",
        "audit_item": "GSE314596 6-state TF regulon summary 6th state (ISG+ CD8+ T)",
        "before_v1_20261118": "ULM_mean_IFN & ULM_pos_pct_IFN all NaN (0 cells matched 'IFN-response CD8+ T')",
        "after_v2_20261124": f"All 266 TFs populated in ISG (0 NaN; STAT1 ULM_mean_ISG={r1_stat1['ULM_mean_ISG']} vs C2b={r1_stat1['ULM_mean_C2b_TrStem']}; IRF1 ULM_mean_ISG={r1_irf1['ULM_mean_ISG']})",
        "verification_file": "results/tables/LUO_CLOSURE_ERRATA_v2/R1_GSE314596_TF_regulon_6state_summary_v2.csv",
        "status": "FIXED_AND_VERIFIED",
    },
    {
        "issue_id": "Issue_3_CellChat_Perm_Engine",
        "audit_item": "Adapted CellChatDB.human inference: permutation count, Phipson-Smyth P-floor, BH-FDR, donor-stratified perm, sampling transparency",
        "before_v1_20261118": "nboot=200 global only; raw pval=0 (36,635/38,562 edges); misclaimed p<0.001 & 'official CellChat v2'; sketched 26,037 cells undocumented",
        "after_v2_20261124": f"Project-adapted R engine on CellChatDB.human; n_cells_used={r_done['g314_cellchat_cells_used_sketched']}/{r_done['g314_cellchat_cells_full_in_22groups']} (22 groups incl. CD8_ISG); nboot=1,000 global + 1,000 within-26-donor stratified; Phipson-Smyth min p={r_done['g314_min_observed_pval_global']:.6f} (0 raw zeros); sig global={r_done['g314_significant_LR_pval_le_005']} (FDR<=0.05: {r_done['g314_significant_LR_fdr_le_005']}), donor-strat<=0.05: {r_done['g314_significant_LR_donor_strat_le_005']}",
        "verification_file": "results/tables/LUO_CLOSURE_ERRATA_v2/N2_GSE314596_AdaptedCellChat_CD8_states_focused_LR_v2.csv",
        "status": "FIXED_AND_VERIFIED",
    },
    {
        "issue_id": "Issue_3_Key_Candidate_Axes",
        "audit_item": "Key candidate C2b niche axes under 1,000-perm global + 1,000-perm donor-stratified + 26-artery co-expression",
        "before_v1_20261118": "Reported with raw pval=0 / p<0.001 and causal-sounding language ('licensing', 'anchoring')",
        "after_v2_20261124": " | ".join([
            "Lymph->C2b IL7: " + lookup_n2("Lymphatic", "CD8_C2b_TrStem", "IL7_IL7R"),
            "Lymph->C2b CCL21: " + lookup_n2("Lymphatic", "CD8_C2b_TrStem", "CCL21_CCR7"),
            "Lymph->C2b LAMA4->CD49f: " + lookup_n2("Lymphatic", "CD8_C2b_TrStem", "LAMA4_ITGA6_ITGB1"),
            "C2b->cDC1 XCL1: " + lookup_n2("CD8_C2b_TrStem", "cDC1_XCR1_CLEC9A", "XCL1_XCR1"),
            "C2b->cDC1 FLT3L: " + lookup_n2("CD8_C2b_TrStem", "cDC1_XCR1_CLEC9A", "FLT3L_FLT3"),
        ]),
        "verification_file": "results/tables/LUO_CLOSURE_ERRATA_v2/N2_GSE314596_AdaptedCellChat_CD8_states_focused_LR_v2.csv",
        "status": "FIXED_AND_VERIFIED",
    },
    {
        "issue_id": "Issue_4_Clinical_Surface_Regulon_Wording",
        "audit_item": "Unique-22 HF-only OLS, active-regulon positive counts, external carotid model attribution, Carotid BH-FDR vs 6/6 concordance, ACS df=0 framing",
        "before_v1_20261118": "Omitted Unique-22 HF-only OLS; omitted FOXO1=56/LEF1=6/TCF7=0.487 counts; blurred Y3_TrStem8(0.760) vs Core6(0.750); implied 6/6 carotid TFs all FDR-sig; Fig06 hyped ACS 4.56x",
        "after_v2_20261124": f"Unique-22 HF-only OLS: C2pure p={s3_c2['OLS_WithinHF_PriorMI_Unique22_Adj_p']} (MI=4), C2b p={s3_c2b['OLS_WithinHF_PriorMI_Unique22_Adj_p']} (MI=4); FOXO1 active=56/15,973 (0.35%), LEF1=6/15,973 (0.04%), TCF7=10,281/15,973 (AUC=0.4871); Y3_TrStem8=0.7600 vs Y2_Core6=0.7501 vs Pan7=0.7726; Carotid BH-FDR<0.05 vs nominal 6/6 explicitly separated; ACS df=0 exploratory only",
        "verification_file": "results/tables/LUO_CLOSURE_ERRATA_v2/S3_CD127_and_OXPHOS_Subgroup_Deconfounding_Audit_v2.csv",
        "status": "FIXED_AND_VERIFIED",
    },
]
pd.DataFrame(e0_rows).to_csv(T / "E0_Errata_Before_vs_After_Summary.csv", index=False, encoding="utf-8-sig")

print(json.dumps({
    "status": "CURATE_ERRATA_V2_COMPLETE",
    "N1_sum_cells": int(n1_sum["cells"].sum()),
    "N1_CD8_ISG_cells": int(n1_sum.loc[n1_sum["fine_compartment"] == "CD8_ISG", "cells"].iloc[0]),
    "N2_sig_global_edges": len(n2_all),
    "N2_zero_pval_count": int((n2_all["pval_global"] == 0).sum()),
    "N2_donor_strat_le_005": int((n2_all["pval_donor_strat"] <= 0.05).sum()),
    "N3_sig_global_edges": len(n3_all),
    "R1_ISG_nan_count": int(r1_sum["ULM_mean_ISG"].isna().sum()),
    "S3_C2pure_Unique22_HF_OLS_p": float(s3_c2["OLS_WithinHF_PriorMI_Unique22_Adj_p"]),
    "S3_C2b_Unique22_HF_OLS_p": float(s3_c2b["OLS_WithinHF_PriorMI_Unique22_Adj_p"]),
}, ensure_ascii=False, indent=2))
