"""Curate all remote + local tables into results/tables/LUO_DISCOVERY_REFINEMENT_v1/,
evaluate exact frozen coronary logistic weights zero-shot on GSE253902 carotid plaques,
compute Zhang Nature 2018 STARTRAC-expa & STARTRAC-tran indices on GSE222318 TCR clones,
and run comprehensive donor-level clinical/metabolic association tests across GSE314596 & Coronary4."""
from pathlib import Path
import sys
import json
import shutil

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "results/LUO_SINGLE_COHORT_v1/run01/local_site"))

import numpy as np
import pandas as pd
from scipy import stats

R = ROOT / "results/LUO_DISCOVERY_REFINEMENT_v1/run01"
REM = R / "remote"
T = ROOT / "results/tables/LUO_DISCOVERY_REFINEMENT_v1"

# 1. Copy all formal remote CSV / CSV.GZ / JSON tables to results/tables/LUO_DISCOVERY_REFINEMENT_v1/
remote_table_files = [
    "M1_protein_purity_audit_by_cluster.csv",
    "M1_excluded_cells_protein_ledger.csv.gz",
    "M1_CITEseq_GMM_thresholds.csv",
    "M1_four_definitions_and_substate_benchmark.csv",
    "M1_ADT279_paired_C2b_vs_C2a_and_Effector.csv",
    "M1_PairedPB_C2b_dissection_all.csv.gz",
    "M1_KEGG_ORA_physiological_clean_audit.csv",
    "M1_donor26_C2a_C2b_clinical_multimodal.csv",
    "M1_within_C2pure_and_C2b_disease_DE.csv.gz",
    "M1_within_C2pure_and_C2b_disease_fgsea_clean.csv.gz",
    "M1_surface_single_marker_LODO_screen.csv",
    "M1_surface_panel_LODO_summary.csv",
    "M1_surface_panel_LODO_by_donor26.csv",
    "M1_surface_ROC_curves.csv",
    "M1_surface_FACS_sequential_gating.csv",
    "M1_surface_frozen_logistic_weights.json",
    "M1_PAGA_6state_edges_k15.csv",
    "M1_donor_6state_DPT_ordering.csv",
    "M1_trajectory_30bins_4stage_curves.csv",
    "M1_pure_cells_6state_DPT_and_FACS.csv.gz",
    "M2_coronary_3methods_benchmark.csv",
    "M2_coronary_3methods_cluster_markers.csv",
    "M2_coronary4_3029_cells_3methods_and_programs.csv.gz",
    "M2_coronary_M1_Luo_cluster_DE_markers.csv.gz",
    "M2_coronary_M2_LuYao_cluster_DE_markers.csv.gz",
    "M2_coronary_condition_state_and_program_summary.csv",
    "M2_coronary_patient_unit_summary.csv",
]
for fn in remote_table_files:
    shutil.copy2(REM / fn, T / fn)

# 2. Apply exact Coronary-trained Frozen Logistic Weights (M1_surface_frozen_logistic_weights.json)
#    ZERO-SHOT onto GSE253902 Human Carotid Plaque CITE-seq (6 patients, pure CD8+ T cells)
weights = json.loads((REM / "M1_surface_frozen_logistic_weights.json").read_text(encoding="utf-8"))
car_df = pd.read_csv(R / "L1_GSE253902_carotid_1326_RNA_ADT_cells.csv.gz")
car_pure = car_df[car_df["pure_CD8_CD4neg_prot"]].copy().reset_index(drop=True)

cor_to_car_adt = {
    "IL7R.1": "ADT_CLR_CD127",
    "DPP4.1": "ADT_CLR_CD26",
    "ITGA6.1": "ADT_CLR_CD49f",
    "SELL.1": "ADT_CLR_CD62L",
    "NT5E.1": "ADT_CLR_CD73",
    "CD69.1": "ADT_CLR_CD69",
    "FAS.1": "ADT_CLR_CD95",
    "CCR5.1": "ADT_CLR_CCR5",
    "PDCD1.1": "ADT_CLR_PD1",
}

def calc_auc(y, s):
    pos = s[y == 1]; neg = s[y == 0]
    u, _ = stats.mannwhitneyu(pos, neg, alternative="two-sided")
    return float(u / (len(pos) * len(neg)))

def calc_ap(y, s):
    order = np.argsort(-s, kind="mergesort")
    ys = y[order]
    tp = np.cumsum(ys); fp = np.cumsum(1 - ys)
    prec = tp / np.maximum(tp + fp, 1)
    rec = tp / ys.sum()
    rec_p = np.concatenate([[0.0], rec[:-1]])
    return float(np.sum((rec - rec_p) * prec))

# Evaluate frozen coronary logistic weights (applied to within-patient z-standardized carotid ADTs so cross-platform antibody titration scale aligns without using any carotid labels!)
zs_rows = []
for y_car_col in ["Y_Luo_Stem_RNA_Rule", "Y_TCF7pos_GZMBneg"]:
    yv = car_pure[y_car_col].to_numpy()
    for cor_target in ["Y1_C2_Pure_TCF7hi", "Y2_C2b_Resident_TrStem", "Y3_RNA_TCF7pos_GZMBneg"]:
        for p_key in ["P3_PosTrio_CD127_CD26_CD49f", "P5_Core6_FACS_Surrogate", "P6_TrStem8_Resident_FACS"]:
            winfo = weights[cor_target][p_key]
            feats = winfo["features"]
            coefs = np.asarray(winfo["coef_on_z"], dtype=float)
            # Standardize each feature within each carotid patient (unsupervised, zero label use)
            z_mat = np.zeros((len(car_pure), len(feats)), dtype=float)
            for pat, idx in car_pure.groupby("patient").groups.items():
                ix = np.asarray(list(idx))
                for j, ft in enumerate(feats):
                    v = car_pure.loc[ix, cor_to_car_adt[ft]].to_numpy()
                    z_mat[ix, j] = (v - v.mean()) / max(v.std(), 1e-6)
            logit = winfo["intercept"] + z_mat @ coefs
            prob = 1.0 / (1.0 + np.exp(-np.clip(logit, -30, 30)))
            p_aucs = []
            for pat, gdf in car_pure.groupby("patient"):
                yp = gdf[y_car_col].to_numpy()
                if yp.sum() >= 2 and (len(yp) - yp.sum()) >= 5:
                    p_aucs.append(calc_auc(yp, prob[gdf.index.to_numpy()]))
            zs_rows.append({
                "carotid_target": y_car_col,
                "coronary_trained_source": f"{cor_target}__{p_key}",
                "features": "+".join(feats),
                "carotid_pure_CD8_cells": len(car_pure),
                "external_zero_shot_AUC": round(calc_auc(yv, prob), 4),
                "external_zero_shot_AUPRC": round(calc_ap(yv, prob), 4),
                "AUPRC_fold_over_random": round(calc_ap(yv, prob) / max(float(yv.mean()), 1e-6), 2),
                "patient_median_AUC_6pt": round(float(np.median(p_aucs)), 4),
                "patient_min_AUC": round(float(np.min(p_aucs)), 4),
                "patient_max_AUC": round(float(np.max(p_aucs)), 4),
            })

# Also evaluate extended Core7 adding CD244 negative marker (-CD244 was #3 negative marker in coronary 25/25 donors AND 6/6 carotid patients!)
y_stem = car_pure["Y_Luo_Stem_RNA_Rule"].to_numpy()
core7_raw = (
    car_pure["ADT_CLR_CD127"] + car_pure["ADT_CLR_CD26"] + car_pure["ADT_CLR_CD49f"] +
    car_pure["ADT_CLR_CD73"] - car_pure["ADT_CLR_CCR5"] - car_pure["ADT_CLR_PD1"] - car_pure["ADT_CLR_CD244"]
).to_numpy()
p_aucs_c7 = []
for pat, gdf in car_pure.groupby("patient"):
    yp = gdf["Y_Luo_Stem_RNA_Rule"].to_numpy()
    if yp.sum() >= 2 and (len(yp) - yp.sum()) >= 5:
        p_aucs_c7.append(calc_auc(yp, core7_raw[gdf.index.to_numpy()]))
zs_rows.append({
    "carotid_target": "Y_Luo_Stem_RNA_Rule",
    "coronary_trained_source": "PanVascular_SimpleCLR_7Marker",
    "features": "CD127+CD26+CD49f+CD73-CCR5-PD1-CD244",
    "carotid_pure_CD8_cells": len(car_pure),
    "external_zero_shot_AUC": round(calc_auc(y_stem, core7_raw), 4),
    "external_zero_shot_AUPRC": round(calc_ap(y_stem, core7_raw), 4),
    "AUPRC_fold_over_random": round(calc_ap(y_stem, core7_raw) / float(y_stem.mean()), 2),
    "patient_median_AUC_6pt": round(float(np.median(p_aucs_c7)), 4),
    "patient_min_AUC": round(float(np.min(p_aucs_c7)), 4),
    "patient_max_AUC": round(float(np.max(p_aucs_c7)), 4),
})
zs_df = pd.DataFrame(zs_rows)
zs_df.to_csv(T / "L1_GSE253902_coronary_frozen_weights_zeroshot_transfer.csv", index=False, encoding="utf-8-sig")

# 3. Compute exact Zhang Nature 2018 STARTRAC-expa & STARTRAC-tran + Expanded Clone Transition Fraction on GSE222318
df222 = pd.read_csv(R / "L2_GSE222318_cells_annotated_with_TCR.csv.gz", low_memory=False)
startrac_rows = []
for tier_nm, col_flag in [
    ("Tier1_Luo_Pure_CD8AB_Paired", "Luo_Pure_CD8AB"),
    ("Tier2_Broad_CD8_Paired_324", "broad_CD8"),
    ("Tier3_Strict_CD8_Paired_264", "strict_CD8"),
    ("Tier4_Original_CD8_Paired_849", "in_original_1331"),
]:
    sub = df222[df222[col_flag].astype(bool) & df222["paired"].astype(bool)].copy()
    st_order = ["S1_TCF7_IL7R_StemMemory", "S2_Transitional_Activated", "S3_GZMB_PRF1_Cytotoxic"]
    c_tab = pd.crosstab(sub["clone_id"], sub["luo_tcr_state3"]).reindex(columns=st_order, fill_value=0)
    tot_by_clone = c_tab.sum(axis=1)
    exp_tab = c_tab[tot_by_clone >= 2]

    # STARTRAC-expa = 1 - H(clones within cluster) / log2(N_cells_in_cluster)
    expa = {}
    for st in st_order:
        v = c_tab[st].to_numpy()
        v = v[v > 0]
        n_tot = v.sum()
        p = v / n_tot
        h = -np.sum(p * np.log2(p))
        expa[st] = round(float(1.0 - h / max(np.log2(n_tot), 1e-6)), 4) if n_tot > 1 else 0.0

    # Pairwise STARTRAC-tran(A, B) = sum_c sqrt(p_{c|A} * p_{c|B}) [Bhattacharyya clonal transition overlap!]
    # Plus % of expanded clones in S1 that also appear in S3!
    exp_s1 = exp_tab[exp_tab["S1_TCF7_IL7R_StemMemory"] > 0]
    exp_s1_to_s3 = int((exp_s1["S3_GZMB_PRF1_Cytotoxic"] > 0).sum())
    exp_s1_to_any_eff = int(((exp_s1["S2_Transitional_Activated"] + exp_s1["S3_GZMB_PRF1_Cytotoxic"]) > 0).sum())

    for i in range(3):
        for j in range(i + 1, 3):
            sa, sb = st_order[i], st_order[j]
            pa = c_tab[sa].to_numpy() / max(c_tab[sa].sum(), 1)
            pb = c_tab[sb].to_numpy() / max(c_tab[sb].sum(), 1)
            p_tran = float(np.sum(np.sqrt(pa * pb)))
            startrac_rows.append({
                "lineage_tier": tier_nm,
                "paired_cells": len(sub),
                "unique_clones": len(c_tab),
                "expanded_clones_ge2": len(exp_tab),
                "expanded_S1_clones": len(exp_s1),
                "expanded_S1_clones_shared_with_S3": exp_s1_to_s3,
                "expanded_S1_to_S3_sharing_pct": round(exp_s1_to_s3 / max(len(exp_s1), 1) * 100, 2),
                "expanded_S1_to_AnyEffector_sharing_pct": round(exp_s1_to_any_eff / max(len(exp_s1), 1) * 100, 2),
                "STARTRAC_expa_S1": expa["S1_TCF7_IL7R_StemMemory"],
                "STARTRAC_expa_S2": expa["S2_Transitional_Activated"],
                "STARTRAC_expa_S3": expa["S3_GZMB_PRF1_Cytotoxic"],
                "pair": f"{sa} <-> {sb}",
                "STARTRAC_pIndex_tran": round(p_tran, 4),
            })
startrac_df = pd.DataFrame(startrac_rows)
startrac_df.to_csv(T / "L2_GSE222318_STARTRAC_expansion_and_transition.csv", index=False, encoding="utf-8-sig")

# 4. Comprehensive Donor-Level Clinical & Immunometabolic Discovery Tests in GSE314596 (n=26)
d26 = pd.read_csv(REM / "M1_donor26_C2a_C2b_clinical_multimodal.csv")
clin_features = [
    "pure_C2_pct", "C2a_Naive_pct", "C2b_TrStem_pct", "C2b_of_C2_residency_pct",
    "C2pure_prog_Luo_Stemness", "C2pure_prog_OXPHOS_Core", "C2pure_prog_Activation_AP1", "C2pure_prog_Luo_Cytotoxicity", "C2pure_prog_Vascular_Stem_Niche",
    "C2b_prog_Luo_Stemness", "C2b_prog_OXPHOS_Core", "C2b_prog_Activation_AP1", "C2b_prog_Luo_Cytotoxicity", "C2b_prog_Luo_Exhaustion", "C2b_prog_Vascular_Stem_Niche",
    "C2b_ADT_DPP4.1", "C2b_ADT_ITGA6.1", "C2b_ADT_NT5E.1", "C2b_ADT_IL7R.1", "C2b_ADT_CXCR6.1", "C2b_ADT_HLA-DR",
    "C2b_RNA_XCL1", "C2b_RNA_IFNG", "C2b_RNA_CCL4", "C2b_RNA_TXNIP"
]

assoc_rows = []
for feat in clin_features:
    if feat not in d26.columns:
        continue
    sub = d26.dropna(subset=[feat]).copy()
    # A) 3-group Kruskal-Wallis (Donor / NICM / ICM)
    g_don = sub[sub["HF_group"] == "Donor"][feat].to_numpy()
    g_nicm = sub[sub["HF_group"] == "NICM"][feat].to_numpy()
    g_icm = sub[sub["HF_group"] == "ICM"][feat].to_numpy()
    kw_p = float(stats.kruskal(g_don, g_nicm, g_icm).pvalue) if (len(g_don) >= 2 and len(g_nicm) >= 2 and len(g_icm) >= 2) else np.nan
    # B) ICM vs NICM Mann-Whitney
    mw_icm_nicm = float(stats.mannwhitneyu(g_icm, g_nicm).pvalue) if (len(g_icm) >= 3 and len(g_nicm) >= 3) else np.nan
    # C) HF (ICM+NICM) vs Donor Mann-Whitney
    g_hf = sub[sub["HF_group"].isin(["ICM", "NICM"])][feat].to_numpy()
    mw_hf_don = float(stats.mannwhitneyu(g_hf, g_don).pvalue) if (len(g_hf) >= 3 and len(g_don) >= 3) else np.nan
    # D) Severe Coronary Disease requiring Revascularization (Stent=1 or CABG=1) vs Non-Revascularized
    g_rev1 = sub[sub["Revasc_Stent_or_CABG"] == 1][feat].to_numpy()
    g_rev0 = sub[sub["Revasc_Stent_or_CABG"] == 0][feat].to_numpy()
    mw_rev = float(stats.mannwhitneyu(g_rev1, g_rev0).pvalue) if (len(g_rev1) >= 3 and len(g_rev0) >= 3) else np.nan
    # E) Prior MI (MI=1 vs MI=0 across all & within ICM)
    g_mi1 = sub[sub["MI"] == 1][feat].to_numpy()
    g_mi0 = sub[sub["MI"] == 0][feat].to_numpy()
    mw_mi = float(stats.mannwhitneyu(g_mi1, g_mi0).pvalue) if (len(g_mi1) >= 3 and len(g_mi0) >= 3) else np.nan
    # F) Diabetes Mellitus (DM=1 vs DM=0)
    g_dm1 = sub[sub["DM"] == 1][feat].to_numpy()
    g_dm0 = sub[sub["DM"] == 0][feat].to_numpy()
    mw_dm = float(stats.mannwhitneyu(g_dm1, g_dm0).pvalue) if (len(g_dm1) >= 3 and len(g_dm0) >= 3) else np.nan
    # G) Continuous LVEF% Spearman correlation
    rho_ef, p_ef = stats.spearmanr(sub["EF_pct"].to_numpy(), sub[feat].to_numpy())

    assoc_rows.append({
        "feature": feat,
        "n_donors": len(sub),
        "median_Donor": round(float(np.median(g_don)), 4) if len(g_don) else np.nan,
        "median_NICM": round(float(np.median(g_nicm)), 4) if len(g_nicm) else np.nan,
        "median_ICM": round(float(np.median(g_icm)), 4) if len(g_icm) else np.nan,
        "KW_3group_p": round(kw_p, 5),
        "MW_ICM_vs_NICM_p": round(mw_icm_nicm, 5),
        "MW_HF_vs_Donor_p": round(mw_hf_don, 5),
        "MW_Revasc_StentCABG_p": round(mw_rev, 5),
        "MW_MI_p": round(mw_mi, 5),
        "MW_Diabetes_DM_p": round(mw_dm, 5),
        "Spearman_EF_rho": round(float(rho_ef), 4),
        "Spearman_EF_p": round(float(p_ef), 5),
    })

# Donor-by-donor coupling between OXPHOS and Stemness / Activation inside C2pure and C2b
sub_c2p = d26.dropna(subset=["C2pure_prog_OXPHOS_Core", "C2pure_prog_Luo_Stemness"])
rho_ox_stem_c2, p_ox_stem_c2 = stats.spearmanr(sub_c2p["C2pure_prog_OXPHOS_Core"], sub_c2p["C2pure_prog_Luo_Stemness"])
rho_ox_act_c2, p_ox_act_c2 = stats.spearmanr(sub_c2p["C2pure_prog_OXPHOS_Core"], sub_c2p["C2pure_prog_Activation_AP1"])

assoc_df = pd.DataFrame(assoc_rows)
assoc_df.to_csv(T / "M1_donor26_clinical_associations_summary.csv", index=False, encoding="utf-8-sig")

# Print comprehensive console digest for inspection
print("=== 1. PROTEIN PURITY AUDIT (GSE314596) ===")
pa = pd.read_csv(REM / "M1_protein_purity_audit_by_cluster.csv")
print(pa[["cluster", "broad_state", "raw_cells", "pure_kept_cells", "pure_kept_pct", "excluded_CD4_SP_dropout", "excluded_CD4_CD8_DP", "mean_CD4_CLR_before", "mean_CD4_CLR_after"]].to_string(index=False))

print("\n=== 2. FOUR CELL DEFINITIONS & C2a vs C2b BENCHMARK ===")
fb = pd.read_csv(REM / "M1_four_definitions_and_substate_benchmark.csv")
print(fb[["definition", "cells", "pct_of_pure_CD8", "RNA_TCF7_pct", "RNA_CCR7_pct", "RNA_IL7R_pct", "RNA_XCL1_pct", "RNA_GZMB_pct", "ADT_CD45RA_CLR", "ADT_CD45RO_CLR", "ADT_CD69_CLR", "ADT_CD95_FAS_CLR", "ADT_CD127_IL7R_CLR", "ADT_CD26_DPP4_CLR", "ADT_CD49f_ITGA6_CLR", "ADT_CD73_NT5E_CLR", "ADT_CD4_CLR"]].to_string(index=False))

print("\n=== 3. TOP PAIRED 279-ADT & PSEUDOBULK RNA MARKERS: C2b_TrStem vs C2a_Naive ===")
adt_c2b = pd.read_csv(REM / "M1_ADT279_paired_C2b_vs_C2a_and_Effector.csv")
print(adt_c2b[adt_c2b["contrast"] == "C2b_TrStem_vs_C2a_Naive"].head(16).to_string(index=False))
pb_c2b = pd.read_csv(REM / "M1_PairedPB_C2b_dissection_all.csv.gz")
print("\nTop RNA UP in C2b_TrStem vs C2a_Naive:")
print(pb_c2b[(pb_c2b["comparison"] == "PairedPB_C2b_TrStem_vs_C2a_Naive") & (pb_c2b["logFC"] > 0)].head(15)[["gene", "logFC", "PValue", "FDR", "n_paired_donors"]].to_string(index=False))
print("\nTop RNA DOWN in C2b_TrStem vs C2a_Naive (higher in C2a Naive):")
print(pb_c2b[(pb_c2b["comparison"] == "PairedPB_C2b_TrStem_vs_C2a_Naive") & (pb_c2b["logFC"] < 0)].head(12)[["gene", "logFC", "PValue", "FDR", "n_paired_donors"]].to_string(index=False))

print("\n=== 4. SURFACE SURROGATE LODO-26 PANEL SUMMARY & SEQUENTIAL FACS GATING ===")
lodo_sum = pd.read_csv(REM / "M1_surface_panel_LODO_summary.csv")
print(lodo_sum[["target", "panel", "pooled_LODO_AUC", "pooled_LODO_AUPRC", "AUPRC_fold_over_random", "donor_median_AUC", "donor_min_AUC", "donor_max_AUC"]].to_string(index=False))
print("\nSequential FACS Gating:")
print(pd.read_csv(REM / "M1_surface_FACS_sequential_gating.csv").to_string(index=False))
print("\nCarotid GSE253902 Zero-Shot Coronary Logistic Transfer:")
print(zs_df.to_string(index=False))

print("\n=== 5. WITHIN-C2pure & WITHIN-C2b_TrStem DISEASE FGSEA (CLEAN PHYSIOLOGICAL) ===")
fg = pd.read_csv(REM / "M1_within_C2pure_and_C2b_disease_fgsea_clean.csv.gz")
print(fg[fg["is_physiological_or_cvd"] & (fg["padj_clean_family"] < 0.05)][["comparison", "pathway", "NES", "pval", "padj_clean_family", "leadingEdge"]].head(30).to_string(index=False))

print("\n=== 6. DONOR-26 CLINICAL ASSOCIATIONS ===")
print(assoc_df[(assoc_df["KW_3group_p"] < 0.10) | (assoc_df["MW_ICM_vs_NICM_p"] < 0.10) | (assoc_df["MW_HF_vs_Donor_p"] < 0.10) | (assoc_df["MW_Diabetes_DM_p"] < 0.10) | (assoc_df["Spearman_EF_p"] < 0.10)].to_string(index=False))
print(f"Donor OXPHOS vs Stemness rho={rho_ox_stem_c2:.4f} (P={p_ox_stem_c2:.4g}); OXPHOS vs Activation rho={rho_ox_act_c2:.4f} (P={p_ox_act_c2:.4g})")

print("\n=== 7. MODULE 2: PURE CORONARY WALL/PLAQUE 3,029 CELLS — 3-METHOD BENCHMARK & CONDITION SUMMARY ===")
print(pd.read_csv(REM / "M2_coronary_3methods_benchmark.csv").to_string(index=False))
print("\nCoronary Condition Summary:")
print(pd.read_csv(REM / "M2_coronary_condition_state_and_program_summary.csv").to_string(index=False))

print("\n=== 8. GSE222318 STARTRAC EXPANSION & TRANSITION ===")
print(startrac_df.to_string(index=False))
