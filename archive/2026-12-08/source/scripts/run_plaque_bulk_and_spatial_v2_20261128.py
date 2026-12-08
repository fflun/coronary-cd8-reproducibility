# -*- coding: utf-8 -*-
"""Unified, Audit-Compliant Revision Pipeline (v2) for Pathways A (Bulk + Niche) & B (Spatial).

Addresses every finding from independent audit (reports/斑块Bulk与空间结果独立复核_20261128_v1/复核意见.md):
  1. Single reproducible entrypoint generating ALL Bulk (B1-B5) and Spatial (S1-S5) tables + R0 gene manifest.
  2. Exact frozen R7_C2_NoCognate_41g signs documented (XCL1=-0.2139 negative; CTLA4=+0.1051 positive;
     GSE100927 lacks XCL1 -> 9 pos, 15 neg = 24 genes). Metric accurately named T25_Balance
     ("T-associated early-memory minus effector balance score", NOT "pure T" / "myeloid-free").
  3. Side-by-side E2_A vs E2_B vs T25_Balance sensitivity across ALL Bulk cohorts, BOTH paired GeoMx donors,
     and ALL 4 Visium sections.
  4. Bulk GSE163154 (43 specimens from 24 patients, patient IDs absent in GEO) explicitly flagged as
     Descriptive_Only (no formal unpaired p-values cited in inferential summaries or BH-FDR across the
     5 patient-proper cohorts); GSE43292 control accurately labeled "Macroscopically intact distant tissue (Stary I-II)".
  5. GeoMx CD45+CD4- segment explicitly flagged as single paired donor (S461591: 2 Adv vs 5 Plq; S461588: 1 Adv, 0 Plq)
     and mixed CD45+CD4- immune compartment (includes NK/myeloid).
  6. Visium zones accurately named "Adventitia-like" / "Media-like" / "Macrophage-enriched" (molecularly defined),
     S5 FDR computed separately for Mann-Whitney and section-adjusted OLS, and k=6 neighborhood associations
     evaluated PER SECTION with spatial block permutation (20 contiguous 2D quantile blocks, B=2,000 perms).

Strictly isolated under results/PLAQUE_BULK_AND_SPATIAL_REVISED_20261128_v2/ (prior v1/sealed runs untouched).
Pure Python/NumPy/Pandas/Math (zero scipy/sklearn).
"""

import csv
import gzip
import json
import math
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(r"C:\Users\CYZ20\Documents\单细胞测序")
sys.path.insert(0, str(ROOT / "scripts"))
from validate_plaque_bulk_20261128 import (  # noqa: E402
    bh_fdr,
    load_gse120521,
    load_gpl_map,
    logrank_test,
    mann_whitney_p,
    ols_coef_p,
    paired_ttest_and_sign,
    parse_series_matrix,
    t_pval_2sided,
    welch_ttest,
)

V1_BULK_DL = ROOT / "results" / "PLAQUE_BULK_VALIDATION_20261128_v1" / "downloads"
V1_SPAT_DL = ROOT / "results" / "PLAQUE_SPATIAL_VALIDATION_20261128_v1" / "downloads"
NICHE_CSV = ROOT / "results" / "tables" / "LUO_NICHE_REGULON_CLOSURE_v1" / "N1_coronary_26sample_ecosystem_proportions.csv"
PARAMS_CSV = ROOT / "results" / "tables" / "LUO_RNA_SURROGATE_BENCHMARK_v2" / "B4_v2_Frozen_Coronary_Model_Full_Deployment_Params.csv"

OUT_BASE = ROOT / "results" / "PLAQUE_BULK_AND_SPATIAL_REVISED_20261128_v2"
TAB = OUT_BASE / "tables"
FIG = OUT_BASE / "figures"
TAB.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)

# Exact panel definitions (both A and B E2 explicitly tracked side-by-side)
EARLY_MEM_7_A = ["TCF7", "LEF1", "CCR7", "SELL", "IL7R", "MAL", "LTB"]
EFF_CYTO_7_A = ["GZMK", "GZMB", "PRF1", "NKG7", "CCL5", "GNLY", "GZMA"]

EARLY_MEM_7_B = ["TCF7", "LEF1", "CCR7", "SELL", "IL7R", "MAL", "CD27"]
EFF_CYTO_7_B = ["GZMB", "GZMH", "PRF1", "GNLY", "NKG7", "GZMK", "CX3CR1"]

T25_GENE_SET = {
    "TCF7", "LEF1", "CCR7", "SELL", "MAL", "CD27", "CD28", "CXCR3", "XCL1",
    "GZMK", "GZMA", "CCL5", "IFNG", "PRF1", "GZMB", "GZMH", "GNLY", "NKG7",
    "CXCR6", "PDCD1", "TIGIT", "LAG3", "CTLA4", "TOX", "ITGAE",
}

STROMAL_NICHE = ["IL7", "CCL21", "CXCL12"]
CDC1_RECV = ["XCR1", "CLEC9A"]
CDC1_3G = ["XCR1", "CLEC9A", "BATF3"]
EFF_GZMB4 = ["GZMB", "PRF1", "GNLY", "NKG7"]
EFF_GZMK3 = ["GZMK", "CXCR6", "CCL5"]
MACRO_CORE_7G = ["SPP1", "TREM2", "APOE", "CD68", "TYROBP", "CTSS", "MMP9"]
ADVENTITIA_STRUCT_6G = ["DCN", "LUM", "C7", "CFD", "FBLN1", "COL14A1"]
MEDIA_SMC_4G = ["ACTA2", "TAGLN", "CNN1", "TPM2"]
CD8_LIN = ["CD8A", "CD8B"]
CD4_LIN = ["CD4"]
PANT_6G = ["CD3D", "CD3E", "TRAC", "CD2", "CD8A", "CD4"]

SINGLE_GENES_SPATIAL = [
    "TCF7", "CCR7", "SELL", "LEF1", "IL7R", "DPP4", "CCR5",
    "CD69", "FAS", "GZMB", "GZMK", "PRF1", "GNLY", "CD8A", "CD8B",
    "IL7", "CCL21", "CXCL12", "XCR1", "CLEC9A", "SPP1", "TREM2", "DCN", "ACTA2",
]


def load_frozen_weights():
    df = pd.read_csv(PARAMS_CSV)
    sub = df[df["model_id"] == "R7_C2_NoCognate_41g"].copy()
    w41 = {str(r["gene"]): float(r["beta"]) for _, r in sub.iterrows()}
    t25_pos = sorted([g for g, w in w41.items() if g in T25_GENE_SET and w > 0])
    t25_neg = sorted([g for g, w in w41.items() if g in T25_GENE_SET and w < 0])
    assert len(t25_pos) == 9 and len(t25_neg) == 16, f"Expected 9 pos / 16 neg, got {len(t25_pos)}/{len(t25_neg)}"
    assert "CTLA4" in t25_pos and "XCL1" in t25_neg, "Sign check failed for CTLA4/XCL1!"
    return w41, t25_pos, t25_neg


def spearman_r_p(x, y):
    x = np.asarray(x, dtype=float, copy=True)
    y = np.asarray(y, dtype=float, copy=True)
    m = np.isfinite(x) & np.isfinite(y)
    x, y = x[m], y[m]
    n = len(x)
    if n < 4:
        return np.nan, np.nan
    rx = pd.Series(x).rank().to_numpy(dtype=float, copy=True)
    ry = pd.Series(y).rank().to_numpy(dtype=float, copy=True)
    rx -= rx.mean()
    ry -= ry.mean()
    denom = math.sqrt(float((rx * rx).sum() * (ry * ry).sum()))
    if denom == 0:
        return np.nan, np.nan
    r = max(min(float((rx * ry).sum() / denom), 0.999999999), -0.999999999)
    t = r * math.sqrt((n - 2) / (1.0 - r * r))
    return r, t_pval_2sided(t, n - 2)


def zscore_1d(arr):
    a = np.asarray(arr, dtype=float, copy=True)
    sd = float(np.std(a, ddof=0))
    return np.zeros_like(a) if sd == 0 else (a - float(np.mean(a))) / sd


def compute_t25_from_df(expr_samples_x_genes, w41):
    """Zero-sum T-associated 25-gene balance (pos weights sum=+1, neg weights sum=-1 over available genes)."""
    cols = set(expr_samples_x_genes.columns)
    pos_w = {g: w for g, w in w41.items() if g in T25_GENE_SET and w > 0 and g in cols}
    neg_w = {g: w for g, w in w41.items() if g in T25_GENE_SET and w < 0 and g in cols}
    sp = sum(pos_w.values())
    sn = sum(abs(v) for v in neg_w.values())
    out = np.zeros(len(expr_samples_x_genes), dtype=float)
    for g, w in pos_w.items():
        out += (w / sp) * expr_samples_x_genes[g].to_numpy(dtype=float, copy=True)
    for g, w in neg_w.items():
        out += (w / sn) * expr_samples_x_genes[g].to_numpy(dtype=float, copy=True)
    return out, sorted(pos_w.keys()), sorted(neg_w.keys())


# ===================== PART 1: CORONARY 26-ARTERY NICHE (B1) =====================

def run_coronary26_niche():
    df = pd.read_csv(NICHE_CSV)
    # Match exact denominators used in T1: non-T ecosystem fractions (excluding T/CD8/Proliferating)
    compartments = [
        "BCells", "PlasmaCells", "CD4_Tconv", "CD4_Treg", "NK_Innate",
        "cDC1_XCR1_CLEC9A", "cDC2_CD1C", "pDC",
        "Macro_Foamy_TREM2", "Macro_Inflam_IL1B", "Macro_Resident_LYVE1", "Mono_CD14_CD16",
        "Mast", "Lymphatic", "Endothelium", "Fibroblast1", "Fibroblast2",
        "ModSMC", "SMCPericyte", "Glia",
    ]
    cd8_tot = (
        df["CD8_C2a_Naive"] + df["CD8_C2b_TrStem"] + df["CD8_GZMK_Trans"]
        + df["CD8_PRF1_GZMB_Cyto"] + df["CD8_Prolif"]
    ).to_numpy(dtype=float, copy=True)
    c2_tot = (df["CD8_C2a_Naive"] + df["CD8_C2b_TrStem"]).to_numpy(dtype=float, copy=True)
    non_cd8_tot = df[compartments].sum(axis=1).to_numpy(dtype=float, copy=True)

    targets = {
        "C2_of_CD8": c2_tot / np.maximum(cd8_tot, 1.0),
        "C2b_of_CD8": df["CD8_C2b_TrStem"].to_numpy(dtype=float, copy=True) / np.maximum(cd8_tot, 1.0),
        "C2a_of_CD8": df["CD8_C2a_Naive"].to_numpy(dtype=float, copy=True) / np.maximum(cd8_tot, 1.0),
        "C2b_of_C2": df["CD8_C2b_TrStem"].to_numpy(dtype=float, copy=True) / np.maximum(c2_tot, 1.0),
    }

    rng = np.random.default_rng(20261128)
    n_perm = 9999
    rows = []
    for tname, y in targets.items():
        ry = pd.Series(y).rank().to_numpy(dtype=float, copy=True)
        ry -= ry.mean()
        ry_norm = math.sqrt(float((ry * ry).sum()))
        sub_rows = []
        for comp in compartments:
            x = df[comp].to_numpy(dtype=float, copy=True) / np.maximum(non_cd8_tot, 1.0)
            rx = pd.Series(x).rank().to_numpy(dtype=float, copy=True)
            rx -= rx.mean()
            rx_norm = math.sqrt(float((rx * rx).sum()))
            rho = float((rx * ry).sum() / (rx_norm * ry_norm)) if rx_norm > 0 and ry_norm > 0 else np.nan
            # Vectorized permutation
            cnt_ge = 0
            for _ in range(n_perm):
                perm_ry = rng.permutation(ry)
                r_p = float((rx * perm_ry).sum() / (rx_norm * ry_norm))
                if abs(r_p) >= abs(rho) - 1e-12:
                    cnt_ge += 1
            p_perm = (cnt_ge + 1.0) / (n_perm + 1.0)
            sub_rows.append({"target": tname, "niche_compartment": comp, "spearman_rho": rho, "perm_p": p_perm})
        sdf = pd.DataFrame(sub_rows)
        sdf["BH_FDR"] = bh_fdr(sdf["perm_p"])
        rows.append(sdf)
    b1 = pd.concat(rows, ignore_index=True)
    b1.to_csv(TAB / "B1_Coronary26_Niche_v2.csv", index=False, encoding="utf-8-sig")
    print(f"[B1] Saved Coronary 26-artery niche correlations (n_rows={len(b1)}, min_FDR={b1['BH_FDR'].min():.4f})")
    return b1


# ===================== PART 2: 6 BULK PLAQUE COHORTS (B2-B5) =====================

def score_bulk_v2(mat: pd.DataFrame, w41: dict):
    mu = mat.mean(axis=1)
    sd = mat.std(axis=1, ddof=0).replace(0, np.nan)
    z = mat.sub(mu, axis=0).div(sd, axis=0)
    z_df = z.T.dropna(axis=1, how="any")  # samples x finite genes
    cols = set(z_df.columns)

    def mean_z(gl):
        pres = [g for g in gl if g in cols]
        return (z_df[pres].mean(axis=1).to_numpy(dtype=float, copy=True) if pres else np.full(len(z_df), np.nan)), pres

    p41 = sorted([g for g in w41 if g in cols])
    w41_vec = np.array([w41[g] for g in p41], dtype=float)
    e1 = (z_df[p41].to_numpy(dtype=float, copy=True) @ w41_vec) / float(np.sum(np.abs(w41_vec)))

    # Zero-sum 41g (all available) vs T25_Balance (25 T-associated genes)
    pos41 = {g: w41[g] for g in p41 if w41[g] > 0}
    neg41 = {g: w41[g] for g in p41 if w41[g] < 0}
    sp41, sn41 = sum(pos41.values()), sum(abs(v) for v in neg41.values())
    zs41 = np.zeros(len(z_df), dtype=float)
    for g, w in pos41.items():
        zs41 += (w / sp41) * z_df[g].to_numpy(dtype=float, copy=True)
    for g, w in neg41.items():
        zs41 += (w / sn41) * z_df[g].to_numpy(dtype=float, copy=True)

    t25_vals, t25_pos, t25_neg = compute_t25_from_df(z_df, w41)

    em_a, p_ema = mean_z(EARLY_MEM_7_A)
    ef_a, p_efa = mean_z(EFF_CYTO_7_A)
    em_b, p_emb = mean_z(EARLY_MEM_7_B)
    ef_b, p_efb = mean_z(EFF_CYTO_7_B)
    st_niche, p_st = mean_z(STROMAL_NICHE)
    cdc1, p_dc = mean_z(CDC1_RECV)
    cd8, p_cd8 = mean_z(CD8_LIN)
    cd4, p_cd4 = mean_z(CD4_LIN)

    scores = pd.DataFrame(
        {
            "E1_Frozen41g_Raw": e1,
            "ZeroSum_41g_All": zs41,
            "T25_Balance": t25_vals,
            "E2_A_Balance": em_a - ef_a,
            "E2_B_Balance": em_b - ef_b,
            "EarlyMem7_A": em_a,
            "EffCyto7_A": ef_a,
            "EarlyMem7_B": em_b,
            "EffCyto7_B": ef_b,
            "Stromal_IL7_CCL21_CXCL12": st_niche,
            "cDC1_XCR1_CLEC9A": cdc1,
            "Ctrl_CD8_AB": cd8,
            "Ctrl_CD4": cd4,
        },
        index=z_df.index,
    )
    avail = {
        "n41": len(p41),
        "t25_n_pos": len(t25_pos),
        "t25_n_neg": len(t25_neg),
        "t25_pos_genes": ";".join(t25_pos),
        "t25_neg_genes": ";".join(t25_neg),
        "t25_missing": ";".join(sorted(T25_GENE_SET - set(t25_pos) - set(t25_neg))),
        "e2a_missing": ";".join(sorted((set(EARLY_MEM_7_A) | set(EFF_CYTO_7_A)) - set(p_ema) - set(p_efa))),
        "e2b_missing": ";".join(sorted((set(EARLY_MEM_7_B) | set(EFF_CYTO_7_B)) - set(p_emb) - set(p_efb))),
    }
    return scores, avail


def eval_bulk_cohort(cohort, contrast, scores, is_case, pair_ids=None, extra_covs=None, descriptive_only=False):
    is_case = np.asarray(is_case, dtype=bool, copy=True)
    n_case, n_ctrl = int(is_case.sum()), int((~is_case).sum())
    rows = []
    for ep in scores.columns:
        y = scores[ep].to_numpy(dtype=float, copy=True)
        if not np.isfinite(y).all():
            continue
        if pair_ids is not None:
            tmp = pd.DataFrame({"y": y, "case": is_case, "pid": pair_ids})
            piv = tmp.pivot_table(index="pid", columns="case", values="y", aggfunc="mean").dropna()
            diff, d_eff, p_raw, n_neg, n_pairs = paired_ttest_and_sign(piv[True].to_numpy(), piv[False].to_numpy())
            p_mw = np.nan
            note = f"{n_neg}/{n_pairs} down" if diff < 0 else f"{n_pairs - n_neg}/{n_pairs} up"
            if ep not in ("Ctrl_CD8_AB", "Ctrl_CD4"):
                pids_dum = pd.get_dummies(pair_ids, drop_first=True, dtype=float).to_numpy()
                X = np.column_stack([
                    np.ones(len(y)), is_case.astype(float),
                    scores["Ctrl_CD8_AB"].to_numpy(float, copy=True),
                    scores["Ctrl_CD4"].to_numpy(float, copy=True),
                    pids_dum,
                ])
                adj_b, adj_p = ols_coef_p(y, X, col_idx=1)
            else:
                adj_b, adj_p = np.nan, np.nan
        else:
            diff, d_eff, p_raw = welch_ttest(y[is_case], y[~is_case])
            p_mw = mann_whitney_p(y[is_case], y[~is_case])
            note = f"n={n_case} vs {n_ctrl}"
            if ep not in ("Ctrl_CD8_AB", "Ctrl_CD4"):
                cols = [
                    np.ones(len(y)), is_case.astype(float),
                    scores["Ctrl_CD8_AB"].to_numpy(float, copy=True),
                    scores["Ctrl_CD4"].to_numpy(float, copy=True),
                ]
                if extra_covs is not None:
                    cols.append(extra_covs)
                adj_b, adj_p = ols_coef_p(y, np.column_stack(cols), col_idx=1)
            else:
                adj_b, adj_p = np.nan, np.nan

        if descriptive_only:
            # GSE163154: 43 lesions from 24 patients without GEO patient pairing map -> report descriptive effects only!
            p_raw_out, p_mw_out, adj_p_out = np.nan, np.nan, np.nan
            inf_status = "Descriptive_Only_UnpairedPatientMapMissing"
        else:
            p_raw_out, p_mw_out, adj_p_out = p_raw, p_mw, adj_p
            inf_status = "Inferential_PatientLevel"

        rows.append(
            {
                "cohort": cohort,
                "contrast": contrast,
                "inference_status": inf_status,
                "paired": pair_ids is not None,
                "n_case": n_case,
                "n_ctrl": n_ctrl,
                "endpoint": ep,
                "diff_case_minus_ctrl": diff,
                "effect_d": d_eff,
                "p_ttest": p_raw_out,
                "p_mw": p_mw_out,
                "adj_CD8_CD4_beta": adj_b if not descriptive_only else np.nan,
                "adj_CD8_CD4_p": adj_p_out,
                "note": note,
            }
        )
    return pd.DataFrame(rows)


def run_bulk_v2(w41):
    gpl_cache = {}
    def get_gpl(g):
        if g not in gpl_cache:
            gpl_cache[g] = load_gpl_map(g)
        return gpl_cache[g]

    all_res = []
    manifest_rows = []
    probe_rows = []
    sample_export = []

    def add_manifest(cohort_name, platform, n_spec, avail):
        manifest_rows.append({"dataset": cohort_name, "platform": platform, "n_specimens_or_spots": n_spec, **avail})

    # 1. GSE43292 (32 paired carotid atheroma vs macroscopically intact Stary I-II distant tissue)
    mat43, meta43, _ = parse_series_matrix(V1_BULK_DL / "GSE43292_series_matrix.txt.gz", get_gpl("GPL6244"), collapse="iqr")
    sc43, av43 = score_bulk_v2(mat43, w41)
    is_plq43 = meta43["char_2"].str.contains("Atheroma", case=False).to_numpy()
    pids43 = meta43["char_0"].str.replace("patient:", "", regex=False).str.strip().to_numpy()
    add_manifest("GSE43292", "Bulk_GPL6244", len(sc43), av43)
    all_res.append(eval_bulk_cohort("GSE43292", "Plaque vs Macroscopically Intact Distant Stary I-II (32 paired)", sc43, is_plq43, pair_ids=pids43))
    s43_out = sc43.copy(); s43_out["cohort"] = "GSE43292"; s43_out["group"] = np.where(is_plq43, "Plaque", "Intact_StaryI_II"); s43_out["pair_id"] = pids43
    sample_export.append(s43_out.reset_index().rename(columns={"index": "sample_id"}))
    # Mean collapse sensitivity
    mat43_m, _, _ = parse_series_matrix(V1_BULK_DL / "GSE43292_series_matrix.txt.gz", get_gpl("GPL6244"), collapse="mean")
    sc43_m, _ = score_bulk_v2(mat43_m, w41)
    probe_rows.append(eval_bulk_cohort("GSE43292_MeanCollapse", "Plaque vs Distant Stary I-II (32 paired)", sc43_m[["E1_Frozen41g_Raw", "T25_Balance", "E2_A_Balance", "E2_B_Balance", "Ctrl_CD8_AB", "Ctrl_CD4"]], is_plq43, pair_ids=pids43))

    # 2. GSE28829 (16 advanced vs 13 early carotid plaques)
    mat28, meta28, _ = parse_series_matrix(V1_BULK_DL / "GSE28829_series_matrix.txt.gz", get_gpl("GPL570"), collapse="iqr")
    sc28, av28 = score_bulk_v2(mat28, w41)
    is_adv28 = meta28["char_1"].str.contains("advanced", case=False).to_numpy()
    add_manifest("GSE28829", "Bulk_GPL570", len(sc28), av28)
    all_res.append(eval_bulk_cohort("GSE28829", "Advanced vs Early Plaque (16 vs 13)", sc28, is_adv28))
    mat28_m, _, _ = parse_series_matrix(V1_BULK_DL / "GSE28829_series_matrix.txt.gz", get_gpl("GPL570"), collapse="mean")
    sc28_m, _ = score_bulk_v2(mat28_m, w41)
    probe_rows.append(eval_bulk_cohort("GSE28829_MeanCollapse", "Advanced vs Early (16 vs 13)", sc28_m[["E1_Frozen41g_Raw", "T25_Balance", "E2_A_Balance", "E2_B_Balance", "Ctrl_CD8_AB", "Ctrl_CD4"]], is_adv28))

    # 3. GSE163154 (43 specimens from 24 patients, contains paired segments without patient IDs -> DESCRIPTIVE ONLY)
    mat16, meta16, _ = parse_series_matrix(V1_BULK_DL / "GSE163154_series_matrix.txt.gz", get_gpl("GPL6104"), collapse="iqr")
    sc16, av16 = score_bulk_v2(mat16, w41)
    is_iph16 = (meta16["char_0"].str.strip() == "classification: IPH").to_numpy()
    add_manifest("GSE163154", "Bulk_GPL6104", len(sc16), av16)
    all_res.append(eval_bulk_cohort("GSE163154", "IPH vs non-IPH (43 specimens / 24 patients, DESCRIPTIVE ONLY)", sc16, is_iph16, descriptive_only=True))

    # 4. GSE100927 (69 atherosclerotic vs 35 control arteries across 3 beds; missing XCL1 -> 24 genes for T25!)
    mat10, meta10, _ = parse_series_matrix(V1_BULK_DL / "GSE100927_series_matrix.txt.gz", get_gpl("GPL17077"), collapse="iqr")
    sc10, av10 = score_bulk_v2(mat10, w41)
    is_ath10 = meta10["char_0"].str.contains("Atherosclerotic", case=False).to_numpy()
    bed10 = meta10["char_0"].str.extract(r"(carotid|femoral|infra-popliteal)", flags=re.I)[0].str.lower().to_numpy()
    sex10 = (meta10["char_1"].str.contains("male", case=False) & ~meta10["char_1"].str.contains("female", case=False)).astype(float).to_numpy()
    bed_dum = pd.get_dummies(bed10, drop_first=True, dtype=float).to_numpy()
    add_manifest("GSE100927_All", "Bulk_GPL17077", len(sc10), av10)
    all_res.append(eval_bulk_cohort("GSE100927_All", "Athero vs Control (All 3 Beds, n=104)", sc10, is_ath10, extra_covs=np.column_stack([bed_dum, sex10])))
    mat10_m, _, _ = parse_series_matrix(V1_BULK_DL / "GSE100927_series_matrix.txt.gz", get_gpl("GPL17077"), collapse="mean")
    sc10_m, _ = score_bulk_v2(mat10_m, w41)
    probe_rows.append(eval_bulk_cohort("GSE100927_All_MeanCollapse", "Athero vs Control (n=104)", sc10_m[["E1_Frozen41g_Raw", "T25_Balance", "E2_A_Balance", "E2_B_Balance", "Ctrl_CD8_AB", "Ctrl_CD4"]], is_ath10, extra_covs=np.column_stack([bed_dum, sex10])))

    # 5. GSE120521 (4 paired unstable vs stable carotid regions, RNA-seq)
    mat12, meta12, _ = load_gse120521()
    sc12, av12 = score_bulk_v2(mat12, w41)
    is_unst12 = (meta12["group"] == "unstable").to_numpy()
    pids12 = meta12["pair_id"].to_numpy()
    add_manifest("GSE120521", "Bulk_RNAseq", len(sc12), av12)
    all_res.append(eval_bulk_cohort("GSE120521", "Unstable vs Stable Region (4 paired)", sc12, is_unst12, pair_ids=pids12))

    # 6. GSE21545 (126 Carotid plaques + 97 PBMC prospective follow-up)
    mat21, meta21, _ = parse_series_matrix(V1_BULK_DL / "GSE21545_series_matrix.txt.gz", get_gpl("GPL570"), collapse="iqr")
    is_plq21 = meta21["char_1"].str.contains("plaque", case=False).to_numpy()
    age21 = pd.to_numeric(meta21["char_2"].str.extract(r"(\d+\.?\d*)")[0], errors="coerce").to_numpy()
    time21 = pd.to_numeric(meta21["char_3"].str.extract(r"(\d+\.?\d*)")[0], errors="coerce").to_numpy()
    event21 = meta21["char_4"].str.contains("TRUE", case=False).to_numpy()

    surv_rows = []
    for label, mask in [("GSE21545_Plaque", is_plq21), ("GSE21545_PBMC", ~is_plq21)]:
        sc_sub, av_sub = score_bulk_v2(mat21.iloc[:, mask], w41)
        if label == "GSE21545_Plaque":
            add_manifest(label, "Bulk_GPL570", len(sc_sub), av_sub)
        ev, tm, ag = event21[mask], time21[mask], age21[mask]
        all_res.append(eval_bulk_cohort(label, f"Future Ischemic Event vs Event-Free ({ev.sum()} vs {(~ev).sum()})", sc_sub, ev, extra_covs=ag))
        for ep in ["E1_Frozen41g_Raw", "T25_Balance", "E2_A_Balance", "E2_B_Balance", "EarlyMem7_A", "EffCyto7_A", "Ctrl_CD8_AB"]:
            vals = sc_sub[ep].to_numpy(float, copy=True)
            hi = vals >= np.nanmedian(vals)
            z_lr, p_lr = logrank_test(tm, ev.astype(int), hi.astype(int))
            surv_rows.append(
                {
                    "cohort": label, "endpoint": ep, "n": len(vals), "events": int(ev.sum()),
                    "logrank_z_high_vs_low": z_lr, "logrank_p": p_lr,
                    "event_rate_high": float(ev[hi].mean()), "event_rate_low": float(ev[~hi].mean()),
                }
            )

    b2 = pd.concat(all_res, ignore_index=True)
    # BH-FDR strictly across the 5 patient-proper main cohorts (excluding GSE163154 descriptive-only!)
    proper5 = ["GSE43292", "GSE100927_All", "GSE28829", "GSE120521", "GSE21545_Plaque"]
    b2["BH_FDR_5proper_raw"] = np.nan
    b2["BH_FDR_5proper_adj"] = np.nan
    for ep in b2["endpoint"].unique():
        m = (b2["endpoint"] == ep) & (b2["cohort"].isin(proper5))
        b2.loc[m, "BH_FDR_5proper_raw"] = bh_fdr(b2.loc[m, "p_ttest"])
        b2.loc[m, "BH_FDR_5proper_adj"] = bh_fdr(b2.loc[m, "adj_CD8_CD4_p"])

    b2.to_csv(TAB / "B2_Bulk6Cohorts_Revised_v2.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(surv_rows).to_csv(TAB / "B3_GSE21545_LogRank_v2.csv", index=False, encoding="utf-8-sig")
    pd.concat(probe_rows, ignore_index=True).to_csv(TAB / "B5_Bulk_ProbeCollapse_v2.csv", index=False, encoding="utf-8-sig")
    pd.concat(sample_export, ignore_index=True).to_csv(TAB / "B4_GSE43292_PairedScores_v2.csv", index=False, encoding="utf-8-sig")
    print(f"[B2-B5] Saved revised Bulk tables (5 proper cohorts FDR + GSE163154 descriptive-only)")
    return b2, manifest_rows


# ===================== PART 3: SPATIAL (GEOMX + 4 VISIUM SECTIONS, S1-S5) =====================

def parse_dcc(path):
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        text = f.read()
    in_cs = False
    cnts = {}
    for raw in text.splitlines():
        s = raw.strip()
        if s == "<Code_Summary>":
            in_cs = True
            continue
        if s == "</Code_Summary>":
            break
        if in_cs and s:
            ps = s.split(",")
            if len(ps) >= 2:
                cnts[ps[0]] = int(ps[1])
    return cnts


def score_spatial_v2(expr_df, w41):
    cols = set(expr_df.columns)
    out = pd.DataFrame(index=expr_df.index)
    panels = {
        "EarlyMem7_A": EARLY_MEM_7_A,
        "EffCyto7_A": EFF_CYTO_7_A,
        "EarlyMem7_B": EARLY_MEM_7_B,
        "EffCyto7_B": EFF_CYTO_7_B,
        "Eff_GZMB4": EFF_GZMB4,
        "Eff_GZMK3": EFF_GZMK3,
        "Niche_IL7_CCL21_CXCL12": STROMAL_NICHE,
        "cDC1_3g": CDC1_3G,
        "MacroCore_7g": MACRO_CORE_7G,
        "Adventitia_Struct": ADVENTITIA_STRUCT_6G,
        "Media_SMC": MEDIA_SMC_4G,
        "CD8_Identity": CD8_LIN,
        "PanT_6g": PANT_6G,
    }
    for pname, gl in panels.items():
        pres = [g for g in gl if g in cols]
        out[pname] = expr_df[pres].mean(axis=1) if pres else np.nan
    out["E2_A_Balance"] = out["EarlyMem7_A"] - out["EffCyto7_A"]
    out["E2_B_Balance"] = out["EarlyMem7_B"] - out["EffCyto7_B"]

    t25_vals, t25_pos, t25_neg = compute_t25_from_df(expr_df, w41)
    out["T25_Balance"] = t25_vals

    avail = {
        "n41": sum(1 for g in w41 if g in cols),
        "t25_n_pos": len(t25_pos),
        "t25_n_neg": len(t25_neg),
        "t25_pos_genes": ";".join(t25_pos),
        "t25_neg_genes": ";".join(t25_neg),
        "t25_missing": ";".join(sorted(T25_GENE_SET - set(t25_pos) - set(t25_neg))),
        "e2a_missing": ";".join(sorted((set(EARLY_MEM_7_A) | set(EFF_CYTO_7_A)) - cols)),
        "e2b_missing": ";".join(sorted((set(EARLY_MEM_7_B) | set(EFF_CYTO_7_B)) - cols)),
    }
    return out, avail


def run_geomx_v2(w41, manifest_rows):
    with open(V1_SPAT_DL / "pkc" / "Hs_R_NGS_WTA_v1.0.pkc", "r", encoding="utf-8") as f:
        pkc = json.load(f)
    rts_to_gene = {}
    all_endo = set()
    for tgt in pkc["Targets"]:
        g, c = tgt["DisplayName"], tgt["CodeClass"]
        if "Negative" not in c:
            all_endo.add(g)
        for p in tgt["Probes"]:
            rts_to_gene[p["RTS_ID"]] = (g, c)
    all_endo = sorted(all_endo)

    with gzip.open(V1_SPAT_DL / "GSE277170-GPL18573_series_matrix.txt.gz", "rt", encoding="utf-8", errors="replace") as f:
        lines = [l.rstrip("\r\n") for l in f]
    sm = {}
    for l in lines:
        parts = [x.strip('"') for x in l.split("\t")]
        k = parts[0]
        if k in ("!Sample_geo_accession", "!Sample_title"):
            sm[k] = parts[1:]
        elif k == "!Sample_characteristics_ch1":
            ck = parts[1].split(":")[0].strip()
            sm[f"char_{ck}"] = [v.split(":", 1)[1].strip() if ":" in v else v for v in parts[1:]]
    dcc_map = {p.name.split("_")[0]: p for p in (V1_SPAT_DL / "gse277170").glob("*.dcc*")}

    meta_rows, recs = [], []
    for i, gsm in enumerate(sm["!Sample_geo_accession"]):
        title = sm["!Sample_title"][i]
        donor = title.split("_")[0]
        loc = sm["char_localisation"][i]
        sub_raw = sm["char_subset"][i]
        grade = sm["char_grade"][i]
        sub_clean = "CD45pos_CD4neg" if ("CD4-" in sub_raw and "CD45+" in sub_raw) else (
            "CD45pos_CD4pos" if ("CD4+" in sub_raw and "CD45+" in sub_raw) else "CD45neg_Control_or_Muscle"
        )
        cnts = parse_dcc(dcc_map[gsm])
        gsums = defaultdict(list)
        for rts, val in cnts.items():
            g, _ = rts_to_gene[rts]
            gsums[g].append(val)
        neg_vals = np.array(gsums.get("NegProbe-WTX", [0.0]), dtype=float)
        gdict = {g: float(np.mean(vs)) for g, vs in gsums.items() if g != "NegProbe-WTX"}
        full_vec = np.array([gdict.get(g, 0.0) for g in all_endo], dtype=float)
        q3 = float(np.percentile(full_vec, 75))
        tot_endo = float(full_vec.sum())
        recs.append(gdict)
        meta_rows.append(
            {
                "gsm": gsm, "title": title, "donor": donor, "roi": sm["char_roi"][i],
                "localisation": loc, "subset_raw": sub_raw, "subset_clean": sub_clean, "grade": grade,
                "total_endo_counts": tot_endo, "q3": q3, "neg_probe_median": float(np.median(neg_vals)),
            }
        )
    meta_df = pd.DataFrame(meta_rows)
    raw_df = pd.DataFrame(recs, index=meta_df["gsm"]).reindex(columns=all_endo, fill_value=0.0).fillna(0.0)
    imm_mask = meta_df["localisation"].isin(["Adventitia", "Plaque"]).to_numpy()
    med_q3 = float(np.median(meta_df.loc[imm_mask, "q3"]))

    q3_expr = pd.DataFrame(
        np.log2(raw_df.to_numpy(float, copy=True) / np.maximum(meta_df["q3"].to_numpy(float, copy=True), 1.0)[:, None] * med_q3 + 1.0),
        index=raw_df.index, columns=raw_df.columns,
    )
    cpm_expr = pd.DataFrame(
        np.log2(raw_df.to_numpy(float, copy=True) / np.maximum(meta_df["total_endo_counts"].to_numpy(float, copy=True), 1.0)[:, None] * 1e6 + 1.0),
        index=raw_df.index, columns=raw_df.columns,
    )

    q3_sc, av_g = score_spatial_v2(q3_expr, w41)
    cpm_sc, _ = score_spatial_v2(cpm_expr, w41)
    manifest_rows.append({"dataset": "GSE277170_GeoMx", "platform": "GeoMx_WTA", "n_specimens_or_spots": len(meta_df), **av_g})

    key_g = q3_expr[[g for g in SINGLE_GENES_SPATIAL if g in q3_expr.columns]].add_prefix("geneQ3_")
    s1 = pd.concat([meta_df.set_index("gsm"), q3_sc, cpm_sc.add_suffix("_CPM"), key_g], axis=1).reset_index()
    s1.to_csv(TAB / "S1_GSE277170_ROI_Scores_v2.csv", index=False, encoding="utf-8-sig")

    # S2: Layer tests (SameDonor 2 paired donors + CPM sensitivity + Single genes + descriptive CD45+CD4- single-donor audit)
    sig_feats = [
        "T25_Balance", "E2_A_Balance", "E2_B_Balance",
        "EarlyMem7_A", "EffCyto7_A", "EarlyMem7_B", "EffCyto7_B",
        "Eff_GZMB4", "Eff_GZMK3", "Niche_IL7_CCL21_CXCL12", "cDC1_3g",
        "MacroCore_7g", "Adventitia_Struct", "CD8_Identity",
    ]
    gene_feats = [f"geneQ3_{g}" for g in SINGLE_GENES_SPATIAL if f"geneQ3_{g}" in s1.columns]

    def run_stratum(df_sub, sname, feats, is_cpm=False, descriptive_only=False):
        adv = df_sub["localisation"] == "Adventitia"
        plq = df_sub["localisation"] == "Plaque"
        is_adv = adv.astype(float).to_numpy(float, copy=True)
        donors = sorted(df_sub["donor"].unique())
        X_cols = [np.ones(len(df_sub)), is_adv]
        if len(donors) > 1:
            for dn in donors[1:]:
                X_cols.append((df_sub["donor"] == dn).astype(float).to_numpy(float, copy=True))
        X_fe = np.column_stack(X_cols)
        cd8_col = "CD8_Identity_CPM" if is_cpm else "CD8_Identity"
        X_cd8 = np.column_stack([X_fe, df_sub[cd8_col].to_numpy(float, copy=True)])
        rows = []
        for f in feats:
            col = f"{f}_CPM" if (is_cpm and f"{f}_CPM" in df_sub.columns) else f
            a = df_sub.loc[adv, col].to_numpy(float, copy=True)
            b = df_sub.loc[plq, col].to_numpy(float, copy=True)
            diff, d_coh, p_w = welch_ttest(a, b)
            p_mw = mann_whitney_p(a, b)
            y = df_sub[col].to_numpy(float, copy=True)
            b_fe, p_fe = ols_coef_p(y, X_fe, col_idx=1) if not descriptive_only else (np.nan, np.nan)
            b_cd8, p_cd8 = ols_coef_p(y, X_cd8, col_idx=1) if (not descriptive_only and col != cd8_col) else (np.nan, np.nan)
            rows.append(
                {
                    "stratum": sname,
                    "feature_group": "single_gene" if f.startswith("geneQ3_") else "signature",
                    "feature": f.replace("geneQ3_", ""),
                    "n_donors_paired": sum(1 for d in donors if ((df_sub["donor"] == d) & adv).any() and ((df_sub["donor"] == d) & plq).any()),
                    "n_adv": int(adv.sum()), "n_plq": int(plq.sum()),
                    "adv_mean": float(a.mean()), "plq_mean": float(b.mean()),
                    "diff_adv_minus_plq": diff, "cohens_d": d_coh,
                    "p_welch": np.nan if descriptive_only else p_w,
                    "p_mann_whitney": np.nan if descriptive_only else p_mw,
                    "beta_donor_FE": b_fe, "p_donor_FE": p_fe,
                    "beta_donor_CD8_adj": b_cd8, "p_donor_CD8_adj": p_cd8,
                }
            )
        odf = pd.DataFrame(rows)
        for fg in odf["feature_group"].unique():
            m = odf["feature_group"] == fg
            odf.loc[m, "fdr_mw"] = bh_fdr(odf.loc[m, "p_mann_whitney"])
            odf.loc[m, "fdr_donor_FE"] = bh_fdr(odf.loc[m, "p_donor_FE"])
        return odf

    df_imm = s1[s1["localisation"].isin(["Adventitia", "Plaque"])].copy()
    df_same = df_imm[df_imm["donor"].isin(["S461591", "S461588"])].copy()
    df_s591_cd4neg = df_imm[(df_imm["donor"] == "S461591") & (df_imm["subset_clean"] == "CD45pos_CD4neg")].copy()

    s2 = pd.concat(
        [
            run_stratum(df_same, "1_SameDonor_2PairedHearts_Q3", sig_feats + gene_feats),
            run_stratum(df_same, "2_SameDonor_2PairedHearts_CPM", sig_feats, is_cpm=True),
            run_stratum(df_s591_cd4neg, "3_SingleDonor_S461591_CD45posCD4neg_DescriptiveOnly", sig_feats, descriptive_only=True),
        ],
        ignore_index=True,
    )
    s2.to_csv(TAB / "S2_GSE277170_Layer_Tests_v2.csv", index=False, encoding="utf-8-sig")

    # Per-specimen table rows for GeoMx paired donors
    spec_rows = []
    for dn in ["S461588", "S461591"]:
        sub = df_same[df_same["donor"] == dn]
        adv = sub[sub["localisation"] == "Adventitia"]
        plq = sub[sub["localisation"] == "Plaque"]
        spec_rows.append(
            {
                "specimen": f"Coronary_GeoMx_{dn}",
                "platform": "GeoMx_WTA_Q3",
                "n_adv": len(adv),
                "n_plq": len(plq),
                "diff_E2_A": float(adv["E2_A_Balance"].mean() - plq["E2_A_Balance"].mean()),
                "diff_E2_B": float(adv["E2_B_Balance"].mean() - plq["E2_B_Balance"].mean()),
                "diff_T25_Balance": float(adv["T25_Balance"].mean() - plq["T25_Balance"].mean()),
                "diff_EffCyto7_A": float(adv["EffCyto7_A"].mean() - plq["EffCyto7_A"].mean()),
                "diff_EffCyto7_B": float(adv["EffCyto7_B"].mean() - plq["EffCyto7_B"].mean()),
                "diff_CCL21": float(adv["geneQ3_CCL21"].mean() - plq["geneQ3_CCL21"].mean()),
            }
        )
    print(f"[GeoMx v2] Saved S1 & S2; paired donors={len(spec_rows)}")
    return s1, s2, spec_rows


def assign_spatial_blocks_2d(xy, nx=4, ny=5):
    """Assign spots into nx*ny contiguous spatial quantile blocks (preserving local spatial autocorrelation)."""
    n = len(xy)
    blocks = np.zeros(n, dtype=int)
    x_order = np.argsort(xy[:, 0], kind="mergesort")
    x_splits = np.array_split(x_order, nx)
    bid = 0
    for strip in x_splits:
        y_ord = strip[np.argsort(xy[strip, 1], kind="mergesort")]
        for chunk in np.array_split(y_ord, ny):
            blocks[chunk] = bid
            bid += 1
    return blocks, bid


def block_permutation_spearman(x_vals, y_vals, blocks, n_perm=2000, seed=20261128):
    """Spatially blocked permutation test: permute block-level assignments so neighboring spots move together."""
    r_obs, p_naive = spearman_r_p(x_vals, y_vals)
    if not np.isfinite(r_obs):
        return np.nan, np.nan, np.nan
    rng = np.random.default_rng(seed)
    rx = pd.Series(x_vals).rank().to_numpy(float, copy=True)
    ry = pd.Series(y_vals).rank().to_numpy(float, copy=True)
    rx -= rx.mean()
    ry -= ry.mean()
    denom = math.sqrt(float((rx * rx).sum() * (ry * ry).sum()))
    if denom == 0:
        return r_obs, p_naive, np.nan

    uniq_b = np.unique(blocks)
    # Build contiguous slices per block; shuffle block order & concatenate (re-indexed to spot array)
    b_indices = [np.where(blocks == b)[0] for b in uniq_b]
    # To keep exact length regardless of unequal block sizes (e.g. among PanT+ spots),
    # reorder blocks randomly and stack their ry values in the permuted block sequence.
    cnt_ge = 0
    for _ in range(n_perm):
        perm_ord = rng.permutation(len(b_indices))
        ry_perm = np.concatenate([ry[b_indices[k]] for k in perm_ord])
        # Map permuted contiguous block stream onto the original block-grouped order of rx
        rx_grp = np.concatenate(b_indices)
        r_p = float((rx[rx_grp] * ry_perm).sum() / denom)
        if abs(r_p) >= abs(r_obs) - 1e-12:
            cnt_ge += 1
    p_block = (cnt_ge + 1.0) / (n_perm + 1.0)
    return r_obs, p_naive, p_block


def run_visium_v2(w41, manifest_rows, spec_rows):
    vis_specs = [
        ("GSE243179_Coronary_S1", "Coronary", V1_SPAT_DL / "gse243179" / "GSM7780296_Sample_1", True),
        ("GSE243179_Coronary_S2", "Coronary", V1_SPAT_DL / "gse243179" / "GSM7780297_Sample_2", True),
        ("GSE241346_Carotid_S1", "Carotid", V1_SPAT_DL / "gse241346" / "GSM7727539_sample1", False),
        ("GSE241346_Carotid_S2", "Carotid", V1_SPAT_DL / "gse241346" / "GSM7727540_sample2", False),
    ]
    all_targets = sorted(
        set(EARLY_MEM_7_A) | set(EFF_CYTO_7_A) | set(EARLY_MEM_7_B) | set(EFF_CYTO_7_B)
        | set(w41.keys()) | set(STROMAL_NICHE) | set(CDC1_3G) | set(MACRO_CORE_7G)
        | set(ADVENTITIA_STRUCT_6G) | set(MEDIA_SMC_4G) | set(PANT_6G) | set(CD8_LIN)
        | set(EFF_GZMB4) | set(EFF_GZMK3)
    )

    sec_dfs = []
    for sec_id, bed, prefix, pos_v2 in vis_specs:
        feat_p = prefix.parent / (prefix.name + "_features.tsv.gz")
        bc_p = prefix.parent / (prefix.name + "_barcodes.tsv.gz")
        mtx_p = prefix.parent / (prefix.name + "_matrix.mtx.gz")
        pos_p = prefix.parent / (prefix.name + ("_tissue_positions.csv.gz" if pos_v2 else "_tissue_positions_list.csv.gz"))
        sf_p = prefix.parent / (prefix.name + "_scalefactors_json.json.gz")

        with gzip.open(feat_p, "rt", encoding="utf-8") as f:
            genes = [l.rstrip("\n").split("\t")[1] for l in f if l.strip()]
        with gzip.open(bc_p, "rt", encoding="utf-8") as f:
            bcs = [l.strip() for l in f if l.strip()]
        bc_idx = {b: i for i, b in enumerate(bcs)}

        pos_rows = {}
        with gzip.open(pos_p, "rt", encoding="utf-8") as f:
            r = csv.reader(f)
            if pos_v2:
                next(r)
            for row in r:
                if row[0] in bc_idx:
                    pos_rows[row[0]] = (int(row[1]), float(row[4]), float(row[5]))
        with gzip.open(sf_p, "rt", encoding="utf-8") as f:
            hires_sf = float(json.load(f)["tissue_hires_scalef"])

        tgt_set = set(all_targets)
        row_to_gene = {gi: g for gi, g in enumerate(genes, start=1) if g in tgt_set}
        pres_genes = sorted(set(row_to_gene.values()))
        n_bcs = len(bcs)
        tot_umi = np.zeros(n_bcs, dtype=float)
        gcounts = {g: np.zeros(n_bcs, dtype=float) for g in pres_genes}

        with gzip.open(mtx_p, "rt", encoding="utf-8") as f:
            hdr = False
            for line in f:
                if line.startswith("%"):
                    continue
                if not hdr:
                    hdr = True
                    continue
                gi_s, ci_s, v_s = line.split()
                gi, ci, val = int(gi_s), int(ci_s) - 1, float(v_s)
                tot_umi[ci] += val
                if gi in row_to_gene:
                    gcounts[row_to_gene[gi]][ci] += val

        keep, mlist = [], []
        for i, b in enumerate(bcs):
            in_t, pr, pc = pos_rows.get(b, (0, np.nan, np.nan))
            if in_t == 1 and tot_umi[i] >= 50:
                keep.append(i)
                mlist.append(
                    {
                        "section": sec_id, "vascular_bed": bed, "barcode": b,
                        "pxl_row": pr, "pxl_col": pc,
                        "x_hires": pc * hires_sf, "y_hires": pr * hires_sf, "total_umi": tot_umi[i],
                    }
                )
        keep = np.array(keep, dtype=int)
        meta = pd.DataFrame(mlist).set_index("barcode")
        denom = np.maximum(meta["total_umi"].to_numpy(float, copy=True), 1.0)
        raw_sub = {g: gcounts[g][keep] for g in pres_genes}
        cp10k = pd.DataFrame({g: np.log1p(v / denom * 10000.0) for g, v in raw_sub.items()}, index=meta.index)
        scores, av_v = score_spatial_v2(cp10k, w41)
        manifest_rows.append({"dataset": sec_id, "platform": "Visium_FFPE", "n_specimens_or_spots": len(meta), **av_v})

        cd8_umi = raw_sub["CD8A"] + raw_sub["CD8B"]
        pant_umi = cd8_umi + raw_sub["CD3D"] + raw_sub["CD3E"] + raw_sub["TRAC"] + raw_sub["CD2"]
        meta["is_CD8pos"] = (cd8_umi > 0).astype(int)
        meta["is_PanTpos"] = (pant_umi > 0).astype(int)
        meta["g_CCL21"] = cp10k["CCL21"].to_numpy(float, copy=True)

        # Molecularly defined zones (accurately labeled!)
        z_adv = zscore_1d(scores["Adventitia_Struct"])
        z_med = zscore_1d(scores["Media_SMC"])
        z_mac = zscore_1d(scores["MacroCore_7g"])
        z_names = np.array(["Adventitia_Like", "Media_Like", "Macrophage_Enriched"])
        meta["zone_molecular"] = z_names[np.argmax(np.column_stack([z_adv, z_med, z_mac]), axis=1)]

        sdf = pd.concat([meta, scores], axis=1).reset_index()

        # Assign 20 contiguous 2D spatial blocks on full section
        xy = sdf[["pxl_col", "pxl_row"]].to_numpy(float, copy=True)
        blocks, _ = assign_spatial_blocks_2d(xy, nx=4, ny=5)
        sdf["spatial_block_20"] = blocks

        # k=6 spatial neighbor means
        d2 = ((xy[:, None, :] - xy[None, :, :]) ** 2).sum(axis=2)
        np.fill_diagonal(d2, np.inf)
        nn_idx = np.argpartition(d2, kth=6, axis=1)[:, :6]
        for c in ["Niche_IL7_CCL21_CXCL12", "MacroCore_7g", "Adventitia_Struct"]:
            arr = sdf[c].to_numpy(float, copy=True)
            sdf[f"nbr6_{c}"] = arr[nn_idx].mean(axis=1)

        # Per-specimen sensitivity row (Pan-T spots: Adventitia_Like vs Macrophage_Enriched)
        pt = sdf[sdf["is_PanTpos"] == 1]
        adv_pt = pt[pt["zone_molecular"] == "Adventitia_Like"]
        mac_pt = pt[pt["zone_molecular"] == "Macrophage_Enriched"]
        spec_rows.append(
            {
                "specimen": sec_id,
                "platform": "Visium_PanT_Spots",
                "n_adv": len(adv_pt),
                "n_plq": len(mac_pt),
                "diff_E2_A": float(adv_pt["E2_A_Balance"].mean() - mac_pt["E2_A_Balance"].mean()),
                "diff_E2_B": float(adv_pt["E2_B_Balance"].mean() - mac_pt["E2_B_Balance"].mean()),
                "diff_T25_Balance": float(adv_pt["T25_Balance"].mean() - mac_pt["T25_Balance"].mean()),
                "diff_EffCyto7_A": float(adv_pt["EffCyto7_A"].mean() - mac_pt["EffCyto7_A"].mean()),
                "diff_EffCyto7_B": float(adv_pt["EffCyto7_B"].mean() - mac_pt["EffCyto7_B"].mean()),
                "diff_CCL21": float(adv_pt["g_CCL21"].mean() - mac_pt["g_CCL21"].mean()),
            }
        )
        sec_dfs.append(sdf)

    spots_all = pd.concat(sec_dfs, ignore_index=True)

    # S4: Per-section molecular zone summary
    s4_rows = []
    for sec_id, sdf in spots_all.groupby("section", sort=False):
        bed = sdf["vascular_bed"].iloc[0]
        for zn in ["Adventitia_Like", "Media_Like", "Macrophage_Enriched"]:
            sub = sdf[sdf["zone_molecular"] == zn]
            s4_rows.append(
                {
                    "section": sec_id, "vascular_bed": bed, "zone_molecular": zn,
                    "n_spots": len(sub), "n_CD8pos": int(sub["is_CD8pos"].sum()),
                    "n_PanTpos": int(sub["is_PanTpos"].sum()),
                    "mean_T25_Balance": float(sub["T25_Balance"].mean()),
                    "mean_E2_A": float(sub["E2_A_Balance"].mean()),
                    "mean_E2_B": float(sub["E2_B_Balance"].mean()),
                    "mean_EffCyto7_A": float(sub["EffCyto7_A"].mean()),
                    "mean_EffCyto7_B": float(sub["EffCyto7_B"].mean()),
                    "mean_Niche_3g": float(sub["Niche_IL7_CCL21_CXCL12"].mean()),
                }
            )
    pd.DataFrame(s4_rows).to_csv(TAB / "S4_Visium4Sections_Zone_Summary_v2.csv", index=False, encoding="utf-8-sig")

    # S5: Per-section AND pooled zone tests (separate FDR_mw and FDR_sec!) + PER-SECTION spatial block permutation!
    s5_rows = []
    zone_slices = [
        ("Carotid_CD8pos_Pooled", spots_all[(spots_all["vascular_bed"] == "Carotid") & (spots_all["is_CD8pos"] == 1)], True),
        ("Carotid_PanT_Pooled", spots_all[(spots_all["vascular_bed"] == "Carotid") & (spots_all["is_PanTpos"] == 1)], True),
        ("Coronary_PanT_Pooled", spots_all[(spots_all["vascular_bed"] == "Coronary") & (spots_all["is_PanTpos"] == 1)], True),
    ]
    for sec_id, sdf in spots_all.groupby("section", sort=False):
        zone_slices.append((f"{sec_id}_PanT", sdf[sdf["is_PanTpos"] == 1], False))
        if sdf["is_CD8pos"].sum() >= 20:
            zone_slices.append((f"{sec_id}_CD8pos", sdf[sdf["is_CD8pos"] == 1], False))

    z_feats = ["T25_Balance", "E2_A_Balance", "E2_B_Balance", "EffCyto7_A", "EffCyto7_B", "Eff_GZMB4", "EarlyMem7_A", "EarlyMem7_B"]
    for label, sub_df, sec_adj in zone_slices:
        comp = sub_df[sub_df["zone_molecular"].isin(["Adventitia_Like", "Macrophage_Enriched"])].copy()
        adv = comp["zone_molecular"] == "Adventitia_Like"
        mac = comp["zone_molecular"] == "Macrophage_Enriched"
        secs = sorted(comp["section"].unique())
        Xc = [np.ones(len(comp)), adv.astype(float).to_numpy(float, copy=True)]
        if sec_adj and len(secs) > 1:
            for sn in secs[1:]:
                Xc.append((comp["section"] == sn).astype(float).to_numpy(float, copy=True))
        X_mat = np.column_stack(Xc)
        for col in z_feats:
            a = comp.loc[adv, col].to_numpy(float, copy=True)
            b = comp.loc[mac, col].to_numpy(float, copy=True)
            diff, d_c, p_w = welch_ttest(a, b)
            p_mw = mann_whitney_p(a, b)
            b_s, p_s = ols_coef_p(comp[col].to_numpy(float, copy=True), X_mat, col_idx=1) if len(comp) >= 6 else (np.nan, np.nan)
            s5_rows.append(
                {
                    "analysis_type": "Zone_Contrast_AdvLike_vs_MacroEnriched",
                    "cohort_slice": label, "feature": col,
                    "n_adv_or_total": int(adv.sum()), "n_macro": int(mac.sum()),
                    "diff_adv_minus_macro": diff, "cohens_d": d_c,
                    "p_welch": p_w, "p_mann_whitney": p_mw,
                    "beta_section_adj": b_s, "p_section_adj": p_s,
                    "spearman_r": np.nan, "p_naive_spearman": np.nan, "p_block_perm_2000": np.nan,
                }
            )

    # Spatial block permutation PER SECTION on Pan-T spots (B=2,000 contiguous 2D block permutations)
    corr_pairs = [
        ("T25_Balance", "nbr6_MacroCore_7g"),
        ("T25_Balance", "nbr6_Adventitia_Struct"),
        ("EffCyto7_B", "nbr6_MacroCore_7g"),
        ("EffCyto7_A", "nbr6_MacroCore_7g"),
        ("EarlyMem7_A", "nbr6_Niche_IL7_CCL21_CXCL12"),
        ("EarlyMem7_B", "nbr6_Niche_IL7_CCL21_CXCL12"),
    ]
    for sec_id, sdf in spots_all.groupby("section", sort=False):
        pt = sdf[sdf["is_PanTpos"] == 1].copy()
        blks = pt["spatial_block_20"].to_numpy(int, copy=True)
        for f1, f2 in corr_pairs:
            r_obs, p_naive, p_blk = block_permutation_spearman(
                pt[f1].to_numpy(float, copy=True),
                pt[f2].to_numpy(float, copy=True),
                blks, n_perm=2000, seed=20261128,
            )
            s5_rows.append(
                {
                    "analysis_type": "PerSection_Spatial_BlockPerm_PanT",
                    "cohort_slice": f"{sec_id}_PanT", "feature": f"{f1}__vs__{f2}",
                    "n_adv_or_total": len(pt), "n_macro": np.nan,
                    "diff_adv_minus_macro": np.nan, "cohens_d": np.nan,
                    "p_welch": np.nan, "p_mann_whitney": np.nan,
                    "beta_section_adj": np.nan, "p_section_adj": np.nan,
                    "spearman_r": r_obs, "p_naive_spearman": p_naive, "p_block_perm_2000": p_blk,
                }
            )

    s5 = pd.DataFrame(s5_rows)
    m_z = s5["analysis_type"] == "Zone_Contrast_AdvLike_vs_MacroEnriched"
    for sl in s5.loc[m_z, "cohort_slice"].unique():
        ms = m_z & (s5["cohort_slice"] == sl)
        s5.loc[ms, "fdr_mw_within_slice"] = bh_fdr(s5.loc[ms, "p_mann_whitney"])
        s5.loc[ms, "fdr_sec_adj_within_slice"] = bh_fdr(s5.loc[ms, "p_section_adj"])
    m_bp = s5["analysis_type"] == "PerSection_Spatial_BlockPerm_PanT"
    for sl in s5.loc[m_bp, "cohort_slice"].unique():
        ms = m_bp & (s5["cohort_slice"] == sl)
        s5.loc[ms, "fdr_block_perm_within_sec"] = bh_fdr(s5.loc[ms, "p_block_perm_2000"])
    s5.to_csv(TAB / "S5_Visium4Sections_Tests_and_BlockPerm_v2.csv", index=False, encoding="utf-8-sig")

    # Save spot coords for plotting
    keep_cols = [
        "section", "vascular_bed", "barcode", "x_hires", "y_hires",
        "is_CD8pos", "is_PanTpos", "zone_molecular",
        "T25_Balance", "E2_A_Balance", "E2_B_Balance", "EffCyto7_A", "EffCyto7_B",
    ]
    spots_all[keep_cols].to_csv(TAB / "S6_Visium4Sections_PlotCoords_v2.csv.gz", index=False, compression="gzip")

    pd.DataFrame(spec_rows).to_csv(TAB / "S3_PerSpecimen_E2A_E2B_T25_Sensitivity_v2.csv", index=False, encoding="utf-8-sig")
    print(f"[Visium v2] Saved S3-S6 (with per-section spatial block permutation B=2000)")


def main():
    w41, t25_pos, t25_neg = load_frozen_weights()
    print(f"[Weights] R7_41g loaded. T25 pos(9)={t25_pos}; neg(16)={t25_neg}")
    run_coronary26_niche()
    _, manifest_rows = run_bulk_v2(w41)
    _, _, spec_rows = run_geomx_v2(w41, manifest_rows)
    run_visium_v2(w41, manifest_rows, spec_rows)
    pd.DataFrame(manifest_rows).to_csv(TAB / "R0_Gene_Panel_and_Availability_Manifest_v2.csv", index=False, encoding="utf-8-sig")
    print("\n[ALL DONE v2] Output tables in", TAB)


if __name__ == "__main__":
    main()
