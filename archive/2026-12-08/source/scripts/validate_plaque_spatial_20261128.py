# -*- coding: utf-8 -*-
"""Human Coronary & Carotid Spatial Transcriptomics Validation (Pathway B).

Datasets analyzed (strictly isolated under results/PLAQUE_SPATIAL_VALIDATION_20261128_v1):
  1. GSE277170 (Human Coronary Artery NanoString GeoMx WTA, n=55 ROIs across 3 donors:
     Adventitia, Plaque, Infiltrated muscle layer, Muscle, Negative control).
  2. GSE243179 (Human Coronary Artery Erosion Plaque 10x Visium FFPE, 2 sections:
     GSM7780296_Sample_1, GSM7780297_Sample_2).
  3. GSE241346 (Human Carotid Endarterectomy Plaque 10x Visium FFPE, 2 sections:
     GSM7727539_sample1, GSM7727540_sample2).

Pure Python/NumPy/Pandas/Math (zero scipy/sklearn).
"""

import csv
import gzip
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(r"C:\Users\CYZ20\Documents\单细胞测序")
sys.path.insert(0, str(ROOT / "scripts"))
from validate_plaque_bulk_20261128 import (  # noqa: E402
    bh_fdr,
    mann_whitney_p,
    norm_pval_2sided,
    ols_coef_p,
    t_pval_2sided,
    welch_ttest,
)

BASE = ROOT / "results" / "PLAQUE_SPATIAL_VALIDATION_20261128_v1"
DL = BASE / "downloads"
TAB = BASE / "tables"
TAB.mkdir(parents=True, exist_ok=True)

PARAMS_CSV = (
    ROOT
    / "results"
    / "tables"
    / "LUO_RNA_SURROGATE_BENCHMARK_v2"
    / "B4_v2_Frozen_Coronary_Model_Full_Deployment_Params.csv"
)

# Prespecified non-circular spatial & CD8 signatures
SIGNATURES = {
    "EarlyMem7": ["TCF7", "LEF1", "CCR7", "SELL", "MAL", "IL7R", "CD27"],
    "EffCyto7": ["GZMB", "GZMH", "PRF1", "GNLY", "NKG7", "GZMK", "CX3CR1"],
    "Eff_GZMB4": ["GZMB", "PRF1", "GNLY", "NKG7"],
    "Eff_GZMK3": ["GZMK", "CXCR6", "CCL5"],
    "Niche_IL7_CCL21_CXCL12": ["IL7", "CCL21", "CXCL12"],
    "cDC1_3g": ["XCR1", "CLEC9A", "BATF3"],
    "MacroCore_7g": ["SPP1", "TREM2", "APOE", "CD68", "TYROBP", "CTSS", "MMP9"],
    "CD8_Identity": ["CD8A", "CD8B"],
    "PanT_6g": ["CD3D", "CD3E", "TRAC", "CD2", "CD8A", "CD4"],
    "C2b_RNA_3g": ["CD69", "FAS", "CD44"],
    # Strictly structural layer definitions (NO IL7/CCL21/CXCL12/XCR1/SPP1 leakage into Adventitia!)
    "Adventitia_Struct": ["DCN", "LUM", "C7", "CFD", "FBLN1", "COL14A1"],
    "Media_SMC": ["ACTA2", "TAGLN", "CNN1", "TPM2"],
}

T_ONLY_25G = {
    "TCF7", "LEF1", "CCR7", "SELL", "MAL", "CD27", "CD28", "CXCR3", "XCL1",
    "GZMK", "GZMA", "CCL5", "IFNG", "PRF1", "GZMB", "GZMH", "GNLY", "NKG7",
    "CXCR6", "PDCD1", "TIGIT", "LAG3", "CTLA4", "TOX", "ITGAE",
}

SINGLE_GENES_TEST = [
    "TCF7", "CCR7", "SELL", "LEF1", "IL7R", "DPP4", "CCR5",
    "CD69", "FAS", "GZMB", "GZMK", "PRF1", "GNLY", "CD8A", "CD8B",
    "IL7", "CCL21", "CXCL12", "XCR1", "CLEC9A", "SPP1", "TREM2", "DCN", "ACTA2",
]


def load_frozen_weights():
    df = pd.read_csv(PARAMS_CSV)
    sub = df[df["model_id"] == "R7_C2_NoCognate_41g"].copy()
    w41 = {str(r["gene"]): float(r["beta"]) for _, r in sub.iterrows()}
    pos_raw = {g: w for g, w in w41.items() if g in T_ONLY_25G and w > 0}
    neg_raw = {g: w for g, w in w41.items() if g in T_ONLY_25G and w < 0}
    sp = sum(pos_raw.values())
    sn = sum(abs(v) for v in neg_raw.values())
    w_bal = {}
    for g, w in pos_raw.items():
        w_bal[g] = w / sp
    for g, w in neg_raw.items():
        w_bal[g] = w / sn
    return w41, w_bal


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
    r = float((rx * ry).sum() / denom)
    r = max(min(r, 0.999999999), -0.999999999)
    t = r * math.sqrt((n - 2) / (1.0 - r * r))
    return r, t_pval_2sided(t, n - 2)


def zscore_1d(arr):
    a = np.asarray(arr, dtype=float, copy=True)
    sd = float(np.std(a, ddof=0))
    if sd == 0:
        return np.zeros_like(a)
    return (a - float(np.mean(a))) / sd


def score_matrix(expr_df, w41, w_bal):
    """Compute signature means and linear scores on samples x genes DataFrame."""
    cols = set(expr_df.columns)
    out = pd.DataFrame(index=expr_df.index)
    for name, gl in SIGNATURES.items():
        pres = [g for g in gl if g in cols]
        out[name] = expr_df[pres].mean(axis=1) if pres else np.nan
    out["E2_Balance"] = out["EarlyMem7"] - out["EffCyto7"]

    # R7_41g_Raw & ZeroSum_T25_NoMyeloid (re-normalized if any gene missing)
    w41_p = {g: w for g, w in w41.items() if g in cols}
    raw_s = np.zeros(len(expr_df), dtype=float)
    for g, w in w41_p.items():
        raw_s += w * expr_df[g].to_numpy(dtype=float, copy=True)
    out["R7_41g_Raw"] = raw_s

    wb_pos = {g: w for g, w in w_bal.items() if g in cols and w > 0}
    wb_neg = {g: w for g, w in w_bal.items() if g in cols and w < 0}
    sp = sum(wb_pos.values()) or 1.0
    sn = sum(abs(v) for v in wb_neg.values()) or 1.0
    bal_s = np.zeros(len(expr_df), dtype=float)
    for g, w in wb_pos.items():
        bal_s += (w / sp) * expr_df[g].to_numpy(dtype=float, copy=True)
    for g, w in wb_neg.items():
        bal_s += (w / sn) * expr_df[g].to_numpy(dtype=float, copy=True)
    out["ZeroSum_T25_NoMyeloid"] = bal_s
    return out


# ===================== PART 1: GSE277170 Coronary GeoMx =====================

def parse_dcc(path):
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        text = f.read()
    secs = {}
    cur = None
    for s in text.splitlines():
        s = s.strip()
        if not s:
            continue
        if s.startswith("<") and not s.startswith("</"):
            cur = s.strip("<>")
            secs[cur] = []
        elif s.startswith("</"):
            cur = None
        elif cur is not None:
            secs[cur].append(s)
    cnts = {}
    for r in secs.get("Code_Summary", []):
        ps = r.split(",")
        if len(ps) >= 2:
            cnts[ps[0]] = int(ps[1])
    return cnts


def run_geomx(w41, w_bal):
    with open(DL / "pkc" / "Hs_R_NGS_WTA_v1.0.pkc", "r", encoding="utf-8") as f:
        pkc = json.load(f)
    rts_to_gene = {}
    all_endo_genes = set()
    for tgt in pkc["Targets"]:
        g = tgt["DisplayName"]
        c = tgt["CodeClass"]
        if "Negative" not in c:
            all_endo_genes.add(g)
        for p in tgt["Probes"]:
            rts_to_gene[p["RTS_ID"]] = (g, c)
    all_endo_genes = sorted(all_endo_genes)

    with gzip.open(
        DL / "GSE277170-GPL18573_series_matrix.txt.gz", "rt", encoding="utf-8", errors="replace"
    ) as f:
        lines = [l.rstrip("\r\n") for l in f]

    sm = {}
    for l in lines:
        parts = [x.strip('"') for x in l.split("\t")]
        key = parts[0]
        if key in ("!Sample_geo_accession", "!Sample_title"):
            sm[key] = parts[1:]
        elif key == "!Sample_characteristics_ch1":
            ck = parts[1].split(":")[0].strip()
            sm[f"char_{ck}"] = [v.split(":", 1)[1].strip() if ":" in v else v for v in parts[1:]]

    dcc_by_gsm = {p.name.split("_")[0]: p for p in (DL / "gse277170").glob("*.dcc*")}

    meta_rows = []
    endo_records = []
    for i, gsm in enumerate(sm["!Sample_geo_accession"]):
        title = sm["!Sample_title"][i]
        donor = title.split("_")[0]
        loc = sm["char_localisation"][i]
        sub_raw = sm["char_subset"][i]
        grade = sm["char_grade"][i]
        roi = sm["char_roi"][i]

        if "CD4-" in sub_raw and "CD45+" in sub_raw:
            sub_clean = "CD45pos_CD4neg"
        elif "CD4+" in sub_raw and "CD45+" in sub_raw:
            sub_clean = "CD45pos_CD4pos"
        else:
            sub_clean = "CD45neg_Control_or_Muscle"

        cnts = parse_dcc(dcc_by_gsm[gsm])
        gsums = defaultdict(list)
        for rts, val in cnts.items():
            g, _ = rts_to_gene[rts]
            gsums[g].append(val)

        neg_vals = np.array(gsums.get("NegProbe-WTX", [0.0]), dtype=float)
        gene_dict = {g: float(np.mean(vs)) for g, vs in gsums.items() if g != "NegProbe-WTX"}
        # Omitted probes in GeoMx DCC mean 0 counts; compute Q3 across full 18,676 endogenous PKC panel
        full_vec = np.array([gene_dict.get(g, 0.0) for g in all_endo_genes], dtype=float)
        q3 = float(np.percentile(full_vec, 75))
        tot_endo = float(full_vec.sum())
        neg_med = float(np.median(neg_vals))
        neg_gm = float(np.exp(np.mean(np.log(np.maximum(neg_vals, 0.5)))))
        endo_records.append(gene_dict)
        meta_rows.append(
            {
                "gsm": gsm,
                "title": title,
                "donor": donor,
                "roi": roi,
                "localisation": loc,
                "subset_raw": sub_raw,
                "subset_clean": sub_clean,
                "grade": grade,
                "total_endo_counts": tot_endo,
                "q3": q3,
                "neg_probe_median": neg_med,
                "neg_probe_geomean": neg_gm,
                "snr_q3_over_negmed": q3 / neg_med if neg_med > 0 else np.nan,
                "low_depth_q3_lt_5": int(q3 < 5.0),
            }
        )

    meta_df = pd.DataFrame(meta_rows)
    raw_df = pd.DataFrame(endo_records, index=meta_df["gsm"]).reindex(columns=all_endo_genes, fill_value=0.0).fillna(0.0)

    # Compute Q3 target scale from immune Adventitia/Plaque ROIs so scale preserves true raw magnitude
    imm_mask = meta_df["localisation"].isin(["Adventitia", "Plaque"]).to_numpy()
    med_q3 = float(np.median(meta_df.loc[imm_mask, "q3"]))
    q3_denom = np.maximum(meta_df["q3"].to_numpy(dtype=float, copy=True), 1.0)[:, None]
    cpm_denom = np.maximum(meta_df["total_endo_counts"].to_numpy(dtype=float, copy=True), 1.0)[:, None]

    q3_expr = pd.DataFrame(
        np.log2(raw_df.to_numpy(dtype=float, copy=True) / q3_denom * med_q3 + 1.0),
        index=raw_df.index,
        columns=raw_df.columns,
    )
    cpm_expr = pd.DataFrame(
        np.log2(raw_df.to_numpy(dtype=float, copy=True) / cpm_denom * 1e6 + 1.0),
        index=raw_df.index,
        columns=raw_df.columns,
    )

    q3_scores = score_matrix(q3_expr, w41, w_bal)
    cpm_scores = score_matrix(cpm_expr, w41, w_bal).add_suffix("_CPM")

    # Export key individual genes on Q3_log2 scale
    key_genes_df = q3_expr[[g for g in SINGLE_GENES_TEST if g in q3_expr.columns]].add_prefix("geneQ3_")
    s1 = pd.concat([meta_df.set_index("gsm"), q3_scores, cpm_scores, key_genes_df], axis=1).reset_index()
    s1.to_csv(TAB / "S1_GSE277170_ROI_Metadata_and_Scores.csv", index=False)

    # Verify gene coverage
    all_sig_genes = sorted({g for gl in SIGNATURES.values() for g in gl} | set(w41.keys()))
    miss_pkc = [g for g in all_sig_genes if g not in raw_df.columns]
    print(f"[GSE277170] ROIs={len(s1)}, immune(Adv+Plq)={imm_mask.sum()}, med_Q3_immune={med_q3:.1f}, missing_sig_genes={miss_pkc}")

    # S2: Adventitia vs Plaque tests across strata & sensitivity models
    core_features = [
        "EarlyMem7", "EffCyto7", "E2_Balance", "ZeroSum_T25_NoMyeloid", "R7_41g_Raw",
        "Eff_GZMB4", "Eff_GZMK3", "Niche_IL7_CCL21_CXCL12", "cDC1_3g",
        "MacroCore_7g", "CD8_Identity", "PanT_6g", "C2b_RNA_3g", "Adventitia_Struct",
    ]
    gene_features = [f"geneQ3_{g}" for g in SINGLE_GENES_TEST if f"geneQ3_{g}" in s1.columns]

    def run_stratum(df_sub, stratum_name, feats, is_cpm=False, adjust_donor=True):
        rows = []
        adv = df_sub["localisation"] == "Adventitia"
        plq = df_sub["localisation"] == "Plaque"
        is_adv = adv.astype(float).to_numpy(dtype=float, copy=True)
        donors = sorted(df_sub["donor"].unique())
        # Donor FE dummy columns (drop first donor)
        X_base = [np.ones(len(df_sub)), is_adv]
        if adjust_donor and len(donors) > 1:
            for dname in donors[1:]:
                X_base.append((df_sub["donor"] == dname).astype(float).to_numpy(dtype=float, copy=True))
        X_df = np.column_stack(X_base)

        cd8_col = "CD8_Identity_CPM" if is_cpm else "CD8_Identity"
        X_cd8 = np.column_stack([X_df, df_sub[cd8_col].to_numpy(dtype=float, copy=True)])

        for f in feats:
            col = f"{f}_CPM" if (is_cpm and f"{f}_CPM" in df_sub.columns) else f
            a_vals = df_sub.loc[adv, col].to_numpy(dtype=float, copy=True)
            b_vals = df_sub.loc[plq, col].to_numpy(dtype=float, copy=True)
            diff, d_cohen, p_t = welch_ttest(a_vals, b_vals)
            p_mw = mann_whitney_p(a_vals, b_vals)
            y = df_sub[col].to_numpy(dtype=float, copy=True)
            beta_fe, p_fe = ols_coef_p(y, X_df, col_idx=1)
            beta_cd8, p_cd8 = ols_coef_p(y, X_cd8, col_idx=1) if col != cd8_col else (np.nan, np.nan)
            rows.append(
                {
                    "stratum": stratum_name,
                    "feature_group": "single_gene" if f.startswith("geneQ3_") else "signature",
                    "feature": f.replace("geneQ3_", ""),
                    "n_adventitia": int(adv.sum()),
                    "n_plaque": int(plq.sum()),
                    "adv_mean": float(np.mean(a_vals)),
                    "plq_mean": float(np.mean(b_vals)),
                    "adv_median": float(np.median(a_vals)),
                    "plq_median": float(np.median(b_vals)),
                    "diff_adv_minus_plq": diff,
                    "cohens_d": d_cohen,
                    "p_welch": p_t,
                    "p_mann_whitney": p_mw,
                    "beta_donor_FE": beta_fe,
                    "p_donor_FE": p_fe,
                    "beta_donor_CD8_adj": beta_cd8,
                    "p_donor_CD8_adj": p_cd8,
                }
            )
        out_df = pd.DataFrame(rows)
        # FDR separately for primary signatures vs single genes
        for fg in out_df["feature_group"].unique():
            m = out_df["feature_group"] == fg
            out_df.loc[m, "fdr_mann_whitney"] = bh_fdr(out_df.loc[m, "p_mann_whitney"])
            out_df.loc[m, "fdr_donor_FE"] = bh_fdr(out_df.loc[m, "p_donor_FE"])
        return out_df

    df_imm = s1[s1["localisation"].isin(["Adventitia", "Plaque"])].copy()
    df_same = df_imm[df_imm["donor"].isin(["S461591", "S461588"])].copy()
    df_cd8seg = df_imm[df_imm["subset_clean"] == "CD45pos_CD4neg"].copy()
    df_cd4seg = df_imm[df_imm["subset_clean"] == "CD45pos_CD4pos"].copy()
    df_qc = df_same[df_same["q3"] >= 5.0].copy()

    s2_parts = [
        run_stratum(df_imm, "1_All_Immune_ROIs_3Donors", core_features + gene_features),
        run_stratum(df_same, "2_SameDonor_S461591_S461588", core_features + gene_features),
        run_stratum(df_cd8seg, "3_CD45pos_CD4neg_Segment", core_features),
        run_stratum(df_cd4seg, "4_CD45pos_CD4pos_Segment", core_features),
        run_stratum(df_qc, "5_Sensitivity_Q3ge5_SameDonor", core_features),
        run_stratum(df_same, "6_Sensitivity_CPM_SameDonor", core_features, is_cpm=True),
    ]
    s2 = pd.concat(s2_parts, ignore_index=True)
    s2.to_csv(TAB / "S2_GSE277170_Adventitia_vs_Plaque_Tests.csv", index=False)

    # S3: Adventitia grade progression (Normal -> Mild -> Moderate -> Severe)
    grade_map = {"Normal": 0, "Mild": 1, "Moderate": 2, "Severe": 3}
    df_adv = s1[(s1["localisation"] == "Adventitia") & (s1["grade"].isin(grade_map))].copy()
    df_adv["grade_num"] = df_adv["grade"].map(grade_map)
    s3_rows = []
    for f in core_features + ["geneQ3_TCF7", "geneQ3_CCR7", "geneQ3_SELL", "geneQ3_GZMB", "geneQ3_IL7", "geneQ3_CCL21", "geneQ3_CXCL12", "geneQ3_SPP1"]:
        r_all, p_all = spearman_r_p(df_adv["grade_num"], df_adv[f])
        # Sensitivity within Normal/Mild vs Moderate/Severe
        early_v = df_adv.loc[df_adv["grade"].isin(["Normal", "Mild"]), f].to_numpy(dtype=float, copy=True)
        adv_v = df_adv.loc[df_adv["grade"].isin(["Moderate", "Severe"]), f].to_numpy(dtype=float, copy=True)
        diff_hl, d_hl, p_hl = welch_ttest(adv_v, early_v)
        # Also Spearman excluding S461585 (only Normal+Mild, ultra low depth)
        df_adv_2d = df_adv[df_adv["donor"].isin(["S461591", "S461588"])]
        r_2d, p_2d = spearman_r_p(df_adv_2d["grade_num"], df_adv_2d[f])
        s3_rows.append(
            {
                "feature": f.replace("geneQ3_", ""),
                "n_Normal": int((df_adv["grade"] == "Normal").sum()),
                "n_Mild": int((df_adv["grade"] == "Mild").sum()),
                "n_Moderate": int((df_adv["grade"] == "Moderate").sum()),
                "n_Severe": int((df_adv["grade"] == "Severe").sum()),
                "med_Normal": float(df_adv.loc[df_adv["grade"] == "Normal", f].median()),
                "med_Mild": float(df_adv.loc[df_adv["grade"] == "Mild", f].median()),
                "med_Moderate": float(df_adv.loc[df_adv["grade"] == "Moderate", f].median()),
                "med_Severe": float(df_adv.loc[df_adv["grade"] == "Severe", f].median()),
                "spearman_r_all29": r_all,
                "p_spearman_all29": p_all,
                "diff_ModSev_vs_NormMild": diff_hl,
                "p_welch_ModSev_vs_NormMild": p_hl,
                "spearman_r_2donors20": r_2d,
                "p_spearman_2donors20": p_2d,
            }
        )
    s3 = pd.DataFrame(s3_rows)
    s3["fdr_spearman_all29"] = bh_fdr(s3["p_spearman_all29"])
    s3.to_csv(TAB / "S3_GSE277170_Adventitia_Grade_Trend.csv", index=False)


# ===================== PART 2: 4 Human Visium FFPE Sections =====================

VISIUM_SECTIONS = [
    ("GSE243179_Coronary_S1", "Coronary", DL / "gse243179" / "GSM7780296_Sample_1", True),
    ("GSE243179_Coronary_S2", "Coronary", DL / "gse243179" / "GSM7780297_Sample_2", True),
    ("GSE241346_Carotid_S1", "Carotid", DL / "gse241346" / "GSM7727539_sample1", False),
    ("GSE241346_Carotid_S2", "Carotid", DL / "gse241346" / "GSM7727540_sample2", False),
]


def load_visium_section(sec_id, bed, prefix, pos_v2, target_genes, w41, w_bal):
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
                pos_rows[row[0]] = (int(row[1]), int(row[2]), int(row[3]), float(row[4]), float(row[5]))

    with gzip.open(sf_p, "rt", encoding="utf-8") as f:
        sf = json.load(f)
    hires_sf = float(sf["tissue_hires_scalef"])

    tgt_set = set(target_genes)
    # Collect all 1-based row indices matching target gene symbol (sum duplicates if any)
    row_to_gene = {}
    present_genes = set()
    for gi, g in enumerate(genes, start=1):
        if g in tgt_set:
            row_to_gene[gi] = g
            present_genes.add(g)

    n_spots = len(bcs)
    tot_umi = np.zeros(n_spots, dtype=float)
    n_detected = np.zeros(n_spots, dtype=int)
    gcounts = {g: np.zeros(n_spots, dtype=float) for g in sorted(present_genes)}

    with gzip.open(mtx_p, "rt", encoding="utf-8") as f:
        header_done = False
        for line in f:
            if line.startswith("%"):
                continue
            if not header_done:
                header_done = True
                continue
            gi_s, ci_s, val_s = line.split()
            gi = int(gi_s)
            ci = int(ci_s) - 1
            val = float(val_s)
            tot_umi[ci] += val
            if val > 0:
                n_detected[ci] += 1
            if gi in row_to_gene:
                gcounts[row_to_gene[gi]][ci] += val

    # Filter to in_tissue == 1 and tot_umi >= 50
    keep_idx = []
    meta_list = []
    for i, b in enumerate(bcs):
        in_t, arow, acol, p_row, p_col = pos_rows.get(b, (0, -1, -1, np.nan, np.nan))
        if in_t == 1 and tot_umi[i] >= 50:
            keep_idx.append(i)
            meta_list.append(
                {
                    "section": sec_id,
                    "vascular_bed": bed,
                    "barcode": b,
                    "array_row": arow,
                    "array_col": acol,
                    "pxl_row_fullres": p_row,
                    "pxl_col_fullres": p_col,
                    "x_hires": p_col * hires_sf,
                    "y_hires": p_row * hires_sf,
                    "total_umi": tot_umi[i],
                    "n_genes": n_detected[i],
                }
            )
    keep_idx = np.array(keep_idx, dtype=int)
    meta = pd.DataFrame(meta_list).set_index("barcode")
    denom = np.maximum(meta["total_umi"].to_numpy(dtype=float, copy=True), 1.0)
    raw_sub = {g: gcounts[g][keep_idx] for g in sorted(present_genes)}
    cp10k_log = pd.DataFrame(
        {g: np.log1p(v / denom * 10000.0) for g, v in raw_sub.items()},
        index=meta.index,
    )
    scores = score_matrix(cp10k_log, w41, w_bal)

    # T-cell positivity flags from raw UMI counts
    cd8_umi = raw_sub.get("CD8A", np.zeros(len(keep_idx))) + raw_sub.get("CD8B", np.zeros(len(keep_idx)))
    pant_umi = cd8_umi + sum(
        raw_sub.get(g, np.zeros(len(keep_idx))) for g in ("CD3D", "CD3E", "TRAC", "CD2")
    )
    meta["is_CD8pos"] = (cd8_umi > 0).astype(int)
    meta["is_PanTpos"] = (pant_umi > 0).astype(int)
    meta["cd8_umi"] = cd8_umi
    for g in ("IL7", "CCL21", "CXCL12", "TCF7", "CCR7", "SELL", "GZMB", "GZMK", "SPP1", "TREM2", "DCN", "ACTA2", "XCR1", "CLEC9A"):
        if g in cp10k_log.columns:
            meta[f"g_{g}"] = cp10k_log[g].to_numpy(dtype=float, copy=True)

    # Non-circular Z-score dominant structural zone
    z_adv = zscore_1d(scores["Adventitia_Struct"].to_numpy(dtype=float, copy=True))
    z_med = zscore_1d(scores["Media_SMC"].to_numpy(dtype=float, copy=True))
    z_mac = zscore_1d(scores["MacroCore_7g"].to_numpy(dtype=float, copy=True))
    z_mat = np.column_stack([z_adv, z_med, z_mac])
    z_names = np.array(["Adventitia_Struct", "Media_SMC", "Plaque_MacroCore"])
    best_i = np.argmax(z_mat, axis=1)
    best_v = z_mat[np.arange(len(keep_idx)), best_i]
    sorted_v = np.sort(z_mat, axis=1)
    margin = sorted_v[:, 2] - sorted_v[:, 1]
    zone = z_names[best_i].copy()
    zone_strict = np.where(margin >= 0.25, zone, "Borderline")

    meta["z_Adv"] = z_adv
    meta["z_Media"] = z_med
    meta["z_MacroCore"] = z_mac
    meta["zone"] = zone
    meta["zone_strict"] = zone_strict

    # Combine coordinates + scores
    spot_df = pd.concat([meta, scores], axis=1).reset_index()

    # Spatial k=6 nearest neighbor averages (excluding self, within section pixel coordinates)
    xy = spot_df[["pxl_col_fullres", "pxl_row_fullres"]].to_numpy(dtype=float, copy=True)
    # Euclidean distance matrix (N<=2615, ~50MB max - very fast in NumPy)
    d2 = ((xy[:, None, :] - xy[None, :, :]) ** 2).sum(axis=2)
    np.fill_diagonal(d2, np.inf)
    nn_idx = np.argpartition(d2, kth=6, axis=1)[:, :6]
    for col in ["Niche_IL7_CCL21_CXCL12", "cDC1_3g", "MacroCore_7g", "Adventitia_Struct", "Media_SMC", "EarlyMem7", "EffCyto7", "E2_Balance"]:
        arr = spot_df[col].to_numpy(dtype=float, copy=True)
        spot_df[f"nbr6_{col}"] = arr[nn_idx].mean(axis=1)

    return spot_df, present_genes


def run_visium(w41, w_bal):
    all_targets = sorted(
        {g for gl in SIGNATURES.values() for g in gl}
        | set(w41.keys())
        | set(SINGLE_GENES_TEST)
        | {"CD2", "CD3D", "CD3E", "TRAC", "CD4"}
    )
    sec_dfs = []
    for sec_id, bed, prefix, pos_v2 in VISIUM_SECTIONS:
        sdf, pres = load_visium_section(sec_id, bed, prefix, pos_v2, all_targets, w41, w_bal)
        miss = [g for g in all_targets if g not in pres]
        print(
            f"[Visium {sec_id}] spots={len(sdf)}, CD8+={sdf['is_CD8pos'].sum()}, PanT+={sdf['is_PanTpos'].sum()}, "
            f"zones={dict(Counter(sdf['zone']))}, missing={miss}"
        )
        sec_dfs.append(sdf)

    spots_all = pd.concat(sec_dfs, ignore_index=True)

    # S4: Zone-level spatial composition & gene programs across all 4 sections
    s4_rows = []
    feats_vis = [
        "Niche_IL7_CCL21_CXCL12", "cDC1_3g", "MacroCore_7g", "Adventitia_Struct", "Media_SMC",
        "EarlyMem7", "EffCyto7", "E2_Balance", "ZeroSum_T25_NoMyeloid", "Eff_GZMB4", "Eff_GZMK3",
        "g_IL7", "g_CCL21", "g_CXCL12",
    ]
    for sec_id, sdf in spots_all.groupby("section", sort=False):
        bed = sdf["vascular_bed"].iloc[0]
        for zname in ["Adventitia_Struct", "Media_SMC", "Plaque_MacroCore"]:
            sub = sdf[sdf["zone"] == zname]
            row = {
                "section": sec_id,
                "vascular_bed": bed,
                "zone": zname,
                "n_spots": len(sub),
                "pct_spots": len(sub) / len(sdf) * 100.0,
                "n_CD8pos": int(sub["is_CD8pos"].sum()),
                "pct_CD8pos": float(sub["is_CD8pos"].mean() * 100.0) if len(sub) else np.nan,
                "n_PanTpos": int(sub["is_PanTpos"].sum()),
                "pct_PanTpos": float(sub["is_PanTpos"].mean() * 100.0) if len(sub) else np.nan,
                "pct_IL7pos": float((sub["g_IL7"] > 0).mean() * 100.0) if len(sub) else np.nan,
                "pct_CCL21pos": float((sub["g_CCL21"] > 0).mean() * 100.0) if len(sub) else np.nan,
            }
            for f in feats_vis:
                row[f"mean_{f}"] = float(sub[f].mean()) if len(sub) else np.nan
            s4_rows.append(row)
    pd.DataFrame(s4_rows).to_csv(TAB / "S4_Visium4Sections_Zone_Summary.csv", index=False)

    # S5: Statistical tests (Adventitia_Struct vs Plaque_MacroCore) & k=6 colocalization
    s5_rows = []
    # Pooled by vascular bed (Section-adjusted OLS) + individual sections
    subsets_for_test = [
        ("Coronary_AllSpots_Pooled", spots_all[spots_all["vascular_bed"] == "Coronary"], True),
        ("Carotid_AllSpots_Pooled", spots_all[spots_all["vascular_bed"] == "Carotid"], True),
        ("Carotid_CD8posSpots_Pooled", spots_all[(spots_all["vascular_bed"] == "Carotid") & (spots_all["is_CD8pos"] == 1)], True),
        ("Coronary_PanTposSpots_Pooled", spots_all[(spots_all["vascular_bed"] == "Coronary") & (spots_all["is_PanTpos"] == 1)], True),
        ("Carotid_PanTposSpots_Pooled", spots_all[(spots_all["vascular_bed"] == "Carotid") & (spots_all["is_PanTpos"] == 1)], True),
    ]
    for sec_id, sdf in spots_all.groupby("section", sort=False):
        subsets_for_test.append((f"{sec_id}_AllSpots", sdf, False))

    test_cols = [
        "Niche_IL7_CCL21_CXCL12", "g_IL7", "g_CCL21", "g_CXCL12",
        "cDC1_3g", "EarlyMem7", "EffCyto7", "E2_Balance", "ZeroSum_T25_NoMyeloid",
        "Eff_GZMB4", "Eff_GZMK3", "nbr6_Niche_IL7_CCL21_CXCL12", "nbr6_MacroCore_7g",
    ]
    for label, sub_df, sec_adj in subsets_for_test:
        comp = sub_df[sub_df["zone"].isin(["Adventitia_Struct", "Plaque_MacroCore"])].copy()
        adv = comp["zone"] == "Adventitia_Struct"
        plq = comp["zone"] == "Plaque_MacroCore"
        is_adv = adv.astype(float).to_numpy(dtype=float, copy=True)
        secs = sorted(comp["section"].unique())
        X_cols = [np.ones(len(comp)), is_adv]
        if sec_adj and len(secs) > 1:
            for sname in secs[1:]:
                X_cols.append((comp["section"] == sname).astype(float).to_numpy(dtype=float, copy=True))
        X_mat = np.column_stack(X_cols)
        for col in test_cols:
            a = comp.loc[adv, col].to_numpy(dtype=float, copy=True)
            b = comp.loc[plq, col].to_numpy(dtype=float, copy=True)
            diff, d_coh, p_w = welch_ttest(a, b)
            p_mw = mann_whitney_p(a, b)
            beta_s, p_s = ols_coef_p(comp[col].to_numpy(dtype=float, copy=True), X_mat, col_idx=1) if len(comp) >= 6 else (np.nan, np.nan)
            s5_rows.append(
                {
                    "analysis_type": "Zone_Contrast_Adv_vs_Plaque",
                    "cohort_slice": label,
                    "feature": col.replace("g_", ""),
                    "n_adv": int(adv.sum()),
                    "n_plaque": int(plq.sum()),
                    "adv_mean": float(np.mean(a)) if len(a) else np.nan,
                    "plq_mean": float(np.mean(b)) if len(b) else np.nan,
                    "diff_adv_minus_plq": diff,
                    "cohens_d": d_coh,
                    "p_welch": p_w,
                    "p_mann_whitney": p_mw,
                    "beta_section_adj": beta_s,
                    "p_section_adj": p_s,
                    "spearman_r": np.nan,
                }
            )

    # Spatial k=6 neighborhood correlations across T-cell spots and all tissue spots
    corr_slices = [
        ("Coronary_AllSpots_Pooled", spots_all[spots_all["vascular_bed"] == "Coronary"]),
        ("Carotid_AllSpots_Pooled", spots_all[spots_all["vascular_bed"] == "Carotid"]),
        ("Coronary_PanTposSpots_Pooled", spots_all[(spots_all["vascular_bed"] == "Coronary") & (spots_all["is_PanTpos"] == 1)]),
        ("Carotid_CD8posSpots_Pooled", spots_all[(spots_all["vascular_bed"] == "Carotid") & (spots_all["is_CD8pos"] == 1)]),
        ("Carotid_PanTposSpots_Pooled", spots_all[(spots_all["vascular_bed"] == "Carotid") & (spots_all["is_PanTpos"] == 1)]),
    ]
    corr_pairs = [
        ("E2_Balance", "nbr6_Niche_IL7_CCL21_CXCL12"),
        ("E2_Balance", "nbr6_Adventitia_Struct"),
        ("E2_Balance", "nbr6_MacroCore_7g"),
        ("ZeroSum_T25_NoMyeloid", "nbr6_Niche_IL7_CCL21_CXCL12"),
        ("ZeroSum_T25_NoMyeloid", "nbr6_MacroCore_7g"),
        ("EarlyMem7", "nbr6_Niche_IL7_CCL21_CXCL12"),
        ("EffCyto7", "nbr6_MacroCore_7g"),
        ("cDC1_3g", "nbr6_Niche_IL7_CCL21_CXCL12"),
        ("Niche_IL7_CCL21_CXCL12", "Adventitia_Struct"),
        ("Niche_IL7_CCL21_CXCL12", "MacroCore_7g"),
    ]
    for label, sub_df in corr_slices:
        for f1, f2 in corr_pairs:
            r, p = spearman_r_p(sub_df[f1], sub_df[f2])
            s5_rows.append(
                {
                    "analysis_type": "Spatial_Neighbor_Spearman",
                    "cohort_slice": label,
                    "feature": f"{f1}__vs__{f2}",
                    "n_adv": len(sub_df),
                    "n_plaque": np.nan,
                    "adv_mean": np.nan,
                    "plq_mean": np.nan,
                    "diff_adv_minus_plq": np.nan,
                    "cohens_d": np.nan,
                    "p_welch": p,
                    "p_mann_whitney": p,
                    "beta_section_adj": np.nan,
                    "p_section_adj": np.nan,
                    "spearman_r": r,
                }
            )

    s5 = pd.DataFrame(s5_rows)
    for atype in s5["analysis_type"].unique():
        m = s5["analysis_type"] == atype
        s5.loc[m, "fdr"] = bh_fdr(s5.loc[m, "p_mann_whitney"])
    s5.to_csv(TAB / "S5_Visium4Sections_Spatial_Colocalization.csv", index=False)

    # Save spot coordinates & key scores for figure generation
    plot_cols = [
        "section", "vascular_bed", "barcode", "x_hires", "y_hires",
        "total_umi", "is_CD8pos", "is_PanTpos", "zone", "zone_strict",
        "Adventitia_Struct", "Media_SMC", "MacroCore_7g",
        "Niche_IL7_CCL21_CXCL12", "EarlyMem7", "EffCyto7", "E2_Balance", "ZeroSum_T25_NoMyeloid",
        "g_IL7", "g_CCL21", "g_CXCL12",
    ]
    spots_all[plot_cols].to_csv(TAB / "S6_Visium4Sections_Spot_Coords_and_Scores.csv.gz", index=False, compression="gzip")


def main():
    w41, w_bal = load_frozen_weights()
    run_geomx(w41, w_bal)
    run_visium(w41, w_bal)
    print("\n[DONE] Saved all S1-S6 spatial validation tables to", TAB)


if __name__ == "__main__":
    main()
