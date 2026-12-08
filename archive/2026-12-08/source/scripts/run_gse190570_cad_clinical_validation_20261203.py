# -*- coding: utf-8 -*-
"""Pre-specified clinical validation in human CAD PBMC CITE-seq (GSE190570, n=40 patients).

Key methodological safeguards (no p-hacking, full plate-batch control):
1. Strict dual-modality Pure CD8+ T cell purification (ADT CD3/CD8/CD4/CD14/CD19/CD20/CD56 + RNA CD4==0).
2. Explicit audit of Plate_ID x Group imbalance (Plate1and2 = 8H/0L, Plate3and4 = 0H/8L,
   Mixed plates Plate5and6 + Plate7and8 + Plate9and10 = 14H/10L, total n=24 mixed).
3. Per-plate ADT valley/GMM normalization AND cell-wise CLR + within-patient reference-normalized scores.
4. Pre-specified clinical endpoints:
   - Primary 1: Surface CD127 (IL7R) protein + RNA IL7R/STAT5A/BCL2 in Early CD8 (and neighboring CD8 states)
   - Primary 2: Canonical CD8 subset proportions (Early_RNA, Naive, T_SCM [CCR7+CD45RA+CD95+], T_CM, T_EM, T_EMRA, Cyto_Eff)
   - Secondary: Pre-specified surface phenotype panel inside Early CD8 (CD95, CD69, CD45RO, CD45RA, CD197, CD27, CD195/CCR5, CD279/PD-1, CD183/CXCR3, HLA-DR, CD38, CD25) with BH-FDR.
5. Four orthogonal statistical layers for EVERY endpoint:
   (a) All 40 unadjusted (High_CVD n=22 vs Low_CVD n=18, Mann-Whitney + Spearman vs Gensini)
   (b) All 40 OLS with Plate_ID FE + Age + Diabetes + Statin (+ within-plate Gensini)
   (c) Mixed-plates-only (n=24: 14H vs 10L) OLS with Plate_ID FE + Age + Diabetes + Statin
   (d) Within-High_CVD continuous Gensini (n=22, 32-150) + Diabetes (n=17 vs 23, Plate-FE adjusted).

Outputs strictly to:
  C:\\Users\\CYZ20\\Documents\\单细胞测序\\results\\CLINICAL_CAD_PBMC_CITESEQ_GSE190570_20261203_v1\\
"""

from pathlib import Path
import math
import numpy as np
import pandas as pd

ROOT = Path(r"C:\Users\CYZ20\Documents\单细胞测序")
RAW_DIR = ROOT / "data" / "raw" / "GSE190570_CAD_PBMC_CITEseq"
OUT_DIR = ROOT / "results" / "CLINICAL_CAD_PBMC_CITESEQ_GSE190570_20261203_v1"
TBL_DIR = OUT_DIR / "tables"
FIG_DIR = OUT_DIR / "figures"
TBL_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)


# ---------- Exact Pure-Python Statistical Helpers (no scipy dependency) ----------

def _betacf(a, b, x):
    MAXIT = 200
    EPS = 3e-12
    FPMIN = 1e-30
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < FPMIN:
        d = FPMIN
    d = 1.0 / d
    h = d
    for m in range(1, MAXIT + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < FPMIN:
            d = FPMIN
        c = 1.0 + aa / c
        if abs(c) < FPMIN:
            c = FPMIN
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < FPMIN:
            d = FPMIN
        c = 1.0 + aa / c
        if abs(c) < FPMIN:
            c = FPMIN
        d = 1.0 / d
        del_h = d * c
        h *= del_h
        if abs(del_h - 1.0) < EPS:
            break
    return h


def betainc(a, b, x):
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    bt = math.exp(
        math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
        + a * math.log(x) + b * math.log(1.0 - x)
    )
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def t_twosided_p(t_stat, df):
    if df <= 0 or not np.isfinite(t_stat):
        return np.nan
    x = df / (df + t_stat * t_stat)
    return float(min(1.0, max(0.0, betainc(df / 2.0, 0.5, x))))


def norm_twosided_p(z):
    if not np.isfinite(z):
        return np.nan
    return float(math.erfc(abs(z) / math.sqrt(2.0)))


def rankdata_avg(x):
    x = np.asarray(x, dtype=float)
    order = np.argsort(x)
    ranks = np.empty_like(x, dtype=float)
    n = len(x)
    i = 0
    while i < n:
        j = i
        while j + 1 < n and x[order[j + 1]] == x[order[i]]:
            j += 1
        avg_rank = 0.5 * (i + j) + 1.0
        ranks[order[i:j + 1]] = avg_rank
        i = j + 1
    return ranks


def mannwhitney_u(x, y):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    x = x[np.isfinite(x)]
    y = y[np.isfinite(y)]
    n1, n2 = len(x), len(y)
    if n1 < 2 or n2 < 2:
        return np.nan, np.nan
    comb = np.concatenate([x, y])
    ranks = rankdata_avg(comb)
    R1 = ranks[:n1].sum()
    U1 = R1 - n1 * (n1 + 1) / 2.0
    mu = n1 * n2 / 2.0
    # Tie correction
    _, counts = np.unique(comb, return_counts=True)
    N = n1 + n2
    tie_term = np.sum(counts**3 - counts) / (N * (N - 1)) if N > 1 else 0.0
    var = n1 * n2 / 12.0 * ((N + 1.0) - tie_term)
    if var <= 0:
        return float(U1), 1.0
    z = (U1 - mu) / math.sqrt(var)
    return float(U1), norm_twosided_p(z)


def spearman_corr(x, y):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    mask = np.isfinite(x) & np.isfinite(y)
    x, y = x[mask], y[mask]
    n = len(x)
    if n < 4:
        return np.nan, np.nan
    rx, ry = rankdata_avg(x), rankdata_avg(y)
    rx -= rx.mean()
    ry -= ry.mean()
    denom = math.sqrt(float((rx**2).sum() * (ry**2).sum()))
    if denom == 0:
        return 0.0, 1.0
    rho = float((rx * ry).sum() / denom)
    rho = max(-0.9999999, min(0.9999999, rho))
    t_stat = rho * math.sqrt((n - 2.0) / (1.0 - rho * rho))
    return rho, t_twosided_p(t_stat, n - 2)


def ols_coef(y, X, col_idx=1):
    """OLS with exact t-test for column col_idx (0=intercept)."""
    y = np.asarray(y, dtype=float)
    X = np.asarray(X, dtype=float)
    mask = np.isfinite(y) & np.all(np.isfinite(X), axis=1)
    y, X = y[mask], X[mask]
    n, p = X.shape
    if n <= p + 1:
        return np.nan, np.nan, np.nan
    # Drop zero-variance non-intercept columns safely (keeping col_idx)
    keep = [0]
    for j in range(1, p):
        if j == col_idx or np.std(X[:, j]) > 1e-10:
            keep.append(j)
    Xk = X[:, keep]
    new_idx = keep.index(col_idx)
    # Check rank via lstsq
    beta, _, rank, _ = np.linalg.lstsq(Xk, y, rcond=None)
    if rank < Xk.shape[1]:
        return np.nan, np.nan, np.nan
    resid = y - Xk @ beta
    df = n - Xk.shape[1]
    s2 = float((resid @ resid) / df)
    cov = s2 * np.linalg.pinv(Xk.T @ Xk)
    se = math.sqrt(max(1e-18, float(cov[new_idx, new_idx])))
    b = float(beta[new_idx])
    t_stat = b / se
    return b, se, t_twosided_p(t_stat, df)


def bh_fdr(pvals):
    p = np.asarray(pvals, dtype=float)
    q = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    if ok.sum() == 0:
        return q
    pv = p[ok]
    m = len(pv)
    order = np.argsort(pv)
    ranked = pv[order]
    adj = ranked * m / np.arange(1, m + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0.0, 1.0)
    out = np.empty(m)
    out[order] = adj
    q[ok] = out
    return q


def find_bimodal_valley(vals, low_q=0.15, high_q=0.85, bins=60):
    v = vals[np.isfinite(vals)]
    lo, hi = np.quantile(v, [low_q, high_q])
    hist, edges = np.histogram(v, bins=bins, range=(v.min(), v.max()))
    centers = 0.5 * (edges[:-1] + edges[1:])
    # Smooth histogram slightly
    ker = np.array([1, 2, 3, 2, 1], dtype=float)
    ker /= ker.sum()
    sm = np.convolve(hist, ker, mode="same")
    # Search valley between lo and hi
    mask = (centers >= lo) & (centers <= hi)
    idx = np.where(mask)[0]
    if len(idx) == 0:
        return float(np.median(v))
    best = idx[int(np.argmin(sm[idx]))]
    return float(centers[best])


# ---------- Main Pipeline ----------

def main():
    print("[1/5] Loading GSE190570 Metadata, Antibodies, and Targeted RNA...")
    meta = pd.read_csv(RAW_DIR / "GSE190570_Metadata.csv.gz")
    adt = pd.read_csv(RAW_DIR / "GSE190570_Antibodies_Raw.csv.gz")
    rna = pd.read_csv(RAW_DIR / "GSE190570_Genes_Raw.csv.gz")

    # Audit missing group cells
    miss = meta[meta["Group"].isna() | meta["Pat_ID"].isna()]
    print(f"  Total meta rows: {len(meta):,}; missing Group/Pat_ID: {len(miss):,} (Plates: {miss['Plate_ID'].value_counts().to_dict()})")

    valid = meta["Group"].notna() & meta["Pat_ID"].notna()
    m = meta[valid].copy().set_index("Cell_Index")
    A = adt.set_index("Cell_Index").loc[m.index]
    R = rna.set_index("Cell_Index").loc[m.index]

    # Short clean antibody names
    adt_map = {c: c.split("|")[0] for c in A.columns}
    A = A.rename(columns=adt_map)
    ab_cols = [c for c in A.columns if not c.startswith("Streptavidin")]

    # Cell QC metrics
    m["adt_total"] = A[ab_cols].sum(axis=1).values
    m["rna_total"] = R.sum(axis=1).values
    m["is_high_cvd"] = (m["Group"] == "High_CVD").astype(int)
    m["log_gensini"] = np.log1p(m["Severity_Score"].values)

    # Cell-wise CLR on 49 real surface antibodies (Seurat-equivalent log1p(x) centered by geometric mean)
    logA = np.log1p(A[ab_cols].values.astype(np.float64))
    clr_mat = logA - logA.mean(axis=1, keepdims=True)
    clr = pd.DataFrame(clr_mat, columns=ab_cols, index=m.index)
    logA_df = pd.DataFrame(logA, columns=ab_cols, index=m.index)

    # RNA library-normalized log1p(CP1K) (targeted 487-gene panel, median UMI ~157)
    rna_sum = np.maximum(1.0, m["rna_total"].values[:, None])
    rna_cp1k = pd.DataFrame(
        np.log1p(R.values.astype(np.float64) / rna_sum * 1000.0),
        columns=R.columns,
        index=m.index,
    )

    # [2/5] Plate-wise audit of lineage cutoffs & Pure CD8+ T cell purification
    print("[2/5] Auditing per-plate lineage valleys and purifying Pure CD8+ T cells...")
    plate_audit_rows = []
    # Check global & per-plate valleys in CLR space (more plate-invariant than raw log1p!)
    cd3_cut_global = find_bimodal_valley(clr["CD3"].values, 0.25, 0.70)
    cd8_cut_global = find_bimodal_valley(clr["CD8"].values, 0.55, 0.90)
    cd4_cut_global = find_bimodal_valley(clr["CD4"].values, 0.50, 0.85)
    cd14_cut_global = find_bimodal_valley(clr["CD14"].values, 0.45, 0.82)
    cd19_cut_global = find_bimodal_valley(clr["CD19"].values, 0.70, 0.95)
    print(f"  Global CLR valleys: CD3={cd3_cut_global:.3f}, CD8={cd8_cut_global:.3f}, CD4={cd4_cut_global:.3f}, CD14={cd14_cut_global:.3f}, CD19={cd19_cut_global:.3f}")

    # Compute per-plate valleys for strict plate-adaptive lineage gating (avoids plate staining shift leaking cells!)
    is_pure_cd8 = pd.Series(False, index=m.index)
    is_cd4_t = pd.Series(False, index=m.index)
    is_b_cell = pd.Series(False, index=m.index)
    is_mono = pd.Series(False, index=m.index)

    for pl, idx in m.groupby("Plate_ID").groups.items():
        sub_clr = clr.loc[idx]
        sub_r = R.loc[idx]
        c_cd3 = find_bimodal_valley(sub_clr["CD3"].values, 0.25, 0.70)
        c_cd8 = find_bimodal_valley(sub_clr["CD8"].values, 0.55, 0.90)
        c_cd4 = find_bimodal_valley(sub_clr["CD4"].values, 0.50, 0.85)
        c_cd14 = find_bimodal_valley(sub_clr["CD14"].values, 0.45, 0.82)
        c_cd19 = find_bimodal_valley(sub_clr["CD19"].values, 0.70, 0.95)

        cd8_mask = (
            (sub_clr["CD3"] >= c_cd3)
            & (sub_clr["CD8"] >= c_cd8)
            & (sub_clr["CD4"] < c_cd4)
            & (sub_clr["CD14"] < c_cd14)
            & (sub_clr["CD19"] < c_cd19)
            & (sub_r["CD4"] == 0)
        )
        cd4_mask = (
            (sub_clr["CD3"] >= c_cd3)
            & (sub_clr["CD4"] >= c_cd4)
            & (sub_clr["CD8"] < c_cd8)
            & (sub_clr["CD14"] < c_cd14)
            & (sub_clr["CD19"] < c_cd19)
        )
        b_mask = (sub_clr["CD19"] >= c_cd19) & (sub_clr["CD3"] < c_cd3)
        mono_mask = (sub_clr["CD14"] >= c_cd14) & (sub_clr["CD3"] < c_cd3)

        is_pure_cd8.loc[idx] = cd8_mask
        is_cd4_t.loc[idx] = cd4_mask
        is_b_cell.loc[idx] = b_mask
        is_mono.loc[idx] = mono_mask

        plate_audit_rows.append({
            "Plate_ID": pl,
            "n_patients_High": int(m.loc[idx].drop_duplicates("Pat_ID")["is_high_cvd"].sum()),
            "n_patients_Low": int((m.loc[idx].drop_duplicates("Pat_ID")["is_high_cvd"] == 0).sum()),
            "n_cells": len(idx),
            "n_PureCD8": int(cd8_mask.sum()),
            "pct_PureCD8_of_PBMC": 100.0 * cd8_mask.mean(),
            "med_adt_total": float(m.loc[idx, "adt_total"].median()),
            "med_rna_total": float(m.loc[idx, "rna_total"].median()),
            "cut_CD3_clr": round(c_cd3, 3),
            "cut_CD8_clr": round(c_cd8, 3),
            "cut_CD4_clr": round(c_cd4, 3),
            "med_CD127_CLR_in_CD8": float(sub_clr.loc[cd8_mask, "CD127"].median()),
            "med_CD127_CLR_in_Mono_negref": float(sub_clr.loc[mono_mask, "CD127"].median()),
            "med_CD127_CLR_in_B_negref": float(sub_clr.loc[b_mask, "CD127"].median()),
        })

    plate_df = pd.DataFrame(plate_audit_rows)
    plate_df.to_csv(TBL_DIR / "T0_Plate_Batch_And_Purification_Audit.csv", index=False)
    print(plate_df.to_string(index=False))

    # Verify purity of Pure CD8
    cd8_idx = is_pure_cd8[is_pure_cd8].index
    print(f"\n  Total Pure CD8+ T cells: {len(cd8_idx):,} / {len(m):,} ({100*len(cd8_idx)/len(m):.1f}% of PBMC)")
    print(f"  Pure CD8 RNA positivity: CD8A={(R.loc[cd8_idx,'CD8A']>0).mean()*100:.1f}%, CD8B={(R.loc[cd8_idx,'CD8B']>0).mean()*100:.1f}%, CD3E={(R.loc[cd8_idx,'CD3E']>0).mean()*100:.1f}%, CD4={(R.loc[cd8_idx,'CD4']>0).mean()*100:.1f}%")

    # [3/5] Pre-specified CD8 sub-state definitions (blind to clinical group)
    print("[3/5] Classifying pre-specified Early/Memory/Effector CD8 states (per-plate ADT gates + RNA anchor)...")
    m8 = m.loc[cd8_idx].copy()
    c8 = clr.loc[cd8_idx].copy()
    r8_raw = R.loc[cd8_idx].copy()
    r8 = rna_cp1k.loc[cd8_idx].copy()

    # Check distribution of CCR7 (CD197), CD45RA, CD45RO, CD95, CD69, CD127 inside Pure CD8 per plate
    gate_rows = []
    pos_flags = pd.DataFrame(False, index=cd8_idx, columns=["CCR7p", "CD45RAp", "CD45ROp", "CD95p", "CD69p", "CD127p", "CD27p"])
    for pl, idx in m8.groupby("Plate_ID").groups.items():
        sub = c8.loc[idx]
        g_ccr7 = find_bimodal_valley(sub["CD197"].values, 0.25, 0.85)
        g_ra = find_bimodal_valley(sub["CD45RA"].values, 0.15, 0.85)
        g_ro = find_bimodal_valley(sub["CD45RO"].values, 0.15, 0.85)
        g_cd95 = find_bimodal_valley(sub["CD95"].values, 0.15, 0.85)
        g_cd69 = find_bimodal_valley(sub["CD69"].values, 0.40, 0.92)
        g_cd127 = find_bimodal_valley(sub["CD127"].values, 0.15, 0.80)
        g_cd27 = find_bimodal_valley(sub["CD27"].values, 0.15, 0.85)

        pos_flags.loc[idx, "CCR7p"] = sub["CD197"] >= g_ccr7
        pos_flags.loc[idx, "CD45RAp"] = sub["CD45RA"] >= g_ra
        pos_flags.loc[idx, "CD45ROp"] = sub["CD45RO"] >= g_ro
        pos_flags.loc[idx, "CD95p"] = sub["CD95"] >= g_cd95
        pos_flags.loc[idx, "CD69p"] = sub["CD69"] >= g_cd69
        pos_flags.loc[idx, "CD127p"] = sub["CD127"] >= g_cd127
        pos_flags.loc[idx, "CD27p"] = sub["CD27"] >= g_cd27

        gate_rows.append({
            "Plate_ID": pl, "n_CD8": len(idx),
            "cut_CCR7": round(g_ccr7, 3), "pct_CCR7p": round(100*pos_flags.loc[idx,"CCR7p"].mean(), 1),
            "cut_CD45RA": round(g_ra, 3), "pct_CD45RAp": round(100*pos_flags.loc[idx,"CD45RAp"].mean(), 1),
            "cut_CD45RO": round(g_ro, 3), "pct_CD45ROp": round(100*pos_flags.loc[idx,"CD45ROp"].mean(), 1),
            "cut_CD95": round(g_cd95, 3), "pct_CD95p": round(100*pos_flags.loc[idx,"CD95p"].mean(), 1),
            "cut_CD69": round(g_cd69, 3), "pct_CD69p": round(100*pos_flags.loc[idx,"CD69p"].mean(), 1),
            "cut_CD127": round(g_cd127, 3), "pct_CD127p": round(100*pos_flags.loc[idx,"CD127p"].mean(), 1),
        })
    gate_df = pd.DataFrame(gate_rows)
    gate_df.to_csv(TBL_DIR / "T0b_PerPlate_CD8_Substate_Gates.csv", index=False)
    print(gate_df.to_string(index=False))

    # Define mutually clean, canonical human PBMC CD8 states:
    # (1) RNA-anchored Early-like (matching our coronary/spatial definition):
    has_early_rna = (r8_raw[["TCF7", "LEF1", "CCR7", "SELL"]].sum(axis=1) > 0)
    has_cyto_rna = (r8_raw[["GZMB", "PRF1", "GNLY"]].sum(axis=1) > 0)
    m8["Early_RNA"] = has_early_rna & (~has_cyto_rna)
    m8["TCF7_NonCyto"] = (r8_raw["TCF7"] > 0) & (~has_cyto_rna)
    m8["Cyto_RNA"] = has_cyto_rna
    m8["GZMK_NonCyto"] = (r8_raw["GZMK"] > 0) & (~has_cyto_rna)

    # (2) Surface protein canonical memory compartments (Gattinoni / Sallusto):
    # Note: CD45RA vs CD45RO mutually exclusive ratio is cleaner than separate thresholds
    m8["RA_dominant"] = (c8["CD45RA"] - c8["CD45RO"]) > 0
    m8["Surf_Naive"] = pos_flags["CCR7p"] & m8["RA_dominant"] & (~pos_flags["CD95p"])
    m8["Surf_TSCM"] = pos_flags["CCR7p"] & m8["RA_dominant"] & pos_flags["CD95p"]
    m8["Surf_TCM"] = pos_flags["CCR7p"] & (~m8["RA_dominant"])
    m8["Surf_Early_All"] = pos_flags["CCR7p"]
    m8["Surf_Early_CD95p"] = pos_flags["CCR7p"] & pos_flags["CD95p"]
    m8["Surf_Early_CD69pCD95p"] = pos_flags["CCR7p"] & pos_flags["CD69p"] & pos_flags["CD95p"]
    m8["Surf_TEM"] = (~pos_flags["CCR7p"]) & (~m8["RA_dominant"])
    m8["Surf_TEMRA"] = (~pos_flags["CCR7p"]) & m8["RA_dominant"]

    # Sanity-check biology of our gated PBMC subsets (does T_SCM / T_CM / Early_RNA match known markers?)
    bio_rows = []
    for st in ["Surf_Naive", "Surf_TSCM", "Surf_TCM", "Surf_TEM", "Surf_TEMRA", "Early_RNA", "GZMK_NonCyto", "Cyto_RNA", "Surf_Early_CD69pCD95p"]:
        msk = m8[st].values
        bio_rows.append({
            "Subset": st,
            "n_cells": int(msk.sum()),
            "pct_of_CD8": round(100.0 * msk.mean(), 2),
            "CLR_CD127": round(float(c8.loc[msk, "CD127"].mean()), 3),
            "CLR_CCR7": round(float(c8.loc[msk, "CD197"].mean()), 3),
            "CLR_CD95": round(float(c8.loc[msk, "CD95"].mean()), 3),
            "CLR_CD69": round(float(c8.loc[msk, "CD69"].mean()), 3),
            "CLR_CD45RO": round(float(c8.loc[msk, "CD45RO"].mean()), 3),
            "CLR_CD45RA": round(float(c8.loc[msk, "CD45RA"].mean()), 3),
            "CLR_CCR5": round(float(c8.loc[msk, "CD195"].mean()), 3),
            "CLR_PD1": round(float(c8.loc[msk, "CD279"].mean()), 3),
            "RNA_TCF7_pct": round(100.0 * (r8_raw.loc[msk, "TCF7"] > 0).mean(), 1),
            "RNA_IL7R_pct": round(100.0 * (r8_raw.loc[msk, "IL7R"] > 0).mean(), 1),
            "RNA_GZMK_pct": round(100.0 * (r8_raw.loc[msk, "GZMK"] > 0).mean(), 1),
            "RNA_GZMB_pct": round(100.0 * (r8_raw.loc[msk, "GZMB"] > 0).mean(), 1),
        })
    bio_df = pd.DataFrame(bio_rows)
    bio_df.to_csv(TBL_DIR / "T1_CD8_Subsets_Biological_SanityCheck.csv", index=False)
    print("\n=== Biological Sanity Check of PBMC CD8 Subsets ===")
    print(bio_df.to_string(index=False))

    # [4/5] Build Patient-Level Clinical Matrix (n=40 unique patients)
    print("\n[4/5] Building 40-patient clinical summary & self-normalized protein endpoints...")
    pat_meta = m.drop_duplicates("Pat_ID").sort_values("Pat_ID").copy()
    pat_rows = []

    # Pre-specified surface proteins to audit inside Early_RNA & Surf_Early_All & All_CD8
    prot_panel = ["CD127", "CD95", "CD69", "CD45RO", "CD45RA", "CD197", "CD27", "CD195", "CD279", "CD183", "HLA-DR", "CD38", "CD25"]
    rna_panel = ["IL7R", "TCF7", "LEF1", "CCR7", "SELL", "STAT5A", "BCL2", "DPP4", "GZMK", "GZMB", "PRF1"]

    for _, pr in pat_meta.iterrows():
        pid = pr["Pat_ID"]
        idx_all = m.index[m["Pat_ID"] == pid]
        idx_cd8 = m8.index[m8["Pat_ID"] == pid]
        idx_mono = is_mono[is_mono & (m["Pat_ID"] == pid)].index
        idx_b = is_b_cell[is_b_cell & (m["Pat_ID"] == pid)].index
        idx_cd4 = is_cd4_t[is_cd4_t & (m["Pat_ID"] == pid)].index

        row = {
            "Pat_ID": int(pid),
            "Plate_ID": pr["Plate_ID"],
            "is_mixed_plate": int(pr["Plate_ID"] in ["Plate5and6", "Plate7and8", "Plate9and10"]),
            "Group": pr["Group"],
            "High_CVD": int(pr["Group"] == "High_CVD"),
            "Severity_Score": float(pr["Severity_Score"]),
            "log_Gensini": float(np.log1p(pr["Severity_Score"])),
            "Age": float(pr["Age"]),
            "Diabetes": float(pr["Diabetes"]),
            "Statin": float(pr["Statin"]),
            "n_PBMC": len(idx_all),
            "n_PureCD8": len(idx_cd8),
            "pct_CD8_of_PBMC": 100.0 * len(idx_cd8) / max(1, len(idx_all)),
            "med_CD8_adt_total": float(m8.loc[idx_cd8, "adt_total"].median()) if len(idx_cd8) else np.nan,
            "med_CD8_rna_total": float(m8.loc[idx_cd8, "rna_total"].median()) if len(idx_cd8) else np.nan,
        }

        if len(idx_cd8) < 20:
            pat_rows.append(row)
            continue

        # Proportions within Pure CD8
        for st in ["Early_RNA", "TCF7_NonCyto", "GZMK_NonCyto", "Cyto_RNA",
                   "Surf_Naive", "Surf_TSCM", "Surf_TCM", "Surf_Early_All",
                   "Surf_Early_CD95p", "Surf_Early_CD69pCD95p", "Surf_TEM", "Surf_TEMRA"]:
            n_st = int(m8.loc[idx_cd8, st].sum())
            row[f"n_{st}"] = n_st
            row[f"pct_{st}"] = 100.0 * n_st / len(idx_cd8)

        # Ratio of antigen-experienced within CCR7+ Early CD8 (TSCM+TCM / CCR7+ = CD95+ fraction of Early)
        n_early_surf = max(1, row["n_Surf_Early_All"])
        row["pct_CD95p_within_SurfEarly"] = 100.0 * row["n_Surf_Early_CD95p"] / n_early_surf
        row["pct_TSCM_within_RA_Early"] = 100.0 * row["n_Surf_TSCM"] / max(1, row["n_Surf_Naive"] + row["n_Surf_TSCM"])

        # Negative background reference for CD127 (Monocytes + B cells in same patient -> eliminates plate gain!)
        neg_idx = idx_mono.union(idx_b)
        bg_cd127 = float(clr.loc[neg_idx, "CD127"].median()) if len(neg_idx) >= 20 else np.nan
        bg_cd127_cd4 = float(clr.loc[idx_cd4, "CD127"].mean()) if len(idx_cd4) >= 20 else np.nan
        row["bg_MonoB_CD127_CLR"] = bg_cd127
        row["CD4_CD127_CLR"] = bg_cd127_cd4
        row["CD4_CD127_minus_bg"] = bg_cd127_cd4 - bg_cd127 if np.isfinite(bg_cd127) else np.nan

        # Compartment-specific surface proteins (mean CLR + self-normalized vs MonoB background for CD127)
        comp_map = {
            "AllCD8": idx_cd8,
            "EarlyRNA": idx_cd8[m8.loc[idx_cd8, "Early_RNA"].values],
            "SurfEarly": idx_cd8[m8.loc[idx_cd8, "Surf_Early_All"].values],
            "SurfNaive": idx_cd8[m8.loc[idx_cd8, "Surf_Naive"].values],
            "SurfTSCM": idx_cd8[m8.loc[idx_cd8, "Surf_TSCM"].values],
            "SurfTCM": idx_cd8[m8.loc[idx_cd8, "Surf_TCM"].values],
            "CytoEff": idx_cd8[m8.loc[idx_cd8, "Cyto_RNA"].values],
            "SurfTEMRA": idx_cd8[m8.loc[idx_cd8, "Surf_TEMRA"].values],
        }
        for cname, cidx in comp_map.items():
            if len(cidx) < 10:
                continue
            row[f"{cname}_CD127_CLR"] = float(c8.loc[cidx, "CD127"].mean())
            row[f"{cname}_CD127_pctPos"] = 100.0 * float(pos_flags.loc[cidx, "CD127p"].mean())
            if np.isfinite(bg_cd127):
                row[f"{cname}_CD127_minus_bg"] = row[f"{cname}_CD127_CLR"] - bg_cd127
            if cname in ["AllCD8", "EarlyRNA", "SurfEarly", "SurfTSCM", "SurfTCM", "CytoEff"]:
                for mk in prot_panel:
                    if mk != "CD127":
                        row[f"{cname}_{mk}_CLR"] = float(c8.loc[cidx, mk].mean())
                for g in rna_panel:
                    row[f"{cname}_RNA_{g}"] = float(r8.loc[cidx, g].mean())

        # Within-patient delta: Early CD8 minus CytoEff (completely plate-invariant!)
        if "EarlyRNA_CD127_CLR" in row and "CytoEff_CD127_CLR" in row:
            row["Delta_EarlyRNA_minus_Cyto_CD127"] = row["EarlyRNA_CD127_CLR"] - row["CytoEff_CD127_CLR"]
        if "SurfEarly_CD127_CLR" in row and "SurfTEMRA_CD127_CLR" in row:
            row["Delta_SurfEarly_minus_TEMRA_CD127"] = row["SurfEarly_CD127_CLR"] - row["SurfTEMRA_CD127_CLR"]

        pat_rows.append(row)

    pat_df = pd.DataFrame(pat_rows)
    pat_df.to_csv(TBL_DIR / "T2_Patient40_Clinical_Multimodal_Table.csv", index=False)
    print(f"  Built patient table: {pat_df.shape}; min/med/max PureCD8 per patient = {pat_df['n_PureCD8'].min()} / {int(pat_df['n_PureCD8'].median())} / {pat_df['n_PureCD8'].max()}")

    # [5/5] Statistical testing across all 4 layers (Unadjusted, Plate-FE All40, Mixed24, Gensini/DM)
    print("[5/5] Running 4-layer clinical statistical tests with BH-FDR...")

    # Pre-specified endpoint families (explicitly separated so primary vs secondary FDR is crystal clear!)
    primary_cd127_feats = [
        "EarlyRNA_CD127_CLR", "EarlyRNA_CD127_minus_bg", "EarlyRNA_CD127_pctPos",
        "SurfEarly_CD127_CLR", "SurfEarly_CD127_minus_bg", "SurfEarly_CD127_pctPos",
        "SurfNaive_CD127_CLR", "SurfTSCM_CD127_CLR", "SurfTCM_CD127_CLR",
        "AllCD8_CD127_CLR", "AllCD8_CD127_minus_bg", "CytoEff_CD127_CLR",
        "CD4_CD127_CLR", "CD4_CD127_minus_bg",
        "Delta_EarlyRNA_minus_Cyto_CD127", "Delta_SurfEarly_minus_TEMRA_CD127",
        "EarlyRNA_RNA_IL7R", "EarlyRNA_RNA_STAT5A", "EarlyRNA_RNA_BCL2",
    ]
    primary_prop_feats = [
        "pct_CD8_of_PBMC", "pct_Early_RNA", "pct_TCF7_NonCyto", "pct_GZMK_NonCyto", "pct_Cyto_RNA",
        "pct_Surf_Naive", "pct_Surf_TSCM", "pct_Surf_TCM", "pct_Surf_Early_All",
        "pct_Surf_Early_CD95p", "pct_Surf_Early_CD69pCD95p", "pct_Surf_TEM", "pct_Surf_TEMRA",
        "pct_CD95p_within_SurfEarly", "pct_TSCM_within_RA_Early",
    ]
    secondary_early_markers = [f"EarlyRNA_{mk}_CLR" for mk in prot_panel if mk != "CD127"] + \
                              [f"SurfEarly_{mk}_CLR" for mk in prot_panel if mk != "CD127"] + \
                              [f"EarlyRNA_RNA_{g}" for g in rna_panel if g not in ["IL7R", "STAT5A", "BCL2"]] + \
                              ["med_CD8_adt_total", "med_CD8_rna_total"]

    all_feats = [("Primary_CD127_IL7", f) for f in primary_cd127_feats] + \
                [("Primary_Proportion", f) for f in primary_prop_feats] + \
                [("Secondary_EarlyState", f) for f in secondary_early_markers]

    # Build design matrix helper
    def build_X(df_sub, target_col, include_plate=True):
        cols = [np.ones(len(df_sub)), df_sub[target_col].values.astype(float),
                df_sub["Age"].values.astype(float), df_sub["Diabetes"].values.astype(float),
                df_sub["Statin"].values.astype(float)]
        if include_plate:
            plates = sorted(df_sub["Plate_ID"].unique())
            for pl in plates[1:]:
                cols.append((df_sub["Plate_ID"] == pl).astype(float).values)
        return np.column_stack(cols)

    mix_df = pat_df[pat_df["is_mixed_plate"] == 1].copy()
    hi_df = pat_df[pat_df["High_CVD"] == 1].copy()

    res_rows = []
    for fam, feat in all_feats:
        if feat not in pat_df.columns:
            continue
        sub = pat_df.dropna(subset=[feat]).copy()
        if len(sub) < 15:
            continue
        hi = sub[sub["High_CVD"] == 1][feat].values
        lo = sub[sub["High_CVD"] == 0][feat].values
        _, p_mw_all = mannwhitney_u(hi, lo)
        rho_gen_all, p_gen_all = spearman_corr(sub[feat].values, sub["Severity_Score"].values)
        rho_age, p_age = spearman_corr(sub[feat].values, sub["Age"].values)

        # OLS All40 without Plate (Age+DM+Statin only) vs WITH Plate FE
        b_nopl, _, p_nopl = ols_coef(sub[feat].values, build_X(sub, "High_CVD", include_plate=False), col_idx=1)
        b_plfe, se_plfe, p_plfe = ols_coef(sub[feat].values, build_X(sub, "High_CVD", include_plate=True), col_idx=1)
        b_gen_plfe, _, p_gen_plfe = ols_coef(sub[feat].values, build_X(sub, "log_Gensini", include_plate=True), col_idx=1)

        # Mixed plates only (n=24: 14H vs 10L)
        sub_m = mix_df.dropna(subset=[feat]).copy()
        hi_m = sub_m[sub_m["High_CVD"] == 1][feat].values
        lo_m = sub_m[sub_m["High_CVD"] == 0][feat].values
        _, p_mw_mix = mannwhitney_u(hi_m, lo_m)
        b_mix, _, p_mix = ols_coef(sub_m[feat].values, build_X(sub_m, "High_CVD", include_plate=True), col_idx=1)

        # Within High_CVD continuous Gensini (n=22)
        sub_h = hi_df.dropna(subset=[feat]).copy()
        rho_inhi, p_inhi = spearman_corr(sub_h[feat].values, sub_h["Severity_Score"].values)

        # Diabetes contrast across all 40 with Plate FE (balanced across plates!)
        b_dm, _, p_dm = ols_coef(sub[feat].values, build_X(sub, "Diabetes", include_plate=True), col_idx=1)

        res_rows.append({
            "family": fam,
            "feature": feat,
            "n_all": len(sub),
            "med_Low": round(float(np.median(lo)), 4),
            "med_High": round(float(np.median(hi)), 4),
            "diff_High_minus_Low": round(float(np.median(hi) - np.median(lo)), 4),
            "MW_all40_p": p_mw_all,
            "Spearman_Gensini_all40_rho": round(rho_gen_all, 3),
            "Spearman_Gensini_all40_p": p_gen_all,
            "OLS_AgeDMStatin_beta": round(b_nopl, 4) if np.isfinite(b_nopl) else np.nan,
            "OLS_AgeDMStatin_p": p_nopl,
            "OLS_PlateFE_HighCVD_beta": round(b_plfe, 4) if np.isfinite(b_plfe) else np.nan,
            "OLS_PlateFE_HighCVD_se": round(se_plfe, 4) if np.isfinite(se_plfe) else np.nan,
            "OLS_PlateFE_HighCVD_p": p_plfe,
            "OLS_PlateFE_logGensini_beta": round(b_gen_plfe, 4) if np.isfinite(b_gen_plfe) else np.nan,
            "OLS_PlateFE_logGensini_p": p_gen_plfe,
            "Mixed24_med_Low": round(float(np.median(lo_m)), 4) if len(lo_m) else np.nan,
            "Mixed24_med_High": round(float(np.median(hi_m)), 4) if len(hi_m) else np.nan,
            "Mixed24_MW_p": p_mw_mix,
            "Mixed24_PlateFE_beta": round(b_mix, 4) if np.isfinite(b_mix) else np.nan,
            "Mixed24_PlateFE_p": p_mix,
            "WithinHigh_Gensini_rho": round(rho_inhi, 3) if np.isfinite(rho_inhi) else np.nan,
            "WithinHigh_Gensini_p": p_inhi,
            "Age_Spearman_rho": round(rho_age, 3),
            "Age_Spearman_p": p_age,
            "DM_PlateFE_beta": round(b_dm, 4) if np.isfinite(b_dm) else np.nan,
            "DM_PlateFE_p": p_dm,
        })

    res_df = pd.DataFrame(res_rows)
    # Family-wise BH-FDR
    for col_p, col_q in [
        ("OLS_PlateFE_HighCVD_p", "OLS_PlateFE_HighCVD_q"),
        ("OLS_PlateFE_logGensini_p", "OLS_PlateFE_logGensini_q"),
        ("Mixed24_PlateFE_p", "Mixed24_PlateFE_q"),
        ("MW_all40_p", "MW_all40_q"),
        ("DM_PlateFE_p", "DM_PlateFE_q"),
    ]:
        res_df[col_q] = np.nan
        for fam, idxs in res_df.groupby("family").groups.items():
            res_df.loc[idxs, col_q] = bh_fdr(res_df.loc[idxs, col_p].values)

    res_df.to_csv(TBL_DIR / "T3_PreSpecified_Clinical_Tests_All4Layers.csv", index=False)

    print("\n================ PRIMARY 1: CD127 / IL-7 AXIS ================")
    cols_show = ["feature", "med_Low", "med_High", "MW_all40_p", "OLS_PlateFE_HighCVD_beta", "OLS_PlateFE_HighCVD_p", "OLS_PlateFE_HighCVD_q", "Mixed24_med_Low", "Mixed24_med_High", "Mixed24_PlateFE_p", "WithinHigh_Gensini_rho", "WithinHigh_Gensini_p"]
    print(res_df[res_df["family"] == "Primary_CD127_IL7"][cols_show].to_string(index=False))

    print("\n================ PRIMARY 2: CD8 PROPORTIONS ================")
    print(res_df[res_df["family"] == "Primary_Proportion"][cols_show].to_string(index=False))

    print("\n================ TOP SECONDARY HITS (PlateFE p < 0.10 or All40 MW p < 0.05) ================")
    sec = res_df[res_df["family"] == "Secondary_EarlyState"]
    hits = sec[(sec["OLS_PlateFE_HighCVD_p"] < 0.10) | (sec["MW_all40_p"] < 0.05) | (sec["DM_PlateFE_p"] < 0.05)]
    print(hits[cols_show + ["DM_PlateFE_beta", "DM_PlateFE_p"]].to_string(index=False))


if __name__ == "__main__":
    main()
