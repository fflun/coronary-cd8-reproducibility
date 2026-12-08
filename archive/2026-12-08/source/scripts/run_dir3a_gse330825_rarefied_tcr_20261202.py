# -*- coding: utf-8 -*-
"""Direction 3A: Equal-N Rarefied TCR Clonal Repertoire, Exact Kitagawa
Decomposition of Stable vs Unstable Regional Shifts, and Clone-Size State
Architecture in Paired Human Carotid Plaque + Blood (GSE330825, 6 patients).

Strict methodological safeguards:
  - Dual entries: Author_CD8 & Strict_RNA_CD8 (CD8A|B>0 & CD4==0), valid paired TRA+TRB CTaa.
  - 1,000x equal-N Monte Carlo rarefaction (n_min = min(n_Stable, n_Unstable) per patient)
    eliminates capture-count imbalance (e.g., Patient C 479 vs 19).
  - Exact algebraic Kitagawa decomposition (assert residual < 1e-12) separating
    within-clone plasticity vs shared-clone expansion re-weighting vs non-shared turnover,
    PLUS within-clone fixed-effects OLS adjusting for per-cell log1p(UMI depth).
  - Patient-level inference only (n=5 paired Stable vs Unstable, n=6 Blood vs Plaque),
    with exact sign-flip permutation P-values (2^5=32 / 2^6=64) alongside paired t-test.
"""

import gzip
import itertools
import math
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(r"C:\Users\CYZ20\Documents\单细胞测序")
INPUT = ROOT / "results/PAIRED_BLOOD_PLAQUE_TCR_VALIDATION_20261129_v1/downloads/gse330825"
OUT = ROOT / "results/DIRECTION3_CLONE_AND_SYMPTOM_IL7R_20261202_v1"
TAB = OUT / "tables"
TAB.mkdir(parents=True, exist_ok=True)

EARLY4 = ["TCF7", "LEF1", "CCR7", "SELL"]
EARLY5 = ["TCF7", "LEF1", "CCR7", "SELL", "IL7R"]
CYTO4 = ["GZMB", "PRF1", "GNLY", "GZMH"]
EFF6 = ["GZMB", "GZMH", "PRF1", "GNLY", "NKG7", "GZMK"]
WATCH = sorted(set(EARLY5 + EFF6 + ["CD8A", "CD8B", "CD4", "CD3D", "CD3E", "CD69", "FAS", "XCL1", "CCL5", "BCL2", "JAK1", "JAK3", "STAT5A", "STAT5B", "IL2RG"]))


def _betacf(a, b, x):
    """Continued fraction for regularized incomplete beta I_x(a,b) (Numerical Recipes)."""
    MAXIT = 200
    EPS = 3e-12
    FPMIN = 1e-300
    qab = a + b
    qap = a + 1.0
    qam = a - 1.0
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
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < EPS:
            break
    return h


def betainc(a, b, x):
    """Exact regularized incomplete beta I_x(a,b) in pure Python."""
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    bt = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log(1.0 - x))
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def student_t_pvalue_2sided(t_stat, df):
    """Exact two-sided Student t P-value: I_{df/(df+t^2)}(df/2, 1/2)."""
    if df <= 0 or not math.isfinite(t_stat):
        return np.nan
    x = df / (df + t_stat * t_stat)
    return float(betainc(df / 2.0, 0.5, x))


# Exact self-test against known textbook Student's t critical values (df=4, t=2.776445 -> p=0.050000)
assert abs(student_t_pvalue_2sided(2.776445105, 4) - 0.05) < 1e-7
assert abs(student_t_pvalue_2sided(2.570581836, 5) - 0.05) < 1e-7


def exact_paired_stats(diff_arr):
    """Exact Student's paired t-test + exact two-sided sign-flip permutation P."""
    d = np.asarray(diff_arr, dtype=float)
    d = d[np.isfinite(d)]
    n = len(d)
    if n < 2:
        return dict(n=n, mean_diff=np.nan, median_diff=np.nan, dz=np.nan, n_up=0, n_down=0, n_tie=0, p_paired_t=np.nan, p_signflip=np.nan)
    m = float(d.mean())
    sd = float(d.std(ddof=1))
    dz = m / sd if sd > 0 else 0.0
    n_up = int(np.sum(d > 1e-12))
    n_down = int(np.sum(d < -1e-12))
    n_tie = n - n_up - n_down

    # Exact two-sided sign-flip permutation test (all 2^n sign combinations)
    obs = abs(m)
    ge = 0
    tot = 1 << n
    for bits in range(tot):
        s = 0.0
        for i in range(n):
            s += d[i] if ((bits >> i) & 1) else -d[i]
        if abs(s / n) >= obs - 1e-12:
            ge += 1
    p_sf = ge / tot

    # Exact two-sided Student t P-value (df = n - 1)
    if sd > 0:
        tval = abs(m) / (sd / math.sqrt(n))
        p_t = student_t_pvalue_2sided(tval, n - 1)
    else:
        p_t = 1.0 if abs(m) < 1e-12 else 0.0
    return dict(
        n=n, mean_diff=round(m, 5), median_diff=round(float(np.median(d)), 5), dz=round(dz, 3),
        n_up=n_up, n_down=n_down, n_tie=n_tie, p_paired_t=round(p_t, 5), p_signflip=round(p_sf, 5),
    )


def read_gse330825_sample(prefix):
    meta = pd.read_csv(INPUT / f"{prefix}_cell_metadata.tsv.gz", sep="\t").set_index("barcode")
    genes = pd.read_csv(INPUT / f"{prefix}_features.tsv.gz", sep="\t", header=None, compression="gzip")[1]
    cells = pd.read_csv(INPUT / f"{prefix}_barcodes.tsv.gz", sep="\t", header=None, compression="gzip")[0]
    gene_map = {}
    for i, g in genes.items():
        if g in WATCH and g not in gene_map:
            gene_map[i + 1] = WATCH.index(g)
    total = np.zeros(len(cells), dtype=np.float64)
    counts = np.zeros((len(cells), len(WATCH)), dtype=np.float64)
    with gzip.open(INPUT / f"{prefix}_matrix.mtx.gz", "rt") as handle:
        shape = next(line for line in handle if not line.startswith("%")).split()
        assert int(shape[0]) == len(genes) and int(shape[1]) == len(cells)
        for chunk in pd.read_csv(handle, sep=r"\s+", names=["gene", "cell", "val"], chunksize=400000):
            c_idx = chunk["cell"].to_numpy() - 1
            vals = chunk["val"].to_numpy(dtype=np.float64)
            total += np.bincount(c_idx, weights=vals, minlength=len(cells))
            sel = chunk[chunk["gene"].isin(gene_map)]
            if len(sel):
                np.add.at(counts, (sel["cell"].to_numpy() - 1, sel["gene"].map(gene_map).to_numpy(dtype=int)), sel["val"].to_numpy(dtype=np.float64))

    raw = pd.DataFrame(counts, index=cells, columns=WATCH)
    tag = prefix.split("_")[-1]
    raw.index = [b if b in meta.index else f"{tag}_{b}" for b in raw.index]
    norm = np.log1p(raw.div(total, axis=0) * 10000.0)

    df = meta.join(pd.DataFrame({"total_umi": total}, index=raw.index), validate="one_to_one")
    for g in WATCH:
        df[f"raw_{g}"] = raw[g].to_numpy()
        df[f"log_{g}"] = norm[g].to_numpy()

    df["Early4"] = norm[EARLY4].mean(axis=1).to_numpy()
    df["Early5"] = norm[EARLY5].mean(axis=1).to_numpy()
    df["Cyto4"] = norm[CYTO4].mean(axis=1).to_numpy()
    df["EffCyto6"] = norm[EFF6].mean(axis=1).to_numpy()
    df["is_strict_cd8"] = ((raw["CD8A"] > 0) | (raw["CD8B"] > 0)) & (raw["CD4"] == 0)
    df["is_Early_LuoRule"] = ((raw["TCF7"] > 0) & ((raw["CCR7"] > 0) | (raw["LEF1"] > 0) | (raw["SELL"] > 0) | (raw["IL7R"] > 0)) & (raw["GZMB"] == 0) & (raw["PRF1"] == 0) & (raw["GNLY"] == 0)).astype(int)
    df["is_Early_Any4"] = (((raw["TCF7"] > 0) | (raw["LEF1"] > 0) | (raw["CCR7"] > 0) | (raw["SELL"] > 0)) & (raw["GZMB"] == 0) & (raw["PRF1"] == 0) & (raw["GNLY"] == 0)).astype(int)
    df["is_Cyto_Pos"] = ((raw["GZMB"] > 0) | (raw["PRF1"] > 0) | (raw["GNLY"] > 0)).astype(int)
    df["is_GZMK_NonCyto"] = ((raw["GZMK"] > 0) & (raw["GZMB"] == 0) & (raw["PRF1"] == 0) & (df["is_Early_LuoRule"] == 0)).astype(int)
    valid_tcr = df["CTaa"].fillna("").map(lambda s: "_" in s and "NA" not in s.split("_") and len(s) > 5)
    df["valid_tcr"] = valid_tcr.astype(int)
    return df


def rarefy_repertoire_metrics(clones_arr, n_draw, n_iter=1000, rng=None):
    """Exact Monte Carlo without-replacement rarefaction of clonal repertoire metrics."""
    N = len(clones_arr)
    uniq_vals, inv = np.unique(clones_arr, return_inverse=True)
    n_u = len(uniq_vals)
    richness = np.empty(n_iter)
    exp_pct = np.empty(n_iter)
    top3_pct = np.empty(n_iter)
    clonality = np.empty(n_iter)
    gini_simp = np.empty(n_iter)
    for b in range(n_iter):
        idx = rng.choice(N, size=n_draw, replace=False) if n_draw < N else np.arange(N)
        cnts = np.bincount(inv[idx], minlength=n_u)
        cnts = cnts[cnts > 0]
        S = len(cnts)
        richness[b] = S
        exp_pct[b] = 100.0 * cnts[cnts >= 2].sum() / n_draw
        top3_pct[b] = 100.0 * np.sort(cnts)[-3:].sum() / n_draw
        p = cnts / n_draw
        H = -float(np.sum(p * np.log(p)))
        clonality[b] = (1.0 - H / math.log(S)) if S > 1 else 1.0
        gini_simp[b] = 1.0 - float(np.sum(p * p))
    return {
        "rare_richness": float(richness.mean()),
        "rare_exp_ge2_pct": float(exp_pct.mean()),
        "rare_top3_share_pct": float(top3_pct.mean()),
        "rare_clonality": float(clonality.mean()),
        "rare_gini_simpson": float(gini_simp.mean()),
    }


def rarefy_overlap(clones_a, clones_b, n_draw, n_iter=500, rng=None):
    """Rarefied clone Jaccard and Morisita-Horn overlap at equal N."""
    all_u = np.unique(np.concatenate([clones_a, clones_b]))
    mp = {c: i for i, c in enumerate(all_u)}
    ia = np.array([mp[c] for c in clones_a], dtype=int)
    ib = np.array([mp[c] for c in clones_b], dtype=int)
    n_u = len(all_u)
    jacc = np.empty(n_iter)
    mh = np.empty(n_iter)
    sh_frac = np.empty(n_iter)
    for b in range(n_iter):
        sa = rng.choice(len(ia), size=n_draw, replace=False) if n_draw < len(ia) else np.arange(len(ia))
        sb = rng.choice(len(ib), size=n_draw, replace=False) if n_draw < len(ib) else np.arange(len(ib))
        ca = np.bincount(ia[sa], minlength=n_u)
        cb = np.bincount(ib[sb], minlength=n_u)
        pa = ca / n_draw
        pb = cb / n_draw
        inter = int(np.sum((ca > 0) & (cb > 0)))
        union = int(np.sum((ca > 0) | (cb > 0)))
        jacc[b] = inter / union if union else 0.0
        sh_frac[b] = float((ca[(ca > 0) & (cb > 0)].sum() + cb[(ca > 0) & (cb > 0)].sum()) / (2.0 * n_draw))
        denom = float(np.sum(pa * pa) + np.sum(pb * pb))
        mh[b] = float(2.0 * np.sum(pa * pb) / denom) if denom > 0 else 0.0
    return float(jacc.mean()), float(mh.mean()), float(sh_frac.mean())


def kitagawa_decomposition(sub_df, y_col):
    """Exact algebraic decomposition of mean(Y_Unstable) - mean(Y_Stable) into:
       1) Shared-clone within-clonotype plasticity (weighted by average shared share)
       2) Shared-clone expansion / frequency re-weighting
       3) Non-shared clone composition & share-fraction shift
       PLUS depth-adjusted within-clone fixed-effects OLS beta for is_Unstable!
    """
    st = sub_df[sub_df["Tissue"] == "Stable"]
    un = sub_df[sub_df["Tissue"] == "Unstable"]
    y_st_all = float(st[y_col].mean())
    y_un_all = float(un[y_col].mean())
    total_diff = y_un_all - y_st_all

    shared_clones = sorted(set(st["CTaa"]).intersection(set(un["CTaa"])))
    st_sh = st[st["CTaa"].isin(shared_clones)]
    un_sh = un[un["CTaa"].isin(shared_clones)]
    st_ns = st[~st["CTaa"].isin(shared_clones)]
    un_ns = un[~un["CTaa"].isin(shared_clones)]

    p_st = len(st_sh) / len(st)
    p_un = len(un_sh) / len(un)
    p_bar = 0.5 * (p_st + p_un)

    # Exact Kitagawa inside shared clones
    g_st = st_sh.groupby("CTaa")[y_col].agg(["count", "mean"])
    g_un = un_sh.groupby("CTaa")[y_col].agg(["count", "mean"])
    w_st = (g_st["count"] / len(st_sh)).reindex(shared_clones).to_numpy()
    w_un = (g_un["count"] / len(un_sh)).reindex(shared_clones).to_numpy()
    y_st_c = g_st["mean"].reindex(shared_clones).to_numpy()
    y_un_c = g_un["mean"].reindex(shared_clones).to_numpy()

    y_st_sh = float(np.sum(w_st * y_st_c))
    y_un_sh = float(np.sum(w_un * y_un_c))
    within_shared_plasticity = float(np.sum(0.5 * (w_st + w_un) * (y_un_c - y_st_c)))
    within_shared_reweight = float(np.sum((w_un - w_st) * 0.5 * (y_un_c + y_st_c)))
    assert abs((within_shared_plasticity + within_shared_reweight) - (y_un_sh - y_st_sh)) < 1e-10

    # Equal-clone-weight plasticity (as in paired_plaque_shared_clone_preview.py)
    eq_wt_plasticity = float(np.mean(y_un_c - y_st_c))

    # Contribution to total_diff:
    # total_diff = p_bar * (y_un_sh - y_st_sh) + (1 - p_bar)*(y_un_ns - y_st_ns) + (p_un - p_st)*(y_bar_sh - y_bar_ns)
    contrib_plasticity = p_bar * within_shared_plasticity
    contrib_reweight = p_bar * within_shared_reweight
    contrib_nonshared = total_diff - contrib_plasticity - contrib_reweight

    # Depth-adjusted within-clone fixed-effects OLS on shared-clone cells:
    # Demean y, x_un, log_depth within each clone (exact Frisch-Waugh-Lovell!)
    sh_all = sub_df[sub_df["CTaa"].isin(shared_clones)].copy()
    sh_all["x_un"] = (sh_all["Tissue"] == "Unstable").astype(float)
    sh_all["ld"] = np.log1p(sh_all["total_umi"].to_numpy(dtype=float))
    dm_y = sh_all[y_col] - sh_all.groupby("CTaa")[y_col].transform("mean")
    dm_x = sh_all["x_un"] - sh_all.groupby("CTaa")["x_un"].transform("mean")
    dm_d = sh_all["ld"] - sh_all.groupby("CTaa")["ld"].transform("mean")
    X = np.column_stack([dm_x.to_numpy(), dm_d.to_numpy()])
    beta, *_ = np.linalg.lstsq(X, dm_y.to_numpy(), rcond=None)
    fe_depth_adj_beta = float(beta[0])

    return {
        "n_shared_clones": len(shared_clones),
        "shared_cell_frac_stable": round(p_st, 4),
        "shared_cell_frac_unstable": round(p_un, 4),
        "total_diff_U_minus_S": round(total_diff, 5),
        "shared_only_diff": round(y_un_sh - y_st_sh, 5),
        "within_clone_plasticity_cellwt": round(within_shared_plasticity, 5),
        "within_clone_plasticity_eqclone": round(eq_wt_plasticity, 5),
        "within_clone_FE_depth_adj_beta": round(fe_depth_adj_beta, 5),
        "shared_clone_reweight": round(within_shared_reweight, 5),
        "contrib_plasticity": round(contrib_plasticity, 5),
        "contrib_reweight": round(contrib_reweight, 5),
        "contrib_nonshared_turnover": round(contrib_nonshared, 5),
    }


def main():
    print("Loading all 8 GSE330825 paired carotid + blood samples...")
    frames = []
    for fn in sorted(INPUT.glob("*_cell_metadata.tsv.gz")):
        prefix = fn.name.removesuffix("_cell_metadata.tsv.gz")
        df_s = read_gse330825_sample(prefix)
        frames.append(df_s)
    full = pd.concat(frames, axis=0)
    cd8_all = full[full["celltype"].str.startswith("CD8", na=False) & (full["valid_tcr"] == 1)].copy()
    print(f"Total Author CD8 with valid paired TRA+TRB TCR: {len(cd8_all):,} | Strict RNA CD8: {int(cd8_all['is_strict_cd8'].sum()):,}")

    rng = np.random.default_rng(20261202)

    # ------------------------------------------------------------------
    # PART 1: 1,000x EQUAL-N RAREFACTION (5 Paired Patients B-F, Stable vs Unstable)
    # ------------------------------------------------------------------
    rare_rows = []
    rare_summary_rows = []
    for entry_lbl, mask_col in [("Strict_RNA_CD8", True), ("Author_CD8", False)]:
        sub_e = cd8_all[cd8_all["is_strict_cd8"]] if mask_col else cd8_all
        plq = sub_e[sub_e["Tissue"].isin(["Stable", "Unstable"])].copy()

        pt_list = []
        for pid in ["B", "C", "D", "E", "F"]:
            sp = plq[plq["PID"] == pid]
            st = sp[sp["Tissue"] == "Stable"]
            un = sp[sp["Tissue"] == "Unstable"]
            n_st, n_un = len(st), len(un)
            n_min = min(n_st, n_un)
            r_st = rarefy_repertoire_metrics(st["CTaa"].to_numpy(), n_min, n_iter=1000, rng=rng)
            r_un = rarefy_repertoire_metrics(un["CTaa"].to_numpy(), n_min, n_iter=1000, rng=rng)
            r_jacc, r_mh, r_sh = rarefy_overlap(st["CTaa"].to_numpy(), un["CTaa"].to_numpy(), n_min, n_iter=500, rng=rng)

            row = {
                "entry": entry_lbl, "PID": pid, "n_Stable": n_st, "n_Unstable": n_un, "n_rarefy": n_min,
                "med_umi_Stable": round(float(st["total_umi"].median()), 1),
                "med_umi_Unstable": round(float(un["total_umi"].median()), 1),
                "raw_exp_pct_Stable": round(float(100.0 * (st["CTaa"].map(st["CTaa"].value_counts()) >= 2).mean()), 2),
                "raw_exp_pct_Unstable": round(float(100.0 * (un["CTaa"].map(un["CTaa"].value_counts()) >= 2).mean()), 2),
                "rare_richness_Stable": round(r_st["rare_richness"], 2),
                "rare_richness_Unstable": round(r_un["rare_richness"], 2),
                "rare_exp_ge2_pct_Stable": round(r_st["rare_exp_ge2_pct"], 2),
                "rare_exp_ge2_pct_Unstable": round(r_un["rare_exp_ge2_pct"], 2),
                "rare_top3_share_Stable": round(r_st["rare_top3_share_pct"], 2),
                "rare_top3_share_Unstable": round(r_un["rare_top3_share_pct"], 2),
                "rare_clonality_Stable": round(r_st["rare_clonality"], 4),
                "rare_clonality_Unstable": round(r_un["rare_clonality"], 4),
                "rare_gini_simpson_Stable": round(r_st["rare_gini_simpson"], 4),
                "rare_gini_simpson_Unstable": round(r_un["rare_gini_simpson"], 4),
                "rare_jaccard_S_vs_U": round(r_jacc, 4),
                "rare_morisita_horn_S_vs_U": round(r_mh, 4),
                "rare_shared_cell_frac": round(r_sh, 4),
                "GZMK_Stable": round(float(st["log_GZMK"].mean()), 4),
                "GZMK_Unstable": round(float(un["log_GZMK"].mean()), 4),
                "GZMB_Stable": round(float(st["log_GZMB"].mean()), 4),
                "GZMB_Unstable": round(float(un["log_GZMB"].mean()), 4),
                "Cyto4_Stable": round(float(st["Cyto4"].mean()), 4),
                "Cyto4_Unstable": round(float(un["Cyto4"].mean()), 4),
                "Early4_Stable": round(float(st["Early4"].mean()), 4),
                "Early4_Unstable": round(float(un["Early4"].mean()), 4),
                "IL7R_Stable": round(float(st["log_IL7R"].mean()), 4),
                "IL7R_Unstable": round(float(un["log_IL7R"].mean()), 4),
            }
            rare_rows.append(row)
            pt_list.append(row)

        pdf = pd.DataFrame(pt_list)
        for metric_base in ["raw_exp_pct", "rare_richness", "rare_exp_ge2_pct", "rare_top3_share", "rare_clonality", "rare_gini_simpson", "GZMK", "GZMB", "Cyto4", "Early4", "IL7R"]:
            c_u = f"{metric_base}_Unstable"
            c_s = f"{metric_base}_Stable"
            st_res = exact_paired_stats(pdf[c_u].to_numpy() - pdf[c_s].to_numpy())
            rare_summary_rows.append({
                "entry": entry_lbl, "metric": metric_base,
                "mean_Stable": round(float(pdf[c_s].mean()), 4),
                "mean_Unstable": round(float(pdf[c_u].mean()), 4),
                **st_res,
            })

    rare_df = pd.DataFrame(rare_rows)
    rare_sum_df = pd.DataFrame(rare_summary_rows)
    rare_df.to_csv(TAB / "T3A1_Rarefied_Unstable_vs_Stable_PerPatient.csv", index=False)
    rare_sum_df.to_csv(TAB / "T3A1_Rarefied_Unstable_vs_Stable_Summary.csv", index=False)

    print("\n=== 3A-1: EQUAL-N RAREFIED REPERTOIRE & STATE SHIFT (UNSTABLE - STABLE, n=5) ===")
    print(rare_sum_df[rare_sum_df["entry"] == "Strict_RNA_CD8"][["metric", "mean_Stable", "mean_Unstable", "mean_diff", "n_up", "n_down", "p_paired_t", "p_signflip"]].to_string(index=False))

    # ------------------------------------------------------------------
    # PART 2: EXACT KITAGAWA DECOMPOSITION (Plasticity vs Clone Reweight vs Non-Shared Turnover)
    # ------------------------------------------------------------------
    dec_rows = []
    dec_sum_rows = []
    for entry_lbl, mask_col in [("Strict_RNA_CD8", True), ("Author_CD8", False)]:
        sub_e = cd8_all[cd8_all["is_strict_cd8"]] if mask_col else cd8_all
        plq = sub_e[sub_e["Tissue"].isin(["Stable", "Unstable"])].copy()
        for ycol in ["log_GZMK", "log_GZMB", "Cyto4", "Early4", "log_IL7R", "log_XCL1"]:
            tmp = []
            for pid in ["B", "C", "D", "E", "F"]:
                sp = plq[plq["PID"] == pid]
                res = kitagawa_decomposition(sp, ycol)
                res.update({"entry": entry_lbl, "gene_or_score": ycol, "PID": pid})
                dec_rows.append(res)
                tmp.append(res)
            tdf = pd.DataFrame(tmp)
            row_s = {"entry": entry_lbl, "gene_or_score": ycol, "mean_total_diff": round(float(tdf["total_diff_U_minus_S"].mean()), 4)}
            for comp in ["contrib_plasticity", "contrib_reweight", "contrib_nonshared_turnover", "within_clone_FE_depth_adj_beta"]:
                st_c = exact_paired_stats(tdf[comp].to_numpy())
                row_s[f"{comp}_mean"] = st_c["mean_diff"]
                row_s[f"{comp}_up_dn"] = f"{st_c['n_up']}↑/{st_c['n_down']}↓"
                row_s[f"{comp}_p_t"] = st_c["p_paired_t"]
            dec_sum_rows.append(row_s)

    dec_df = pd.DataFrame(dec_rows)
    dec_sum_df = pd.DataFrame(dec_sum_rows)
    dec_df.to_csv(TAB / "T3A2_Kitagawa_Decomposition_PerPatient.csv", index=False)
    dec_sum_df.to_csv(TAB / "T3A2_Kitagawa_Decomposition_Summary.csv", index=False)

    print("\n=== 3A-2: EXACT KITAGAWA DECOMPOSITION (Strict_RNA_CD8, n=5) ===")
    print(dec_sum_df[dec_sum_df["entry"] == "Strict_RNA_CD8"].to_string(index=False))

    # ------------------------------------------------------------------
    # PART 3: CLONE-SIZE ARCHITECTURE (Singleton vs Small vs Hyper-Expanded) ACROSS ALL 6 PATIENTS
    # ------------------------------------------------------------------
    cs_rows = []
    cs_tests = []
    for entry_lbl, mask_col in [("Strict_RNA_CD8", True), ("Author_CD8", False)]:
        sub_e = cd8_all[cd8_all["is_strict_cd8"]] if mask_col else cd8_all
        # Plaque clone size defined within each patient's plaque
        plq_all = sub_e[sub_e["Tissue"].isin(["Stable", "Unstable", "Plaque"])].copy()
        per_pt_state = []
        for pid, sp in plq_all.groupby("PID"):
            vc = sp["CTaa"].value_counts()
            sp = sp.copy()
            sp["plq_clone_size"] = sp["CTaa"].map(vc)
            sp["size_bin"] = np.where(sp["plq_clone_size"] == 1, "1_Singleton(n=1)",
                                      np.where(sp["plq_clone_size"] <= 4, "2_Small(2-4)", "3_HyperExpanded(>=5)"))
            for sb, g in sp.groupby("size_bin"):
                cs_rows.append({
                    "entry": entry_lbl, "PID": pid, "size_bin": sb, "n_cells": len(g),
                    "med_umi": round(float(g["total_umi"].median()), 1),
                    "pct_Early_LuoRule": round(float(100.0 * g["is_Early_LuoRule"].mean()), 2),
                    "pct_Early_Any4": round(float(100.0 * g["is_Early_Any4"].mean()), 2),
                    "pct_Cyto_Pos": round(float(100.0 * g["is_Cyto_Pos"].mean()), 2),
                    "Early4": round(float(g["Early4"].mean()), 4),
                    "IL7R": round(float(g["log_IL7R"].mean()), 4),
                    "GZMK": round(float(g["log_GZMK"].mean()), 4),
                    "GZMB": round(float(g["log_GZMB"].mean()), 4),
                    "Cyto4": round(float(g["Cyto4"].mean()), 4),
                })

            # Paired comparison within each patient: Expanded (>=2) vs Singleton (=1)
            g_exp = sp[sp["plq_clone_size"] >= 2]
            g_sng = sp[sp["plq_clone_size"] == 1]
            # Also state-level expansion rate: Early_Any4 vs Cyto_Pos
            g_e = sp[sp["is_Early_Any4"] == 1]
            g_c = sp[sp["is_Cyto_Pos"] == 1]
            per_pt_state.append({
                "PID": pid, "n_exp": len(g_exp), "n_sng": len(g_sng),
                "Early4_exp_minus_sng": float(g_exp["Early4"].mean() - g_sng["Early4"].mean()),
                "EarlyPct_exp_minus_sng": float(100.0 * (g_exp["is_Early_Any4"].mean() - g_sng["is_Early_Any4"].mean())),
                "IL7R_exp_minus_sng": float(g_exp["log_IL7R"].mean() - g_sng["log_IL7R"].mean()),
                "GZMK_exp_minus_sng": float(g_exp["log_GZMK"].mean() - g_sng["log_GZMK"].mean()),
                "GZMB_exp_minus_sng": float(g_exp["log_GZMB"].mean() - g_sng["log_GZMB"].mean()),
                "Cyto4_exp_minus_sng": float(g_exp["Cyto4"].mean() - g_sng["Cyto4"].mean()),
                "ExpRate_Early_pct": float(100.0 * (g_e["plq_clone_size"] >= 2).mean()) if len(g_e) >= 3 else np.nan,
                "ExpRate_Cyto_pct": float(100.0 * (g_c["plq_clone_size"] >= 2).mean()) if len(g_c) >= 3 else np.nan,
                "MeanCloneSize_Early": float(g_e["plq_clone_size"].mean()) if len(g_e) >= 3 else np.nan,
                "MeanCloneSize_Cyto": float(g_c["plq_clone_size"].mean()) if len(g_c) >= 3 else np.nan,
            })
        pt_cs = pd.DataFrame(per_pt_state)
        for col in ["Early4_exp_minus_sng", "EarlyPct_exp_minus_sng", "IL7R_exp_minus_sng", "GZMK_exp_minus_sng", "GZMB_exp_minus_sng", "Cyto4_exp_minus_sng"]:
            st_r = exact_paired_stats(pt_cs[col].to_numpy())
            cs_tests.append({"entry": entry_lbl, "contrast": col, **st_r})
        # Also test Early vs Cyto expansion rate
        st_er = exact_paired_stats((pt_cs["ExpRate_Early_pct"] - pt_cs["ExpRate_Cyto_pct"]).to_numpy())
        cs_tests.append({"entry": entry_lbl, "contrast": "ExpRate_Early_minus_Cyto_pct", **st_er})

    cs_df = pd.DataFrame(cs_rows)
    cs_test_df = pd.DataFrame(cs_tests)
    cs_df.to_csv(TAB / "T3A3_CloneSize_Architecture_PerPatient.csv", index=False)
    cs_test_df.to_csv(TAB / "T3A3_CloneSize_Architecture_PairedTests.csv", index=False)

    print("\n=== 3A-3: PLAQUE CLONE-SIZE ARCHITECTURE (Expanded >=2 vs Singleton =1, n=6 patients) ===")
    print(cs_test_df[cs_test_df["entry"] == "Strict_RNA_CD8"].to_string(index=False))

    # Mean summary across 6 patients by clone size bin
    print("\n=== 3A-3 MEAN ACROSS 6 PATIENTS BY CLONE SIZE BIN (Strict_RNA_CD8) ===")
    print(cs_df[cs_df["entry"] == "Strict_RNA_CD8"].groupby("size_bin")[["n_cells", "pct_Early_Any4", "pct_Cyto_Pos", "Early4", "IL7R", "GZMK", "GZMB", "Cyto4"]].mean().round(3).to_string())


if __name__ == "__main__":
    main()
