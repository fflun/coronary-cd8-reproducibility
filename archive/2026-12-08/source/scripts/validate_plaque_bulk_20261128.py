# -*- coding: utf-8 -*-
"""Pre-specified cross-cohort validation of coronary C2 early-memory vs effector/cytotoxic CD8
balance and C2b->cDC1 niche axis across 6 public human atherosclerotic plaque GEO cohorts:
  1. GSE43292 (n=64, 32 paired carotid atheroma plaque vs intact arterial wall)
  2. GSE28829 (n=29, 16 advanced vs 13 early carotid plaques)
  3. GSE163154 (n=43, vulnerable IPH vs stable non-IPH carotid plaques)
  4. GSE100927 (n=104, atherosclerotic vs control arteries across carotid, femoral, infra-popliteal)
  5. GSE120521 (n=8, 4 paired unstable/ruptured vs stable carotid plaque regions, RNA-seq)
  6. GSE21545 (n=126 carotid plaques + n=97 PBMC, prospective post-CEA ischemic events)

Strictly controls for total CD8 (CD8A/CD8B) and CD4 infiltration to distinguish genuine state shifts
from bulk immune-abundance confounding. Pure NumPy/Pandas/Math (zero scipy/sklearn).
"""

import gzip
import math
import re
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(r"C:\Users\CYZ20\Documents\单细胞测序")
BASE = ROOT / "results" / "PLAQUE_BULK_VALIDATION_20261128_v1"
DL = BASE / "downloads"
GPL_DIR = DL / "gpl"
TAB_DIR = BASE / "tables"
TAB_DIR.mkdir(parents=True, exist_ok=True)


# ---------------- Pure-Python / NumPy exact statistics ----------------

def _betacf(a, b, x):
    maxit = 200
    eps = 3e-12
    fpmin = 1e-30
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < fpmin:
        d = fpmin
    d = 1.0 / d
    h = d
    for m in range(1, maxit + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < eps:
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


def t_pval_2sided(t_stat, df):
    if not np.isfinite(t_stat) or df <= 0:
        return np.nan
    x = df / (df + t_stat * t_stat)
    return float(betainc(df / 2.0, 0.5, x))


def norm_pval_2sided(z):
    if not np.isfinite(z):
        return np.nan
    return float(math.erfc(abs(z) / math.sqrt(2.0)))


def bh_fdr(pvals):
    p = np.asarray(pvals, dtype=float, copy=True)
    out = np.full(len(p), np.nan, dtype=float)
    ok = np.isfinite(p)
    if not ok.any():
        return out
    pv = p[ok]
    n = len(pv)
    order = np.argsort(pv)
    q = np.empty(n, dtype=float)
    prev = 1.0
    for i in range(n - 1, -1, -1):
        idx = order[i]
        prev = min(prev, pv[idx] * n / (i + 1))
        q[idx] = prev
    out[ok] = q
    return out


def welch_ttest(a, b):
    a = np.asarray(a, dtype=float, copy=True)
    b = np.asarray(b, dtype=float, copy=True)
    a = a[np.isfinite(a)]
    b = b[np.isfinite(b)]
    n1, n2 = len(a), len(b)
    if n1 < 2 or n2 < 2:
        return np.nan, np.nan, np.nan
    m1, m2 = float(a.mean()), float(b.mean())
    v1, v2 = float(a.var(ddof=1)), float(b.var(ddof=1))
    se = math.sqrt(v1 / n1 + v2 / n2)
    if se == 0:
        return m1 - m2, np.nan, np.nan
    t = (m1 - m2) / se
    df = (v1 / n1 + v2 / n2) ** 2 / ((v1 / n1) ** 2 / (n1 - 1) + (v2 / n2) ** 2 / (n2 - 1))
    sp = math.sqrt(((n1 - 1) * v1 + (n2 - 1) * v2) / (n1 + n2 - 2))
    d = (m1 - m2) / sp if sp > 0 else np.nan
    return float(m1 - m2), float(d), t_pval_2sided(t, df)


def mann_whitney_p(a, b):
    a = np.asarray(a, dtype=float, copy=True)
    b = np.asarray(b, dtype=float, copy=True)
    a = a[np.isfinite(a)]
    b = b[np.isfinite(b)]
    n1, n2 = len(a), len(b)
    if n1 < 2 or n2 < 2:
        return np.nan
    comb = np.concatenate([a, b])
    ranks = pd.Series(comb).rank().to_numpy(dtype=float, copy=True)
    u1 = float(ranks[:n1].sum() - n1 * (n1 + 1) / 2.0)
    mu = n1 * n2 / 2.0
    _, counts = np.unique(comb, return_counts=True)
    n = n1 + n2
    tie_term = float(np.sum(counts ** 3 - counts)) / (n * (n - 1)) if n > 1 else 0.0
    sigma = math.sqrt(max(n1 * n2 / 12.0 * (n + 1 - tie_term), 0.0))
    if sigma == 0:
        return 1.0
    diff = abs(u1 - mu)
    z = (diff - 0.5) / sigma if diff > 0.5 else 0.0
    return norm_pval_2sided(z)


def paired_ttest_and_sign(a, b):
    d = np.asarray(a, dtype=float, copy=True) - np.asarray(b, dtype=float, copy=True)
    d = d[np.isfinite(d)]
    n = len(d)
    if n < 2:
        return np.nan, np.nan, np.nan, 0, n
    md = float(d.mean())
    sd = float(d.std(ddof=1))
    t = md / (sd / math.sqrt(n)) if sd > 0 else np.nan
    dz = md / sd if sd > 0 else np.nan
    n_neg = int((d < 0).sum())
    return md, dz, t_pval_2sided(t, n - 1), n_neg, n


def ols_coef_p(y, X, col_idx=1):
    y = np.asarray(y, dtype=float, copy=True)
    X = np.asarray(X, dtype=float, copy=True)
    mask = np.isfinite(y) & np.all(np.isfinite(X), axis=1)
    y, X = y[mask], X[mask]
    n, k = X.shape
    if n <= k + 1:
        return np.nan, np.nan
    beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    s2 = float((resid @ resid) / (n - k))
    cov = s2 * np.linalg.pinv(X.T @ X)
    se = math.sqrt(max(float(cov[col_idx, col_idx]), 0.0))
    if se == 0:
        return float(beta[col_idx]), np.nan
    t = float(beta[col_idx]) / se
    return float(beta[col_idx]), t_pval_2sided(t, n - k)


def logrank_test(times, events, group_high):
    t = np.asarray(times, dtype=float, copy=True)
    e = np.asarray(events, dtype=int, copy=True)
    g = np.asarray(group_high, dtype=int, copy=True)
    mask = np.isfinite(t) & (t >= 0)
    t, e, g = t[mask], e[mask], g[mask]
    event_times = np.unique(t[e == 1])
    o1 = e1 = v1 = 0.0
    for ti in event_times:
        at_risk = t >= ti
        n = float(at_risk.sum())
        n1 = float((at_risk & (g == 1)).sum())
        d = float(((t == ti) & (e == 1)).sum())
        d1 = float(((t == ti) & (e == 1) & (g == 1)).sum())
        if n <= 1:
            continue
        o1 += d1
        e1 += d * (n1 / n)
        v1 += (n1 * (n - n1) * d * (n - d)) / (n * n * (n - 1.0))
    if v1 <= 0:
        return np.nan, np.nan
    z = (o1 - e1) / math.sqrt(v1)
    return float(z), norm_pval_2sided(z)


# ---------------- GEO Platform & Matrix Loaders ----------------

def load_gpl_map(gpl_name):
    if gpl_name in ("GPL570", "GPL6244", "GPL6104"):
        fp = GPL_DIR / f"{gpl_name}.annot.gz"
        sym_col = "Gene symbol"
        opener = gzip.open
    elif gpl_name == "GPL17077":
        fp = GPL_DIR / "GPL17077_self.soft"
        sym_col = "GENE_SYMBOL"
        opener = open
    else:
        raise ValueError(f"Unknown GPL {gpl_name}")

    mapping = {}
    with opener(fp, "rt", encoding="utf-8", errors="ignore") as f:
        in_tbl = False
        idx_id = idx_sym = None
        for line in f:
            if line.startswith("!platform_table_begin"):
                in_tbl = True
                hdr = next(f).rstrip("\r\n").split("\t")
                idx_id = hdr.index("ID")
                idx_sym = hdr.index(sym_col)
                continue
            if line.startswith("!platform_table_end"):
                break
            if in_tbl:
                parts = line.rstrip("\r\n").split("\t")
                if len(parts) <= max(idx_id, idx_sym):
                    continue
                pid = parts[idx_id].strip().strip('"')
                sym = parts[idx_sym].strip().strip('"')
                if not sym or "///" in sym or sym in ("---", "NA", "control", "CONTROL"):
                    continue
                mapping[pid] = sym.upper()
    return mapping


def parse_series_matrix(gz_path, gpl_map, collapse="iqr"):
    gsms, titles, chars = [], [], []
    data_lines = []
    in_tbl = False
    hdr = []
    with gzip.open(gz_path, "rt", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if not in_tbl:
                if line.startswith("!Sample_geo_accession"):
                    gsms = [x.strip('"').strip() for x in line.rstrip("\r\n").split("\t")[1:]]
                elif line.startswith("!Sample_title"):
                    titles = [x.strip('"').strip() for x in line.rstrip("\r\n").split("\t")[1:]]
                elif line.startswith("!Sample_characteristics_ch1"):
                    chars.append([x.strip('"').strip() for x in line.rstrip("\r\n").split("\t")[1:]])
                elif line.startswith("!series_matrix_table_begin"):
                    in_tbl = True
                    hdr = [x.strip('"').strip() for x in next(f).rstrip("\r\n").split("\t")]
            else:
                if line.startswith("!series_matrix_table_end"):
                    break
                data_lines.append([x.strip('"').strip() for x in line.rstrip("\r\n").split("\t")])

    meta = pd.DataFrame({"gsm": gsms, "title": titles})
    for ci, c in enumerate(chars):
        meta[f"char_{ci}"] = c

    mat = pd.DataFrame(data_lines, columns=hdr)
    mat = mat.set_index(hdr[0])
    mat = mat.apply(pd.to_numeric, errors="coerce")

    q99 = float(np.nanpercentile(mat.to_numpy(dtype=float, copy=True), 99))
    scale_note = f"already_log (q99={q99:.2f})"
    if q99 > 50:
        mat = np.log2(mat.clip(lower=0) + 1.0)
        scale_note = f"log2p1_applied (raw_q99={q99:.1f})"

    syms = mat.index.map(gpl_map)
    keep = syms.notna()
    mat = mat.loc[keep].copy()
    mat["__gene__"] = syms[keep].to_numpy()
    if collapse == "iqr":
        iqr = mat.iloc[:, :-1].quantile(0.75, axis=1) - mat.iloc[:, :-1].quantile(0.25, axis=1)
        mat["__iqr__"] = iqr.fillna(0.0)
        mat = mat.sort_values("__iqr__", ascending=False).drop_duplicates("__gene__", keep="first")
        mat = mat.set_index("__gene__").drop(columns=["__iqr__"])
    elif collapse == "mean":
        mat = mat.groupby("__gene__", sort=False).mean()
    else:
        raise ValueError(collapse)

    mat = mat[meta["gsm"].tolist()]
    return mat, meta, scale_note


def load_gse120521():
    fp = DL / "GSE120521_Athero_RNAseq_FPKM.xlsx"
    df = pd.read_excel(fp)
    samp_cols = [c for c in df.columns if "FPKM" in c]
    df["__gene__"] = df["name"].astype(str).str.strip().str.upper()
    df = df[df["__gene__"].notna() & (df["__gene__"] != "NAN") & (df["__gene__"] != "")].copy()
    mat = df[samp_cols].apply(pd.to_numeric, errors="coerce")
    mat = np.log2(mat.clip(lower=0) + 1.0)
    mat["__gene__"] = df["__gene__"].to_numpy()
    mat["__mean__"] = mat[samp_cols].mean(axis=1)
    mat = mat.sort_values("__mean__", ascending=False).drop_duplicates("__gene__", keep="first")
    mat = mat.set_index("__gene__").drop(columns=["__mean__"])

    rows = []
    for c in samp_cols:
        num = int(re.search(r"MB(\d+)", c).group(1))
        state = "unstable" if "unstable" in c else "stable"
        pair_id = (num + 1) // 2
        rows.append({"gsm": c, "title": c, "group": state, "pair_id": pair_id})
    meta = pd.DataFrame(rows)
    return mat, meta, "log2(FPKM+1)"


# ---------------- Pre-specified Frozen Endpoints ----------------

def load_frozen_41g():
    b4 = pd.read_csv(ROOT / "results/tables/LUO_RNA_SURROGATE_BENCHMARK_v2/B4_v2_Frozen_Coronary_Model_Full_Deployment_Params.csv")
    r7 = b4[b4["model_id"] == "R7_C2_NoCognate_41g"].copy()
    r7["gene"] = r7["gene"].astype(str).str.upper()
    assert len(r7) == 41, f"Expected 41 genes, got {len(r7)}"
    return dict(zip(r7["gene"], r7["beta"]))


EARLY_MEM_7 = ["TCF7", "LEF1", "CCR7", "SELL", "IL7R", "MAL", "LTB"]
EFF_CYTO_7 = ["GZMK", "GZMB", "PRF1", "NKG7", "CCL5", "GNLY", "GZMA"]
C2B_CDC1_SEND = ["XCL1", "FLT3LG", "CD40LG"]
CDC1_RECV = ["XCR1", "CLEC9A"]
CYTO_MAC_SEND = ["IFNG", "GZMB", "CCL5"]
STROMAL_NICHE = ["IL7", "CCL21", "CXCL12"]
CD8_LIN = ["CD8A", "CD8B"]
CD4_LIN = ["CD4"]
SINGLE_GENES_18 = [
    "TCF7", "LEF1", "CCR7", "SELL", "IL7R",
    "GZMK", "GZMB", "PRF1", "NKG7", "CCL5",
    "XCL1", "XCR1", "CLEC9A", "IL7", "CCL21",
    "CD8A", "CD8B", "CD4",
]

PRIMARY_ENDPOINTS = [
    "E1_Frozen41g_C2",
    "E2_Balance_EarlyMem_minus_EffCyto",
    "Comp_EarlyMem7",
    "Comp_EffCyto7",
    "E3_Axis_C2bSend_minus_CytoSend",
    "Comp_cDC1_XCR1_CLEC9A",
    "Comp_Stromal_IL7_CCL21_CXCL12",
    "Ctrl_CD8_AB",
    "Ctrl_CD4",
]


def score_cohort(mat: pd.DataFrame, weights_41: dict):
    mu = mat.mean(axis=1)
    sd = mat.std(axis=1, ddof=0).replace(0, np.nan)
    z = mat.sub(mu, axis=0).div(sd, axis=0)

    def mean_z(genes):
        present = [g for g in genes if g in z.index and z.loc[g].notna().all()]
        if not present:
            return pd.Series(np.nan, index=mat.columns), 0
        return z.loc[present].mean(axis=0), len(present)

    p41 = [g for g in weights_41 if g in z.index and z.loc[g].notna().all()]
    w_vec = np.array([weights_41[g] for g in p41], dtype=float)
    w_norm = float(np.sum(np.abs(w_vec)))
    e1 = pd.Series((z.loc[p41].T.to_numpy(dtype=float, copy=True) @ w_vec) / (w_norm if w_norm > 0 else 1.0),
                   index=mat.columns)

    em7, n_em = mean_z(EARLY_MEM_7)
    ef7, n_ef = mean_z(EFF_CYTO_7)
    e2_bal = em7 - ef7

    send_c2b, n_sc = mean_z(C2B_CDC1_SEND)
    send_cyto, n_sm = mean_z(CYTO_MAC_SEND)
    cdc1, n_dc = mean_z(CDC1_RECV)
    stromal, n_st = mean_z(STROMAL_NICHE)
    e3_axis = send_c2b - send_cyto

    cd8_z, n_cd8 = mean_z(CD8_LIN)
    cd4_z, n_cd4 = mean_z(CD4_LIN)

    out = pd.DataFrame({
        "E1_Frozen41g_C2": e1,
        "E2_Balance_EarlyMem_minus_EffCyto": e2_bal,
        "Comp_EarlyMem7": em7,
        "Comp_EffCyto7": ef7,
        "E3_Axis_C2bSend_minus_CytoSend": e3_axis,
        "Comp_cDC1_XCR1_CLEC9A": cdc1,
        "Comp_Stromal_IL7_CCL21_CXCL12": stromal,
        "Ctrl_CD8_AB": cd8_z,
        "Ctrl_CD4": cd4_z,
    }, index=mat.columns)
    for g in SINGLE_GENES_18:
        out[f"gene_{g}"] = z.loc[g] if (g in z.index and z.loc[g].notna().all()) else np.nan
    cov = {"n41": len(p41), "n_em7": n_em, "n_ef7": n_ef, "n_cd8": n_cd8, "n_cd4": n_cd4, "n_dc": n_dc, "n_st": n_st}
    return out, cov


def eval_features(cohort_name, contrast_label, scores_df, features, is_case, pair_ids=None, extra_covs=None, n41=None):
    rows = []
    is_case = np.asarray(is_case, dtype=bool, copy=True)
    n_case = int(is_case.sum())
    n_ctrl = int((~is_case).sum())

    for ep in features:
        y = scores_df[ep].to_numpy(dtype=float, copy=True)
        if not np.isfinite(y).all():
            rows.append({
                "cohort": cohort_name, "contrast": contrast_label, "paired": pair_ids is not None,
                "n_case": n_case, "n_ctrl": n_ctrl, "n41": n41, "endpoint": ep,
                "diff_case_minus_ctrl": np.nan, "effect_d": np.nan, "p_ttest": np.nan, "p_mw": np.nan,
                "adj_CD8_CD4_beta": np.nan, "adj_CD8_CD4_p": np.nan, "note": "missing_gene",
            })
            continue

        if pair_ids is not None:
            tmp = pd.DataFrame({"y": y, "case": is_case, "pid": pair_ids})
            piv = tmp.pivot_table(index="pid", columns="case", values="y", aggfunc="mean").dropna()
            diff, d_eff, p_raw, n_neg, n_pairs = paired_ttest_and_sign(piv[True].to_numpy(), piv[False].to_numpy())
            p_np = np.nan
            dir_frac = f"{n_neg}/{n_pairs} down" if diff < 0 else f"{n_pairs - n_neg}/{n_pairs} up"
            if ep not in ("Ctrl_CD8_AB", "Ctrl_CD4", "gene_CD8A", "gene_CD8B", "gene_CD4"):
                pids_dum = pd.get_dummies(pair_ids, drop_first=True, dtype=float).to_numpy()
                X = np.column_stack([
                    np.ones(len(y)),
                    is_case.astype(float),
                    scores_df["Ctrl_CD8_AB"].to_numpy(dtype=float, copy=True),
                    scores_df["Ctrl_CD4"].to_numpy(dtype=float, copy=True),
                    pids_dum,
                ])
                adj_b, adj_p = ols_coef_p(y, X, col_idx=1)
            else:
                adj_b, adj_p = np.nan, np.nan
        else:
            diff, d_eff, p_raw = welch_ttest(y[is_case], y[~is_case])
            p_np = mann_whitney_p(y[is_case], y[~is_case])
            dir_frac = f"n={n_case} vs {n_ctrl}"
            if ep not in ("Ctrl_CD8_AB", "Ctrl_CD4", "gene_CD8A", "gene_CD8B", "gene_CD4"):
                cols = [
                    np.ones(len(y)),
                    is_case.astype(float),
                    scores_df["Ctrl_CD8_AB"].to_numpy(dtype=float, copy=True),
                    scores_df["Ctrl_CD4"].to_numpy(dtype=float, copy=True),
                ]
                if extra_covs is not None:
                    cols.append(extra_covs)
                X = np.column_stack(cols)
                adj_b, adj_p = ols_coef_p(y, X, col_idx=1)
            else:
                adj_b, adj_p = np.nan, np.nan

        rows.append({
            "cohort": cohort_name,
            "contrast": contrast_label,
            "paired": pair_ids is not None,
            "n_case": n_case,
            "n_ctrl": n_ctrl,
            "n41": n41,
            "endpoint": ep,
            "diff_case_minus_ctrl": diff,
            "effect_d": d_eff,
            "p_ttest": p_raw,
            "p_mw": p_np,
            "adj_CD8_CD4_beta": adj_b,
            "adj_CD8_CD4_p": adj_p,
            "note": dir_frac,
        })
    return pd.DataFrame(rows)


def main():
    w41 = load_frozen_41g()
    print(f"Loaded frozen R7_C2_NoCognate_41g ({len(w41)} genes)")

    gpl_cache = {}
    def get_gpl(g):
        if g not in gpl_cache:
            gpl_cache[g] = load_gpl_map(g)
            print(f"  GPL {g}: {len(gpl_cache[g])} unambiguous probes")
        return gpl_cache[g]

    all_res = []
    all_single = []
    all_sample_scores = []
    probe_sens = []

    single_cols = [f"gene_{g}" for g in SINGLE_GENES_18]

    def run_cohort_eval(cohort_name, contrast_label, scores, cov, is_case, group_labels, pair_ids=None, extra_covs=None):
        all_res.append(eval_features(cohort_name, contrast_label, scores, PRIMARY_ENDPOINTS,
                                     is_case, pair_ids=pair_ids, extra_covs=extra_covs, n41=cov["n41"]))
        all_single.append(eval_features(cohort_name, contrast_label, scores, single_cols,
                                        is_case, pair_ids=pair_ids, extra_covs=extra_covs, n41=cov["n41"]))
        s_out = scores.copy()
        s_out["sample_id"] = s_out.index
        s_out["cohort"] = cohort_name
        s_out["group"] = group_labels
        s_out["pair_id"] = pair_ids if pair_ids is not None else ""
        all_sample_scores.append(s_out)

    # ---- 1. GSE43292 (32 paired carotid atheroma vs intact wall) ----
    mat43, meta43, sc43 = parse_series_matrix(DL / "GSE43292_series_matrix.txt.gz", get_gpl("GPL6244"), collapse="iqr")
    scores43, cov43 = score_cohort(mat43, w41)
    is_plq43 = meta43["char_2"].str.contains("Atheroma", case=False).to_numpy()
    pids43 = meta43["char_0"].str.replace("patient:", "", regex=False).str.strip().to_numpy()
    assert len(set(pids43[is_plq43])) == 32 and len(set(pids43[~is_plq43])) == 32, "GSE43292 pairing mismatch!"
    print(f"\n[GSE43292] {sc43}, cov={cov43}, pairs=32")
    run_cohort_eval("GSE43292", "Plaque vs Intact (32 paired)", scores43, cov43, is_plq43,
                    np.where(is_plq43, "Plaque", "Intact"), pair_ids=pids43)

    # Probe sensitivity (mean collapse)
    mat43_m, _, _ = parse_series_matrix(DL / "GSE43292_series_matrix.txt.gz", get_gpl("GPL6244"), collapse="mean")
    sc43_m, _ = score_cohort(mat43_m, w41)
    probe_sens.append(eval_features("GSE43292_MeanCollapse", "Plaque vs Intact (32 paired)", sc43_m,
                                    ["E1_Frozen41g_C2", "E2_Balance_EarlyMem_minus_EffCyto"], is_plq43, pair_ids=pids43))

    # ---- 2. GSE28829 (16 advanced vs 13 early carotid plaques) ----
    mat28, meta28, sc28 = parse_series_matrix(DL / "GSE28829_series_matrix.txt.gz", get_gpl("GPL570"), collapse="iqr")
    scores28, cov28 = score_cohort(mat28, w41)
    is_adv28 = meta28["char_1"].str.contains("advanced", case=False).to_numpy()
    print(f"\n[GSE28829] {sc28}, cov={cov28}, adv={is_adv28.sum()}, early={(~is_adv28).sum()}")
    run_cohort_eval("GSE28829", "Advanced vs Early Plaque (16 vs 13)", scores28, cov28, is_adv28,
                    np.where(is_adv28, "Advanced", "Early"))
    mat28_m, _, _ = parse_series_matrix(DL / "GSE28829_series_matrix.txt.gz", get_gpl("GPL570"), collapse="mean")
    sc28_m, _ = score_cohort(mat28_m, w41)
    probe_sens.append(eval_features("GSE28829_MeanCollapse", "Advanced vs Early Plaque", sc28_m,
                                    ["E1_Frozen41g_C2", "E2_Balance_EarlyMem_minus_EffCyto"], is_adv28))

    # ---- 3. GSE163154 (vulnerable IPH vs stable non-IPH carotid plaques) ----
    mat16, meta16, sc16 = parse_series_matrix(DL / "GSE163154_series_matrix.txt.gz", get_gpl("GPL6104"), collapse="iqr")
    scores16, cov16 = score_cohort(mat16, w41)
    c0_16 = meta16["char_0"].str.strip()
    assert set(c0_16.unique()) == {"classification: IPH", "classification: non-IPH"}, f"Unexpected GSE163154 labels: {c0_16.unique()}"
    is_iph16 = (c0_16 == "classification: IPH").to_numpy()
    print(f"\n[GSE163154] {sc16}, cov={cov16}, IPH={is_iph16.sum()}, non-IPH={(~is_iph16).sum()}")
    run_cohort_eval("GSE163154", f"Vulnerable IPH vs Stable non-IPH ({is_iph16.sum()} vs {(~is_iph16).sum()})",
                    scores16, cov16, is_iph16, np.where(is_iph16, "IPH_Vulnerable", "NonIPH_Stable"))
    mat16_m, _, _ = parse_series_matrix(DL / "GSE163154_series_matrix.txt.gz", get_gpl("GPL6104"), collapse="mean")
    sc16_m, _ = score_cohort(mat16_m, w41)
    probe_sens.append(eval_features("GSE163154_MeanCollapse", "Vulnerable IPH vs Stable non-IPH", sc16_m,
                                    ["E1_Frozen41g_C2", "E2_Balance_EarlyMem_minus_EffCyto"], is_iph16))

    # ---- 4. GSE100927 (104 human arteries: Atherosclerotic vs Control across 3 beds) ----
    mat10, meta10, sc10 = parse_series_matrix(DL / "GSE100927_series_matrix.txt.gz", get_gpl("GPL17077"), collapse="iqr")
    scores10, cov10 = score_cohort(mat10, w41)
    is_ath10 = meta10["char_0"].str.contains("Atherosclerotic", case=False).to_numpy()
    bed10 = meta10["char_0"].str.extract(r"(carotid|femoral|infra-popliteal)", flags=re.I)[0].str.lower().to_numpy()
    sex10 = (meta10["char_1"].str.contains("male", case=False) & ~meta10["char_1"].str.contains("female", case=False)).astype(float).to_numpy()
    bed_dum = pd.get_dummies(bed10, drop_first=True, dtype=float).to_numpy()
    print(f"\n[GSE100927] {sc10}, cov={cov10}, Athero={is_ath10.sum()}, Ctrl={(~is_ath10).sum()}")
    run_cohort_eval("GSE100927_All", "Athero vs Control (All 3 Beds, n=104)", scores10, cov10, is_ath10,
                    np.where(is_ath10, "Athero", "Control") + "_" + bed10,
                    extra_covs=np.column_stack([bed_dum, sex10]))
    mat10_m, _, _ = parse_series_matrix(DL / "GSE100927_series_matrix.txt.gz", get_gpl("GPL17077"), collapse="mean")
    sc10_m, _ = score_cohort(mat10_m, w41)
    probe_sens.append(eval_features("GSE100927_All_MeanCollapse", "Athero vs Control (All 3 Beds)", sc10_m,
                                    ["E1_Frozen41g_C2", "E2_Balance_EarlyMem_minus_EffCyto"], is_ath10,
                                    extra_covs=np.column_stack([bed_dum, sex10])))
    for bname in ["carotid", "femoral", "infra-popliteal"]:
        idx = bed10 == bname
        sc_b, cov_b = score_cohort(mat10.iloc[:, idx], w41)
        all_res.append(eval_features(f"GSE100927_{bname}", f"Athero vs Control ({bname})", sc_b, PRIMARY_ENDPOINTS,
                                     is_ath10[idx], extra_covs=sex10[idx], n41=cov_b["n41"]))
        all_single.append(eval_features(f"GSE100927_{bname}", f"Athero vs Control ({bname})", sc_b, single_cols,
                                        is_ath10[idx], extra_covs=sex10[idx], n41=cov_b["n41"]))

    # ---- 5. GSE120521 (4 paired unstable vs stable carotid plaque regions, RNA-seq) ----
    mat12, meta12, sc12 = load_gse120521()
    scores12, cov12 = score_cohort(mat12, w41)
    is_unst12 = (meta12["group"] == "unstable").to_numpy()
    pids12 = meta12["pair_id"].to_numpy()
    print(f"\n[GSE120521] {sc12}, cov={cov12}, pairs=4")
    run_cohort_eval("GSE120521", "Unstable vs Stable Region (4 paired)", scores12, cov12,
                    is_unst12, meta12["group"].to_numpy(), pair_ids=pids12)

    # ---- 6. GSE21545 (BiKE: 126 Carotid Plaques + 97 PBMC with prospective ischemic events) ----
    mat21, meta21, sc21 = parse_series_matrix(DL / "GSE21545_series_matrix.txt.gz", get_gpl("GPL570"), collapse="iqr")
    is_plq21 = meta21["char_1"].str.contains("plaque", case=False).to_numpy()
    ind21 = meta21["char_0"].str.replace("individual:", "", regex=False).str.strip().to_numpy()
    age21 = pd.to_numeric(meta21["char_2"].str.extract(r"(\d+\.?\d*)")[0], errors="coerce").to_numpy()
    time21 = pd.to_numeric(meta21["char_3"].str.extract(r"(\d+\.?\d*)")[0], errors="coerce").to_numpy()
    event21 = meta21["char_4"].str.contains("TRUE", case=False).to_numpy()
    print(f"\n[GSE21545] {sc21}: plaques={is_plq21.sum()} (events={event21[is_plq21].sum()}), pbmc={(~is_plq21).sum()} (events={event21[~is_plq21].sum()})")

    surv_rows = []
    for label, mask in [("GSE21545_Plaque", is_plq21), ("GSE21545_PBMC", ~is_plq21)]:
        sc_sub, cov_sub = score_cohort(mat21.iloc[:, mask], w41)
        ev = event21[mask]
        tm = time21[mask]
        ag = age21[mask]
        run_cohort_eval(label, f"Future Ischemic Event vs Event-Free ({ev.sum()} vs {(~ev).sum()})",
                        sc_sub, cov_sub, ev, np.where(ev, "Event", "NoEvent"), extra_covs=ag)
        for ep in ["E1_Frozen41g_C2", "E2_Balance_EarlyMem_minus_EffCyto", "Comp_EarlyMem7", "Comp_EffCyto7",
                   "E3_Axis_C2bSend_minus_CytoSend", "Comp_cDC1_XCR1_CLEC9A", "Ctrl_CD8_AB"]:
            vals = sc_sub[ep].to_numpy(dtype=float, copy=True)
            hi = vals >= np.nanmedian(vals)
            z_lr, p_lr = logrank_test(tm, ev.astype(int), hi.astype(int))
            surv_rows.append({
                "cohort": label, "endpoint": ep, "n": len(vals), "events": int(ev.sum()),
                "logrank_z_high_vs_low": z_lr, "logrank_p": p_lr,
                "event_rate_high": float(ev[hi].mean()), "event_rate_low": float(ev[~hi].mean()),
            })

    # Also check paired Plaque vs PBMC within the same patients in GSE21545!
    overlap_inds = sorted(set(ind21[is_plq21]) & set(ind21[~is_plq21]))
    print(f"  GSE21545 paired same-patient Plaque & PBMC individuals: {len(overlap_inds)}")
    if len(overlap_inds) >= 10:
        in_ov = np.isin(ind21, overlap_inds)
        sc_ov, cov_ov = score_cohort(mat21.iloc[:, in_ov], w41)
        all_res.append(eval_features("GSE21545_PairedTissue", f"Carotid Plaque vs Same-Patient PBMC ({len(overlap_inds)} paired)",
                                     sc_ov, PRIMARY_ENDPOINTS, is_plq21[in_ov], pair_ids=ind21[in_ov], n41=cov_ov["n41"]))

    # Save tables
    res_df = pd.concat(all_res, ignore_index=True)
    # Add BH-FDR within each primary endpoint across the 6 independent cohorts (using the 6 main contrasts)
    main_cohorts = ["GSE43292", "GSE100927_All", "GSE28829", "GSE163154", "GSE120521", "GSE21545_Plaque"]
    res_df["BH_FDR_6main_raw"] = np.nan
    res_df["BH_FDR_6main_adj"] = np.nan
    for ep in PRIMARY_ENDPOINTS:
        m = (res_df["endpoint"] == ep) & (res_df["cohort"].isin(main_cohorts))
        res_df.loc[m, "BH_FDR_6main_raw"] = bh_fdr(res_df.loc[m, "p_ttest"])
        res_df.loc[m, "BH_FDR_6main_adj"] = bh_fdr(res_df.loc[m, "adj_CD8_CD4_p"])

    res_df.to_csv(TAB_DIR / "T2_Bulk6Cohorts_CrossValidation_Results.csv", index=False, encoding="utf-8-sig")
    surv_df = pd.DataFrame(surv_rows)
    surv_df.to_csv(TAB_DIR / "T3_GSE21545_Prospective_IschemicEvent_LogRank.csv", index=False, encoding="utf-8-sig")
    pd.concat(all_sample_scores, ignore_index=True).to_csv(TAB_DIR / "T4_AllSample_Scores.csv.gz", index=False, compression="gzip")
    pd.concat(all_single, ignore_index=True).to_csv(TAB_DIR / "T5_SingleGene_Audit.csv", index=False, encoding="utf-8-sig")
    sens_df = pd.concat(probe_sens, ignore_index=True)
    sens_df.to_csv(TAB_DIR / "T6_ProbeCollapse_Sensitivity.csv", index=False, encoding="utf-8-sig")

    print("\n================ KEY SUMMARY ACROSS 6 HUMAN PLAQUE COHORTS ================")
    for ep in ["E1_Frozen41g_C2", "E2_Balance_EarlyMem_minus_EffCyto", "Comp_EarlyMem7", "Comp_EffCyto7",
               "E3_Axis_C2bSend_minus_CytoSend", "Comp_cDC1_XCR1_CLEC9A", "Ctrl_CD8_AB", "Ctrl_CD4"]:
        print(f"\n>>> ENDPOINT: {ep} <<<")
        s = res_df[res_df["endpoint"] == ep][
            ["cohort", "diff_case_minus_ctrl", "effect_d", "p_ttest", "adj_CD8_CD4_beta", "adj_CD8_CD4_p", "BH_FDR_6main_raw", "BH_FDR_6main_adj", "note"]
        ]
        print(s.to_string(index=False))

    print("\n================ PROBE COLLAPSE SENSITIVITY (MEAN VS IQR) ================")
    print(sens_df[["cohort", "endpoint", "diff_case_minus_ctrl", "p_ttest", "adj_CD8_CD4_beta", "adj_CD8_CD4_p"]].to_string(index=False))

    print("\n================ GSE21545 PROSPECTIVE LOG-RANK ================")
    print(surv_df.to_string(index=False))


if __name__ == "__main__":
    main()
