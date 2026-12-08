"""Remote Python Regulon Network Inference (DoRothEA A-C + decoupler ULM & AUCell)
for LUO_NICHE_REGULON_CLOSURE_v1/run01."""
from pathlib import Path
import sys
import json
import zipfile
import platform

phase = sys.argv[1]
d = Path(sys.argv[2])

import numpy as np
import pandas as pd
from scipy import io as sio, sparse, stats
import anndata as ad

# Unpack matching official decoupler pure-python wheel into task_py_site (never modifies shared env!)
site_dir = d / "task_py_site"
site_dir.mkdir(exist_ok=True)
np_major = int(np.__version__.split(".")[0])
whl_name = "decoupler-1.9.2-py3-none-any.whl" if np_major >= 2 else "decoupler-1.8.0-py3-none-any.whl"
if not (site_dir / "decoupler").exists():
    with zipfile.ZipFile(d / "resources" / whl_name) as zf:
        zf.extractall(site_dir)
sys.path.insert(0, str(site_dir))
import decoupler as dc

SEED = 20261118

def dump(p: Path, obj) -> None:
    p.write_text(json.dumps(obj, ensure_ascii=False, indent=2), encoding="utf-8")

def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    out = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    if not ok.any():
        return out
    pv = p[ok]
    n = len(pv)
    order = np.argsort(pv)
    ranked = pv[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    ranked = np.clip(ranked, 0.0, 1.0)
    tmp = np.empty_like(pv)
    tmp[order] = ranked
    out[ok] = tmp
    return out

def calc_auc(y_bin: np.ndarray, scores: np.ndarray) -> float:
    pos = scores[y_bin == 1]
    neg = scores[y_bin == 0]
    if len(pos) == 0 or len(neg) == 0:
        return np.nan
    u, _ = stats.mannwhitneyu(pos, neg, alternative="two-sided")
    return float(u / (len(pos) * len(neg)))

# ==============================================================================
# PHASE 1: SYNTHETIC PREFLIGHT (NO REAL STUDY DATA READ)
# ==============================================================================
if phase == "preflight":
    net = pd.read_csv(d / "resources/dorothea_ABC_human_official.csv.gz")
    net_pos = net[net["mor"] > 0].copy()
    assert len(net) > 10000 and "TCF7" in set(net["source"]) and "TBX21" in set(net["source"])

    tcf7_pos_t = net_pos[net_pos["source"] == "TCF7"]["target"].tolist()[:15]
    tbx21_pos_t = [g for g in net_pos[net_pos["source"] == "TBX21"]["target"].tolist() if g not in tcf7_pos_t][:15]
    bg_genes = [f"BG_GENE_{i}" for i in range(60)]
    all_g = tcf7_pos_t + tbx21_pos_t + bg_genes

    rng = np.random.default_rng(SEED)
    X = rng.uniform(0.0, 0.3, size=(40, len(all_g))).astype(np.float32)
    X[:20, :len(tcf7_pos_t)] += 3.0
    X[20:, len(tcf7_pos_t):len(tcf7_pos_t) + len(tbx21_pos_t)] += 3.0

    syn_ad = ad.AnnData(
        X=sparse.csr_matrix(X),
        obs=pd.DataFrame(index=[f"c{i}" for i in range(40)]),
        var=pd.DataFrame(index=all_g),
    )
    dc.run_ulm(mat=syn_ad, net=net, source="source", target="target", weight="weight", min_n=5, use_raw=False)
    dc.run_aucell(mat=syn_ad, net=net_pos, source="source", target="target", min_n=5, seed=SEED, use_raw=False)

    ulm_df = syn_ad.obsm["ulm_estimate"]
    auc_df = syn_ad.obsm["aucell_estimate"]
    _, p_tcf7 = stats.mannwhitneyu(ulm_df["TCF7"].iloc[:20], ulm_df["TCF7"].iloc[20:], alternative="greater")
    _, p_tbx = stats.mannwhitneyu(ulm_df["TBX21"].iloc[20:], ulm_df["TBX21"].iloc[:20], alternative="greater")
    assert p_tcf7 < 1e-4 and p_tbx < 1e-4
    assert auc_df["TCF7"].iloc[:20].mean() > auc_df["TCF7"].iloc[20:].mean()

    dump(d / "py_preflight.json", {
        "status": "PY_PREFLIGHT_PASS",
        "real_data_read": False,
        "python": platform.python_version(),
        "numpy": np.__version__,
        "anndata": ad.__version__,
        "decoupler_wheel_used": whl_name,
        "decoupler_version": getattr(dc, "__version__", whl_name),
        "dorothea_ABC_edges": int(len(net)),
        "dorothea_ABC_TFs": int(net["source"].nunique()),
        "synthetic_TCF7_p": float(p_tcf7),
        "synthetic_TBX21_p": float(p_tbx),
    })
    print("PY_PREFLIGHT_PASS")
    sys.exit(0)

# ==============================================================================
# PHASE 2: FORMAL SCIENTIFIC COMPUTE
# ==============================================================================
assert phase == "compute"
net = pd.read_csv(d / "resources/dorothea_ABC_human_official.csv.gz")
net_pos = net[net["mor"] > 0].copy()

# ------------------------------------------------------------------------------
# 1. GSE314596 (15,973 PURE SINGLE-POSITIVE CD8ab+ CELLS, 26 HUMAN CORONARY ARTERIES)
# ------------------------------------------------------------------------------
print("[Py 1/3] Loading GSE314596 15,973-cell sparse matrix and running decoupler ULM + AUCell...")
m1_meta = pd.read_csv(d / "m1_pure_15973_cells.csv.gz")
clin26 = pd.read_csv(d / "clinical_g314_26_merged.csv")
genes_15k = (d / "tmp_g314_15973_genes.txt").read_text().splitlines()
bcs_15k = (d / "tmp_g314_15973_barcodes.txt").read_text().splitlines()
mtx_15k = sio.mmread(str(d / "tmp_g314_15973_norm.mtx")).T.tocsr().astype(np.float32)

assert mtx_15k.shape == (len(bcs_15k), len(genes_15k))
assert bcs_15k == m1_meta["barcode"].tolist()

ad_15k = ad.AnnData(
    X=mtx_15k,
    obs=pd.DataFrame(index=bcs_15k),
    var=pd.DataFrame(index=genes_15k),
)
dc.run_ulm(mat=ad_15k, net=net, source="source", target="target", weight="weight", min_n=5, use_raw=False)
dc.run_aucell(mat=ad_15k, net=net_pos, source="source", target="target", min_n=5, seed=SEED, use_raw=False)

ulm_15k = ad_15k.obsm["ulm_estimate"]
auc_15k = ad_15k.obsm["aucell_estimate"]
common_tfs = sorted(set(ulm_15k.columns))
print(f"Evaluated {len(common_tfs)} TFs by ULM and {auc_15k.shape[1]} TFs by AUCell on GSE314596.")

# 1A. State-level summary across all 6 CD8 substates
states6 = [
    "C2a: Naive-like CD8+ T",
    "C2b: Resident Stem-like CD8+ T",
    "GZMK+ TCF7lo CD8+ T",
    "PRF1+GZMB+ TCF7lo CD8+ T",
    "Proliferating CD8+ T",
    "IFN-response CD8+ T",
]
st_series = m1_meta["refined_6state"].to_numpy()
sb_series = m1_meta["sample_batch"].to_numpy()

tf_target_counts = net[net["target"].isin(set(genes_15k))].groupby("source")["target"].nunique().to_dict()
tf_conf_top = net.groupby("source")["confidence"].first().to_dict()

state_rows = []
for tf in common_tfs:
    v_u = ulm_15k[tf].to_numpy()
    v_a = auc_15k[tf].to_numpy() if tf in auc_15k.columns else np.full(len(v_u), np.nan)
    row = {
        "TF": tf,
        "dorothea_top_confidence": tf_conf_top.get(tf, ""),
        "n_targets_measured": int(tf_target_counts.get(tf, 0)),
    }
    for s_nm, s_short in [
        ("C2a: Naive-like CD8+ T", "C2a_Naive"),
        ("C2b: Resident Stem-like CD8+ T", "C2b_TrStem"),
        ("GZMK+ TCF7lo CD8+ T", "GZMK_Trans"),
        ("PRF1+GZMB+ TCF7lo CD8+ T", "PRF1_GZMB_Cyto"),
        ("Proliferating CD8+ T", "Prolif"),
        ("IFN-response CD8+ T", "IFN"),
    ]:
        mask = st_series == s_nm
        row[f"ULM_mean_{s_short}"] = round(float(np.mean(v_u[mask])), 4)
        row[f"ULM_pos_pct_{s_short}"] = round(float(np.mean(v_u[mask] > 1.96) * 100.0), 2)
        if np.isfinite(v_a[mask]).any():
            row[f"AUCell_mean_{s_short}"] = round(float(np.mean(v_a[mask])), 5)
    state_rows.append(row)
pd.DataFrame(state_rows).to_csv(d / "R1_GSE314596_TF_regulon_6state_summary.csv", index=False)

# 1B. 26-Donor Paired Statistical Comparisons across Key Lineage Transitions!
contrasts = [
    ("C2_TCF7hi_vs_Effector", st_series != "__NONE__", m1_meta["new_cluster"].to_numpy() == "LUO_V1_C2",
     np.isin(st_series, ["GZMK+ TCF7lo CD8+ T", "PRF1+GZMB+ TCF7lo CD8+ T"]), 5),
    ("C2b_TrStem_vs_Effector", st_series != "__NONE__", st_series == "C2b: Resident Stem-like CD8+ T",
     np.isin(st_series, ["GZMK+ TCF7lo CD8+ T", "PRF1+GZMB+ TCF7lo CD8+ T"]), 5),
    ("C2b_TrStem_vs_C2a_Naive", st_series != "__NONE__", st_series == "C2b: Resident Stem-like CD8+ T",
     st_series == "C2a: Naive-like CD8+ T", 5),
    ("C2b_TrStem_vs_GZMK_Trans", st_series != "__NONE__", st_series == "C2b: Resident Stem-like CD8+ T",
     st_series == "GZMK+ TCF7lo CD8+ T", 5),
    ("GZMK_Trans_vs_PRF1_GZMB_Cyto", st_series != "__NONE__", st_series == "GZMK+ TCF7lo CD8+ T",
     st_series == "PRF1+GZMB+ TCF7lo CD8+ T", 5),
]

pair_rows = []
for c_name, _, mask_a, mask_b, min_cells in contrasts:
    c_tmp = []
    for tf in common_tfs:
        vu = ulm_15k[tf].to_numpy()
        va = auc_15k[tf].to_numpy() if tf in auc_15k.columns else None
        da_list, db_list, diff_u, diff_a = [], [], [], []
        for sb in sorted(set(sb_series)):
            ma = (sb_series == sb) & mask_a
            mb = (sb_series == sb) & mask_b
            if ma.sum() >= min_cells and mb.sum() >= min_cells:
                ua = float(vu[ma].mean()); ub = float(vu[mb].mean())
                da_list.append(ua); db_list.append(ub); diff_u.append(ua - ub)
                if va is not None:
                    diff_a.append(float(va[ma].mean() - va[mb].mean()))
        n_d = len(diff_u)
        if n_d >= 6:
            t_stat, t_p = stats.ttest_1samp(diff_u, 0.0)
            try:
                _, w_p = stats.wilcoxon(diff_u)
            except Exception:
                w_p = 1.0
        else:
            t_stat, t_p, w_p = np.nan, np.nan, np.nan
        c_tmp.append({
            "contrast": c_name,
            "TF": tf,
            "confidence": tf_conf_top.get(tf, ""),
            "n_targets": int(tf_target_counts.get(tf, 0)),
            "n_paired_donors": n_d,
            "mean_ULM_groupA": round(float(np.mean(da_list)), 4),
            "mean_ULM_groupB": round(float(np.mean(db_list)), 4),
            "mean_paired_diff_ULM": round(float(np.mean(diff_u)), 4),
            "concordant_pos_donors": int(sum(x > 0 for x in diff_u)),
            "concordant_neg_donors": int(sum(x < 0 for x in diff_u)),
            "paired_ttest_t": round(float(t_stat), 4),
            "paired_ttest_p": float(t_p),
            "paired_wilcoxon_p": float(w_p),
            "mean_paired_diff_AUCell": round(float(np.mean(diff_a)), 5) if diff_a else np.nan,
        })
    cdf = pd.DataFrame(c_tmp)
    cdf["paired_ttest_FDR"] = bh_fdr(cdf["paired_ttest_p"].to_numpy())
    cdf["paired_wilcoxon_FDR"] = bh_fdr(cdf["paired_wilcoxon_p"].to_numpy())
    cdf = cdf.sort_values(["paired_ttest_p"])
    pair_rows.append(cdf)

pd.concat(pair_rows, ignore_index=True).to_csv(d / "R1_GSE314596_TF_regulon_paired_comparisons.csv", index=False)

# 1C. 30-bin DPT Pseudotime Regulon Trajectory Curves (C2a -> C2b -> GZMK -> PRF1+GZMB)
focus_tfs = [t for t in [
    "TCF7", "LEF1", "FOXO1", "MYB", "STAT5A", "STAT5B", "ETS1", "NR3C1",
    "JUN", "FOS", "NFKB1", "MYC", "STAT1", "IRF1", "EOMES", "TBX21", "RUNX3", "PRDM1", "BATF", "HIF1A"
] if t in ulm_15k.columns]

dpt_vals = m1_meta["dpt_6state_rootC2a"].to_numpy()
ok_dpt = np.isfinite(dpt_vals) & np.isin(st_series, [
    "C2a: Naive-like CD8+ T", "C2b: Resident Stem-like CD8+ T",
    "GZMK+ TCF7lo CD8+ T", "PRF1+GZMB+ TCF7lo CD8+ T"
])
sub_idx = np.where(ok_dpt)[0]
ranks = pd.Series(dpt_vals[sub_idx]).rank(method="first").to_numpy()
bins30 = np.minimum((ranks / (len(sub_idx) + 1.0) * 30.0).astype(int), 29)

bin_rows = []
for b in range(30):
    b_ix = sub_idx[bins30 == b]
    r_b = {
        "bin": b + 1,
        "n_cells": len(b_ix),
        "median_DPT": round(float(np.median(dpt_vals[b_ix])), 5),
        "pct_C2a": round(float(np.mean(st_series[b_ix] == "C2a: Naive-like CD8+ T") * 100), 2),
        "pct_C2b": round(float(np.mean(st_series[b_ix] == "C2b: Resident Stem-like CD8+ T") * 100), 2),
        "pct_GZMK": round(float(np.mean(st_series[b_ix] == "GZMK+ TCF7lo CD8+ T") * 100), 2),
        "pct_PRF1_GZMB": round(float(np.mean(st_series[b_ix] == "PRF1+GZMB+ TCF7lo CD8+ T") * 100), 2),
    }
    for tf in focus_tfs:
        r_b[f"ULM_{tf}"] = round(float(ulm_15k[tf].to_numpy()[b_ix].mean()), 4)
        if tf in auc_15k.columns:
            r_b[f"AUCell_{tf}"] = round(float(auc_15k[tf].to_numpy()[b_ix].mean()), 5)
    bin_rows.append(r_b)
pd.DataFrame(bin_rows).to_csv(d / "R1_GSE314596_TF_regulon_DPT30bins.csv", index=False)

# 1D. Donor-level (26 coronary arteries) TF Regulon Activity in C2pure and C2b + Clinical Disease Tests
don_reg_rows = []
for sb in sorted(set(sb_series)):
    m_c2 = (sb_series == sb) & (m1_meta["new_cluster"].to_numpy() == "LUO_V1_C2")
    m_c2b = (sb_series == sb) & (st_series == "C2b: Resident Stem-like CD8+ T")
    r_d = {"sample_batch": sb, "n_C2": int(m_c2.sum()), "n_C2b": int(m_c2b.sum())}
    for tf in focus_tfs:
        vu = ulm_15k[tf].to_numpy()
        r_d[f"C2_ULM_{tf}"] = round(float(vu[m_c2].mean()), 4) if m_c2.sum() >= 5 else np.nan
        r_d[f"C2b_ULM_{tf}"] = round(float(vu[m_c2b].mean()), 4) if m_c2b.sum() >= 3 else np.nan
    don_reg_rows.append(r_d)
don_reg_df = clin26.merge(pd.DataFrame(don_reg_rows), on="sample_batch", how="left")
don_reg_df.to_csv(d / "R1_GSE314596_donor26_C2_C2b_TF_regulons.csv", index=False)

# 1E. Non-Circular Test: Does Core6 Surface Surrogate (CD127+CD26+CD49f+CD62L-CCR5-PD1) predict TCF7 / FOXO1 / LEF1 Regulon Activity?
surf_reg_rows = []
for score_col in ["LODO_prob_Y1_Core6", "SimpleCLR_Core6"]:
    sv = m1_meta[score_col].to_numpy()
    for tf in ["TCF7", "LEF1", "FOXO1", "MYB", "TBX21", "EOMES", "PRDM1"]:
        vu = ulm_15k[tf].to_numpy()
        rho_all, p_all = stats.spearmanr(sv, vu)
        y_active = (vu > 1.96).astype(int)  # P < 0.05 active regulon cells
        auc_act = calc_auc(y_active, sv)
        d_aucs = []
        d_rhos = []
        for sb in sorted(set(sb_series)):
            ms = sb_series == sb
            d_rhos.append(float(stats.spearmanr(sv[ms], vu[ms]).statistic))
            ya_s = y_active[ms]
            if ya_s.sum() >= 5 and (len(ya_s) - ya_s.sum()) >= 5:
                d_aucs.append(calc_auc(ya_s, sv[ms]))
        surf_reg_rows.append({
            "surface_predictor": score_col,
            "target_TF_regulon": tf,
            "n_cells": len(sv),
            "active_regulon_prevalence_ULM_gt_1_96": round(float(y_active.mean()), 4),
            "pooled_Spearman_rho": round(float(rho_all), 4),
            "pooled_Spearman_p": float(p_all),
            "donor_median_Spearman_rho": round(float(np.median(d_rhos)), 4),
            "pooled_AUC_predicting_active_regulon": round(float(auc_act), 4),
            "donor_median_AUC_active_regulon": round(float(np.median(d_aucs)), 4) if d_aucs else np.nan,
        })
pd.DataFrame(surf_reg_rows).to_csv(d / "R1_GSE314596_Core6_predicts_TF_regulons.csv", index=False)

# Save cell-level key regulons for GSE314596
cell_reg_15k = m1_meta[["barcode", "sample_batch", "refined_6state", "LUOUMAP_1", "LUOUMAP_2", "dpt_6state_rootC2a"]].copy()
for tf in ["TCF7", "LEF1", "FOXO1", "MYB", "STAT5A", "NR3C1", "JUN", "NFKB1", "TBX21", "EOMES", "PRDM1", "RUNX3", "STAT1"]:
    if tf in ulm_15k.columns:
        cell_reg_15k[f"ULM_{tf}"] = np.round(ulm_15k[tf].to_numpy(), 4)
    if tf in auc_15k.columns:
        cell_reg_15k[f"AUCell_{tf}"] = np.round(auc_15k[tf].to_numpy(), 5)
cell_reg_15k.to_csv(d / "R1_GSE314596_cells_key_TF_regulons.csv.gz", index=False, compression="gzip")

# ------------------------------------------------------------------------------
# 2. CORONARY4_PURE_CD8AB_3029 (3,029 PURE HUMAN CORONARY WALL/PLAQUE CD8 CELLS)
# ------------------------------------------------------------------------------
print("[Py 2/3] Running decoupler ULM + AUCell on Coronary4 (3,029 pure coronary wall/plaque CD8 cells)...")
m2_meta = pd.read_csv(d / "m2_coronary4_3029_cells.csv.gz")
genes_3k = (d / "tmp_cor4_3029_genes.txt").read_text().splitlines()
bcs_3k = (d / "tmp_cor4_3029_barcodes.txt").read_text().splitlines()
mtx_3k = sio.mmread(str(d / "tmp_cor4_3029_norm.mtx")).T.tocsr().astype(np.float32)

assert mtx_3k.shape == (len(bcs_3k), len(genes_3k))
assert bcs_3k == m2_meta["barcode"].tolist()

ad_3k = ad.AnnData(
    X=mtx_3k,
    obs=pd.DataFrame(index=bcs_3k),
    var=pd.DataFrame(index=genes_3k),
)
dc.run_ulm(mat=ad_3k, net=net, source="source", target="target", weight="weight", min_n=5, use_raw=False)
dc.run_aucell(mat=ad_3k, net=net_pos, source="source", target="target", min_n=5, seed=SEED, use_raw=False)

ulm_3k = ad_3k.obsm["ulm_estimate"]
auc_3k = ad_3k.obsm["aucell_estimate"]

is_c6 = m2_meta["M3_RPCA_cluster"].to_numpy() == "RPCA_C6"
is_gzmk = m2_meta["M3_RPCA_state"].astype(str).str.contains("GZMK").to_numpy()
is_cyto = m2_meta["M3_RPCA_state"].astype(str).str.contains("PRF1").to_numpy()

c4_rows = []
for tf in sorted(ulm_3k.columns):
    vu = ulm_3k[tf].to_numpy()
    va = auc_3k[tf].to_numpy() if tf in auc_3k.columns else np.full(len(vu), np.nan)
    _, mw_p = stats.mannwhitneyu(vu[is_c6], vu[is_gzmk | is_cyto], alternative="two-sided")
    # Also check consistency across the 4 datasets!
    ds_diffs = []
    for ds_nm, gdf in m2_meta.groupby("dataset"):
        ix = gdf.index.to_numpy()
        m_s = is_c6[ix]
        m_e = (is_gzmk | is_cyto)[ix]
        if m_s.sum() >= 3 and m_e.sum() >= 5:
            ds_diffs.append(float(vu[ix][m_s].mean() - vu[ix][m_e].mean()))
    c4_rows.append({
        "TF": tf,
        "confidence": tf_conf_top.get(tf, ""),
        "ULM_mean_RPCA_C6_PureStem": round(float(vu[is_c6].mean()), 4),
        "ULM_mean_GZMK_Trans": round(float(vu[is_gzmk].mean()), 4),
        "ULM_mean_PRF1_GZMB_Cyto": round(float(vu[is_cyto].mean()), 4),
        "diff_ULM_C6_vs_Effector": round(float(vu[is_c6].mean() - vu[is_gzmk | is_cyto].mean()), 4),
        "MW_C6_vs_Effector_p": float(mw_p),
        "AUCell_mean_RPCA_C6_PureStem": round(float(np.nanmean(va[is_c6])), 5),
        "AUCell_mean_Effector": round(float(np.nanmean(va[is_gzmk | is_cyto])), 5),
        "concordant_pos_datasets_of_4": int(sum(x > 0 for x in ds_diffs)),
        "concordant_neg_datasets_of_4": int(sum(x < 0 for x in ds_diffs)),
    })
c4_df = pd.DataFrame(c4_rows)
c4_df["MW_C6_vs_Effector_FDR"] = bh_fdr(c4_df["MW_C6_vs_Effector_p"].to_numpy())
c4_df.sort_values("MW_C6_vs_Effector_p").to_csv(d / "R2_Coronary4_3029_TF_regulon_summary.csv", index=False)

cell_reg_3k = m2_meta[["barcode", "dataset", "sample_batch", "condition_detail", "M3_RPCA_cluster", "M3_RPCA_state", "M3_UMAP1", "M3_UMAP2"]].copy()
for tf in ["TCF7", "LEF1", "FOXO1", "MYB", "STAT5A", "NR3C1", "JUN", "NFKB1", "TBX21", "EOMES", "PRDM1", "RUNX3", "STAT1"]:
    if tf in ulm_3k.columns:
        cell_reg_3k[f"ULM_{tf}"] = np.round(ulm_3k[tf].to_numpy(), 4)
    if tf in auc_3k.columns:
        cell_reg_3k[f"AUCell_{tf}"] = np.round(auc_3k[tf].to_numpy(), 5)
cell_reg_3k.to_csv(d / "R2_Coronary4_3029_cells_key_TF_regulons.csv.gz", index=False, compression="gzip")

# 3. Clean up temporary large .mtx files so server run folder stays compact
print("[Py 3/3] Cleaning up temporary .mtx intermediates...")
for tmp_nm in [
    "tmp_g314_15973_norm.mtx", "tmp_g314_15973_genes.txt", "tmp_g314_15973_barcodes.txt",
    "tmp_cor4_3029_norm.mtx", "tmp_cor4_3029_genes.txt", "tmp_cor4_3029_barcodes.txt",
]:
    tp = d / tmp_nm
    if tp.exists():
        tp.unlink()

dump(d / "py_compute_done.json", {
    "status": "PY_COMPUTE_COMPLETE",
    "decoupler_wheel": whl_name,
    "g314_tfs_evaluated": len(common_tfs),
    "coronary4_tfs_evaluated": int(ulm_3k.shape[1]),
    "g314_TCF7_ULM_C2b": round(float(ulm_15k["TCF7"].to_numpy()[st_series == "C2b: Resident Stem-like CD8+ T"].mean()), 4),
    "g314_TCF7_ULM_Cyto": round(float(ulm_15k["TCF7"].to_numpy()[st_series == "PRF1+GZMB+ TCF7lo CD8+ T"].mean()), 4),
    "cor4_TCF7_ULM_RPCA_C6": round(float(ulm_3k["TCF7"].to_numpy()[is_c6].mean()), 4),
})
print("PY_COMPUTE_COMPLETE")
