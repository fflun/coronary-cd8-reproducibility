"""Remote Python Regulon Errata v2 (DoRothEA A-C + decoupler ULM & AUCell)
Fixes missing 'ISG+ CD8+ T' (188 cells) 6th state in R1_GSE314596_TF_regulon_6state_summary_v2.csv
and records exact active positive counts (ULM > 1.96) in R1_GSE314596_Core6_predicts_TF_regulons_v2.csv.
"""
from pathlib import Path
import sys
import json
import zipfile
import platform
import time

phase = sys.argv[1]
d = Path(sys.argv[2])

import numpy as np
import pandas as pd
from scipy import sparse, stats
import anndata as ad

# Unpack matching official decoupler pure-python wheel into task_py_site
site_dir = d / "task_py_site"
site_dir.mkdir(exist_ok=True)
np_major = int(np.__version__.split(".")[0])
whl_name = "decoupler-1.9.2-py3-none-any.whl" if np_major >= 2 else "decoupler-1.8.0-py3-none-any.whl"
if not (site_dir / "decoupler").exists():
    with zipfile.ZipFile(d / "resources" / whl_name) as zf:
        zf.extractall(site_dir)
sys.path.insert(0, str(site_dir))
import decoupler as dc

SEED = 20261118  # Exact same seed as v1 for deterministic parity verification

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

def load_binary_csc(prefix: Path):
    meta = json.loads((prefix.parent / f"{prefix.name}_meta.json").read_text(encoding="utf-8"))
    i = np.fromfile(prefix.parent / f"{prefix.name}_i.bin", dtype="<i4")
    p = np.fromfile(prefix.parent / f"{prefix.name}_p.bin", dtype="<i4")
    x = np.fromfile(prefix.parent / f"{prefix.name}_x.bin", dtype="<f8").astype(np.float32)
    assert len(i) == meta["nnz"] and len(x) == meta["nnz"] and len(p) == meta["ncol"] + 1
    mat_gc = sparse.csc_matrix((x, i, p), shape=(meta["nrow"], meta["ncol"]))
    mat_cg = mat_gc.T.tocsr().astype(np.float32)
    return mat_cg, meta["genes"], meta["barcodes"]

# ==============================================================================
# PHASE 1: SYNTHETIC PREFLIGHT (NO REAL STUDY DATA READ)
# ==============================================================================
if phase == "preflight":
    net = pd.read_csv(d / "resources/dorothea_ABC_human_official.csv.gz")
    net_pos = net[net["mor"] > 0].copy()
    assert len(net) > 10000 and "TCF7" in set(net["source"]) and "STAT1" in set(net["source"])

    # Test binary CSC round-trip loader on synthetic matrix
    rng = np.random.default_rng(SEED)
    syn_gc = sparse.csc_matrix(rng.uniform(0, 2, size=(10, 8)).astype(np.float32))
    syn_gc.data[syn_gc.data < 1.0] = 0.0
    syn_gc.eliminate_zeros()
    (d / "tmp_pf_i.bin").write_bytes(syn_gc.indices.astype("<i4").tobytes())
    (d / "tmp_pf_p.bin").write_bytes(syn_gc.indptr.astype("<i4").tobytes())
    (d / "tmp_pf_x.bin").write_bytes(syn_gc.data.astype("<f8").tobytes())
    dump(d / "tmp_pf_meta.json", {
        "nrow": int(syn_gc.shape[0]), "ncol": int(syn_gc.shape[1]), "nnz": int(syn_gc.nnz),
        "genes": [f"G{k}" for k in range(10)], "barcodes": [f"C{k}" for k in range(8)]
    })
    loaded_cg, _, _ = load_binary_csc(d / "tmp_pf")
    assert np.max(np.abs(loaded_cg.toarray() - syn_gc.T.toarray())) < 1e-6
    for suf in ["_i.bin", "_p.bin", "_x.bin", "_meta.json"]:
        (d / f"tmp_pf{suf}").unlink()

    # Test decoupler ULM + AUCell including STAT1 (ISG sanity check)
    tcf7_pos_t = net_pos[net_pos["source"] == "TCF7"]["target"].tolist()[:15]
    stat1_pos_t = [g for g in net_pos[net_pos["source"] == "STAT1"]["target"].tolist() if g not in tcf7_pos_t][:15]
    bg_genes = [f"BG_GENE_{i}" for i in range(60)]
    all_g = tcf7_pos_t + stat1_pos_t + bg_genes

    X = rng.uniform(0.0, 0.3, size=(40, len(all_g))).astype(np.float32)
    X[:20, :len(tcf7_pos_t)] += 3.0
    X[20:, len(tcf7_pos_t):len(tcf7_pos_t) + len(stat1_pos_t)] += 3.0

    syn_ad = ad.AnnData(X=sparse.csr_matrix(X), obs=pd.DataFrame(index=[f"c{i}" for i in range(40)]), var=pd.DataFrame(index=all_g))
    dc.run_ulm(mat=syn_ad, net=net, source="source", target="target", weight="weight", min_n=5, use_raw=False)
    dc.run_aucell(mat=syn_ad, net=net_pos, source="source", target="target", min_n=5, seed=SEED, use_raw=False)
    ulm_df = syn_ad.obsm["ulm_estimate"]
    _, p_tcf7 = stats.mannwhitneyu(ulm_df["TCF7"].iloc[:20], ulm_df["TCF7"].iloc[20:], alternative="greater")
    _, p_stat1 = stats.mannwhitneyu(ulm_df["STAT1"].iloc[20:], ulm_df["STAT1"].iloc[:20], alternative="greater")
    assert p_tcf7 < 1e-4 and p_stat1 < 1e-4

    dump(d / "py_preflight.json", {
        "status": "PY_PREFLIGHT_PASS",
        "real_data_read": False,
        "python": platform.python_version(),
        "numpy": np.__version__,
        "anndata": ad.__version__,
        "decoupler_wheel_used": whl_name,
        "binary_csc_roundtrip_ok": True,
        "synthetic_TCF7_p": float(p_tcf7),
        "synthetic_STAT1_p": float(p_stat1),
    })
    print("PY_PREFLIGHT_PASS")
    sys.exit(0)

# ==============================================================================
# PHASE 2: FORMAL SCIENTIFIC COMPUTE (GSE314596 15,973 PURE CD8 REGULONS WITH ISG FIXED)
# ==============================================================================
assert phase == "compute"
t0 = time.time()
net = pd.read_csv(d / "resources/dorothea_ABC_human_official.csv.gz")
net_pos = net[net["mor"] > 0].copy()

print("[Py 1/2] Loading GSE314596 15,973-cell binary CSC matrix & running decoupler ULM + AUCell...")
m1_meta = pd.read_csv(d / "m1_pure_15973_cells.csv.gz")
mtx_15k, genes_15k, bcs_15k = load_binary_csc(d / "tmp_g314")
assert mtx_15k.shape == (15973, len(genes_15k))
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

# EXACT 6-state mapping WITH "ISG+ CD8+ T" (188 cells) FIXED!
state_pairs = [
    ("C2a: Naive-like CD8+ T", "C2a_Naive"),
    ("C2b: Resident Stem-like CD8+ T", "C2b_TrStem"),
    ("GZMK+ TCF7lo CD8+ T", "GZMK_Trans"),
    ("PRF1+GZMB+ TCF7lo CD8+ T", "PRF1_GZMB_Cyto"),
    ("Proliferating CD8+ T", "Prolif"),
    ("ISG+ CD8+ T", "ISG"),
]
st_series = m1_meta["refined_6state"].to_numpy()
sb_series = m1_meta["sample_batch"].to_numpy()

observed_states = set(pd.unique(st_series))
expected_states = {s for s, _ in state_pairs}
assert observed_states == expected_states, f"State mismatch: {observed_states} vs {expected_states}"
assert int((st_series == "ISG+ CD8+ T").sum()) == 188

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
    for s_nm, s_short in state_pairs:
        mask = st_series == s_nm
        assert mask.sum() > 0, f"Empty mask for {s_nm}"
        row[f"ULM_mean_{s_short}"] = round(float(np.mean(v_u[mask])), 4)
        row[f"ULM_pos_pct_{s_short}"] = round(float(np.mean(v_u[mask] > 1.96) * 100.0), 2)
        if np.isfinite(v_a[mask]).any():
            row[f"AUCell_mean_{s_short}"] = round(float(np.mean(v_a[mask])), 5)
        else:
            row[f"AUCell_mean_{s_short}"] = np.nan
    state_rows.append(row)

r1_state_df = pd.DataFrame(state_rows)
assert r1_state_df["ULM_mean_ISG"].notna().all() and r1_state_df["ULM_pos_pct_ISG"].notna().all()
r1_state_df.to_csv(d / "R1_GSE314596_TF_regulon_6state_summary_v2.csv", index=False)

# Updated Core6 -> TF regulon table INCLUDING explicit active positive cell counts (ULM > 1.96)!
surf_reg_rows = []
for score_col in ["LODO_prob_Y1_Core6", "SimpleCLR_Core6"]:
    sv = m1_meta[score_col].to_numpy()
    for tf in ["TCF7", "LEF1", "FOXO1", "MYB", "TBX21", "EOMES", "PRDM1", "RUNX3", "STAT1"]:
        if tf not in ulm_15k.columns:
            continue
        vu = ulm_15k[tf].to_numpy()
        rho_all, p_all = stats.spearmanr(sv, vu)
        y_active = (vu > 1.96).astype(int)
        n_pos = int(y_active.sum())
        auc_act = calc_auc(y_active, sv)
        d_aucs, d_rhos = [], []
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
            "active_regulon_n_pos_ULM_gt_1_96": n_pos,
            "active_regulon_prevalence_pct": round(100.0 * n_pos / len(sv), 3),
            "pooled_Spearman_rho": round(float(rho_all), 4),
            "pooled_Spearman_p": float(p_all),
            "donor_median_Spearman_rho": round(float(np.median(d_rhos)), 4),
            "pooled_AUC_predicting_active_regulon": round(float(auc_act), 4),
            "n_donors_eligible_for_donor_AUC_ge5pos": len(d_aucs),
            "donor_median_AUC_active_regulon": round(float(np.median(d_aucs)), 4) if d_aucs else np.nan,
            "low_prevalence_caution": bool(n_pos < 100),
        })
pd.DataFrame(surf_reg_rows).to_csv(d / "R1_GSE314596_Core6_predicts_TF_regulons_v2.csv", index=False)

# Clean up binary CSC intermediates
print("[Py 2/2] Cleaning up temporary binary CSC intermediates...")
for suf in ["_i.bin", "_p.bin", "_x.bin", "_meta.json"]:
    tp = d / f"tmp_g314{suf}"
    if tp.exists():
        tp.unlink()

stat1_isg = float(r1_state_df.loc[r1_state_df["TF"] == "STAT1", "ULM_mean_ISG"].iloc[0])
stat1_c2b = float(r1_state_df.loc[r1_state_df["TF"] == "STAT1", "ULM_mean_C2b_TrStem"].iloc[0])
irf1_isg = float(r1_state_df.loc[r1_state_df["TF"] == "IRF1", "ULM_mean_ISG"].iloc[0])
tcf7_c2b = float(r1_state_df.loc[r1_state_df["TF"] == "TCF7", "ULM_mean_C2b_TrStem"].iloc[0])

dump(d / "py_compute_done.json", {
    "status": "PY_COMPUTE_COMPLETE",
    "elapsed_seconds": round(time.time() - t0, 2),
    "decoupler_wheel": whl_name,
    "g314_tfs_evaluated": len(common_tfs),
    "g314_ISG_cells_mapped": 188,
    "g314_ISG_nan_count": int(r1_state_df["ULM_mean_ISG"].isna().sum()),
    "sanity_STAT1_ULM_ISG_vs_C2b": {"ISG": stat1_isg, "C2b": stat1_c2b},
    "sanity_IRF1_ULM_ISG": irf1_isg,
    "parity_TCF7_ULM_C2b": tcf7_c2b,
})
print("PY_COMPUTE_COMPLETE")
