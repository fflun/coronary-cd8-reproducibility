"""Local Human Carotid Plaque CITE-seq (GSE253902, 6 patients, 1,326 CD8+ T cells)
DoRothEA + decoupler ULM Transcription Factor Regulon Replication & Non-Circular Surface-to-Regulon Validation."""
from pathlib import Path
import sys
import json
import gzip
import zipfile
import hashlib
import platform

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "results/LUO_SINGLE_COHORT_v1/run01/local_site"))

import numpy as np
import pandas as pd
from scipy import sparse, stats

R = ROOT / "results/LUO_NICHE_REGULON_CLOSURE_v1/run01"
SEED = 20261118

def dump(p: Path, obj) -> None:
    p.write_text(json.dumps(obj, ensure_ascii=False, indent=2), encoding="utf-8")

def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()

def calc_auc(y_bin: np.ndarray, scores: np.ndarray) -> float:
    pos = scores[y_bin == 1]
    neg = scores[y_bin == 0]
    if len(pos) == 0 or len(neg) == 0:
        return np.nan
    u, _ = stats.mannwhitneyu(pos, neg, alternative="two-sided")
    return float(u / (len(pos) * len(neg)))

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

# Load exact mathematical ULM kernel directly from official decoupler-1.9.2 wheel
with zipfile.ZipFile(R / "resources/decoupler-1.9.2-py3-none-any.whl") as zf:
    ulm_src = zf.read("decoupler/method_ulm.py").decode("utf-8")

# Extract official mat_cov, mat_cor, t_val, ulm functions verbatim from decoupler/method_ulm.py
ulm_ns = {"np": np, "pd": pd, "csr_matrix": sparse.csr_matrix, "t": stats.t, "tqdm": lambda x, **kw: x}
exec(ulm_src[ulm_src.find("def mat_cov"):ulm_src.find("def run_ulm")], ulm_ns)
official_ulm_kernel = ulm_ns["ulm"]

def run_official_decoupler_ulm_df(expr_csr: sparse.csr_matrix, cell_ids: list, gene_names: list,
                                  net_df: pd.DataFrame, min_n: int = 5):
    gene_set = set(gene_names)
    sub_net = net_df[net_df["target"].isin(gene_set)].copy()
    cnts = sub_net.groupby("source")["target"].nunique()
    keep_tfs = sorted(cnts[cnts >= min_n].index.tolist())
    sub_net = sub_net[sub_net["source"].isin(keep_tfs)]
    piv = sub_net.pivot(index="target", columns="source", values="weight").fillna(0.0)
    # Match full expressed gene space (exact decoupler.pre.match behavior!)
    net_mat = np.zeros((len(gene_names), len(keep_tfs)), dtype=np.float32)
    g_to_i = {g: i for i, g in enumerate(gene_names)}
    for t_gene, row_vals in zip(piv.index, piv.to_numpy(dtype=np.float32)):
        net_mat[g_to_i[t_gene], :] = row_vals
    es, pv = official_ulm_kernel(expr_csr.astype(np.float32), net_mat, batch_size=5000, verbose=False)
    return pd.DataFrame(es, index=cell_ids, columns=keep_tfs), pd.DataFrame(pv, index=cell_ids, columns=keep_tfs)

# ==============================================================================
# 1. SYNTHETIC LOCAL PREFLIGHT (NO REAL STUDY DATA READ)
# ==============================================================================
net = pd.read_csv(R / "resources/dorothea_ABC_human_official.csv.gz")
tcf7_pos = net[(net["source"] == "TCF7") & (net["mor"] > 0)]["target"].tolist()[:15]
tbx21_pos = [g for g in net[(net["source"] == "TBX21") & (net["mor"] > 0)]["target"].tolist() if g not in tcf7_pos][:15]
syn_genes = tcf7_pos + tbx21_pos + [f"BG_{i}" for i in range(50)]
rng = np.random.default_rng(SEED)
X_syn = rng.uniform(0.0, 0.2, size=(30, len(syn_genes))).astype(np.float32)
X_syn[:15, :15] += 3.0
X_syn[15:, 15:30] += 3.0
es_syn, pv_syn = run_official_decoupler_ulm_df(sparse.csr_matrix(X_syn), [f"c{i}" for i in range(30)], syn_genes, net, min_n=5)
assert es_syn["TCF7"].iloc[:15].mean() > 3.0 and es_syn["TBX21"].iloc[15:].mean() > 3.0

dump(R / "local_preflight.json", {
    "status": "LOCAL_PREFLIGHT_PASS",
    "real_data_read": False,
    "python": platform.python_version(),
    "numpy": np.__version__,
    "scipy": stats.__package__ if hasattr(stats, "__package__") else "scipy",
    "synthetic_TCF7_mean_t": round(float(es_syn["TCF7"].iloc[:15].mean()), 4),
    "synthetic_TBX21_mean_t": round(float(es_syn["TBX21"].iloc[15:].mean()), 4),
})

# ==============================================================================
# 2. STREAM-EXTRACT FULL GENE EXPRESSION FOR GSE253902 (6 CAROTID PATIENTS, 1,326 CELLS)
# ==============================================================================
print("Extracting full transcriptome for GSE253902 (1,326 carotid plaque CD8+ T cells) & running decoupler ULM...")
smap = json.loads((ROOT / "results/HUMAN_GSE253902_TPEX_ORTHOGONAL_INPUT_FEASIBILITY_01_v1/sample_mapping.json").read_text(encoding="utf-8"))
pre_man = {
    Path(item["path"]).name: item["sha256"]
    for item in json.loads((ROOT / "results/HUMAN_CD8_ADT_CAI_02_v1/input_manifest_pre.json").read_text(encoding="utf-8"))
}
mtx_dir = ROOT / "results/HUMAN_GSE253902_TPEX_ORTHOGONAL_INPUT_FEASIBILITY_01_v1/input"
car_meta = pd.read_csv(ROOT / "results/LUO_DISCOVERY_REFINEMENT_v1/run01/L1_GSE253902_carotid_1326_RNA_ADT_cells.csv.gz")

pat_mats = []
pat_cell_order = []
ref_gene_symbols = None

for entry in smap:
    pat = entry["patient"]
    prefix = entry["urls"][0].split("/")[-1].replace("_barcodes.tsv.gz", "")
    f_bc = mtx_dir / f"{prefix}_barcodes.tsv.gz"
    f_ft = mtx_dir / f"{prefix}_features.tsv.dup_marked.tsv.gz"
    f_mx = mtx_dir / f"{prefix}_matrix.mtx.gz"
    for fp in (f_bc, f_ft, f_mx):
        assert sha256_file(fp) == pre_man[fp.name], f"SHA mismatch on {fp.name}"

    sub_m = car_meta[car_meta["patient"] == pat].reset_index(drop=True)
    bc_to_local = {b: i for i, b in enumerate(sub_m["barcode"].astype(str))}
    bcs_all = pd.read_csv(f_bc, sep="\t", header=None)[0].astype(str).tolist()
    col1_to_c = {c0 + 1: bc_to_local[b] for c0, b in enumerate(bcs_all) if b in bc_to_local}
    assert len(col1_to_c) == len(sub_m)

    feats = pd.read_csv(f_ft, sep="\t", header=None)
    gex_rows = feats[feats[2] == "Gene Expression"]
    # Deduplicate symbols by taking first / summing onto unique symbol index
    if ref_gene_symbols is None:
        ref_gene_symbols = sorted(set(gex_rows[1].astype(str)))
        sym_to_gidx = {g: i for i, g in enumerate(ref_gene_symbols)}
    row1_to_g = {}
    for r0, sym in zip(gex_rows.index, gex_rows[1].astype(str)):
        gi = sym_to_gidx.get(sym)
        if gi is not None:
            row1_to_g[int(r0) + 1] = gi

    rows_l, cols_l, vals_l = [], [], []
    with gzip.open(f_mx, "rt", encoding="ascii") as fh:
        for line in fh:
            if not line.startswith("%"):
                break
        for line in fh:
            p = line.split()
            cp = col1_to_c.get(int(p[1]))
            if cp is None:
                continue
            gi = row1_to_g.get(int(p[0]))
            if gi is not None:
                rows_l.append(cp)
                cols_l.append(gi)
                vals_l.append(float(p[2]))

    m_raw = sparse.coo_matrix((vals_l, (rows_l, cols_l)), shape=(len(sub_m), len(ref_gene_symbols))).tocsr()
    # Log-normalize per cell: ln(1 + 10000 * count / total_RNA_UMI)
    umi_denom = np.maximum(np.asarray(m_raw.sum(axis=1)).ravel(), 1.0)
    inv_d = sparse.diags(10000.0 / umi_denom)
    m_log = (inv_d @ m_raw).tocsr()
    m_log.data = np.log1p(m_log.data)
    pat_mats.append(m_log)
    pat_cell_order.append(sub_m)

car_ordered = pd.concat(pat_cell_order, ignore_index=True)
X_car = sparse.vstack(pat_mats, format="csr")
cell_keys = (car_ordered["patient"] + "__" + car_ordered["barcode"]).tolist()

# Run official decoupler ULM on full DoRothEA A-C AND strictly target-disjoint DoRothEA (excluding rule genes!)
es_car, pv_car = run_official_decoupler_ulm_df(X_car, cell_keys, ref_gene_symbols, net, min_n=5)

rule_genes = {"TCF7", "LEF1", "CCR7", "SELL", "IL7R", "GZMB", "PRF1"}
net_disjoint = net[~net["target"].isin(rule_genes)].copy()
es_disj, _ = run_official_decoupler_ulm_df(X_car, cell_keys, ref_gene_symbols, net_disjoint, min_n=5)

# Restrict to CD4-protein-pure CD8+ T cells (consistent with L1 validation)
pure_mask = car_ordered["pure_CD8_CD4neg_prot"].to_numpy().astype(bool)
car_pure = car_ordered[pure_mask].reset_index(drop=True)
es_pure = es_car.iloc[np.where(pure_mask)[0]].reset_index(drop=True)
es_disj_pure = es_disj.iloc[np.where(pure_mask)[0]].reset_index(drop=True)

# 2A. Paired 6-patient Carotid Stem-like vs Effector TF Regulon comparison
car_tf_rows = []
for tf in sorted(es_pure.columns):
    vu = es_pure[tf].to_numpy()
    vd = es_disj_pure[tf].to_numpy() if tf in es_disj_pure.columns else np.full(len(vu), np.nan)
    diffs, diffs_disj, m_pos, m_neg = [], [], [], []
    for pat, gdf in car_pure.groupby("patient"):
        ix = gdf.index.to_numpy()
        ys = gdf["Y_Luo_Stem_RNA_Rule"].to_numpy()
        if ys.sum() >= 2 and (len(ys) - ys.sum()) >= 5:
            p_m = float(vu[ix][ys == 1].mean())
            n_m = float(vu[ix][ys == 0].mean())
            m_pos.append(p_m); m_neg.append(n_m); diffs.append(p_m - n_m)
            if np.isfinite(vd[ix]).all():
                diffs_disj.append(float(vd[ix][ys == 1].mean() - vd[ix][ys == 0].mean()))
    t_stat, t_p = stats.ttest_1samp(diffs, 0.0) if len(diffs) >= 4 else (np.nan, np.nan)
    car_tf_rows.append({
        "TF": tf,
        "n_paired_patients": len(diffs),
        "mean_ULM_StemRNA_pos": round(float(np.mean(m_pos)), 4),
        "mean_ULM_Effector_rest": round(float(np.mean(m_neg)), 4),
        "mean_paired_diff_ULM": round(float(np.mean(diffs)), 4),
        "mean_paired_diff_ULM_TargetDisjoint": round(float(np.mean(diffs_disj)), 4) if diffs_disj else np.nan,
        "concordant_pos_patients_of_6": int(sum(x > 0 for x in diffs)),
        "concordant_neg_patients_of_6": int(sum(x < 0 for x in diffs)),
        "paired_ttest_p": float(t_p),
    })
car_tf_df = pd.DataFrame(car_tf_rows)
car_tf_df["paired_ttest_FDR"] = bh_fdr(car_tf_df["paired_ttest_p"].to_numpy())
car_tf_df.sort_values("paired_ttest_p").to_csv(R / "R3_GSE253902_Carotid_TF_regulon_paired_patients.csv", index=False)

# 2B. Completely Non-Circular Zero-Shot Surface Panel -> Carotid TF Regulon Activity Validation!
surf_car_rows = []
pan7 = (
    car_pure["ADT_CLR_CD127"] + car_pure["ADT_CLR_CD26"] + car_pure["ADT_CLR_CD49f"] +
    car_pure["ADT_CLR_CD73"] - car_pure["ADT_CLR_CCR5"] - car_pure["ADT_CLR_PD1"] - car_pure["ADT_CLR_CD244"]
).to_numpy()
for pred_nm, sv in [
    ("ZeroShot_Core6_PatientZ", car_pure["ZeroShot_Core6_PatientZ"].to_numpy()),
    ("ZeroShot_PanVascular7_RawCLR", pan7),
]:
    for tf in ["TCF7", "LEF1", "FOXO1", "MYB", "ETS1", "TBX21", "PRDM1", "RUNX3"]:
        if tf not in es_pure.columns:
            continue
        vu = es_pure[tf].to_numpy()
        rho_p, p_rho = stats.spearmanr(sv, vu)
        y_top = (vu > np.percentile(vu, 85)).astype(int)
        auc_top = calc_auc(y_top, sv)
        pat_rhos = [float(stats.spearmanr(sv[g.index], vu[g.index]).statistic) for _, g in car_pure.groupby("patient")]
        surf_car_rows.append({
            "carotid_surface_predictor": pred_nm,
            "target_TF_regulon": tf,
            "n_pure_carotid_CD8": len(sv),
            "pooled_Spearman_rho": round(float(rho_p), 4),
            "pooled_Spearman_p": float(p_rho),
            "patient_median_Spearman_rho_6pt": round(float(np.median(pat_rhos)), 4),
            "concordant_pos_patients_of_6": int(sum(r > 0 for r in pat_rhos)),
            "AUC_predicting_top15pct_regulon": round(float(auc_top), 4),
        })
pd.DataFrame(surf_car_rows).to_csv(R / "R3_GSE253902_Carotid_Surface_predicts_TF_regulon.csv", index=False)

dump(R / "local_carotid_regulon_done.json", {
    "status": "LOCAL_CAROTID_REGULON_COMPLETE",
    "carotid_cells_total": int(X_car.shape[0]),
    "carotid_genes_extracted": len(ref_gene_symbols),
    "carotid_TFs_evaluated": int(es_pure.shape[1]),
})
print("LOCAL_CAROTID_REGULON_COMPLETE")
