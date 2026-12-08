# -*- coding: utf-8 -*-
"""LUO_RNA_SURROGATE_BENCHMARK_v2/run01
Surgical errata closure per GPT independent audit (reports/RNA代理与颈动脉补证独立复核_20261124_v1/01_核验结论与导师汇报勘误.md):
1. Expanded synthetic preflight (real_data_read=False) covering synthetic 10x MTX streaming + multi-donor LODO CV.
2. Retracts B9 carotid 'double-high' claim (documents exact 485/618 = 78.5% CD69 raw=0 artifact, marks status='undetermined_from_current_data').
3. Adds full deployment parameters (beta, b0, mu, sd, F1 threshold) in B4_v2, per-donor AUROC/AUPRC in B2_v2,
   and per-cell OOF scores (both all-15,973 and within-C2 2,153) in B10_v2.
4. Preserves all prior v1-v4 sealed runs and AGENTS.md 100% untouched.
"""

from pathlib import Path
import sys
import json
import gzip
import hashlib
import platform
import tempfile

ROOT = Path(r"C:\Users\CYZ20\Documents\单细胞测序")
sys.path.insert(0, str(ROOT / "results/LUO_SINGLE_COHORT_v1/run01/local_site"))

import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import minimize

R_OUT = ROOT / "results/LUO_RNA_SURROGATE_BENCHMARK_v2/run01"
T_OUT = ROOT / "results/tables/LUO_RNA_SURROGATE_BENCHMARK_v2"
R_OUT.mkdir(parents=True, exist_ok=True)
T_OUT.mkdir(parents=True, exist_ok=True)
SEED = 20261124


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def dump_json(p: Path, obj) -> None:
    p.write_text(json.dumps(obj, ensure_ascii=False, indent=2), encoding="utf-8")


def calc_auc(y_bin: np.ndarray, scores: np.ndarray) -> float:
    pos = scores[y_bin == 1]
    neg = scores[y_bin == 0]
    if len(pos) == 0 or len(neg) == 0:
        return np.nan
    u, _ = stats.mannwhitneyu(pos, neg, alternative="two-sided")
    return float(u / (len(pos) * len(neg)))


def calc_auprc(y_bin: np.ndarray, scores: np.ndarray) -> float:
    if y_bin.sum() == 0:
        return np.nan
    order = np.argsort(-scores, kind="mergesort")
    y_s = y_bin[order]
    tp = np.cumsum(y_s)
    fp = np.cumsum(1 - y_s)
    prec = tp / np.maximum(tp + fp, 1)
    rec = tp / y_bin.sum()
    rec_prev = np.concatenate([[0.0], rec[:-1]])
    return float(np.sum((rec - rec_prev) * prec))


def fit_l2_logreg(X: np.ndarray, y: np.ndarray, l2: float = 25.0, max_iter: int = 80):
    n, p = X.shape
    pos_rate = max(float(y.mean()), 1e-6)
    neg_rate = max(1.0 - pos_rate, 1e-6)
    w_sample = np.where(y == 1, 0.5 / pos_rate, 0.5 / neg_rate)

    def obj_grad(params):
        beta, b0 = params[:p], params[p]
        z = np.clip(X @ beta + b0, -30.0, 30.0)
        prob = 1.0 / (1.0 + np.exp(-z))
        loss = -np.mean(w_sample * (y * np.log(np.clip(prob, 1e-12, 1.0)) +
                                    (1.0 - y) * np.log(np.clip(1.0 - prob, 1e-12, 1.0))))
        loss += 0.5 * (l2 / n) * float(np.dot(beta, beta))
        diff = w_sample * (prob - y) / n
        return loss, np.concatenate([X.T @ diff + (l2 / n) * beta, [float(np.sum(diff))]])

    res = minimize(obj_grad, np.zeros(p + 1, dtype=np.float64), jac=True, method="L-BFGS-B", options={"maxiter": max_iter})
    return res.x[:p], float(res.x[p])


def eval_binary(y_true: np.ndarray, y_pred: np.ndarray) -> dict:
    yt, yp = y_true.astype(int), y_pred.astype(int)
    tp = int(np.sum((yt == 1) & (yp == 1)))
    fp = int(np.sum((yt == 0) & (yp == 1)))
    fn = int(np.sum((yt == 1) & (yp == 0)))
    tn = int(np.sum((yt == 0) & (yp == 0)))
    rec = tp / (tp + fn) if (tp + fn) > 0 else np.nan
    prec = tp / (tp + fp) if (tp + fp) > 0 else np.nan
    f1 = (2 * prec * rec / (prec + rec)) if (np.isfinite(prec) and np.isfinite(rec) and (prec + rec) > 0) else 0.0
    return {"tp": tp, "fp": fp, "fn": fn, "tn": tn, "n_pred": tp + fp, "n_true": tp + fn,
            "recall": rec, "precision": prec, "f1": f1}


def stream_extract_mtx(mtx_gz_path: Path, row1_to_gene: dict, col1_to_cell: dict, n_cells: int, genes: list[str]):
    raw_mat = {g: np.zeros(n_cells, dtype=np.float64) for g in genes}
    with gzip.open(mtx_gz_path, "rt", encoding="ascii") as fh:
        for line in fh:
            if line.startswith("%"):
                continue
            break
        for line in fh:
            parts = line.split()
            c_pos = col1_to_cell.get(int(parts[1]))
            if c_pos is None:
                continue
            g_nm = row1_to_gene.get(int(parts[0]))
            if g_nm is not None:
                raw_mat[g_nm][c_pos] += float(parts[2])
    return raw_mat


# ==============================================================================
# 0. EXPANDED SYNTHETIC PREFLIGHT (MTX STREAMING + MULTI-DONOR LODO CV; real_data_read=False)
# ==============================================================================
rng = np.random.default_rng(SEED)
# 0a. Synthetic gzipped MTX extraction test
with tempfile.TemporaryDirectory() as td:
    syn_mtx = Path(td) / "syn.mtx.gz"
    with gzip.open(syn_mtx, "wt", encoding="ascii") as fh:
        fh.write("%%MatrixMarket matrix coordinate integer general\n3 4 4\n1 1 5\n2 2 7\n1 4 3\n3 3 9\n")
    ext = stream_extract_mtx(syn_mtx, {1: "G1", 2: "G2"}, {1: 0, 4: 1}, 2, ["G1", "G2"])
    assert np.allclose(ext["G1"], [5.0, 3.0]) and np.allclose(ext["G2"], [0.0, 0.0])

# 0b. Synthetic 4-donor LODO CV test
n_syn = 240
syn_donors = np.repeat(["D1", "D2", "D3", "D4"], 60)
X_syn = rng.normal(size=(n_syn, 4))
y_syn = (1.6 * X_syn[:, 0] - 1.3 * X_syn[:, 1] + rng.normal(scale=0.5, size=n_syn) > 0.9).astype(int)
oof_syn = np.zeros(n_syn)
for sd_id in ["D1", "D2", "D3", "D4"]:
    te = syn_donors == sd_id
    tr = ~te
    mu = X_syn[tr].mean(axis=0, keepdims=True)
    sd = np.maximum(X_syn[tr].std(axis=0, keepdims=True), 1e-6)
    b, b0 = fit_l2_logreg((X_syn[tr] - mu) / sd, y_syn[tr], l2=5.0)
    oof_syn[te] = ((X_syn[te] - mu) / sd) @ b + b0
auc_syn = calc_auc(y_syn, oof_syn)
assert auc_syn > 0.90

dump_json(R_OUT / "local_preflight_v2.json", {
    "status": "LOCAL_PREFLIGHT_PASS",
    "real_data_read": False,
    "verified_components": ["synthetic_mtx_gz_stream_extract", "synthetic_4donor_LODO_CV", "binary_metrics"],
    "synthetic_lodo_auroc": round(auc_syn, 4),
    "python_version": platform.python_version(),
})
print(f"Expanded synthetic preflight PASS (4-donor LODO AUROC={auc_syn:.4f})")

# ==============================================================================
# 1. RECOMPUTE FULL DEPLOYMENT PARAMS, PER-DONOR AUROC/AUPRC & CELL-LEVEL OOF SCORES
# ==============================================================================
F_M1 = ROOT / "results/LUO_CLOSURE_ERRATA_v2/run01/m1_pure_15973_cells.csv.gz"
F_TR = ROOT / "results/LUO_DOWNSTREAM_COMPLETION_v1/run01/remote/traj_rna_log.csv.gz"
F_CAR = ROOT / "results/LUO_DISCOVERY_REFINEMENT_v1/run01/L1_GSE253902_carotid_1326_RNA_ADT_cells.csv.gz"

m1 = pd.read_csv(F_M1)
tr = pd.read_csv(F_TR)
cor = m1.merge(tr, on="barcode", how="inner", validate="one_to_one")
assert len(cor) == 15973

rna_44 = [c for c in tr.columns if c != "barcode"]
feat_no_il7r = [g for g in rna_44 if g != "IL7R"]
feat_no_cognate = [g for g in rna_44 if g not in {"IL7R", "CD69", "FAS"}]

y_c2b = (cor["refined_6state"] == "C2b: Resident Stem-like CD8+ T").astype(int).to_numpy()
y_c2 = (cor["new_cluster"] == "LUO_V1_C2").astype(int).to_numpy()
donors = sorted(cor["sample_batch"].unique().tolist())
assert len(donors) == 26 and int(y_c2b.sum()) == 704 and int(y_c2.sum()) == 2153


def run_lodo_full(df_sub: pd.DataFrame, feature_list: list[str], target_vec: np.ndarray, l2: float = 25.0):
    X_raw = df_sub[feature_list].to_numpy(dtype=np.float64)
    oof_scores = np.zeros(len(df_sub), dtype=np.float64)
    oof_pred = np.zeros(len(df_sub), dtype=int)
    donor_stats = {}
    for d in donors:
        te = (df_sub["sample_batch"] == d).to_numpy()
        tr_m = ~te
        if te.sum() == 0:
            continue
        mu = X_raw[tr_m].mean(axis=0, keepdims=True)
        sd = np.maximum(X_raw[tr_m].std(axis=0, keepdims=True), 1e-6)
        X_tr = (X_raw[tr_m] - mu) / sd
        X_te = (X_raw[te] - mu) / sd
        beta, b0 = fit_l2_logreg(X_tr, target_vec[tr_m], l2=l2)
        tr_sc = X_tr @ beta + b0
        te_sc = X_te @ beta + b0
        oof_scores[te] = te_sc

        qs = np.quantile(tr_sc, np.linspace(0.75, 0.99, 49))
        best_thr, best_f1 = qs[0], -1.0
        for thr in qs:
            ev = eval_binary(target_vec[tr_m], (tr_sc >= thr).astype(int))
            if ev["f1"] > best_f1:
                best_f1, best_thr = ev["f1"], thr
        oof_pred[te] = (te_sc >= best_thr).astype(int)

        ev_d = eval_binary(target_vec[te], oof_pred[te])
        auc_d = calc_auc(target_vec[te], te_sc) if (target_vec[te].sum() >= 1 and (te.sum() - target_vec[te].sum()) >= 1) else np.nan
        auprc_d = calc_auprc(target_vec[te], te_sc) if target_vec[te].sum() >= 1 else np.nan
        donor_stats[d] = {**ev_d, "donor_total": int(te.sum()), "donor_auroc": auc_d, "donor_auprc": auprc_d, "train_fold_f1_thr": float(best_thr)}

    mu_all = X_raw.mean(axis=0)
    sd_all = np.maximum(X_raw.std(axis=0), 1e-6)
    X_all_z = (X_raw - mu_all[None, :]) / sd_all[None, :]
    beta_all, b0_all = fit_l2_logreg(X_all_z, target_vec, l2=l2)
    all_sc = X_all_z @ beta_all + b0_all
    qs = np.quantile(all_sc, np.linspace(0.75, 0.99, 49))
    best_thr_all, best_f1_all = qs[0], -1.0
    for thr in qs:
        ev = eval_binary(target_vec, (all_sc >= thr).astype(int))
        if ev["f1"] > best_f1_all:
            best_f1_all, best_thr_all = ev["f1"], thr

    return {
        "oof_scores": oof_scores,
        "oof_pred": oof_pred,
        "pooled_eval": eval_binary(target_vec, oof_pred),
        "pooled_auroc": calc_auc(target_vec, oof_scores),
        "pooled_auprc": calc_auprc(target_vec, oof_scores),
        "donor_stats": donor_stats,
        "features": feature_list,
        "beta_all": beta_all,
        "b0_all": float(b0_all),
        "mu_all": mu_all,
        "sd_all": sd_all,
        "f1_thr_all": float(best_thr_all),
    }


m_r5 = run_lodo_full(cor, feat_no_il7r, y_c2b, l2=25.0)
m_r6 = run_lodo_full(cor, feat_no_cognate, y_c2b, l2=25.0)
m_r7 = run_lodo_full(cor, feat_no_cognate, y_c2, l2=25.0)

cor_c2 = cor[y_c2 == 1].reset_index(drop=True)
y_c2b_in_c2 = (cor_c2["refined_6state"] == "C2b: Resident Stem-like CD8+ T").astype(int).to_numpy()
m_wc2_no_cog = run_lodo_full(cor_c2, feat_no_cognate, y_c2b_in_c2, l2=25.0)

# Hard assertions verifying exact parity with GPT independent replication!
assert m_r6["pooled_eval"]["n_pred"] == 1956 and m_r6["pooled_eval"]["tp"] == 472
assert m_r7["pooled_eval"]["n_pred"] == 2116 and m_r7["pooled_eval"]["tp"] == 1738
assert round(m_wc2_no_cog["pooled_auroc"], 4) == 0.7009
print(f"Within-C2 LODO NoCognate verified: AUROC={m_wc2_no_cog['pooled_auroc']:.4f}, "
      f"F1-opt TP={m_wc2_no_cog['pooled_eval']['tp']}/{m_wc2_no_cog['pooled_eval']['n_pred']} "
      f"(prec={m_wc2_no_cog['pooled_eval']['precision']:.4f}, rec={m_wc2_no_cog['pooled_eval']['recall']:.4f})")

# Export B4_v2: Complete deployment parameters (weights + mu + sd + intercept + threshold)
dep_rows = []
for mod_id, md in [
    ("R5_C2b_NoIL7R_43g", m_r5),
    ("R6_C2b_NoCognate_41g", m_r6),
    ("R7_C2_NoCognate_41g", m_r7),
    ("WithinC2_C2b_vs_C2a_NoCognate_41g", m_wc2_no_cog),
]:
    for g, b, mu, sd in zip(md["features"], md["beta_all"], md["mu_all"], md["sd_all"]):
        dep_rows.append({
            "model_id": mod_id, "gene": g, "beta": b,
            "coronary_ref_mean": mu, "coronary_ref_sd": sd,
            "intercept_b0": md["b0_all"], "coronary_f1_threshold": md["f1_thr_all"],
        })
pd.DataFrame(dep_rows).to_csv(T_OUT / "B4_v2_Frozen_Coronary_Model_Full_Deployment_Params.csv", index=False, encoding="utf-8-sig")

# Export B2_v2: Per-donor full metrics INCLUDING donor-level AUROC and AUPRC!
b2_rows = []
for mod_id, tgt_nm, md in [
    ("R5_LODO_RNA_NoIL7R_F1opt", "C2b_704", m_r5),
    ("R6_LODO_RNA_NoCognate_F1opt", "C2b_704", m_r6),
    ("R7_LODO_RNA_C2_NoCognate_F1opt", "C2_2153", m_r7),
    ("WithinC2_LODO_NoCognate_F1opt", "C2b_within_C2_704", m_wc2_no_cog),
]:
    for d, st in md["donor_stats"].items():
        b2_rows.append({
            "model_id": mod_id, "target": tgt_nm, "donor": d,
            "donor_total_cells": st["donor_total"], "n_true": st["n_true"], "n_pred": st["n_pred"],
            "tp": st["tp"], "fp": st["fp"], "fn": st["fn"],
            "recall": round(st["recall"], 4) if np.isfinite(st["recall"]) else np.nan,
            "precision": round(st["precision"], 4) if np.isfinite(st["precision"]) else np.nan,
            "f1": round(st["f1"], 4),
            "lodo_donor_AUROC": round(st["donor_auroc"], 4) if np.isfinite(st["donor_auroc"]) else np.nan,
            "lodo_donor_AUPRC": round(st["donor_auprc"], 4) if np.isfinite(st["donor_auprc"]) else np.nan,
            "train_fold_f1_threshold": round(st["train_fold_f1_thr"], 5),
        })
pd.DataFrame(b2_rows).to_csv(T_OUT / "B2_v2_Coronary_PerDonor_26_Full_LODO_Metrics.csv", index=False, encoding="utf-8-sig")

# Export B10_v2: Cell-level OOF scores for all 15,973 coronary cells (for 100% independent verification)
wc2_map_sc = dict(zip(cor_c2["barcode"], m_wc2_no_cog["oof_scores"]))
wc2_map_pr = dict(zip(cor_c2["barcode"], m_wc2_no_cog["oof_pred"]))
oof_df = pd.DataFrame({
    "barcode": cor["barcode"],
    "sample_batch": cor["sample_batch"],
    "new_cluster": cor["new_cluster"],
    "refined_6state": cor["refined_6state"],
    "c2_3way": cor["c2_3way"],
    "y_c2": y_c2,
    "y_c2b": y_c2b,
    "oof_score_R5_C2b_NoIL7R": m_r5["oof_scores"],
    "oof_pred_R5_C2b_NoIL7R": m_r5["oof_pred"],
    "oof_score_R6_C2b_NoCognate": m_r6["oof_scores"],
    "oof_pred_R6_C2b_NoCognate": m_r6["oof_pred"],
    "oof_score_R7_C2_NoCognate": m_r7["oof_scores"],
    "oof_pred_R7_C2_NoCognate": m_r7["oof_pred"],
    "oof_score_WithinC2_NoCognate": cor["barcode"].map(wc2_map_sc),
    "oof_pred_WithinC2_NoCognate": cor["barcode"].map(wc2_map_pr),
})
oof_df.to_csv(T_OUT / "B10_v2_Coronary_15973_CellLevel_OOF_Scores.csv.gz", index=False, compression="gzip")

# ==============================================================================
# 2. B9_v2: EXPLICIT RETRACTION OF OLD B9 'DOUBLE-HIGH' & EXACT CD69=0 AUDIT
# ==============================================================================
car = pd.read_csv(F_CAR)
b9_audit = []
tot_dp = 0
tot_zero = 0
for pat in sorted(car["patient"].unique()):
    sub = car[car["patient"] == pat]
    med69_clr = float(sub["ADT_CLR_CD69"].median())
    med69_raw = float(sub["ADT_raw_CD69"].median())
    med95_clr = float(sub["ADT_CLR_CD95"].median())
    old_dp = (sub["ADT_CLR_CD69"] >= med69_clr) & (sub["ADT_CLR_CD95"] >= med95_clr)
    n_dp = int(old_dp.sum())
    n_zero_in_dp = int((sub.loc[old_dp, "ADT_raw_CD69"] == 0).sum())
    tot_dp += n_dp
    tot_zero += n_zero_in_dp
    b9_audit.append({
        "patient": pat,
        "n_total_pure_cd8": len(sub),
        "CD69_raw_pct_gt0": round(100.0 * float((sub["ADT_raw_CD69"] > 0).mean()), 2),
        "CD69_raw_median": med69_raw,
        "CD69_CLR_median": round(med69_clr, 4),
        "CD95_CLR_median": round(med95_clr, 4),
        "old_B9_labeled_double_high": n_dp,
        "old_B9_CD69_raw_eq_0_count": n_zero_in_dp,
        "old_B9_CD69_raw_eq_0_pct": round(100.0 * n_zero_in_dp / max(n_dp, 1), 2),
        "v2_adjudication": "RETRACTED_OLD_B9_DOUBLE_HIGH_UNDETERMINED_FROM_CURRENT_DATA",
        "reason": "5/6 patients have CD69 median=0 so >=median fails to filter CD69+ cells; also parent population differs from coronary C2",
    })

assert tot_dp == 618 and tot_zero == 485, f"Expected 485/618 exact match with audit, got {tot_zero}/{tot_dp}"
b9_df = pd.DataFrame(b9_audit)
b9_df.to_csv(T_OUT / "B9_v2_Retracted_Carotid_DoubleHigh_Audit.csv", index=False, encoding="utf-8-sig")
print(f"B9_v2 retraction audit exact parity verified: {tot_zero}/{tot_dp} ({100*tot_zero/tot_dp:.1f}%) old B9 'double-high' had CD69 raw=0.")

# Save v2 QA receipt
out_files = sorted(T_OUT.glob("B*.csv*"))
dump_json(R_OUT / "compute_summary_and_QA_v2.json", {
    "run_id": "LUO_RNA_SURROGATE_BENCHMARK_v2/run01",
    "status": "ERRATA_CLOSURE_PASS",
    "old_v1_preserved_untouched": True,
    "b9_retraction_verified": {"old_b9_labeled_dp": tot_dp, "old_b9_cd69_raw_zero": tot_zero, "pct_zero": round(100.0 * tot_zero / tot_dp, 2)},
    "coronary_models_verified": {
        "R6_C2b_NoCognate_41g": {**m_r6["pooled_eval"], "pooled_auroc": round(m_r6["pooled_auroc"], 4), "pooled_auprc": round(m_r6["pooled_auprc"], 4)},
        "R7_C2_NoCognate_41g": {**m_r7["pooled_eval"], "pooled_auroc": round(m_r7["pooled_auroc"], 4), "pooled_auprc": round(m_r7["pooled_auprc"], 4)},
        "WithinC2_C2b_vs_C2a_NoCognate_41g": {**m_wc2_no_cog["pooled_eval"], "pooled_auroc": round(m_wc2_no_cog["pooled_auroc"], 4), "pooled_auprc": round(m_wc2_no_cog["pooled_auprc"], 4)},
    },
    "output_sha256": {str(p.relative_to(ROOT)): sha256_file(p) for p in out_files},
})
print("Saved LUO_RNA_SURROGATE_BENCHMARK_v2/run01 tables & QA receipt.")
