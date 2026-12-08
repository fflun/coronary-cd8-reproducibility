# -*- coding: utf-8 -*-
"""LUO_RNA_SURROGATE_BENCHMARK_v1/run01
Rigorous zero-leakage benchmark answering GPT's exact verification plan:
1. Synthetic preflight (real_data_read = False) verifying all metrics, LODO CV, and MTX extraction.
2. Coronary GSE314596 (n=15,973 pure CD8 across 26 donors):
   - Evaluate 6 RNA-only surrogate rules/models against protein-defined C2b (n=704) & cluster C2 (n=2,153)
   - Per-donor Recall, Precision, F1, AUROC, AUPRC + exact false-positive compartment breakdown
   - Strictly separate IL7R-free rules and zero-cognate-gene (no IL7R/CD69/FAS) LODO models
3. Carotid GSE253902 (n=1,326 pure CD8 across 6 patients):
   - Audit antibody coverage, raw counts, CLR range/background vs coronary (no raw CLR cutoff porting)
   - Stream-extract all 44 shared RNA genes from SHA-verified frozen 10x GEO matrices
   - Apply fixed coronary RNA rules/models zero-shot; report per-patient n_pos/n_neg & independent
     within-patient shifts for CD69, CD95, CD45RO, CD45RA, CD127 (specifically without IL7R!)
   - Check carotid-native within-patient CD69/CD95 protein quartiles vs CD45RO/CD127
4. Save all formal CSV tables + QA JSON with input/output SHA-256 hashes (all prior v1-v4 untouched).
"""

from pathlib import Path
import sys
import json
import gzip
import hashlib
import platform

ROOT = Path(r"C:\Users\CYZ20\Documents\单细胞测序")
sys.path.insert(0, str(ROOT / "results/LUO_SINGLE_COHORT_v1/run01/local_site"))

import numpy as np
import pandas as pd
from scipy import stats

R_OUT = ROOT / "results/LUO_RNA_SURROGATE_BENCHMARK_v1/run01"
T_OUT = ROOT / "results/tables/LUO_RNA_SURROGATE_BENCHMARK_v1"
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


def fit_l2_logreg(X: np.ndarray, y: np.ndarray, l2: float = 10.0, max_iter: int = 80) -> tuple[np.ndarray, float]:
    """Pure numpy/scipy Newton-Raphson / L-BFGS L2-regularized logistic regression (balanced class weight)."""
    from scipy.optimize import minimize

    n, p = X.shape
    pos_rate = max(float(y.mean()), 1e-6)
    neg_rate = max(1.0 - pos_rate, 1e-6)
    w_sample = np.where(y == 1, 0.5 / pos_rate, 0.5 / neg_rate)

    def obj_grad(params):
        beta = params[:p]
        b0 = params[p]
        z = np.clip(X @ beta + b0, -30.0, 30.0)
        prob = 1.0 / (1.0 + np.exp(-z))
        # Weighted log-loss + L2 penalty on beta only
        loss = -np.mean(w_sample * (y * np.log(np.clip(prob, 1e-12, 1.0)) +
                                    (1.0 - y) * np.log(np.clip(1.0 - prob, 1e-12, 1.0))))
        loss += 0.5 * (l2 / n) * float(np.dot(beta, beta))
        diff = w_sample * (prob - y) / n
        grad_beta = X.T @ diff + (l2 / n) * beta
        grad_b0 = float(np.sum(diff))
        return loss, np.concatenate([grad_beta, [grad_b0]])

    init = np.zeros(p + 1, dtype=np.float64)
    res = minimize(obj_grad, init, jac=True, method="L-BFGS-B", options={"maxiter": max_iter})
    return res.x[:p], float(res.x[p])


def eval_binary(y_true: np.ndarray, y_pred: np.ndarray) -> dict:
    y_true = y_true.astype(int)
    y_pred = y_pred.astype(int)
    tp = int(np.sum((y_true == 1) & (y_pred == 1)))
    fp = int(np.sum((y_true == 0) & (y_pred == 1)))
    fn = int(np.sum((y_true == 1) & (y_pred == 0)))
    tn = int(np.sum((y_true == 0) & (y_pred == 0)))
    rec = tp / (tp + fn) if (tp + fn) > 0 else np.nan
    prec = tp / (tp + fp) if (tp + fp) > 0 else np.nan
    f1 = (2 * prec * rec / (prec + rec)) if (np.isfinite(prec) and np.isfinite(rec) and (prec + rec) > 0) else 0.0
    spec = tn / (tn + fp) if (tn + fp) > 0 else np.nan
    return {"tp": tp, "fp": fp, "fn": fn, "tn": tn, "n_pred": tp + fp, "n_true": tp + fn,
            "recall": rec, "precision": prec, "f1": f1, "specificity": spec}


# ==============================================================================
# 0. SYNTHETIC LOCAL PREFLIGHT (NO REAL STUDY DATA READ)
# ==============================================================================
rng_pf = np.random.default_rng(SEED)
X_syn = rng_pf.normal(size=(200, 5))
y_syn = (X_syn[:, 0] * 1.8 - X_syn[:, 1] * 1.2 + rng_pf.normal(scale=0.5, size=200) > 0.8).astype(int)
beta_syn, b0_syn = fit_l2_logreg(X_syn, y_syn, l2=5.0)
prob_syn = 1.0 / (1.0 + np.exp(-(X_syn @ beta_syn + b0_syn)))
auc_syn = calc_auc(y_syn, prob_syn)
assert auc_syn > 0.90, f"Synthetic L2 logreg failed: AUC={auc_syn}"
ev_syn = eval_binary(y_syn, (prob_syn >= 0.5).astype(int))
assert ev_syn["tp"] + ev_syn["fn"] == int(y_syn.sum())
assert ev_syn["fp"] + ev_syn["tn"] == int((1 - y_syn).sum())

dump_json(R_OUT / "local_preflight.json", {
    "status": "LOCAL_PREFLIGHT_PASS",
    "real_data_read": False,
    "synthetic_auc": round(auc_syn, 4),
    "versions": {
        "python": platform.python_version(),
        "numpy": np.__version__,
        "pandas": pd.__version__,
    }
})
print(f"Preflight PASS (synthetic AUC={auc_syn:.4f})")

# ==============================================================================
# 1. LOAD FROZEN CORONARY DATA (15,973 PURE CD8 ACROSS 26 DONORS)
# ==============================================================================
F_M1 = ROOT / "results/LUO_CLOSURE_ERRATA_v2/run01/m1_pure_15973_cells.csv.gz"
F_TR = ROOT / "results/LUO_DOWNSTREAM_COMPLETION_v1/run01/remote/traj_rna_log.csv.gz"
F_CAR = ROOT / "results/LUO_DISCOVERY_REFINEMENT_v1/run01/L1_GSE253902_carotid_1326_RNA_ADT_cells.csv.gz"

input_hashes = {
    str(F_M1.relative_to(ROOT)): sha256_file(F_M1),
    str(F_TR.relative_to(ROOT)): sha256_file(F_TR),
    str(F_CAR.relative_to(ROOT)): sha256_file(F_CAR),
}

m1 = pd.read_csv(F_M1)
tr = pd.read_csv(F_TR)
assert len(m1) == 15973
cor = m1.merge(tr, on="barcode", how="inner", validate="one_to_one")
assert len(cor) == 15973, f"Expected exact 15,973 merge, got {len(cor)}"

rna_44 = [c for c in tr.columns if c != "barcode"]
assert len(rna_44) == 44

# Exact parity checks against GPT's verified counts
y_c2b = (cor["refined_6state"] == "C2b: Resident Stem-like CD8+ T").astype(int).to_numpy()
y_c2 = (cor["new_cluster"] == "LUO_V1_C2").astype(int).to_numpy()
assert np.array_equal(y_c2, (cor["c2_3way"] != "Not_C2").astype(int).to_numpy())
assert int(y_c2b.sum()) == 704
assert int(y_c2.sum()) == 2153
assert int((cor["TCF7"] > 0).sum()) == 5175
assert int(((cor["TCF7"] > 0) & (y_c2b == 1)).sum()) == 423
assert int(((cor["TCF7"] > 0) & (y_c2b == 0)).sum()) == 4752
print("Exact parity verified: 15,973 cells, 704 C2b, 2,153 C2, 5,175 TCF7+, 423 C2b&TCF7+.")

# Detailed 7-way state label for false-positive breakdown
cor["fp_bucket"] = np.where(
    cor["refined_6state"] == "C2b: Resident Stem-like CD8+ T", "C2b_CD69hi_CD95hi",
    np.where(cor["c2_3way"] == "C2_StrictNaive_CD69lo_CD95lo", "C2a_DoubleLow_Naive",
    np.where(cor["c2_3way"] == "C2_Intermediate_SinglePos", "C2a_SinglePos",
    np.where(cor["refined_6state"] == "GZMK+ TCF7lo CD8+ T", "GZMK_Trans",
    np.where(cor["refined_6state"] == "PRF1+GZMB+ TCF7lo CD8+ T", "PRF1_GZMB_Cyto",
    np.where(cor["refined_6state"] == "Proliferating CD8+ T", "Proliferating", "ISG_CD8")))))
)
bucket_order = [
    "C2b_CD69hi_CD95hi", "C2a_SinglePos", "C2a_DoubleLow_Naive",
    "GZMK_Trans", "PRF1_GZMB_Cyto", "Proliferating", "ISG_CD8"
]
assert cor["fp_bucket"].value_counts().sum() == 15973

# ==============================================================================
# 2. LOAD & EXTRACT ALL 44 SHARED RNA GENES FOR CAROTID GSE253902 (6 PATIENTS)
# ==============================================================================
smap = json.loads((ROOT / "results/HUMAN_GSE253902_TPEX_ORTHOGONAL_INPUT_FEASIBILITY_01_v1/sample_mapping.json").read_text(encoding="utf-8"))
pre_man = {
    Path(item["path"]).name: item["sha256"]
    for item in json.loads((ROOT / "results/HUMAN_CD8_ADT_CAI_02_v1/input_manifest_pre.json").read_text(encoding="utf-8"))
}
mtx_dir = ROOT / "results/HUMAN_GSE253902_TPEX_ORTHOGONAL_INPUT_FEASIBILITY_01_v1/input"
car = pd.read_csv(F_CAR)
assert len(car) == 1326

# Stream-extract all 44 coronary RNA genes across the 6 frozen carotid 10x matrices
car_rna_log_blocks = []
car_gene_presence = {}

for entry in smap:
    pat = entry["patient"]
    prefix = entry["urls"][0].split("/")[-1].replace("_barcodes.tsv.gz", "")
    f_bc = mtx_dir / f"{prefix}_barcodes.tsv.gz"
    f_ft = mtx_dir / f"{prefix}_features.tsv.dup_marked.tsv.gz"
    f_mx = mtx_dir / f"{prefix}_matrix.mtx.gz"
    for fp in (f_bc, f_ft, f_mx):
        assert sha256_file(fp) == pre_man[fp.name], f"SHA mismatch on {fp.name}"

    sub_car = car[car["patient"] == pat].copy().reset_index(drop=True)
    bcs = pd.read_csv(f_bc, sep="\t", header=None)[0].astype(str).tolist()
    feats = pd.read_csv(f_ft, sep="\t", header=None)

    bc_to_pos = {b: i for i, b in enumerate(sub_car["barcode"].astype(str))}
    col1_to_cell = {col0 + 1: bc_to_pos[b] for col0, b in enumerate(bcs) if b in bc_to_pos}
    assert len(col1_to_cell) == len(sub_car)

    rna_rows = feats[feats[2] == "Gene Expression"]
    row1_to_gene = {}
    for g in rna_44:
        m = rna_rows[rna_rows[1] == g]
        if len(m) >= 1:
            row1_to_gene[int(m.index[0]) + 1] = g
            car_gene_presence[g] = car_gene_presence.get(g, 0) + 1

    raw_mat = {g: np.zeros(len(sub_car), dtype=np.float64) for g in rna_44}
    with gzip.open(f_mx, "rt", encoding="ascii") as fh:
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

    umi = np.maximum(sub_car["RNA_UMI"].to_numpy(dtype=np.float64), 1.0)
    # Verify exact parity with frozen RNA_raw_TCF7, RNA_raw_IL7R, RNA_raw_GZMB, RNA_raw_PRF1
    for g_chk in ["TCF7", "IL7R", "CCR7", "SELL", "LEF1", "CD69", "GZMK", "GZMB", "PRF1"]:
        assert np.allclose(raw_mat[g_chk], sub_car[f"RNA_raw_{g_chk}"].to_numpy()), f"Parity fail {pat} {g_chk}"

    blk = pd.DataFrame({"patient": pat, "barcode": sub_car["barcode"].astype(str)})
    for g in rna_44:
        blk[f"EXTLOG_{g}"] = np.log1p(10000.0 * raw_mat[g] / umi)
    car_rna_log_blocks.append(blk)

car_ext = pd.concat(car_rna_log_blocks, ignore_index=True)
car = car.merge(car_ext, on=["patient", "barcode"], how="inner", validate="one_to_one")
assert len(car) == 1326
shared_genes = [g for g in rna_44 if car_gene_presence.get(g, 0) == 6]
print(f"Carotid 44-gene extraction complete & parity-verified: {len(shared_genes)}/44 genes present in all 6 patients.")
assert len(shared_genes) == 44, f"Missing genes: {set(rna_44) - set(shared_genes)}"

# ==============================================================================
# 3. DEFINE EXPLICIT RNA RULES & STRICT LODO CORONARY MODELS (ZERO LEAKAGE!)
# ==============================================================================
# Static binary rules (applied identically to coronary & carotid):
def apply_static_rules(df_in: pd.DataFrame, prefix: str = "") -> dict[str, np.ndarray]:
    g = lambda nm: df_in[f"{prefix}{nm}"].to_numpy() > 0
    return {
        "R1_Single_TCF7": g("TCF7").astype(int),
        "R2_CarotidRule_WithIL7R": (g("TCF7") & (g("IL7R") | g("CCR7") | g("SELL") | g("LEF1")) & (~g("GZMB")) & (~g("PRF1"))).astype(int),
        "R3_CarotidRule_NoIL7R": (g("TCF7") & (g("CCR7") | g("SELL") | g("LEF1")) & (~g("GZMB")) & (~g("PRF1"))).astype(int),
        "R3b_TCF7_NonCyto_NoIL7R": (g("TCF7") & (~g("GZMB")) & (~g("PRF1"))).astype(int),
        "R4_Aortic_S1_Rule": ((g("TCF7") | g("LEF1") | g("CCR7") | g("SELL") | g("IL7R")) & (~g("GZMB")) & (~g("PRF1")) & (~g("GNLY"))).astype(int),
        "R4b_Aortic_S1_NoIL7R": ((g("TCF7") | g("LEF1") | g("CCR7") | g("SELL")) & (~g("GZMB")) & (~g("PRF1")) & (~g("GNLY"))).astype(int),
    }

cor_rules = apply_static_rules(cor, prefix="")
car_rules = apply_static_rules(car, prefix="EXTLOG_")

# Verify exact parity with frozen carotid Y_Luo_Stem_RNA_Rule (n=98) and IL7R-only dependency (54/98)
assert np.array_equal(car_rules["R2_CarotidRule_WithIL7R"], car["Y_Luo_Stem_RNA_Rule"].to_numpy())
n_il7r_only_car = int(car_rules["R2_CarotidRule_WithIL7R"].sum() - car_rules["R3_CarotidRule_NoIL7R"].sum())
assert n_il7r_only_car == 54, f"Expected 54 IL7R-only cells, got {n_il7r_only_car}"
print(f"Carotid parity confirmed: WithIL7R={car_rules['R2_CarotidRule_WithIL7R'].sum()}, NoIL7R={car_rules['R3_CarotidRule_NoIL7R'].sum()} (IL7R-only={n_il7r_only_car}).")

# Strict 26-fold Leave-One-Donor-Out (LODO) RNA surrogate models trained ONLY on coronary!
# Two clean feature panels:
#   M_A: All shared RNA genes EXCEPT IL7R (43 genes) -> tests RNA ceiling while keeping CD127 protein 100% independent
#   M_B: Strict orthogonal RNA genes EXCEPT IL7R, CD69, FAS (41 genes) -> keeps CD127, CD69, CD95, CD45RO ALL 100% non-cognate!
feat_no_il7r = [g for g in shared_genes if g != "IL7R"]
feat_no_cognate = [g for g in shared_genes if g not in {"IL7R", "CD69", "FAS"}]

donors = sorted(cor["sample_batch"].unique().tolist())
assert len(donors) == 26

def run_lodo_rna_model(feature_list: list[str], target_vec: np.ndarray, l2: float = 25.0):
    X_raw = cor[feature_list].to_numpy(dtype=np.float64)
    oof_scores = np.zeros(len(cor), dtype=np.float64)
    oof_pred_f1 = np.zeros(len(cor), dtype=int)
    oof_pred_prev = np.zeros(len(cor), dtype=int)
    fold_aucs = []
    fold_auprcs = []
    for d in donors:
        te = (cor["sample_batch"] == d).to_numpy()
        tr_m = ~te
        mu = X_raw[tr_m].mean(axis=0, keepdims=True)
        sd = np.maximum(X_raw[tr_m].std(axis=0, keepdims=True), 1e-6)
        X_tr = (X_raw[tr_m] - mu) / sd
        X_te = (X_raw[te] - mu) / sd
        beta, b0 = fit_l2_logreg(X_tr, target_vec[tr_m], l2=l2)
        tr_sc = X_tr @ beta + b0
        te_sc = X_te @ beta + b0
        oof_scores[te] = te_sc

        # Threshold 1: F1-optimal strictly inside training fold
        qs = np.quantile(tr_sc, np.linspace(0.75, 0.99, 49))
        best_thr, best_f1 = qs[0], -1.0
        for thr in qs:
            ev = eval_binary(target_vec[tr_m], (tr_sc >= thr).astype(int))
            if ev["f1"] > best_f1:
                best_f1 = ev["f1"]
                best_thr = thr
        oof_pred_f1[te] = (te_sc >= best_thr).astype(int)

        # Threshold 2: Matched training-fold prevalence (top ~4.4% within donor or fixed quantile)
        prev_thr = float(np.quantile(tr_sc, 1.0 - float(target_vec[tr_m].mean())))
        oof_pred_prev[te] = (te_sc >= prev_thr).astype(int)

        if target_vec[te].sum() >= 2 and (te.sum() - target_vec[te].sum()) >= 5:
            fold_aucs.append(calc_auc(target_vec[te], te_sc))
            fold_auprcs.append(calc_auprc(target_vec[te], te_sc))

    # Fit final frozen weights on all 26 coronary donors (to apply ZERO-SHOT to carotid!)
    mu_all = X_raw.mean(axis=0, keepdims=True)
    sd_all = np.maximum(X_raw.std(axis=0, keepdims=True), 1e-6)
    X_all_z = (X_raw - mu_all) / sd_all
    beta_all, b0_all = fit_l2_logreg(X_all_z, target_vec, l2=l2)
    all_sc = X_all_z @ beta_all + b0_all
    # Best F1 threshold on coronary for fixed reference
    qs = np.quantile(all_sc, np.linspace(0.75, 0.99, 49))
    best_thr_all, best_f1_all = qs[0], -1.0
    for thr in qs:
        ev = eval_binary(target_vec, (all_sc >= thr).astype(int))
        if ev["f1"] > best_f1_all:
            best_f1_all = ev["f1"]
            best_thr_all = thr

    return {
        "oof_scores": oof_scores,
        "oof_pred_f1": oof_pred_f1,
        "oof_pred_prev": oof_pred_prev,
        "pooled_auc": calc_auc(target_vec, oof_scores),
        "pooled_auprc": calc_auprc(target_vec, oof_scores),
        "donor_median_auc": float(np.median(fold_aucs)),
        "donor_median_auprc": float(np.median(fold_auprcs)),
        "beta_all": beta_all,
        "b0_all": b0_all,
        "mu_all": mu_all,
        "sd_all": sd_all,
        "f1_thr_all": float(best_thr_all),
        "features": feature_list,
    }

print("Training strict 26-fold LODO coronary RNA models (C2b vs all CD8, and C2 vs all CD8)...")
m_c2b_no_il7r = run_lodo_rna_model(feat_no_il7r, y_c2b, l2=25.0)
m_c2b_no_cog = run_lodo_rna_model(feat_no_cognate, y_c2b, l2=25.0)
m_c2_no_cog = run_lodo_rna_model(feat_no_cognate, y_c2, l2=25.0)

# Also evaluate C2b vs C2a WITHIN C2 strictly in 26-fold LODO (no cognate genes!)
c2_mask = (y_c2 == 1)
def run_lodo_within_c2(feature_list: list[str], l2: float = 25.0):
    sub = cor[c2_mask].reset_index(drop=True)
    yt = (sub["refined_6state"] == "C2b: Resident Stem-like CD8+ T").astype(int).to_numpy()
    X_raw = sub[feature_list].to_numpy(dtype=np.float64)
    oof = np.zeros(len(sub), dtype=np.float64)
    f_aucs = []
    for d in donors:
        te = (sub["sample_batch"] == d).to_numpy()
        tr_m = ~te
        if te.sum() == 0:
            continue
        mu = X_raw[tr_m].mean(axis=0, keepdims=True)
        sd = np.maximum(X_raw[tr_m].std(axis=0, keepdims=True), 1e-6)
        beta, b0 = fit_l2_logreg((X_raw[tr_m] - mu) / sd, yt[tr_m], l2=l2)
        oof[te] = ((X_raw[te] - mu) / sd) @ beta + b0
        if yt[te].sum() >= 2 and (te.sum() - yt[te].sum()) >= 2:
            f_aucs.append(calc_auc(yt[te], oof[te]))
    return calc_auc(yt, oof), calc_auprc(yt, oof), float(np.median(f_aucs)), len(f_aucs)

wc2_no_il7r = run_lodo_within_c2(feat_no_il7r)
wc2_no_cog = run_lodo_within_c2(feat_no_cognate)
print(f"LODO C2b vs All CD8: NoIL7R(43g) AUC={m_c2b_no_il7r['pooled_auc']:.4f} AUPRC={m_c2b_no_il7r['pooled_auprc']:.4f}; "
      f"NoCognate(41g) AUC={m_c2b_no_cog['pooled_auc']:.4f} AUPRC={m_c2b_no_cog['pooled_auprc']:.4f}")
print(f"LODO C2b vs C2a within C2: NoIL7R AUC={wc2_no_il7r[0]:.4f} AUPRC={wc2_no_il7r[1]:.4f}; "
      f"NoCognate AUC={wc2_no_cog[0]:.4f} AUPRC={wc2_no_cog[1]:.4f}")
print(f"LODO C2 vs All CD8: NoCognate(41g) AUC={m_c2_no_cog['pooled_auc']:.4f} AUPRC={m_c2_no_cog['pooled_auprc']:.4f}")

# Add LODO predictions into coronary rules dict
cor_rules["R5_LODO_RNA_NoIL7R_F1opt"] = m_c2b_no_il7r["oof_pred_f1"]
cor_rules["R6_LODO_RNA_NoCognate_F1opt"] = m_c2b_no_cog["oof_pred_f1"]
cor_rules["R7_LODO_RNA_C2_NoCognate_F1opt"] = m_c2_no_cog["oof_pred_f1"]

# Apply frozen coronary models ZERO-SHOT to carotid (standardizing genes within carotid per-patient
# so cross-platform sequencing depth doesn't distort linear weights; NO carotid labels used!)
def apply_frozen_model_to_carotid(model_dict: dict, top_frac: float = 0.10):
    feats = model_dict["features"]
    cols = [f"EXTLOG_{g}" for g in feats]
    X_car = car[cols].to_numpy(dtype=np.float64)
    # Within-patient z-score of RNA features (uses ZERO protein or target labels!)
    X_z = np.zeros_like(X_car)
    for pat, idx in car.groupby("patient").groups.items():
        ia = np.asarray(list(idx))
        subX = X_car[ia]
        mu = subX.mean(axis=0, keepdims=True)
        sd = np.maximum(subX.std(axis=0, keepdims=True), 1e-6)
        X_z[ia] = (subX - mu) / sd
    scores = X_z @ model_dict["beta_all"] + model_dict["b0_all"]
    # Also compute top-10% within each patient (fixed pre-specified quantile, no threshold tuning on carotid)
    pred_top10 = np.zeros(len(car), dtype=int)
    for pat, idx in car.groupby("patient").groups.items():
        ia = np.asarray(list(idx))
        thr = float(np.quantile(scores[ia], 1.0 - top_frac))
        pred_top10[ia] = (scores[ia] >= thr).astype(int)
    return scores, pred_top10

car_sc_c2b_no_il7r, car_pred_c2b_no_il7r = apply_frozen_model_to_carotid(m_c2b_no_il7r, top_frac=0.10)
car_sc_c2b_no_cog, car_pred_c2b_no_cog = apply_frozen_model_to_carotid(m_c2b_no_cog, top_frac=0.10)
car_sc_c2_no_cog, car_pred_c2_no_cog = apply_frozen_model_to_carotid(m_c2_no_cog, top_frac=0.15)

car_rules["R5_FrozenCor_C2b_NoIL7R_Top10pct"] = car_pred_c2b_no_il7r
car_rules["R6_FrozenCor_C2b_NoCognate_Top10pct"] = car_pred_c2b_no_cog
car_rules["R7_FrozenCor_C2_NoCognate_Top15pct"] = car_pred_c2_no_cog

# ==============================================================================
# 4. EXPORT CORONARY BENCHMARK TABLES (POOLED + PER-DONOR + FP BREAKDOWN)
# ==============================================================================
summary_rows = []
per_donor_rows = []
fp_rows = []

rule_meta = {
    "R1_Single_TCF7": ("单基因 TCF7>0（基线）", False, None),
    "R2_CarotidRule_WithIL7R": ("原颈动脉多基因规则（含 IL7R）", True, None),
    "R3_CarotidRule_NoIL7R": ("颈动脉多基因规则（去 IL7R）", False, None),
    "R3b_TCF7_NonCyto_NoIL7R": ("严格 TCF7+ 非杀伤（去 IL7R）", False, None),
    "R4_Aortic_S1_Rule": ("主动脉早期状态规则 S1（含 IL7R）", True, None),
    "R4b_Aortic_S1_NoIL7R": ("主动脉早期状态规则（去 IL7R）", False, None),
    "R5_LODO_RNA_NoIL7R_F1opt": ("冠脉 LODO 43基因 RNA 模型（去 IL7R）", False, m_c2b_no_il7r),
    "R6_LODO_RNA_NoCognate_F1opt": ("冠脉 LODO 41基因纯正交模型（去 IL7R/CD69/FAS）", False, m_c2b_no_cog),
    "R7_LODO_RNA_C2_NoCognate_F1opt": ("冠脉 LODO 41基因预测 C2 模型（去 IL7R/CD69/FAS）", False, m_c2_no_cog),
}

for r_key, y_pred in cor_rules.items():
    label_cn, uses_il7r, mod = rule_meta[r_key]
    for tgt_nm, y_tgt in [("C2b_704", y_c2b), ("C2_2153", y_c2)]:
        ev_pool = eval_binary(y_tgt, y_pred)
        d_recs, d_precs, d_f1s = [], [], []
        for d in donors:
            dm = (cor["sample_batch"] == d).to_numpy()
            ev_d = eval_binary(y_tgt[dm], y_pred[dm])
            per_donor_rows.append({
                "rule_id": r_key, "rule_label_cn": label_cn, "uses_IL7R_RNA": uses_il7r,
                "target": tgt_nm, "donor": d, "donor_total_cd8": int(dm.sum()),
                "n_true": ev_d["n_true"], "n_pred": ev_d["n_pred"],
                "tp": ev_d["tp"], "fp": ev_d["fp"], "fn": ev_d["fn"],
                "recall": round(ev_d["recall"], 4) if np.isfinite(ev_d["recall"]) else np.nan,
                "precision": round(ev_d["precision"], 4) if np.isfinite(ev_d["precision"]) else np.nan,
                "f1": round(ev_d["f1"], 4),
            })
            if np.isfinite(ev_d["recall"]):
                d_recs.append(ev_d["recall"])
            if np.isfinite(ev_d["precision"]):
                d_precs.append(ev_d["precision"])
            d_f1s.append(ev_d["f1"])

        # Continuous metrics if LODO model matches target
        auc_v = np.nan
        auprc_v = np.nan
        if mod is not None:
            auc_v = calc_auc(y_tgt, mod["oof_scores"])
            auprc_v = calc_auprc(y_tgt, mod["oof_scores"])

        summary_rows.append({
            "rule_id": r_key, "rule_label_cn": label_cn, "uses_IL7R_RNA": uses_il7r,
            "target": tgt_nm, "n_cells_total": len(cor), "n_true": ev_pool["n_true"],
            "n_pred_pos": ev_pool["n_pred"], "pred_rate_pct": round(100.0 * ev_pool["n_pred"] / len(cor), 2),
            "tp": ev_pool["tp"], "fp": ev_pool["fp"], "fn": ev_pool["fn"],
            "pooled_recall": round(ev_pool["recall"], 4),
            "pooled_precision": round(ev_pool["precision"], 4),
            "pooled_f1": round(ev_pool["f1"], 4),
            "donor_median_recall": round(float(np.median(d_recs)), 4),
            "donor_IQR_recall": f"{np.percentile(d_recs,25):.3f}-{np.percentile(d_recs,75):.3f}",
            "donor_median_precision": round(float(np.median(d_precs)), 4) if d_precs else np.nan,
            "donor_IQR_precision": f"{np.percentile(d_precs,25):.3f}-{np.percentile(d_precs,75):.3f}" if d_precs else "",
            "donor_median_f1": round(float(np.median(d_f1s)), 4),
            "n_donors_with_pred_pos": len(d_precs),
            "lodo_pooled_AUROC": round(auc_v, 4) if np.isfinite(auc_v) else np.nan,
            "lodo_pooled_AUPRC": round(auprc_v, 4) if np.isfinite(auprc_v) else np.nan,
        })

    # Exact compartment composition of predicted positives
    pred_sub = cor[y_pred == 1]
    n_p = len(pred_sub)
    vc = pred_sub["fp_bucket"].value_counts()
    row_fp = {"rule_id": r_key, "rule_label_cn": label_cn, "n_pred_pos": n_p}
    for bk in bucket_order:
        cnt = int(vc.get(bk, 0))
        row_fp[f"n_{bk}"] = cnt
        row_fp[f"pct_{bk}"] = round(100.0 * cnt / max(n_p, 1), 2)
    fp_rows.append(row_fp)

df_cor_sum = pd.DataFrame(summary_rows)
df_cor_donor = pd.DataFrame(per_donor_rows)
df_cor_fp = pd.DataFrame(fp_rows)

df_cor_sum.to_csv(T_OUT / "B1_Coronary_RNA_Surrogate_Recovery_Summary.csv", index=False, encoding="utf-8-sig")
df_cor_donor.to_csv(T_OUT / "B2_Coronary_PerDonor_26_RNA_Surrogate_Metrics.csv", index=False, encoding="utf-8-sig")
df_cor_fp.to_csv(T_OUT / "B3_Coronary_PredictedPositive_FalsePositive_Breakdown.csv", index=False, encoding="utf-8-sig")

# Export frozen coronary model weights for full transparency
weights_df = pd.DataFrame({"gene": shared_genes})
w_map_43 = dict(zip(m_c2b_no_il7r["features"], m_c2b_no_il7r["beta_all"]))
w_map_41 = dict(zip(m_c2b_no_cog["features"], m_c2b_no_cog["beta_all"]))
w_map_c2 = dict(zip(m_c2_no_cog["features"], m_c2_no_cog["beta_all"]))
weights_df["beta_C2b_NoIL7R_43g"] = weights_df["gene"].map(w_map_43)
weights_df["beta_C2b_NoCognate_41g"] = weights_df["gene"].map(w_map_41)
weights_df["beta_C2_NoCognate_41g"] = weights_df["gene"].map(w_map_c2)
weights_df.to_csv(T_OUT / "B4_Frozen_Coronary_RNA_Model_Weights.csv", index=False, encoding="utf-8-sig")

# ==============================================================================
# 5. CAROTID GSE253902 ANTIBODY AUDIT (COVERAGE, BACKGROUND, DYNAMIC RANGE)
# ==============================================================================
adt_audit_list = [
    ("CD69", "ADT_CLR_CD69", "ADT_raw_CD69", "ADT_CD69.1"),
    ("CD95", "ADT_CLR_CD95", "ADT_raw_CD95", "ADT_FAS.1"),
    ("CD45RO", "ADT_CLR_CD45RO", "ADT_raw_CD45RO", "ADT_CD45RO"),
    ("CD45RA", "ADT_CLR_CD45RA", "ADT_raw_CD45RA", "ADT_CD45RA"),
    ("CD127", "ADT_CLR_CD127", "ADT_raw_CD127", "ADT_IL7R.1"),
    ("CD26", "ADT_CLR_CD26", "ADT_raw_CD26", "ADT_DPP4.1"),
    ("CD49f", "ADT_CLR_CD49f", "ADT_raw_CD49f", "ADT_ITGA6.1"),
    ("CD62L", "ADT_CLR_CD62L", "ADT_raw_CD62L", "ADT_SELL.1"),
    ("CCR5", "ADT_CLR_CCR5", "ADT_raw_CCR5", "ADT_CCR5.1"),
    ("PD1", "ADT_CLR_PD1", "ADT_raw_PD1", "ADT_PDCD1.1"),
]

audit_rows = []
for ab_nm, c_clr, c_raw, cor_col in adt_audit_list:
    cor_v = cor[cor_col].to_numpy()
    car_v = car[c_clr].to_numpy()
    car_r = car[c_raw].to_numpy()
    audit_rows.append({
        "antibody": ab_nm,
        "carotid_n_cells": len(car),
        "carotid_raw_pct_gt0": round(100.0 * float((car_r > 0).mean()), 2),
        "carotid_raw_median": round(float(np.median(car_r)), 2),
        "carotid_raw_p95": round(float(np.percentile(car_r, 95)), 2),
        "carotid_CLR_median": round(float(np.median(car_v)), 3),
        "carotid_CLR_IQR": f"{np.percentile(car_v,25):.3f}-{np.percentile(car_v,75):.3f}",
        "carotid_CLR_p05_p95": f"{np.percentile(car_v,5):.3f}-{np.percentile(car_v,95):.3f}",
        "coronary_CLR_median": round(float(np.median(cor_v)), 3),
        "coronary_CLR_IQR": f"{np.percentile(cor_v,25):.3f}-{np.percentile(cor_v,75):.3f}",
        "coronary_CLR_p05_p95": f"{np.percentile(cor_v,5):.3f}-{np.percentile(cor_v,95):.3f}",
        "CLR_scale_shift_car_minus_cor": round(float(np.median(car_v) - np.median(cor_v)), 3),
    })
df_ab_audit = pd.DataFrame(audit_rows)
df_ab_audit.to_csv(T_OUT / "B5_GSE253902_vs_Coronary_ADT_Scale_Audit.csv", index=False, encoding="utf-8-sig")

# ==============================================================================
# 6. CAROTID GSE253902 PER-PATIENT INDEPENDENT PROTEIN READOUTS (NO IL7R LEAKAGE!)
# ==============================================================================
readout_adts = ["CD69", "CD95", "CD45RO", "CD45RA", "CD127", "CD26", "CD49f", "CCR5", "PD1"]
car_patients = sorted(car["patient"].unique().tolist())

car_pat_rows = []
car_sum_rows = []

car_rule_labels = {
    "R1_Single_TCF7": ("单基因 TCF7>0", False),
    "R2_CarotidRule_WithIL7R": ("原颈动脉规则（含 IL7R，仅作对照）", True),
    "R3_CarotidRule_NoIL7R": ("颈动脉规则（去 IL7R，完全独立验 CD127）", False),
    "R3b_TCF7_NonCyto_NoIL7R": ("严格 TCF7+ 非杀伤（去 IL7R）", False),
    "R4_Aortic_S1_Rule": ("主动脉 S1 规则（含 IL7R）", True),
    "R4b_Aortic_S1_NoIL7R": ("主动脉 S1 规则（去 IL7R）", False),
    "R5_FrozenCor_C2b_NoIL7R_Top10pct": ("冻结冠脉 43基因 RNA 模型 Top10%（去 IL7R）", False),
    "R6_FrozenCor_C2b_NoCognate_Top10pct": ("冻结冠脉 41基因纯正交模型 Top10%（去 IL7R/CD69/FAS）", False),
    "R7_FrozenCor_C2_NoCognate_Top15pct": ("冻结冠脉 41基因 C2 模型 Top15%（去 IL7R/CD69/FAS）", False),
}

for r_key, y_car_pred in car_rules.items():
    r_lbl, uses_il7r = car_rule_labels[r_key]
    for ab in readout_adts:
        ab_col = f"ADT_CLR_{ab}"
        diffs_all, diffs_min3, diffs_min5 = [], [], []
        pos_cnt_all, pos_cnt_min3 = 0, 0
        eval_all, eval_min3 = 0, 0
        for pat in car_patients:
            pm = (car["patient"] == pat).to_numpy()
            yp = y_car_pred[pm]
            vp = car.loc[pm, ab_col].to_numpy()
            n_pos = int(yp.sum())
            n_neg = int((1 - yp).sum())
            if n_pos >= 1 and n_neg >= 1:
                m_pos = float(vp[yp == 1].mean())
                m_neg = float(vp[yp == 0].mean())
                med_pos = float(np.median(vp[yp == 1]))
                med_neg = float(np.median(vp[yp == 0]))
                d_mean = m_pos - m_neg
                d_med = med_pos - med_neg
                auc_p = calc_auc(yp, vp)
                eval_all += 1
                diffs_all.append(d_mean)
                if d_mean > 0:
                    pos_cnt_all += 1
                if n_pos >= 3:
                    eval_min3 += 1
                    diffs_min3.append(d_mean)
                    if d_mean > 0:
                        pos_cnt_min3 += 1
                if n_pos >= 5:
                    diffs_min5.append(d_mean)
            else:
                m_pos = m_neg = med_pos = med_neg = d_mean = d_med = auc_p = np.nan

            car_pat_rows.append({
                "rule_id": r_key, "rule_label_cn": r_lbl, "uses_IL7R_RNA": uses_il7r,
                "patient": pat, "patient_total_cd8": int(pm.sum()),
                "n_pos": n_pos, "n_neg": n_neg,
                "small_sample_flag_n_pos_lt_5": bool(n_pos < 5),
                "antibody": ab,
                "mean_CLR_pos": round(m_pos, 4) if np.isfinite(m_pos) else np.nan,
                "mean_CLR_neg": round(m_neg, 4) if np.isfinite(m_neg) else np.nan,
                "diff_mean_CLR": round(d_mean, 4) if np.isfinite(d_mean) else np.nan,
                "diff_median_CLR": round(d_med, 4) if np.isfinite(d_med) else np.nan,
                "within_patient_AUROC": round(auc_p, 4) if np.isfinite(auc_p) else np.nan,
            })

        # Paired t-test / Wilcoxon across evaluable patients (n>=1)
        p_t = float(stats.ttest_1samp(diffs_all, 0.0).pvalue) if len(diffs_all) >= 3 else np.nan
        car_sum_rows.append({
            "rule_id": r_key, "rule_label_cn": r_lbl, "uses_IL7R_RNA": uses_il7r,
            "antibody": ab,
            "total_carotid_pos_cells": int(y_car_pred.sum()),
            "n_patients_evaluable_ge1": eval_all,
            "n_patients_pos_shift_ge1": pos_cnt_all,
            "direction_ge1": f"{pos_cnt_all}/{eval_all}",
            "mean_paired_diff_CLR_ge1": round(float(np.mean(diffs_all)), 4) if diffs_all else np.nan,
            "median_paired_diff_CLR_ge1": round(float(np.median(diffs_all)), 4) if diffs_all else np.nan,
            "paired_ttest_p_ge1": round(p_t, 5) if np.isfinite(p_t) else np.nan,
            "n_patients_evaluable_ge3": eval_min3,
            "n_patients_pos_shift_ge3": pos_cnt_min3,
            "direction_ge3": f"{pos_cnt_min3}/{eval_min3}",
            "mean_paired_diff_CLR_ge3": round(float(np.mean(diffs_min3)), 4) if diffs_min3 else np.nan,
        })

df_car_pat = pd.DataFrame(car_pat_rows)
df_car_sum = pd.DataFrame(car_sum_rows)
df_car_pat.to_csv(T_OUT / "B6_Carotid_GSE253902_PerPatient_Independent_Protein_Shifts.csv", index=False, encoding="utf-8-sig")
df_car_sum.to_csv(T_OUT / "B7_Carotid_GSE253902_Summary_Independent_Protein_Validation.csv", index=False, encoding="utf-8-sig")

# Continuous Spearman correlation per carotid patient (no threshold dichotomization!)
cont_rows = []
for sc_nm, sc_vec, sc_desc in [
    ("FrozenCor_C2b_NoIL7R_43g", car_sc_c2b_no_il7r, "冻结冠脉 43基因 C2b RNA 分数（去 IL7R）"),
    ("FrozenCor_C2b_NoCognate_41g", car_sc_c2b_no_cog, "冻结冠脉 41基因纯正交 C2b 分数（去 IL7R/CD69/FAS）"),
    ("FrozenCor_C2_NoCognate_41g", car_sc_c2_no_cog, "冻结冠脉 41基因纯正交 C2 分数（去 IL7R/CD69/FAS）"),
]:
    for ab in readout_adts:
        rhos = []
        for pat in car_patients:
            pm = (car["patient"] == pat).to_numpy()
            rho, pval = stats.spearmanr(sc_vec[pm], car.loc[pm, f"ADT_CLR_{ab}"].to_numpy())
            rhos.append(float(rho))
        cont_rows.append({
            "score_id": sc_nm, "score_desc": sc_desc, "antibody": ab,
            "n_patients_pos_rho": int(sum(r > 0 for r in rhos)),
            "direction_6pt": f"{sum(r > 0 for r in rhos)}/6",
            "median_spearman_rho": round(float(np.median(rhos)), 4),
            "mean_spearman_rho": round(float(np.mean(rhos)), 4),
            "min_rho": round(float(np.min(rhos)), 4),
            "max_rho": round(float(np.max(rhos)), 4),
        })
df_car_cont = pd.DataFrame(cont_rows)
df_car_cont.to_csv(T_OUT / "B8_Carotid_Continuous_RNA_Score_vs_Protein_Spearman.csv", index=False, encoding="utf-8-sig")

# Carotid-native protein test: within each carotid patient, if we define CD69-high & CD95-high
# using carotid's OWN within-patient medians (zero coronary CLR threshold porting!), is CD45RO higher?
native_rows = []
for pat in car_patients:
    sub = car[car["patient"] == pat]
    m69 = float(sub["ADT_CLR_CD69"].median())
    m95 = float(sub["ADT_CLR_CD95"].median())
    dp = (sub["ADT_CLR_CD69"] >= m69) & (sub["ADT_CLR_CD95"] >= m95)
    for ab in ["CD45RO", "CD45RA", "CD127", "CD26", "CD49f", "CCR5", "PD1"]:
        v = sub[f"ADT_CLR_{ab}"].to_numpy()
        native_rows.append({
            "patient": pat, "n_total": len(sub), "n_carotid_native_CD69hiCD95hi": int(dp.sum()),
            "antibody": ab,
            "mean_dp": round(float(v[dp].mean()), 4),
            "mean_rest": round(float(v[~dp].mean()), 4),
            "diff_dp_minus_rest": round(float(v[dp].mean() - v[~dp].mean()), 4),
        })
df_native = pd.DataFrame(native_rows)
df_native.to_csv(T_OUT / "B9_Carotid_Native_CD69hiCD95hi_WithinPatient_Protein_Check.csv", index=False, encoding="utf-8-sig")

# Save QA receipt
out_files = sorted(T_OUT.glob("B*.csv"))
qa_obj = {
    "run_id": "LUO_RNA_SURROGATE_BENCHMARK_v1/run01",
    "status": "COMPUTE_PASS",
    "input_hashes": input_hashes,
    "coronary_parity": {
        "n_cells": 15973, "n_donors": 26, "n_c2": 2153, "n_c2b": 704,
        "n_tcf7_pos": 5175, "n_c2b_and_tcf7_pos": 423,
    },
    "carotid_parity": {
        "n_cells": 1326, "n_patients": 6,
        "n_with_il7r": int(car_rules["R2_CarotidRule_WithIL7R"].sum()),
        "n_without_il7r": int(car_rules["R3_CarotidRule_NoIL7R"].sum()),
        "n_il7r_only_dependent": n_il7r_only_car,
        "shared_rna_genes_extracted": len(shared_genes),
    },
    "lodo_summary": {
        "C2b_vs_All_NoIL7R_43g": {"AUROC": round(m_c2b_no_il7r["pooled_auc"], 4), "AUPRC": round(m_c2b_no_il7r["pooled_auprc"], 4)},
        "C2b_vs_All_NoCognate_41g": {"AUROC": round(m_c2b_no_cog["pooled_auc"], 4), "AUPRC": round(m_c2b_no_cog["pooled_auprc"], 4)},
        "C2b_vs_C2a_WithinC2_NoIL7R": {"AUROC": round(wc2_no_il7r[0], 4), "AUPRC": round(wc2_no_il7r[1], 4), "donor_median_AUC": round(wc2_no_il7r[2], 4)},
        "C2b_vs_C2a_WithinC2_NoCognate": {"AUROC": round(wc2_no_cog[0], 4), "AUPRC": round(wc2_no_cog[1], 4), "donor_median_AUC": round(wc2_no_cog[2], 4)},
        "C2_vs_All_NoCognate_41g": {"AUROC": round(m_c2_no_cog["pooled_auc"], 4), "AUPRC": round(m_c2_no_cog["pooled_auprc"], 4)},
    },
    "output_tables_sha256": {str(p.relative_to(ROOT)): sha256_file(p) for p in out_files},
}
dump_json(R_OUT / "compute_summary_and_QA.json", qa_obj)

print("\n=== CORONARY C2b (n=704) RECOVERY SUMMARY ===")
print(df_cor_sum[df_cor_sum["target"] == "C2b_704"][["rule_id", "n_pred_pos", "tp", "pooled_recall", "pooled_precision", "pooled_f1", "donor_median_recall", "donor_median_precision", "lodo_pooled_AUROC", "lodo_pooled_AUPRC"]].to_string(index=False))

print("\n=== CORONARY C2 (n=2,153) RECOVERY SUMMARY ===")
print(df_cor_sum[df_cor_sum["target"] == "C2_2153"][["rule_id", "n_pred_pos", "tp", "pooled_recall", "pooled_precision", "pooled_f1"]].to_string(index=False))

print("\n=== CORONARY FALSE-POSITIVE BREAKDOWN (%) ===")
print(df_cor_fp[["rule_id", "n_pred_pos", "pct_C2b_CD69hi_CD95hi", "pct_C2a_SinglePos", "pct_C2a_DoubleLow_Naive", "pct_GZMK_Trans", "pct_PRF1_GZMB_Cyto"]].to_string(index=False))

print("\n=== CAROTID INDEPENDENT PROTEIN VALIDATION (KEY ANTIBODIES) ===")
key_ab = df_car_sum[df_car_sum["antibody"].isin(["CD69", "CD95", "CD45RO", "CD127", "CD26", "CCR5"])]
for r_k in ["R2_CarotidRule_WithIL7R", "R3_CarotidRule_NoIL7R", "R3b_TCF7_NonCyto_NoIL7R", "R5_FrozenCor_C2b_NoIL7R_Top10pct", "R6_FrozenCor_C2b_NoCognate_Top10pct", "R7_FrozenCor_C2_NoCognate_Top15pct"]:
    sub = key_ab[key_ab["rule_id"] == r_k]
    print(f"\n-- {r_k} (total_pos={sub['total_carotid_pos_cells'].iloc[0]}) --")
    print(sub[["antibody", "direction_ge1", "mean_paired_diff_CLR_ge1", "paired_ttest_p_ge1", "direction_ge3", "mean_paired_diff_CLR_ge3"]].to_string(index=False))

print("\n=== CAROTID CONTINUOUS SPEARMAN RHO (6 PATIENTS) ===")
print(df_car_cont[df_car_cont["antibody"].isin(["CD69", "CD95", "CD45RO", "CD45RA", "CD127", "CD26", "CCR5"])][["score_id", "antibody", "direction_6pt", "median_spearman_rho", "mean_spearman_rho"]].to_string(index=False))

print("\n=== CAROTID ADT SCALE AUDIT ===")
print(df_ab_audit[["antibody", "carotid_raw_pct_gt0", "carotid_CLR_median", "coronary_CLR_median", "CLR_scale_shift_car_minus_cor"]].to_string(index=False))

print("\n=== CAROTID-NATIVE CD69hi+CD95hi WITHIN-PATIENT CHECK ===")
print(df_native.groupby("antibody").agg(
    n_pos_patients=("diff_dp_minus_rest", lambda s: int((s > 0).sum())),
    mean_diff=("diff_dp_minus_rest", "mean"),
    median_diff=("diff_dp_minus_rest", "median"),
).to_string())
