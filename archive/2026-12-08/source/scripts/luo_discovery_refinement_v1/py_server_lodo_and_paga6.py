"""Server Python Module for LUO_DISCOVERY_REFINEMENT_v1/run01:
1. Synthetic preflight (scikit-learn LODO logistic + Scanpy 4-state PAGA/DPT, real_data_read=False)
2. Leave-One-Donor-Out (LODO, 26 donors) Surface Surrogate Classifier for TCF7hi (C2), Resident Stem-like (C2b), and TCF7+GZMB- RNA
3. Refined 6-State Scanpy Diffusion Map + PAGA + DPT Trajectory (C2a Naive -> C2b Resident Stem-like -> GZMK+ -> PRF1+GZMB+)
"""
import os
import sys
import json
from pathlib import Path

os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", NUMBA_NUM_THREADS="1")

import importlib.metadata as md
import numpy as np
import pandas as pd
from scipy import stats
from scipy.spatial.distance import cdist
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score, average_precision_score, roc_curve
import anndata as ad
import scanpy as sc
import igraph

SEED = 20261118

def dump(p: Path, obj) -> None:
    p.write_text(json.dumps(obj, ensure_ascii=False, indent=2), encoding="utf-8")

def as_bool_series(s: pd.Series) -> np.ndarray:
    return s.astype(str).str.strip().str.lower().isin(["true", "t", "1"]).to_numpy()

def find_medoid_index(coords: np.ndarray, candidate_indices: np.ndarray) -> int:
    sub = coords[candidate_indices]
    centroid = sub.mean(axis=0, keepdims=True)
    dists = cdist(sub, centroid, metric="euclidean").ravel()
    return int(candidate_indices[int(np.argmin(dists))])

def run_lodo_logistic(x_mat: np.ndarray, y_vec: np.ndarray, donors: np.ndarray) -> tuple[np.ndarray, dict]:
    oof_prob = np.zeros(len(y_vec), dtype=np.float64)
    u_donors = np.unique(donors)
    for d in u_donors:
        te = donors == d
        tr = ~te
        scaler = StandardScaler()
        x_tr = scaler.fit_transform(x_mat[tr])
        x_te = scaler.transform(x_mat[te])
        clf = LogisticRegression(C=1.0, penalty="l2", solver="lbfgs", max_iter=500, class_weight="balanced", random_state=SEED)
        clf.fit(x_tr, y_vec[tr])
        oof_prob[te] = clf.predict_proba(x_te)[:, 1]

    # Fit full-cohort standardized model to export frozen transfer weights
    full_scaler = StandardScaler()
    x_full = full_scaler.fit_transform(x_mat)
    full_clf = LogisticRegression(C=1.0, penalty="l2", solver="lbfgs", max_iter=500, class_weight="balanced", random_state=SEED)
    full_clf.fit(x_full, y_vec)
    model_info = {
        "intercept": float(full_clf.intercept_[0]),
        "coef_on_z": [float(v) for v in full_clf.coef_[0]],
        "scaler_mean": [float(v) for v in full_scaler.mean_],
        "scaler_scale": [float(v) for v in full_scaler.scale_],
    }
    return oof_prob, model_info

def main() -> None:
    phase = sys.argv[1]
    wdir = Path(sys.argv[2]).resolve()
    os.chdir(wdir)

    if phase == "preflight":
        assert not (wdir / "py_preflight.json").exists(), "Duplicate py_preflight"
        rng = np.random.default_rng(SEED)
        # 1. Synthetic 4-donor LODO logistic classifier check
        n_syn = 400
        donors_syn = np.repeat(["D1", "D2", "D3", "D4"], 100)
        y_syn = np.tile(np.array([1] * 25 + [0] * 75), 4)
        x_syn = rng.normal(0.0, 1.0, size=(n_syn, 4))
        x_syn[y_syn == 1, 0] += 2.2
        x_syn[y_syn == 1, 1] += 1.6
        x_syn[y_syn == 1, 2] -= 1.5
        oof_syn, minfo = run_lodo_logistic(x_syn, y_syn, donors_syn)
        auc_syn = float(roc_auc_score(y_syn, oof_syn))
        ap_syn = float(average_precision_score(y_syn, oof_syn))
        assert auc_syn > 0.90 and ap_syn > 0.75, f"Synthetic LODO failed: AUC={auc_syn}"

        # 2. Synthetic 4-state Scanpy PAGA + DPT check
        t = np.linspace(0.0, 5.0, n_syn)
        xh = rng.normal(0.0, 0.25, size=(n_syn, 30)).astype(np.float32)
        xh[:, 0] += t
        st = pd.Categorical(["S0"] * 100 + ["S1"] * 100 + ["S2"] * 100 + ["S3"] * 100, categories=["S0", "S1", "S2", "S3"])
        syn_ad = ad.AnnData(X=np.abs(xh[:, :8]), obs=pd.DataFrame({"state": st}, index=[f"C{i}" for i in range(n_syn)]))
        syn_ad.obsm["X_harmony"] = xh
        sc.pp.neighbors(syn_ad, n_neighbors=15, use_rep="X_harmony", random_state=SEED)
        sc.tl.diffmap(syn_ad, n_comps=10)
        sc.tl.paga(syn_ad, groups="state")
        syn_ad.uns["iroot"] = 0
        sc.tl.dpt(syn_ad, n_dcs=8)
        dpt = syn_ad.obs["dpt_pseudotime"].to_numpy()
        meds = [float(np.median(dpt[syn_ad.obs["state"] == s])) for s in ["S0", "S1", "S2", "S3"]]
        assert meds[0] < meds[1] < meds[2] < meds[3], f"Synthetic 4-state DPT non-monotonic: {meds}"

        dump(wdir / "py_preflight.json", {
            "status": "PY_PREFLIGHT_PASS",
            "real_data_read": False,
            "versions": {
                "scanpy": md.version("scanpy"),
                "anndata": md.version("anndata"),
                "scikit-learn": md.version("scikit-learn"),
                "numpy": md.version("numpy"),
                "scipy": md.version("scipy"),
                "igraph": md.version("igraph"),
                "pandas": md.version("pandas"),
            },
            "synthetic_lodo_auc": auc_syn,
            "synthetic_4state_dpt_medians": meds,
        })
        return

    assert phase == "compute", f"Unknown phase: {phase}"
    pf = json.loads((wdir / "py_preflight.json").read_text(encoding="utf-8"))
    assert pf["status"] == "PY_PREFLIGHT_PASS"
    rc = json.loads((wdir / "r_compute_done.json").read_text(encoding="utf-8"))
    assert rc["status"] == "R_COMPUTE_COMPLETE"
    assert not (wdir / "py_compute_done.json").exists(), "Duplicate py_compute"

    df_all = pd.read_csv(wdir / "m1_cells_for_py.csv.gz", low_memory=False)
    assert len(df_all) == 16657
    keep_mask = as_bool_series(df_all["pure_prot_keep"])
    df = df_all[keep_mask].copy().reset_index(drop=True)
    assert len(df) == int(rc["g314_pure_prot_cells"])

    donors = df["sample_batch"].astype(str).to_numpy()
    u_donors = sorted(np.unique(donors))
    assert len(u_donors) == 26

    # ==========================================================================
    # PART P1: LEAVE-ONE-DONOR-OUT (LODO-26) SURFACE SURROGATE CLASSIFIER
    # ==========================================================================
    targets = {
        "Y1_C2_Pure_TCF7hi": (df["new_cluster"].to_numpy() == "LUO_V1_C2").astype(int),
        "Y2_C2b_Resident_TrStem": (df["refined_6state"].to_numpy() == "C2b: Resident Stem-like CD8+ T").astype(int),
        "Y3_RNA_TCF7pos_GZMBneg": ((df["RNApos_TCF7"].to_numpy() == 1) & (df["RNApos_GZMB"].to_numpy() == 0)).astype(int),
    }

    adt_cols = [c for c in df.columns if c.startswith("ADT_")]
    # 1. Single-marker LODO AUC across all candidate ADTs
    single_rows = []
    for ac in adt_cols:
        m_name = ac.removeprefix("ADT_")
        vals = df[ac].to_numpy(dtype=np.float64)
        # Within-donor z-standardized single-marker LODO score (no target leakage)
        z_vals = np.zeros_like(vals)
        for d in u_donors:
            dm = donors == d
            sd = np.std(vals[dm])
            z_vals[dm] = (vals[dm] - np.mean(vals[dm])) / (sd if sd > 1e-8 else 1.0)
        for t_key, y in targets.items():
            auc_raw = float(roc_auc_score(y, vals))
            auc_z = float(roc_auc_score(y, z_vals))
            direction = "Positive_Enriched" if auc_raw >= 0.5 else "Negative_Excluded"
            eff_auc_raw = auc_raw if auc_raw >= 0.5 else 1.0 - auc_raw
            eff_auc_z = auc_z if auc_z >= 0.5 else 1.0 - auc_z
            single_rows.append({
                "target": t_key,
                "adt_marker": m_name,
                "direction": direction,
                "signed_AUC_rawCLR": round(auc_raw, 4),
                "discriminative_AUC_rawCLR": round(eff_auc_raw, 4),
                "discriminative_AUC_donorZ": round(eff_auc_z, 4),
                "mean_CLR_pos": round(float(vals[y == 1].mean()), 4),
                "mean_CLR_neg": round(float(vals[y == 0].mean()), 4),
                "delta_CLR": round(float(vals[y == 1].mean() - vals[y == 0].mean()), 4),
            })
    single_df = pd.DataFrame(single_rows).sort_values(["target", "discriminative_AUC_rawCLR"], ascending=[True, False])
    single_df.to_csv(wdir / "M1_surface_single_marker_LODO_screen.csv", index=False)

    # 2. Multi-marker FACS panels (26-fold LODO Logistic + Parameter-Free Raw CLR Linear Indices)
    panels = {
        "P1_Single_CD127": ["IL7R.1"],
        "P2_NovelDuo_CD26_CD49f": ["DPP4.1", "ITGA6.1"],
        "P3_PosTrio_CD127_CD26_CD49f": ["IL7R.1", "DPP4.1", "ITGA6.1"],
        "P4_Pos5_Add_CD62L_CD73": ["IL7R.1", "DPP4.1", "ITGA6.1", "SELL.1", "NT5E.1"],
        "P5_Core6_FACS_Surrogate": ["IL7R.1", "DPP4.1", "ITGA6.1", "SELL.1", "CCR5.1", "PDCD1.1"],
        "P6_TrStem8_Resident_FACS": ["IL7R.1", "DPP4.1", "ITGA6.1", "SELL.1", "CD69.1", "FAS.1", "CCR5.1", "PDCD1.1"],
    }

    # Parameter-free simple linear CLR scores (directly usable on FACS or external CITE-seq without fitting!)
    simple_core6 = (
        df["ADT_IL7R.1"].to_numpy() + df["ADT_DPP4.1"].to_numpy() +
        df["ADT_ITGA6.1"].to_numpy() + df["ADT_SELL.1"].to_numpy() -
        df["ADT_CCR5.1"].to_numpy() - df["ADT_PDCD1.1"].to_numpy()
    )
    simple_trstem8 = (
        df["ADT_IL7R.1"].to_numpy() + df["ADT_DPP4.1"].to_numpy() +
        df["ADT_ITGA6.1"].to_numpy() + 0.5 * df["ADT_SELL.1"].to_numpy() +
        0.8 * df["ADT_CD69.1"].to_numpy() + 0.8 * df["ADT_FAS.1"].to_numpy() -
        df["ADT_CCR5.1"].to_numpy() - df["ADT_PDCD1.1"].to_numpy()
    )

    panel_summary_rows = []
    donor_lodo_rows = []
    roc_curve_rows = []
    frozen_weights = {}

    for t_key, y in targets.items():
        frozen_weights[t_key] = {}
        eval_items = []
        for p_key, feats in panels.items():
            x_m = df[[f"ADT_{f}" for f in feats]].to_numpy(dtype=np.float64)
            oof_p, m_info = run_lodo_logistic(x_m, y, donors)
            m_info["features"] = feats
            frozen_weights[t_key][p_key] = m_info
            eval_items.append((p_key, "LODO_Logistic_26fold", "+".join(feats), oof_p))
            if t_key == "Y1_C2_Pure_TCF7hi" and p_key == "P5_Core6_FACS_Surrogate":
                df["LODO_prob_Y1_Core6"] = oof_p
            if t_key == "Y2_C2b_Resident_TrStem" and p_key == "P6_TrStem8_Resident_FACS":
                df["LODO_prob_Y2_TrStem8"] = oof_p

        eval_items.append(("P7_SimpleCLR_Core6_ZeroParam", "ParameterFree_RawCLR", "CD127+CD26+CD49f+CD62L-CCR5-PD1", simple_core6))
        eval_items.append(("P8_SimpleCLR_TrStem8_ZeroParam", "ParameterFree_RawCLR", "CD127+CD26+CD49f+0.5*CD62L+0.8*CD69+0.8*CD95-CCR5-PD1", simple_trstem8))

        for p_key, m_type, f_str, scores in eval_items:
            pooled_auc = float(roc_auc_score(y, scores))
            pooled_ap = float(average_precision_score(y, scores))
            base_rate = float(y.mean())

            d_aucs = []
            d_aps = []
            for d in u_donors:
                dm = donors == d
                yd = y[dm]
                sd = scores[dm]
                if yd.sum() >= 3 and (len(yd) - yd.sum()) >= 10:
                    da = float(roc_auc_score(yd, sd))
                    dap = float(average_precision_score(yd, sd))
                    d_aucs.append(da)
                    d_aps.append(dap)
                    donor_lodo_rows.append({
                        "target": t_key,
                        "panel": p_key,
                        "sample_batch": d,
                        "n_cells": int(dm.sum()),
                        "n_pos": int(yd.sum()),
                        "donor_AUC": round(da, 4),
                        "donor_AUPRC": round(dap, 4),
                    })

            # Save downsampled ROC curve (200 points) for key publication panels
            if p_key in ("P1_Single_CD127", "P2_NovelDuo_CD26_CD49f", "P3_PosTrio_CD127_CD26_CD49f", "P5_Core6_FACS_Surrogate", "P6_TrStem8_Resident_FACS", "P7_SimpleCLR_Core6_ZeroParam"):
                fpr, tpr, _ = roc_curve(y, scores)
                if len(fpr) > 220:
                    ix_s = np.unique(np.linspace(0, len(fpr) - 1, 220).astype(int))
                    fpr, tpr = fpr[ix_s], tpr[ix_s]
                for fp_v, tp_v in zip(fpr, tpr):
                    roc_curve_rows.append({
                        "target": t_key, "panel": p_key,
                        "fpr": round(float(fp_v), 5), "tpr": round(float(tp_v), 5),
                        "pooled_AUC": round(pooled_auc, 4)
                    })

            panel_summary_rows.append({
                "target": t_key,
                "panel": p_key,
                "model_type": m_type,
                "features": f_str,
                "prevalence": round(base_rate, 4),
                "pooled_LODO_AUC": round(pooled_auc, 4),
                "pooled_LODO_AUPRC": round(pooled_ap, 4),
                "AUPRC_fold_over_random": round(pooled_ap / max(base_rate, 1e-6), 2),
                "n_evaluable_donors": len(d_aucs),
                "donor_median_AUC": round(float(np.median(d_aucs)), 4),
                "donor_IQR_low_AUC": round(float(np.quantile(d_aucs, 0.25)), 4),
                "donor_IQR_high_AUC": round(float(np.quantile(d_aucs, 0.75)), 4),
                "donor_min_AUC": round(float(np.min(d_aucs)), 4),
                "donor_max_AUC": round(float(np.max(d_aucs)), 4),
            })

    # Also test within-C2 discrimination: C2b_Resident_TrStem vs C2a_Naive using P6_TrStem8 vs non-residency P5_Core6
    c2_mask = df["new_cluster"].to_numpy() == "LUO_V1_C2"
    y_c2_internal = (df.loc[c2_mask, "refined_6state"].to_numpy() == "C2b: Resident Stem-like CD8+ T").astype(int)
    d_c2 = donors[c2_mask]
    for p_key in ["P5_Core6_FACS_Surrogate", "P6_TrStem8_Resident_FACS"]:
        feats = panels[p_key]
        xm_c2 = df.loc[c2_mask, [f"ADT_{f}" for f in feats]].to_numpy(dtype=np.float64)
        oof_c2, _ = run_lodo_logistic(xm_c2, y_c2_internal, d_c2)
        panel_summary_rows.append({
            "target": "Y4_WithinC2_C2b_TrStem_vs_C2a_Naive",
            "panel": p_key,
            "model_type": "LODO_Logistic_26fold",
            "features": "+".join(feats),
            "prevalence": round(float(y_c2_internal.mean()), 4),
            "pooled_LODO_AUC": round(float(roc_auc_score(y_c2_internal, oof_c2)), 4),
            "pooled_LODO_AUPRC": round(float(average_precision_score(y_c2_internal, oof_c2)), 4),
            "AUPRC_fold_over_random": round(float(average_precision_score(y_c2_internal, oof_c2)) / max(float(y_c2_internal.mean()), 1e-6), 2),
            "n_evaluable_donors": int(len(np.unique(d_c2))),
            "donor_median_AUC": np.nan,
            "donor_IQR_low_AUC": np.nan,
            "donor_IQR_high_AUC": np.nan,
            "donor_min_AUC": np.nan,
            "donor_max_AUC": np.nan,
        })

    pd.DataFrame(panel_summary_rows).to_csv(wdir / "M1_surface_panel_LODO_summary.csv", index=False)
    pd.DataFrame(donor_lodo_rows).to_csv(wdir / "M1_surface_panel_LODO_by_donor26.csv", index=False)
    pd.DataFrame(roc_curve_rows).to_csv(wdir / "M1_surface_ROC_curves.csv", index=False)
    dump(wdir / "M1_surface_frozen_logistic_weights.json", frozen_weights)

    # 3. Practical Sequential 2D Flow-Cytometry Gating Hierarchy Audit
    # Gate 0: All Pure CD8ab+ T cells
    # Gate 1: CCR5-lo & PD-1-lo (below median + 0.25 SD or GMM threshold)
    # Gate 2: Gate 1 & CD127 (IL7R.1) >= median(CD8) & CD26 (DPP4.1) >= median(CD8)
    # Gate 3: Gate 2 & CD49f (ITGA6.1) >= median(CD8)  --> Total TCF7hi Live-Sort Gate!
    # Gate 4: Gate 3 & CD69.1 >= GMM_thr & CD95 (FAS.1) >= GMM_thr --> Pure C2b Resident Stem-like Live-Sort Gate!
    gmm_df = pd.read_csv(wdir / "M1_CITEseq_GMM_thresholds.csv").set_index("marker")
    cd69_t = float(gmm_df.loc["CD69.1_residency", "applied_CLR"])
    fas_t = float(gmm_df.loc["FAS.1_CD95_memory", "applied_CLR"])

    ccr5_cut = float(np.quantile(df["ADT_CCR5.1"], 0.55))
    pd1_cut = float(np.quantile(df["ADT_PDCD1.1"], 0.60))
    cd127_cut = float(np.quantile(df["ADT_IL7R.1"], 0.60))
    cd26_cut = float(np.quantile(df["ADT_DPP4.1"], 0.55))
    cd49f_cut = float(np.quantile(df["ADT_ITGA6.1"], 0.50))

    g0 = np.ones(len(df), dtype=bool)
    g1 = (df["ADT_CCR5.1"].to_numpy() <= ccr5_cut) & (df["ADT_PDCD1.1"].to_numpy() <= pd1_cut)
    g2 = g1 & (df["ADT_IL7R.1"].to_numpy() >= cd127_cut) & (df["ADT_DPP4.1"].to_numpy() >= cd26_cut)
    g3 = g2 & (df["ADT_ITGA6.1"].to_numpy() >= cd49f_cut)
    g4_trstem = g3 & (df["ADT_CD69.1"].to_numpy() >= cd69_t) & (df["ADT_FAS.1"].to_numpy() >= fas_t)
    g4_naive = g3 & (~((df["ADT_CD69.1"].to_numpy() >= cd69_t) & (df["ADT_FAS.1"].to_numpy() >= fas_t)))

    gate_steps = [
        ("Step0_All_Pure_CD8ab", "CD3+ CD8ab+ CD4- singlets", g0),
        ("Step1_Exclude_Effector_Exhausted", f"CCR5.1 <= {ccr5_cut:.2f} & PD-1.1 <= {pd1_cut:.2f}", g1),
        ("Step2_Positive_CD127hi_CD26hi", f"+ CD127 >= {cd127_cut:.2f} & CD26 >= {cd26_cut:.2f}", g2),
        ("Step3_Positive_CD49f_StemGate", f"+ CD49f >= {cd49f_cut:.2f} (Live TCF7hi Gate)", g3),
        ("Step4A_Resident_CD69pos_CD95pos", f"+ CD69 >= {cd69_t:.2f} & CD95 >= {fas_t:.2f} (Live C2b Tr-Stem)", g4_trstem),
        ("Step4B_NonResident_Naive_Control", "Step3 & NOT(CD69+CD95+) (Live C2a Naive)", g4_naive),
    ]
    base_c2 = float(targets["Y1_C2_Pure_TCF7hi"].mean())
    base_c2b = float(targets["Y2_C2b_Resident_TrStem"].mean())
    base_tcf_rna = float((df["RNApos_TCF7"].to_numpy() == 1).mean())

    gate_rows = []
    for s_id, rule_desc, gm in gate_steps:
        n_g = int(gm.sum())
        c2_p = float(targets["Y1_C2_Pure_TCF7hi"][gm].mean())
        c2b_p = float(targets["Y2_C2b_Resident_TrStem"][gm].mean())
        tcf_p = float((df["RNApos_TCF7"].to_numpy()[gm] == 1).mean())
        gzmb_p = float((df["RNApos_GZMB"].to_numpy()[gm] == 1).mean())
        gate_rows.append({
            "gate_step": s_id,
            "gate_rule": rule_desc,
            "sorted_cells": n_g,
            "pct_of_CD8": round(n_g / len(df) * 100, 2),
            "purity_C2_TCF7hi_pct": round(c2_p * 100, 2),
            "fold_enrichment_C2": round(c2_p / base_c2, 2),
            "purity_C2b_TrStem_pct": round(c2b_p * 100, 2),
            "fold_enrichment_C2b": round(c2b_p / base_c2b, 2),
            "TCF7_mRNA_detected_pct": round(tcf_p * 100, 2),
            "fold_enrichment_TCF7_mRNA": round(tcf_p / base_tcf_rna, 2),
            "GZMB_mRNA_contaminant_pct": round(gzmb_p * 100, 2),
        })
    pd.DataFrame(gate_rows).to_csv(wdir / "M1_surface_FACS_sequential_gating.csv", index=False)

    # ==========================================================================
    # PART P2: REFINED 6-STATE SCANPY PAGA + DPT TRAJECTORY
    # (C2a: Naive-like -> C2b: Resident Stem-like -> GZMK+ -> PRF1+GZMB+)
    # ==========================================================================
    harm_cols = [f"HARM_{i}" for i in range(1, 31)]
    x_harm = df[harm_cols].to_numpy(dtype=np.float32)
    x_umap = df[["LUOUMAP_1", "LUOUMAP_2"]].to_numpy(dtype=np.float32)

    state6_order = [
        "C2a: Naive-like CD8+ T",
        "C2b: Resident Stem-like CD8+ T",
        "GZMK+ TCF7lo CD8+ T",
        "PRF1+GZMB+ TCF7lo CD8+ T",
        "Proliferating CD8+ T",
        "ISG+ CD8+ T",
    ]
    obs = pd.DataFrame({
        "barcode": df["barcode"].astype(str).to_numpy(),
        "sample_batch": donors,
        "refined_6state": pd.Categorical(df["refined_6state"].astype(str).to_numpy(), categories=state6_order, ordered=True),
    }, index=df["barcode"].astype(str).to_numpy())

    # Root A (Primary): C2a Naive pole (CD45RA >= median(C2a) & CD69.1 <= median(C2a))
    c2a_idx = np.where(df["refined_6state"].to_numpy() == "C2a: Naive-like CD8+ T")[0]
    c2b_idx = np.where(df["refined_6state"].to_numpy() == "C2b: Resident Stem-like CD8+ T")[0]

    ra_c2a = df["ADT_CD45RA"].to_numpy()[c2a_idx]
    cd69_c2a = df["ADT_CD69.1"].to_numpy()[c2a_idx]
    pole_a = (ra_c2a >= np.median(ra_c2a)) & (cd69_c2a <= np.median(cd69_c2a))
    root_c2a = find_medoid_index(x_harm, c2a_idx[pole_a] if pole_a.sum() >= 10 else c2a_idx)

    # Root B (Sensitivity): Top-20% stemness inside C2b Resident Stem-like
    stem_c2b = df["prog_Luo_Stemness"].to_numpy()[c2b_idx]
    pole_b = stem_c2b >= np.quantile(stem_c2b, 0.80)
    root_c2b = find_medoid_index(x_harm, c2b_idx[pole_b] if pole_b.sum() >= 10 else c2b_idx)

    rna_feat_cols = [c for c in df.columns if c.startswith("RNAlog_")]
    adata = ad.AnnData(X=df[rna_feat_cols].to_numpy(dtype=np.float32), obs=obs)
    adata.obsm["X_harmony"] = x_harm
    adata.obsm["X_umap"] = x_umap
    sc.pp.neighbors(adata, n_neighbors=15, use_rep="X_harmony", random_state=SEED)
    sc.tl.diffmap(adata, n_comps=15)
    sc.tl.paga(adata, groups="refined_6state")

    conn6 = adata.uns["paga"]["connectivities"].toarray()
    paga6_rows = []
    for i, s1 in enumerate(state6_order):
        for j, s2 in enumerate(state6_order):
            if j <= i:
                continue
            paga6_rows.append({
                "source": s1, "target": s2,
                "connectivity": round(float(conn6[i, j]), 5),
                "source_cells": int((obs["refined_6state"] == s1).sum()),
                "target_cells": int((obs["refined_6state"] == s2).sum()),
            })
    pd.DataFrame(paga6_rows).to_csv(wdir / "M1_PAGA_6state_edges_k15.csv", index=False)

    adata.uns["iroot"] = int(root_c2a)
    sc.tl.dpt(adata, n_dcs=10)
    df["dpt_6state_rootC2a"] = adata.obs["dpt_pseudotime"].to_numpy(dtype=np.float64)

    adata.uns["iroot"] = int(root_c2b)
    sc.tl.dpt(adata, n_dcs=10)
    df["dpt_6state_rootC2b"] = adata.obs["dpt_pseudotime"].to_numpy(dtype=np.float64)

    rho_roots, _ = stats.spearmanr(df["dpt_6state_rootC2a"], df["dpt_6state_rootC2b"])

    # Donor-level 4-stage monotonic ordering verification: C2a < C2b < GZMK+ < PRF1+GZMB+
    d_ord = df.groupby(["sample_batch", "refined_6state"], observed=True, as_index=False).agg(
        cells=("barcode", "size"),
        dpt_median=("dpt_6state_rootC2a", "median"),
        dpt_mean=("dpt_6state_rootC2a", "mean"),
    )
    d_ord.to_csv(wdir / "M1_donor_6state_DPT_ordering.csv", index=False)

    piv = d_ord[d_ord["cells"] >= 5].pivot(index="sample_batch", columns="refined_6state", values="dpt_median")
    step_pairs = [
        ("C2a_lt_C2b", "C2a: Naive-like CD8+ T", "C2b: Resident Stem-like CD8+ T"),
        ("C2b_lt_GZMK", "C2b: Resident Stem-like CD8+ T", "GZMK+ TCF7lo CD8+ T"),
        ("GZMK_lt_PRF1", "GZMK+ TCF7lo CD8+ T", "PRF1+GZMB+ TCF7lo CD8+ T"),
    ]
    step_stats = {}
    for k_nm, s_early, s_late in step_pairs:
        sub_p = piv.dropna(subset=[s_early, s_late])
        diffs = (sub_p[s_late] - sub_p[s_early]).to_numpy()
        w_res = stats.wilcoxon(diffs) if len(diffs) >= 5 else None
        step_stats[k_nm] = {
            "n_paired_donors": int(len(diffs)),
            "concordant_donors": int((diffs > 0).sum()),
            "median_delta_dpt": round(float(np.median(diffs)), 5),
            "wilcoxon_p": float(w_res.pvalue) if w_res is not None else None,
        }

    # 30-bin trajectory dynamics along the 4-stage main continuum (C2a -> C2b -> GZMK+ -> PRF1+GZMB+)
    main4 = [
        "C2a: Naive-like CD8+ T",
        "C2b: Resident Stem-like CD8+ T",
        "GZMK+ TCF7lo CD8+ T",
        "PRF1+GZMB+ TCF7lo CD8+ T",
    ]
    m4_df = df[df["refined_6state"].isin(main4)].copy()
    m4_df["dpt_bin30"] = pd.qcut(m4_df["dpt_6state_rootC2a"], q=30, labels=False, duplicates="drop") + 1
    track_cols = [c for c in m4_df.columns if c.startswith(("prog_", "ADT_", "RNAlog_"))]
    bin30_rows = []
    for b in sorted(m4_df["dpt_bin30"].unique()):
        sb = m4_df[m4_df["dpt_bin30"] == b]
        r = {
            "bin": int(b),
            "cells": len(sb),
            "dpt_median": float(sb["dpt_6state_rootC2a"].median()),
            "pct_C2a_Naive": float((sb["refined_6state"] == "C2a: Naive-like CD8+ T").mean() * 100),
            "pct_C2b_TrStem": float((sb["refined_6state"] == "C2b: Resident Stem-like CD8+ T").mean() * 100),
            "pct_GZMK": float((sb["refined_6state"] == "GZMK+ TCF7lo CD8+ T").mean() * 100),
            "pct_PRF1_GZMB": float((sb["refined_6state"] == "PRF1+GZMB+ TCF7lo CD8+ T").mean() * 100),
        }
        for tc in track_cols:
            r[tc] = float(sb[tc].mean())
        bin30_rows.append(r)
    pd.DataFrame(bin30_rows).to_csv(wdir / "M1_trajectory_30bins_4stage_curves.csv", index=False)

    # Export compact per-cell summary with refined 6-state, DPT, and LODO FACS probabilities
    df["SimpleCLR_Core6"] = simple_core6
    df["SimpleCLR_TrStem8"] = simple_trstem8
    export_cols = [
        "barcode", "sample_batch", "new_cluster", "refined_6state", "c2_3way",
        "LUOUMAP_1", "LUOUMAP_2", "dpt_6state_rootC2a", "dpt_6state_rootC2b",
        "LODO_prob_Y1_Core6", "LODO_prob_Y2_TrStem8", "SimpleCLR_Core6", "SimpleCLR_TrStem8",
        "ADT_IL7R.1", "ADT_DPP4.1", "ADT_ITGA6.1", "ADT_SELL.1", "ADT_NT5E.1",
        "ADT_CD69.1", "ADT_FAS.1", "ADT_CD45RA", "ADT_CD45RO", "ADT_CCR5.1", "ADT_PDCD1.1",
        "prog_Luo_Stemness", "prog_Vascular_Stem_Niche", "prog_OXPHOS_Core",
        "prog_Activation_AP1", "prog_Luo_Cytotoxicity", "RNApos_TCF7", "RNApos_GZMB"
    ]
    df[export_cols].to_csv(wdir / "M1_pure_cells_6state_DPT_and_FACS.csv.gz", index=False, compression="gzip")

    dump(wdir / "py_compute_done.json", {
        "status": "PY_COMPUTE_COMPLETE",
        "pure_cells": len(df),
        "rootC2a_vs_rootC2b_spearman_rho": round(float(rho_roots), 5),
        "four_stage_donor_ordering": step_stats,
        "core6_LODO_AUC_Y1": float(pd.DataFrame(panel_summary_rows).query("target=='Y1_C2_Pure_TCF7hi' and panel=='P5_Core6_FACS_Surrogate'")["pooled_LODO_AUC"].iloc[0]),
        "trstem8_LODO_AUC_Y2": float(pd.DataFrame(panel_summary_rows).query("target=='Y2_C2b_Resident_TrStem' and panel=='P6_TrStem8_Resident_FACS'")["pooled_LODO_AUC"].iloc[0]),
    })

if __name__ == "__main__":
    main()
