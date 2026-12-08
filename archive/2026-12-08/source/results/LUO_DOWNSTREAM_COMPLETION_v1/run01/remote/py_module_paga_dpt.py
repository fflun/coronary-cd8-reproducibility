"""Server Module B: Scanpy Diffusion Map + PAGA + Multi-Root DPT Trajectory on LUO_CD8AB (16,657 cells)."""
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
import anndata as ad
import scanpy as sc
import igraph

SEED = 20261118

def dump(p: Path, obj) -> None:
    p.write_text(json.dumps(obj, ensure_ascii=False, indent=2), encoding="utf-8")

def find_medoid_index(coords: np.ndarray, candidate_indices: np.ndarray) -> int:
    sub = coords[candidate_indices]
    centroid = sub.mean(axis=0, keepdims=True)
    dists = cdist(sub, centroid, metric="euclidean").ravel()
    return int(candidate_indices[int(np.argmin(dists))])

def main() -> None:
    phase = sys.argv[1]
    wdir = Path(sys.argv[2]).resolve()
    os.chdir(wdir)

    if phase == "preflight":
        assert not (wdir / "py_preflight.json").exists(), "Duplicate py_preflight"
        rng = np.random.default_rng(SEED)
        # Construct 300 synthetic cells along a 1D latent continuum embedded in 30D
        t = np.linspace(0.0, 4.0, 300)
        x_harm = rng.normal(0.0, 0.25, size=(300, 30)).astype(np.float32)
        x_harm[:, 0] += t
        x_harm[:, 1] += 0.5 * np.sin(t)
        states = pd.Categorical(["S0"] * 100 + ["S1"] * 100 + ["S2"] * 100, categories=["S0", "S1", "S2"])
        syn = ad.AnnData(X=np.abs(x_harm[:, :10]), obs=pd.DataFrame({"state": states}, index=[f"C{i}" for i in range(300)]))
        syn.obsm["X_harmony"] = x_harm
        sc.pp.neighbors(syn, n_neighbors=15, use_rep="X_harmony", random_state=SEED)
        sc.tl.diffmap(syn, n_comps=10)
        sc.tl.paga(syn, groups="state")
        syn.uns["iroot"] = 0
        sc.tl.dpt(syn, n_dcs=8)
        dpt = syn.obs["dpt_pseudotime"].to_numpy()
        assert np.isfinite(dpt).all() and dpt.min() >= 0.0 and dpt.max() <= 1.0 + 1e-6
        m0, m1, m2 = [float(np.median(dpt[syn.obs["state"] == s])) for s in ["S0", "S1", "S2"]]
        assert m0 < m1 < m2, f"Synthetic DPT non-monotonic: {m0}, {m1}, {m2}"
        conn = syn.uns["paga"]["connectivities"].toarray()
        assert conn.shape == (3, 3) and conn[0, 1] > conn[0, 2]

        dump(wdir / "py_preflight.json", {
            "status": "PY_PREFLIGHT_PASS",
            "real_data_read": False,
            "versions": {
                "scanpy": md.version("scanpy"),
                "anndata": md.version("anndata"),
                "numpy": md.version("numpy"),
                "scipy": md.version("scipy"),
                "igraph": md.version("igraph"),
                "pandas": md.version("pandas")
            },
            "synthetic_medians": {"S0": m0, "S1": m1, "S2": m2}
        })
        return

    assert phase == "compute", f"Unknown phase: {phase}"
    pf = json.loads((wdir / "py_preflight.json").read_text(encoding="utf-8"))
    assert pf["status"] == "PY_PREFLIGHT_PASS"
    rc = json.loads((wdir / "r_compute_done.json").read_text(encoding="utf-8"))
    assert rc["status"] == "R_COMPUTE_COMPLETE"
    assert not (wdir / "py_compute_done.json").exists(), "Duplicate py_compute"

    meta = pd.read_csv(wdir / "traj_meta_harmony.csv.gz")
    rna = pd.read_csv(wdir / "traj_rna_log.csv.gz")
    adt = pd.read_csv(wdir / "traj_adt_clr.csv.gz")
    assert len(meta) == 16657 and len(rna) == 16657 and len(adt) == 16657
    assert (meta["barcode"] == rna["barcode"]).all() and (meta["barcode"] == adt["barcode"]).all()

    harm_cols = [f"HARM_{i}" for i in range(1, 31)]
    x_harm = meta[harm_cols].to_numpy(dtype=np.float32)
    x_umap = meta[["LUOUMAP_1", "LUOUMAP_2"]].to_numpy(dtype=np.float32)

    broad_order = [
        "TCF7hi CD8+ T",
        "GZMK+ TCF7lo CD8+ T",
        "PRF1+GZMB+ TCF7lo CD8+ T",
        "Proliferating CD8+ T",
        "ISG+ CD8+ T"
    ]
    clus_order = [f"LUO_V1_C{i}" for i in range(11)]

    obs = meta[["barcode", "sample_batch", "new_cluster", "luo_broad_state", "LUOUMAP_1", "LUOUMAP_2",
                "prog_Luo_Stemness", "prog_Luo_Cytotoxicity", "prog_Luo_Exhaustion", "prog_Luo_Proliferation",
                "prog_Activation_AP1", "prog_Residency_Homing", "prog_IFN_Response", "prog_HLA_ClassII"]].copy()
    obs.index = obs["barcode"]
    obs["luo_broad_state"] = pd.Categorical(obs["luo_broad_state"], categories=broad_order, ordered=True)
    obs["new_cluster"] = pd.Categorical(obs["new_cluster"], categories=clus_order, ordered=True)

    # Identify 3 deterministic roots inside LUO_V1_C2 (TCF7hi CD8+ T, n=2,440)
    c2_idx = np.where(obs["new_cluster"].to_numpy() == "LUO_V1_C2")[0]
    assert len(c2_idx) == 2440

    stem_vals = obs["prog_Luo_Stemness"].to_numpy()[c2_idx]
    top10_mask = stem_vals >= np.quantile(stem_vals, 0.90)
    root1_idx = find_medoid_index(x_harm, c2_idx[top10_mask])

    root2_idx = find_medoid_index(x_harm, c2_idx)

    cd45ra_c2 = adt["CD45RA"].to_numpy()[c2_idx]
    cd69_c2 = adt["CD69.1"].to_numpy()[c2_idx]
    pole_mask = (cd45ra_c2 >= np.quantile(cd45ra_c2, 0.75)) & (cd69_c2 <= np.quantile(cd69_c2, 0.25))
    if pole_mask.sum() < 10:
        pole_mask = (cd45ra_c2 >= np.median(cd45ra_c2)) & (cd69_c2 <= np.median(cd69_c2))
    root3_idx = find_medoid_index(x_harm, c2_idx[pole_mask])

    roots = {
        "root1": ("C2_Top10pct_Stemness_Medoid", root1_idx),
        "root2": ("C2_Overall_Harmony30_Medoid", root2_idx),
        "root3": ("C2_CD45RAhi_CD69lo_Pole_Medoid", root3_idx),
    }

    root_rows = []
    for rkey, (rdesc, ridx) in roots.items():
        root_rows.append({
            "root_id": rkey,
            "description": rdesc,
            "cell_index": int(ridx),
            "barcode": obs.index[ridx],
            "sample_batch": str(obs["sample_batch"].iloc[ridx]),
            "cluster": str(obs["new_cluster"].iloc[ridx]),
            "LUOUMAP_1": float(x_umap[ridx, 0]),
            "LUOUMAP_2": float(x_umap[ridx, 1]),
            "prog_Luo_Stemness": float(obs["prog_Luo_Stemness"].iloc[ridx]),
            "RNA_TCF7": float(rna["TCF7"].iloc[ridx]),
            "RNA_CD69": float(rna["CD69"].iloc[ridx]),
            "ADT_CD45RA": float(adt["CD45RA"].iloc[ridx]),
            "ADT_CD69_1": float(adt["CD69.1"].iloc[ridx]),
        })
    pd.DataFrame(root_rows).to_csv(wdir / "B2_root_cells_metadata.csv", index=False)

    rna_mat = rna.drop(columns=["barcode"]).to_numpy(dtype=np.float32)
    rna_genes = [c for c in rna.columns if c != "barcode"]

    dpt_results = pd.DataFrame({
        "barcode": obs.index.to_numpy(),
        "sample_batch": obs["sample_batch"].astype(str).to_numpy(),
        "new_cluster": obs["new_cluster"].astype(str).to_numpy(),
        "luo_broad_state": obs["luo_broad_state"].astype(str).to_numpy(),
        "LUOUMAP_1": x_umap[:, 0],
        "LUOUMAP_2": x_umap[:, 1],
    })

    for k in (15, 30):
        adata = ad.AnnData(X=rna_mat.copy(), obs=obs.copy(), var=pd.DataFrame(index=rna_genes))
        adata.obsm["X_harmony"] = x_harm.copy()
        adata.obsm["X_umap"] = x_umap.copy()
        sc.pp.neighbors(adata, n_neighbors=k, use_rep="X_harmony", random_state=SEED)
        sc.tl.diffmap(adata, n_comps=15)

        if k == 15:
            dc = adata.obsm["X_diffmap"]
            dpt_results["DC1"] = dc[:, 1] if dc.shape[1] > 1 else dc[:, 0]
            dpt_results["DC2"] = dc[:, 2] if dc.shape[1] > 2 else dc[:, 1]
            dpt_results["DC3"] = dc[:, 3] if dc.shape[1] > 3 else dc[:, 2]

        # PAGA on 5 broad states
        sc.tl.paga(adata, groups="luo_broad_state")
        conn5 = adata.uns["paga"]["connectivities"].toarray()
        paga5_rows = []
        for i, s1 in enumerate(broad_order):
            m1 = adata.obs["luo_broad_state"].to_numpy() == s1
            for j, s2 in enumerate(broad_order):
                if j <= i:
                    continue
                paga5_rows.append({
                    "k": k, "source": s1, "target": s2,
                    "connectivity": float(conn5[i, j]),
                    "source_cells": int(m1.sum()),
                    "target_cells": int((adata.obs["luo_broad_state"].to_numpy() == s2).sum())
                })
        pd.DataFrame(paga5_rows).to_csv(wdir / f"B1_PAGA_5states_edges_k{k}.csv", index=False)

        # PAGA on 11 clusters
        sc.tl.paga(adata, groups="new_cluster")
        conn11 = adata.uns["paga"]["connectivities"].toarray()
        paga11_rows = []
        for i, c1 in enumerate(clus_order):
            m1 = adata.obs["new_cluster"].to_numpy() == c1
            for j, c2 in enumerate(clus_order):
                if j <= i:
                    continue
                paga11_rows.append({
                    "k": k, "source": c1, "target": c2,
                    "connectivity": float(conn11[i, j]),
                    "source_cells": int(m1.sum()),
                    "target_cells": int((adata.obs["new_cluster"].to_numpy() == c2).sum())
                })
        pd.DataFrame(paga11_rows).to_csv(wdir / f"B1_PAGA_11clusters_edges_k{k}.csv", index=False)

        # DPT across 3 roots
        for rkey, (_, ridx) in roots.items():
            adata.uns["iroot"] = int(ridx)
            sc.tl.dpt(adata, n_dcs=10)
            col_nm = f"dpt_k{k}_{rkey}"
            dpt_results[col_nm] = adata.obs["dpt_pseudotime"].to_numpy(dtype=np.float64)

    dpt_cols = [f"dpt_k{k}_root{r}" for k in (15, 30) for r in (1, 2, 3)]
    for dc in dpt_cols:
        assert np.isfinite(dpt_results[dc].to_numpy()).all(), f"Non-finite DPT in {dc}"
    dpt_results.to_csv(wdir / "B2_cell_DPT_all6_combinations.csv.gz", index=False, compression="gzip")

    # 6x6 Spearman concordance matrix across all 16,657 cells
    conc_rows = []
    for c1 in dpt_cols:
        for c2 in dpt_cols:
            rho, pval = stats.spearmanr(dpt_results[c1].to_numpy(), dpt_results[c2].to_numpy())
            conc_rows.append({"combo_1": c1, "combo_2": c2, "spearman_rho": float(rho), "p_value": float(pval), "cells": len(dpt_results)})
    pd.DataFrame(conc_rows).to_csv(wdir / "B2_six_combination_spearman_concordance.csv", index=False)

    # State & cluster DPT summary
    sum_rows = []
    for gtype, gcol, order_list in [("broad_state", "luo_broad_state", broad_order), ("cluster_11", "new_cluster", clus_order)]:
        for lv in order_list:
            sub = dpt_results[dpt_results[gcol] == lv]
            row = {"group_type": gtype, "group": lv, "cells": len(sub)}
            for dc in dpt_cols:
                v = sub[dc].to_numpy()
                row[f"{dc}_median"] = float(np.median(v))
                row[f"{dc}_q25"] = float(np.quantile(v, 0.25))
                row[f"{dc}_q75"] = float(np.quantile(v, 0.75))
                row[f"{dc}_mean"] = float(np.mean(v))
            sum_rows.append(row)
    pd.DataFrame(sum_rows).to_csv(wdir / "B3_state_and_cluster_DPT_summary.csv", index=False)

    # Donor x State median DPT ordering & paired donor verification
    donor_dpt = dpt_results.groupby(["sample_batch", "luo_broad_state"], as_index=False).agg(
        cells=("barcode", "size"),
        dpt_primary_median=("dpt_k15_root1", "median"),
        dpt_primary_mean=("dpt_k15_root1", "mean"),
        dpt_k30_root2_median=("dpt_k30_root2", "median")
    )
    donor_dpt.to_csv(wdir / "B3_donor_by_state_DPT_ordering.csv", index=False)

    piv = donor_dpt[donor_dpt["cells"] >= 5].pivot(index="sample_batch", columns="luo_broad_state", values="dpt_primary_median")
    both_t_g = piv.dropna(subset=["TCF7hi CD8+ T", "GZMK+ TCF7lo CD8+ T"])
    both_g_p = piv.dropna(subset=["GZMK+ TCF7lo CD8+ T", "PRF1+GZMB+ TCF7lo CD8+ T"])
    w_tg = stats.wilcoxon((both_t_g["GZMK+ TCF7lo CD8+ T"] - both_t_g["TCF7hi CD8+ T"]).to_numpy())
    w_gp = stats.wilcoxon((both_g_p["PRF1+GZMB+ TCF7lo CD8+ T"] - both_g_p["GZMK+ TCF7lo CD8+ T"]).to_numpy())

    # 25 equal-count bins along primary DPT on the main non-cycling/non-ISG differentiation continuum (16,197 cells)
    merged_full = pd.concat([
        dpt_results[["barcode", "luo_broad_state", "new_cluster", "dpt_k15_root1"]],
        obs.reset_index(drop=True)[[c for c in obs.columns if c.startswith("prog_")]],
        rna.drop(columns=["barcode"]).add_prefix("RNA_"),
        adt.drop(columns=["barcode"]).add_prefix("ADT_")
    ], axis=1)

    main_axis_states = ["TCF7hi CD8+ T", "GZMK+ TCF7lo CD8+ T", "PRF1+GZMB+ TCF7lo CD8+ T"]
    main_sub = merged_full[merged_full["luo_broad_state"].isin(main_axis_states)].copy()
    main_sub["dpt_bin"] = pd.qcut(main_sub["dpt_k15_root1"], q=25, labels=False, duplicates="drop") + 1

    feat_cols = [c for c in main_sub.columns if c.startswith(("prog_", "RNA_", "ADT_"))]
    bin_rows = []
    for b in sorted(main_sub["dpt_bin"].unique()):
        sb = main_sub[main_sub["dpt_bin"] == b]
        r = {
            "bin": int(b),
            "cells": len(sb),
            "dpt_min": float(sb["dpt_k15_root1"].min()),
            "dpt_median": float(sb["dpt_k15_root1"].median()),
            "dpt_max": float(sb["dpt_k15_root1"].max()),
            "pct_TCF7hi": float((sb["luo_broad_state"] == "TCF7hi CD8+ T").mean() * 100),
            "pct_GZMK_TCF7lo": float((sb["luo_broad_state"] == "GZMK+ TCF7lo CD8+ T").mean() * 100),
            "pct_PRF1_GZMB_TCF7lo": float((sb["luo_broad_state"] == "PRF1+GZMB+ TCF7lo CD8+ T").mean() * 100),
        }
        for fc in feat_cols:
            r[fc] = float(sb[fc].mean())
        bin_rows.append(r)
    bin_df = pd.DataFrame(bin_rows)
    bin_df.to_csv(wdir / "B4_trajectory_25bins_multimodal_curves.csv", index=False)

    conc_df = pd.DataFrame(conc_rows)
    min_offdiag_rho = float(conc_df.loc[conc_df["combo_1"] != conc_df["combo_2"], "spearman_rho"].min())
    dump(wdir / "py_compute_done.json", {
        "status": "PY_COMPUTE_COMPLETE",
        "cells": len(dpt_results),
        "main_axis_cells": len(main_sub),
        "combinations": 6,
        "min_offdiagonal_spearman_rho": min_offdiag_rho,
        "donor_ordering_TCF7hi_lt_GZMK": {
            "n_donors": len(both_t_g),
            "concordant_donors": int((both_t_g["TCF7hi CD8+ T"] < both_t_g["GZMK+ TCF7lo CD8+ T"]).sum()),
            "wilcoxon_p": float(w_tg.pvalue)
        },
        "donor_ordering_GZMK_lt_PRF1": {
            "n_donors": len(both_g_p),
            "concordant_donors": int((both_g_p["GZMK+ TCF7lo CD8+ T"] < both_g_p["PRF1+GZMB+ TCF7lo CD8+ T"]).sum()),
            "wilcoxon_p": float(w_gp.pvalue)
        }
    })

if __name__ == "__main__":
    main()
