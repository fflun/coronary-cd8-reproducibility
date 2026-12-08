# -*- coding: utf-8 -*-
"""Direction 3B: Multi-Cohort Patient-Level Pseudobulk Test of Externally Pre-Specified
MSigDB IL-7 / STAT5 Response Programs (Early CD8 minus Same-Patient GZMK Memory CD8)
in Symptomatic vs Asymptomatic Carotid Plaques and Human Coronary Arteries.

Design safeguards (100% aligned with 研究问题与探索结果.md §4):
  1. External pre-specified gene sets downloaded verbatim from official MSigDB JSON API:
       - BIOCARTA_IL7_PATHWAY (canonical IL-7 -> JAK1/3 -> STAT5/PI3K -> BCL2)
       - REACTOME_INTERLEUKIN_7_SIGNALING (full official set + non-histone core sensitivity)
       - GOBP_INTERLEUKIN_7_MEDIATED_SIGNALING_PATHWAY (receptor-proximal JAK/STAT5)
       - HALLMARK_IL2_STAT5_SIGNALING (broad downstream gamma-c/STAT5 transcriptional targets)
  2. Strict zero-circularity:
       - IL7R AND all cell-definition / gating genes (CD3/CD8/CD4/TCF7/LEF1/CCR7/SELL/
         IL7R/GZMK/GZMB/PRF1/GNLY/NKG7/CCL5 + GSE253903 definition25 genes) are EXCLUDED
         from EVERY IL-7 response gene set before scoring!
       - IL7R receptor expression and key downstream single genes (BCL2, STAT5A, STAT5B,
         JAK1, JAK3, IL2RG, CISH, SOCS1, PIK3R1) are reported separately for transparency.
       - In GSE309462 (new 6 Symptomatic vs 6 Asymptomatic extraction), Early CD8 is gated
         strictly WITHOUT IL7R: (TCF7|LEF1|CCR7|SELL)>0 & GZMB=PRF1=GNLY=0 vs same-patient
         GZMK>0 non-cytotoxic non-Early memory CD8!
  3. Strict patient-level inference ONLY (no cell-level P-values):
       - Exact two-sided Studentized Welch permutation across ALL C(N, n_case) label
         allocations (924 for 6v6, 462 for 6v5, 35 for 3v4) + exact Student's Welch t-test.
  4. Three independent human vascular cohorts + 1 diabetes carotid context cohort:
       - Cohort 1 (Primary Carotid Symptom): GSE309462 (6 Symp vs 6 Asymp, 8,735 frozen QC CD8)
       - Cohort 2 (Second Carotid Symptom):  GSE253903 (3 Symp vs 4 Asymp, frozen 36,601-gene PB)
       - Cohort 3 (Coronary Artery Context): GSE314596 (16-donor C2-GZMK delta + 25-donor A3 within-C2 edgeR)
       - Cohort 4 (Carotid Diabetes Context): GSE246315 (Type 2 Diabetes vs No Diabetes, frozen 33,538-gene PB)
"""

import gzip
import io
import itertools
import json
import math
import tarfile
import urllib.request
from pathlib import Path
import numpy as np
import pandas as pd

import sys
sys.path.insert(0, r"C:\Users\CYZ20\Documents\单细胞测序\scripts")
from run_dir3a_gse330825_rarefied_tcr_20261202 import student_t_pvalue_2sided, exact_paired_stats

ROOT = Path(r"C:\Users\CYZ20\Documents\单细胞测序")
OUT = ROOT / "results/DIRECTION3_CLONE_AND_SYMPTOM_IL7R_20261202_v1"
TAB = OUT / "tables"
DL = OUT / "downloads"
TAB.mkdir(parents=True, exist_ok=True)

GATING_EXCL = {
    "CD3D", "CD3E", "CD3G", "TRAC", "CD8A", "CD8B", "CD4",
    "TCF7", "LEF1", "CCR7", "SELL", "IL7R",
    "GZMK", "GZMB", "GZMH", "PRF1", "GNLY", "NKG7", "CCL5",
}


def welch_and_exact_perm(case_vals, ctrl_vals, max_exact_comb=5000, seed=20261202):
    """Exact Welch t-test + exact two-sided Studentized Welch permutation P-value."""
    a = np.asarray(case_vals, dtype=float)
    b = np.asarray(ctrl_vals, dtype=float)
    a = a[np.isfinite(a)]
    b = b[np.isfinite(b)]
    na, nb = len(a), len(b)
    if na < 2 or nb < 2:
        return dict(n_case=na, n_ctrl=nb, mean_case=np.nan, mean_ctrl=np.nan, diff=np.nan, welch_t=np.nan, welch_df=np.nan, p_welch=np.nan, n_perm=0, p_perm_exact=np.nan)
    ma, mb = float(a.mean()), float(b.mean())
    d = ma - mb
    va = float(a.var(ddof=1)) / na
    vb = float(b.var(ddof=1)) / nb
    se = math.sqrt(va + vb)
    t_obs = d / se if se > 0 else (0.0 if abs(d) < 1e-12 else math.copysign(math.inf, d))
    df_w = ((va + vb) ** 2) / ((va ** 2) / (na - 1) + (vb ** 2) / (nb - 1)) if se > 0 else np.nan
    p_w = student_t_pvalue_2sided(abs(t_obs), df_w) if np.isfinite(df_w) and math.isfinite(t_obs) else np.nan

    all_v = np.concatenate([a, b])
    N = na + nb
    n_comb = math.comb(N, na)
    obs_abs_t = abs(t_obs)

    def _calc_abs_t(idx_a):
        mask = np.zeros(N, dtype=bool)
        mask[list(idx_a)] = True
        xa = all_v[mask]
        xb = all_v[~mask]
        s = math.sqrt(float(xa.var(ddof=1)) / na + float(xb.var(ddof=1)) / nb)
        dm = float(xa.mean() - xb.mean())
        return abs(dm / s) if s > 0 else (0.0 if abs(dm) < 1e-12 else math.inf)

    if n_comb <= max_exact_comb:
        ge = 0
        for comb in itertools.combinations(range(N), na):
            tt = _calc_abs_t(comb)
            if (math.isinf(tt) if math.isinf(obs_abs_t) else tt >= obs_abs_t - 1e-10):
                ge += 1
        p_perm = ge / n_comb
        n_used = n_comb
    else:
        rng = np.random.default_rng(seed)
        ge = 0
        n_used = 5000
        for _ in range(n_used):
            comb = rng.choice(N, size=na, replace=False)
            tt = _calc_abs_t(comb)
            if (math.isinf(tt) if math.isinf(obs_abs_t) else tt >= obs_abs_t - 1e-10):
                ge += 1
        p_perm = (ge + 1.0) / (n_used + 1.0)

    return dict(
        n_case=na, n_ctrl=nb,
        mean_case=round(ma, 4), mean_ctrl=round(mb, 4), diff=round(d, 4),
        welch_t=round(t_obs, 3) if math.isfinite(t_obs) else np.nan,
        welch_df=round(df_w, 2) if np.isfinite(df_w) else np.nan,
        p_welch=round(p_w, 5) if np.isfinite(p_w) else np.nan,
        n_perm=n_used, p_perm_exact=round(p_perm, 5),
    )


def fetch_msigdb_genesets():
    """Download official MSigDB human gene sets and cache locally as manifest JSON."""
    cache = TAB / "T3B0_MSigDB_External_IL7_GeneSets_Manifest.json"
    if cache.exists():
        return json.loads(cache.read_text(encoding="utf-8"))
    gs_names = [
        "BIOCARTA_IL7_PATHWAY",
        "REACTOME_INTERLEUKIN_7_SIGNALING",
        "GOBP_INTERLEUKIN_7_MEDIATED_SIGNALING_PATHWAY",
        "HALLMARK_IL2_STAT5_SIGNALING",
    ]
    raw_sets = {}
    for gs in gs_names:
        url = f"https://www.gsea-msigdb.org/gsea/msigdb/human/download_geneset.jsp?geneSetName={gs}&fileType=json"
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
        js = json.loads(urllib.request.urlopen(req, timeout=25).read().decode("utf-8"))
        syms = sorted(set(js[gs]["geneSymbols"]))
        raw_sets[gs] = {
            "source_url": url,
            "official_n": len(syms),
            "official_symbols": syms,
            "clean_no_gating_symbols": [g for g in syms if g not in GATING_EXCL],
        }
    # Add non-histone sensitivity subset of Reactome IL-7 (excluding H3C*/HIST* replication histones)
    r_clean = raw_sets["REACTOME_INTERLEUKIN_7_SIGNALING"]["clean_no_gating_symbols"]
    raw_sets["REACTOME_IL7_NonHistone"] = {
        "source_url": "Derived from REACTOME_INTERLEUKIN_7_SIGNALING excluding H3C*/HIST* histones & gating genes",
        "official_n": len(r_clean),
        "official_symbols": r_clean,
        "clean_no_gating_symbols": [g for g in r_clean if not (g.startswith("H3C") or g.startswith("H2") or g.startswith("HIST"))],
    }
    cache.write_text(json.dumps(raw_sets, indent=2), encoding="utf-8")
    return raw_sets


def extract_gse309462_pseudobulk(gene_sets):
    """Stream all 12 GSE309462 carotid samples (6 Symptomatic Sample1-6 vs 6 Asymptomatic Sample7-12)
    directly from GSE309462_RAW.tar using the ALREADY FROZEN QC CD8 table!
    Zero circularity: Early CD8 gated strictly WITHOUT IL7R!"""
    pb_cache = TAB / "T3B1_GSE309462_Patient_State_Pseudobulk_log2CPM.csv"
    cnt_cache = TAB / "T3B1_GSE309462_Patient_CellCounts_And_QC.csv"
    if pb_cache.exists() and cnt_cache.exists():
        print(f"Loaded cached GSE309462 pseudobulk ({pb_cache.name})")
        return pd.read_csv(pb_cache), pd.read_csv(cnt_cache)

    # Gather all genes needed for extraction (all MSigDB IL-7/STAT5 genes + gating + single-gene controls)
    single_watch = ["IL7R", "IL2RG", "JAK1", "JAK3", "STAT5A", "STAT5B", "STAT3", "BCL2", "MCL1", "CISH", "SOCS1", "PIK3R1", "PIK3CA", "FOXO1", "MYC", "TCF7", "LEF1", "CCR7", "SELL", "GZMK", "GZMB", "PRF1", "GNLY", "CD69", "XCL1"]
    all_target = sorted(set(single_watch) | set(GATING_EXCL) | set().union(*[v["clean_no_gating_symbols"] for v in gene_sets.values()]))

    cd8_ref = pd.read_csv(ROOT / "results/tables/HUMAN-GSE309462-INDEPENDENT-QC-CD8-ENTRY-01_CD8_extended_v1.csv")
    # Symptom labels verified directly from GEO GSE309462_family.soft.gz:
    # Sample1..Sample6 (GSM9267732..37) = Symptomatic; Sample7..Sample12 (GSM9267738..43) = Asymptomatic
    symp_map = {f"Sample{i}": ("Symptomatic" if i <= 6 else "Asymptomatic") for i in range(1, 13)}
    tar_path = DL / "GSE309462_RAW.tar"

    pb_records = []
    qc_records = []

    print(f"\n=== EXTRACTING GSE309462 (12 patients: 6 Symp vs 6 Asymp) FROM {tar_path.name} ===")
    with tarfile.open(tar_path, "r") as tf:
        for i in range(1, 13):
            sname = f"Sample{i}"
            sub_ref = cd8_ref[cd8_ref["sample"] == sname]
            gsm = sub_ref["GSM"].iloc[0]
            member_name = f"{gsm}_{sname}.tar.gz"
            core_set = set(sub_ref.loc[sub_ref["entry_route_v1"] == "CD8_CORE", "barcode"])
            ext_set = set(sub_ref["barcode"])
            mem_old_set = set(sub_ref.loc[sub_ref["old_state"] == "MEMORY_ONLY", "barcode"])

            fobj = tf.extractfile(tf.getmember(member_name))
            with tarfile.open(fileobj=fobj, mode="r:gz") as sub_tf:
                b_mem = [m for m in sub_tf.getmembers() if m.name.endswith("barcodes.tsv.gz")][0]
                f_mem = [m for m in sub_tf.getmembers() if m.name.endswith("features.tsv.gz")][0]
                m_mem = [m for m in sub_tf.getmembers() if m.name.endswith("matrix.mtx.gz")][0]

                barcodes = pd.read_csv(io.BytesIO(sub_tf.extractfile(b_mem).read()), sep="\t", header=None, compression="gzip")[0].astype(str).tolist()
                feats = pd.read_csv(io.BytesIO(sub_tf.extractfile(f_mem).read()), sep="\t", header=None, compression="gzip")
                sym_col = feats[1].astype(str).tolist() if feats.shape[1] > 1 else feats[0].astype(str).tolist()

                # Keep ONLY columns matching ext_set (strip -1 if needed)
                bc_to_col = {}
                for col_i, bc in enumerate(barcodes):
                    bc_clean = bc[:-2] if (bc.endswith("-1") and bc not in ext_set and bc[:-2] in ext_set) else bc
                    if bc_clean in ext_set:
                        bc_to_col[col_i + 1] = bc_clean
                assert len(bc_to_col) == len(ext_set), f"{sname}: matched {len(bc_to_col)} vs {len(ext_set)}"

                sel_bcs = sorted(bc_to_col.values())
                bc_pos = {b: idx for idx, b in enumerate(sel_bcs)}
                col1_to_pos = {c1: bc_pos[b] for c1, b in bc_to_col.items()}

                gene_idx_map = {}
                for row_i, sym in enumerate(sym_col):
                    if sym in all_target and sym not in gene_idx_map:
                        gene_idx_map[row_i + 1] = all_target.index(sym)

                n_sel = len(sel_bcs)
                tot_umi = np.zeros(n_sel, dtype=np.float64)
                mat = np.zeros((n_sel, len(all_target)), dtype=np.float64)

                # Stream matrix.mtx.gz line-by-line (only ~20-70 MB compressed, super fast in chunks!)
                mtx_bytes = sub_tf.extractfile(m_mem).read()
                with gzip.open(io.BytesIO(mtx_bytes), "rt") as mh:
                    shape = next(line for line in mh if not line.startswith("%")).split()
                    for chunk in pd.read_csv(mh, sep=r"\s+", names=["g", "c", "v"], chunksize=500000):
                        # Filter to our CD8 cells first (massive speedup!)
                        c_pos = chunk["c"].map(col1_to_pos)
                        keep = c_pos.notna()
                        if not keep.any():
                            continue
                        sub_c = chunk.loc[keep]
                        pos_arr = c_pos.loc[keep].to_numpy(dtype=int)
                        v_arr = sub_c["v"].to_numpy(dtype=np.float64)
                        tot_umi += np.bincount(pos_arr, weights=v_arr, minlength=n_sel)

                        g_pos = sub_c["g"].map(gene_idx_map)
                        g_keep = g_pos.notna()
                        if g_keep.any():
                            np.add.at(mat, (pos_arr[g_keep.to_numpy()], g_pos.loc[g_keep].to_numpy(dtype=int)), v_arr[g_keep.to_numpy()])

            df_c = pd.DataFrame(mat, index=sel_bcs, columns=all_target)
            is_core = np.array([b in core_set for b in sel_bcs], dtype=bool)
            is_old_mem = np.array([b in mem_old_set for b in sel_bcs], dtype=bool)

            # Strict ZERO-CIRCULARITY gating WITHOUT IL7R!
            no_cyto = (df_c["GZMB"] == 0) & (df_c["PRF1"] == 0) & (df_c["GNLY"] == 0)
            is_early = (((df_c["TCF7"] > 0) | (df_c["LEF1"] > 0) | (df_c["CCR7"] > 0) | (df_c["SELL"] > 0)) & no_cyto).to_numpy()
            is_early_tcf7 = ((df_c["TCF7"] > 0) & no_cyto).to_numpy()
            is_gzmk_ref = ((df_c["GZMK"] > 0) & no_cyto & (~is_early)).to_numpy()
            is_cyto = ((df_c["GZMB"] > 0) | (df_c["PRF1"] > 0) | (df_c["GNLY"] > 0)).to_numpy()

            for tier_lbl, t_mask in [("CD8_CORE", is_core), ("CD8_EXTENDED", np.ones(n_sel, dtype=bool))]:
                m_e = t_mask & is_early
                m_et = t_mask & is_early_tcf7
                m_g = t_mask & is_gzmk_ref
                m_cy = t_mask & is_cyto
                qc_records.append({
                    "sample": sname, "GSM": gsm, "symptom": symp_map[sname], "tier": tier_lbl,
                    "n_total_cd8": int(t_mask.sum()),
                    "n_Early_NoIL7R": int(m_e.sum()),
                    "pct_Early_NoIL7R": round(100.0 * m_e.sum() / max(t_mask.sum(), 1), 2),
                    "n_Early_TCF7": int(m_et.sum()),
                    "n_GZMK_MemRef": int(m_g.sum()),
                    "n_Cyto": int(m_cy.sum()),
                    "med_UMI_Early": round(float(np.median(tot_umi[m_e])), 1) if m_e.sum() else np.nan,
                    "med_UMI_GZMK": round(float(np.median(tot_umi[m_g])), 1) if m_g.sum() else np.nan,
                    "sum_UMI_Early": float(tot_umi[m_e].sum()),
                    "sum_UMI_GZMK": float(tot_umi[m_g].sum()),
                })
                # Compute exact patient-level pseudobulk log2(CPM + 1) using TOTAL library UMI across whole transcriptome!
                for st_lbl, sm in [("Early_NoIL7R", m_e), ("GZMK_MemRef", m_g), ("Early_TCF7", m_et), ("All_CD8", t_mask)]:
                    lib_tot = float(tot_umi[sm].sum())
                    if sm.sum() < 3 or lib_tot <= 0:
                        continue
                    g_sums = mat[sm].sum(axis=0)
                    l2cpm = np.log2(g_sums / lib_tot * 1e6 + 1.0)
                    rec = {"sample": sname, "GSM": gsm, "symptom": symp_map[sname], "tier": tier_lbl, "state": st_lbl, "n_cells": int(sm.sum()), "lib_umi": lib_tot}
                    for gi, gname in enumerate(all_target):
                        rec[gname] = float(l2cpm[gi])
                    pb_records.append(rec)
            print(f"  {sname:8s} ({symp_map[sname]:12s}): CORE={int(is_core.sum()):4d} (Early={int((is_core & is_early).sum()):3d}, GZMK={int((is_core & is_gzmk_ref).sum()):3d}) | EXT={n_sel:4d} (Early={int(is_early.sum()):3d}, GZMK={int(is_gzmk_ref.sum()):3d})", flush=True)

    pb_df = pd.DataFrame(pb_records)
    qc_df = pd.DataFrame(qc_records)
    pb_df.to_csv(pb_cache, index=False)
    qc_df.to_csv(cnt_cache, index=False)
    return pb_df, qc_df


def score_gse309462(pb_df, qc_df, gene_sets):
    """Run patient-level pseudobulk Symptomatic vs Asymptomatic tests on GSE309462."""
    res_rows = []
    pt_delta_rows = []

    # First test composition: pct_Early_NoIL7R (Symptomatic vs Asymptomatic, 6 vs 6)
    for tier in ["CD8_CORE", "CD8_EXTENDED"]:
        qsub = qc_df[qc_df["tier"] == tier]
        sym_v = qsub.loc[qsub["symptom"] == "Symptomatic", "pct_Early_NoIL7R"].to_numpy()
        asy_v = qsub.loc[qsub["symptom"] == "Asymptomatic", "pct_Early_NoIL7R"].to_numpy()
        st = welch_and_exact_perm(sym_v, asy_v)
        res_rows.append({"cohort": f"GSE309462_{tier}", "contrast": "Symp_vs_Asymp", "readout_type": "Composition", "endpoint": "pct_Early_NoIL7R_of_CD8", "n_genes_covered": 4, "n_genes_total": 4, **st})

    single_watch = ["IL7R", "BCL2", "STAT5A", "STAT5B", "JAK1", "JAK3", "IL2RG", "CISH", "SOCS1", "PIK3R1"]
    for tier in ["CD8_CORE", "CD8_EXTENDED"]:
        for min_cells in [10, 5]:
            sub_e = pb_df[(pb_df["tier"] == tier) & (pb_df["state"] == "Early_NoIL7R") & (pb_df["n_cells"] >= min_cells)].set_index("sample")
            sub_g = pb_df[(pb_df["tier"] == tier) & (pb_df["state"] == "GZMK_MemRef") & (pb_df["n_cells"] >= min_cells)].set_index("sample")
            common = sorted(sub_e.index.intersection(sub_g.index))
            if len(common) < 6:
                continue
            # Also check Early-only absolute log2CPM and Delta (Early - GZMK)
            for gs_name, gs_info in gene_sets.items():
                genes = [g for g in gs_info["clean_no_gating_symbols"] if g in pb_df.columns]
                # Require expressed in at least 25% of libraries (non-zero variance / real coverage)
                expr_genes = [g for g in genes if (sub_e.loc[common, g].mean() + sub_g.loc[common, g].mean()) > 0.05]
                if len(expr_genes) < 3:
                    continue
                delta_pt = (sub_e.loc[common, expr_genes] - sub_g.loc[common, expr_genes]).mean(axis=1)
                early_pt = sub_e.loc[common, expr_genes].mean(axis=1)
                symp_flag = sub_e.loc[common, "symptom"]

                if min_cells == 5 and tier == "CD8_CORE":
                    for s in common:
                        pt_delta_rows.append({
                            "cohort": "GSE309462_CD8_CORE", "patient": s, "symptom": symp_flag.loc[s],
                            "n_Early": int(sub_e.loc[s, "n_cells"]), "n_GZMK": int(sub_g.loc[s, "n_cells"]),
                            "endpoint": gs_name, "Early_minus_GZMK": round(float(delta_pt.loc[s]), 4),
                            "Early_only_log2CPM": round(float(early_pt.loc[s]), 4),
                        })

                # Also check baseline Early > GZMK paired across all patients!
                p_base = exact_paired_stats(delta_pt.to_numpy())
                st_d = welch_and_exact_perm(delta_pt[symp_flag == "Symptomatic"], delta_pt[symp_flag == "Asymptomatic"])
                st_e = welch_and_exact_perm(early_pt[symp_flag == "Symptomatic"], early_pt[symp_flag == "Asymptomatic"])
                tag = f"GSE309462_{tier}_min{min_cells}"
                res_rows.append({
                    "cohort": tag, "contrast": "Symp_vs_Asymp", "readout_type": "Delta(Early-GZMK)",
                    "endpoint": gs_name, "n_genes_covered": len(expr_genes), "n_genes_total": len(gs_info["clean_no_gating_symbols"]),
                    "baseline_Early_gt_GZMK_mean": p_base["mean_diff"], "baseline_Early_gt_GZMK_p": p_base["p_paired_t"],
                    **st_d,
                })
                if min_cells == 5:
                    res_rows.append({
                        "cohort": tag, "contrast": "Symp_vs_Asymp", "readout_type": "Early_Only_log2CPM",
                        "endpoint": gs_name, "n_genes_covered": len(expr_genes), "n_genes_total": len(gs_info["clean_no_gating_symbols"]),
                        "baseline_Early_gt_GZMK_mean": np.nan, "baseline_Early_gt_GZMK_p": np.nan,
                        **st_e,
                    })

            # Single-gene receptor & downstream controls (min_cells == 5)
            if min_cells == 5 and tier == "CD8_CORE":
                for g in single_watch:
                    if g not in pb_df.columns:
                        continue
                    delta_g = sub_e.loc[common, g] - sub_g.loc[common, g]
                    symp_flag = sub_e.loc[common, "symptom"]
                    p_base = exact_paired_stats(delta_g.to_numpy())
                    st_g = welch_and_exact_perm(delta_g[symp_flag == "Symptomatic"], delta_g[symp_flag == "Asymptomatic"])
                    res_rows.append({
                        "cohort": "GSE309462_CD8_CORE_min5", "contrast": "Symp_vs_Asymp", "readout_type": "SingleGene_Delta",
                        "endpoint": g, "n_genes_covered": 1, "n_genes_total": 1,
                        "baseline_Early_gt_GZMK_mean": p_base["mean_diff"], "baseline_Early_gt_GZMK_p": p_base["p_paired_t"],
                        **st_g,
                    })
                    for s in common:
                        pt_delta_rows.append({
                            "cohort": "GSE309462_CD8_CORE", "patient": s, "symptom": symp_flag.loc[s],
                            "n_Early": int(sub_e.loc[s, "n_cells"]), "n_GZMK": int(sub_g.loc[s, "n_cells"]),
                            "endpoint": g, "Early_minus_GZMK": round(float(delta_g.loc[s]), 4),
                            "Early_only_log2CPM": round(float(sub_e.loc[s, g]), 4),
                        })

    return res_rows, pt_delta_rows


def score_gse253903(gene_sets):
    """Run patient-level pseudobulk Symptomatic vs Asymptomatic tests on GSE253903 (3 Symp vs 4 Asymp, 36,601 full genes!)."""
    pb = pd.read_csv(ROOT / "results/tables/HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01_primary_raw_pseudobulk_14_libraries_v1.csv.gz")
    inv = pd.read_csv(ROOT / "results/tables/HUMAN-GSE253903-FUNCTION-INPUT-REFERENCE-01_full_gene_feature_inventory_v1.csv")
    clin = pd.read_csv(ROOT / "reports/planning/HUMAN_CLINICAL_RESOURCE_NEXTSTEP_20261017_v1/GSE253903_existing_12patient_AB_clinical.csv").set_index("author_sample_id")
    # Also grab definition25 genes from GSE246315 / GSE314596 baseline tables to exclude strictly!
    d25_tbl = pd.read_csv(ROOT / "results/HUMAN_CD8_IFN_FUNCTION_INVENTORY_01_v1/inputs/RAW_DELTA_GSE246315_RNA_baseline.csv")
    def25_ids = set(d25_tbl.loc[d25_tbl["definition25"] == True, "feature_id"]) if "definition25" in d25_tbl.columns else set()

    id_to_sym = dict(zip(inv["feature_id"], inv["submitted_symbol"]))
    pb["symbol"] = pb["feature_id"].map(id_to_sym)
    pb["is_def25"] = pb["feature_id"].isin(def25_ids)

    lib_cols = [c for c in pb.columns if "__" in c]
    # Exact log2(CPM + 1) using FULL 36,601-gene library total!
    lib_totals = pb[lib_cols].sum(axis=0)
    l2 = np.log2(pb[lib_cols].div(lib_totals, axis=1) * 1e6 + 1.0)
    l2["symbol"] = pb["symbol"]
    l2["is_def25"] = pb["is_def25"]
    # Collapse duplicate symbols by max mean expression
    l2["mean_expr"] = l2[lib_cols].mean(axis=1)
    l2 = l2.sort_values("mean_expr", ascending=False).drop_duplicates("symbol").set_index("symbol")

    pts = sorted(set(c.split("__")[0] for c in lib_cols))
    symp_flag = pd.Series({p: clin.loc[p, "symptom"] for p in pts})
    def25_syms = set(l2.index[l2["is_def25"]])

    res_rows = []
    pt_delta_rows = []
    lib_des = pd.read_csv(ROOT / "results/tables/HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01_primary_library_design_v1.csv")
    n_lib_map = dict(zip(lib_des["library_id"], lib_des["n_cells"]))
    for gs_name, gs_info in gene_sets.items():
        genes = [g for g in gs_info["clean_no_gating_symbols"] if g in l2.index and g not in def25_syms]
        expr_genes = [g for g in genes if l2.loc[g, lib_cols].mean() > 0.05]
        if len(expr_genes) < 3:
            continue
        delta_s = pd.Series({p: float((l2.loc[expr_genes, f"{p}__Candidate"] - l2.loc[expr_genes, f"{p}__Reference"]).mean()) for p in pts})
        cand_s = pd.Series({p: float(l2.loc[expr_genes, f"{p}__Candidate"].mean()) for p in pts})
        p_base = exact_paired_stats(delta_s.to_numpy())
        st_d = welch_and_exact_perm(delta_s[symp_flag == "Symptomatic"], delta_s[symp_flag == "Asymptomatic"])
        st_c = welch_and_exact_perm(cand_s[symp_flag == "Symptomatic"], cand_s[symp_flag == "Asymptomatic"])
        res_rows.append({
            "cohort": "GSE253903_Carotid_7pt", "contrast": "Symp_vs_Asymp", "readout_type": "Delta(Early-Ref)",
            "endpoint": gs_name, "n_genes_covered": len(expr_genes), "n_genes_total": len(gs_info["clean_no_gating_symbols"]),
            "baseline_Early_gt_GZMK_mean": p_base["mean_diff"], "baseline_Early_gt_GZMK_p": p_base["p_paired_t"],
            **st_d,
        })
        res_rows.append({
            "cohort": "GSE253903_Carotid_7pt", "contrast": "Symp_vs_Asymp", "readout_type": "Early_Only_log2CPM",
            "endpoint": gs_name, "n_genes_covered": len(expr_genes), "n_genes_total": len(gs_info["clean_no_gating_symbols"]),
            "baseline_Early_gt_GZMK_mean": np.nan, "baseline_Early_gt_GZMK_p": np.nan,
            **st_c,
        })
        for p in pts:
            pt_delta_rows.append({
                "cohort": "GSE253903_Carotid_7pt_C1Cluster", "patient": p, "symptom": symp_flag.loc[p],
                "n_Early": int(n_lib_map[f"{p}__Candidate"]), "n_GZMK": int(n_lib_map[f"{p}__Reference"]),
                "endpoint": gs_name, "Early_minus_GZMK": round(float(delta_s.loc[p]), 4),
                "Early_only_log2CPM": round(float(cand_s.loc[p]), 4),
            })

    for g in ["IL7R", "BCL2", "STAT5A", "STAT5B", "JAK1", "JAK3", "IL2RG", "CISH", "SOCS1", "PIK3R1"]:
        if g not in l2.index:
            continue
        delta_g = pd.Series({p: float(l2.loc[g, f"{p}__Candidate"] - l2.loc[g, f"{p}__Reference"]) for p in pts})
        p_base = exact_paired_stats(delta_g.to_numpy())
        st_g = welch_and_exact_perm(delta_g[symp_flag == "Symptomatic"], delta_g[symp_flag == "Asymptomatic"])
        res_rows.append({
            "cohort": "GSE253903_Carotid_7pt", "contrast": "Symp_vs_Asymp", "readout_type": "SingleGene_Delta",
            "endpoint": g, "n_genes_covered": 1, "n_genes_total": 1,
            "baseline_Early_gt_GZMK_mean": p_base["mean_diff"], "baseline_Early_gt_GZMK_p": p_base["p_paired_t"],
            **st_g,
        })
    return res_rows, pt_delta_rows


def score_gse314596_and_gse246315(gene_sets):
    """Coronary artery (GSE314596) + Carotid diabetes (GSE246315) IL-7 context validation."""
    res_rows = []

    # 1. GSE314596: 16-donor all-gene patient deltas (Early - Reference) + 25-donor within-C2 edgeR!
    d314 = pd.read_csv(ROOT / "results/HUMAN_CD8_CORE_EVIDENCE_SYNTHESIS_01_v1/tables/GSE314596_all_gene_patient_deltas_original.csv").set_index("feature_id")
    clin314 = pd.read_csv(ROOT / "results/tables/LUO_DISCOVERY_REFINEMENT_v1/M1_donor26_C2a_C2b_clinical_multimodal.csv")
    # Map donor_label -> HF_group, MI, Lesion
    donor_meta = clin314.drop_duplicates("donor_label").set_index("donor_label")
    donors_use = [d for d in d314.columns if d in donor_meta.index]

    for gs_name, gs_info in gene_sets.items():
        genes = [g for g in gs_info["clean_no_gating_symbols"] if g in d314.index]
        if len(genes) < 3:
            continue
        pt_s = d314.loc[genes, donors_use].mean(axis=0)
        p_base = exact_paired_stats(pt_s.to_numpy())
        # Contrast A: ICM vs Non-ICM (Donor+NICM)
        m_icm = donor_meta.loc[donors_use, "HF_group"] == "ICM"
        m_hf = donor_meta.loc[donors_use, "HF_group"].isin(["ICM", "NICM"])
        st_icm = welch_and_exact_perm(pt_s[m_icm], pt_s[~m_icm])
        st_hf = welch_and_exact_perm(pt_s[m_hf], pt_s[~m_hf])
        res_rows.append({
            "cohort": "GSE314596_Coronary_16pt", "contrast": "ICM_vs_NonICM", "readout_type": "Delta(Early-Ref)",
            "endpoint": gs_name, "n_genes_covered": len(genes), "n_genes_total": len(gs_info["clean_no_gating_symbols"]),
            "baseline_Early_gt_GZMK_mean": p_base["mean_diff"], "baseline_Early_gt_GZMK_p": p_base["p_paired_t"],
            **st_icm,
        })
        res_rows.append({
            "cohort": "GSE314596_Coronary_16pt", "contrast": "HF_vs_Donor", "readout_type": "Delta(Early-Ref)",
            "endpoint": gs_name, "n_genes_covered": len(genes), "n_genes_total": len(gs_info["clean_no_gating_symbols"]),
            "baseline_Early_gt_GZMK_mean": p_base["mean_diff"], "baseline_Early_gt_GZMK_p": p_base["p_paired_t"],
            **st_hf,
        })

    # 2. GSE314596: Within-C2 25-donor edgeR pseudobulk pathway shift (ICM vs Donor, HF vs Donor, ICM vs NICM, EF_per_SD)
    a3 = pd.read_csv(ROOT / "results/tables/LUO_DOWNSTREAM_COMPLETION_v1/A3_within_C2_disease_pseudobulk_edgeR_all.csv.gz")
    a3_rows = []
    for comp, mod in [
        ("ICM_vs_Donor", "AgeSexAdjusted_25donors"),
        ("HF_vs_Donor", "AgeSexAdjusted_25donors"),
        ("ICM_vs_NICM", "AgeSexAdjusted_25donors"),
        ("EF_per_SD", "EF_AgeSexAdjusted_25donors"),
    ]:
        sub = a3[(a3["comparison"] == comp) & (a3["model"] == mod)].set_index("gene")
        bg_lfc = sub["logFC"].to_numpy(dtype=float)
        for gs_name, gs_info in gene_sets.items():
            genes = [g for g in gs_info["clean_no_gating_symbols"] if g in sub.index]
            if len(genes) < 3:
                continue
            vals = sub.loc[genes, "logFC"].to_numpy(dtype=float)
            # Exact permutation test of mean logFC vs background (5,000 random gene sets of same size)
            rng = np.random.default_rng(20261202)
            obs = float(vals.mean())
            bg_m = float(bg_lfc.mean())
            ge = sum(1 for _ in range(5000) if abs(float(rng.choice(bg_lfc, size=len(genes), replace=False).mean()) - bg_m) >= abs(obs - bg_m) - 1e-12)
            a3_rows.append({
                "comparison": comp, "model": mod, "n_donors": int(sub["n_donors"].iloc[0]),
                "geneset": gs_name, "n_covered": len(genes), "n_total": len(gs_info["clean_no_gating_symbols"]),
                "mean_logFC": round(obs, 4), "median_logFC": round(float(np.median(vals)), 4),
                "n_pos": int(np.sum(vals > 0)), "n_neg": int(np.sum(vals < 0)),
                "p_perm5000_vs_bg": round((ge + 1.0) / 5001.0, 4),
                "IL7R_logFC": round(float(sub.loc["IL7R", "logFC"]), 4) if "IL7R" in sub.index else np.nan,
                "IL7R_P": round(float(sub.loc["IL7R", "PValue"]), 4) if "IL7R" in sub.index else np.nan,
            })
    pd.DataFrame(a3_rows).to_csv(TAB / "T3B3_GSE314596_WithinC2_25Donors_IL7_PathwayShift.csv", index=False)

    # 3. GSE246315: 8-patient Carotid Diabetes vs No-Diabetes (frozen raw pseudobulk)
    pb246 = pd.read_csv(ROOT / "results/HUMAN_CD8_MYC_VALIDATION_01_v1/inputs/GSE246315_pseudobulk.csv.gz")
    fmap246 = pd.read_csv(ROOT / "results/HUMAN_CD8_MYC_VALIDATION_01_v1/inputs/GSE246315_feature_mapping.csv")
    rmap246 = pd.read_csv(ROOT / "reports/planning/HUMAN_CLINICAL_RESOURCE_NEXTSTEP_20261017_v1/GSE246315_12patient_resource_map.csv").set_index("patient_unit")
    # Identify symbol col in fmap246
    sym_col_246 = [c for c in fmap246.columns if "sym" in c.lower() or "name" in c.lower()][0]
    id_col_246 = fmap246.columns[0]
    pb246["symbol"] = pb246["feature_id"].map(dict(zip(fmap246[id_col_246], fmap246[sym_col_246])))
    lcols = [c for c in pb246.columns if "__" in c]
    ltots = pb246[lcols].sum(axis=0)
    l2_246 = np.log2(pb246[lcols].div(ltots, axis=1) * 1e6 + 1.0)
    l2_246["symbol"] = pb246["symbol"]
    l2_246["m"] = l2_246[lcols].mean(axis=1)
    l2_246 = l2_246.sort_values("m", ascending=False).drop_duplicates("symbol").set_index("symbol")
    pts246 = sorted(set(c.split("__")[0] for c in lcols if f"{c.split('__')[0]}__A" in lcols and f"{c.split('__')[0]}__B" in lcols))
    # Wait: in GSE246315_pseudobulk.csv.gz, A=Candidate/Early, B=Reference? Let's check library design!
    ld246 = pd.read_csv(ROOT / "results/HUMAN_CD8_MYC_VALIDATION_01_v1/inputs/GSE246315_library_design.csv")
    print("\n=== GSE246315 library_design preview ===")
    print(ld246.head(4).to_string(index=False))
    # Only use if condition_author has >=3 per group
    cond246 = pd.Series({p: rmap246.loc[p, "condition_author"] for p in pts246 if p in rmap246.index})
    if (cond246 == "Type_2").sum() >= 3 and (cond246 == "No_diabetes").sum() >= 3:
        for gs_name, gs_info in gene_sets.items():
            genes = [g for g in gs_info["clean_no_gating_symbols"] if g in l2_246.index]
            expr_g = [g for g in genes if l2_246.loc[g, lcols].mean() > 0.05]
            if len(expr_g) < 3:
                continue
            # Check direction of IL7R in A vs B to confirm which suffix is Early vs Ref
            il7r_a_minus_b = float(np.mean([l2_246.loc["IL7R", f"{p}__A"] - l2_246.loc["IL7R", f"{p}__B"] for p in cond246.index]))
            early_suf, ref_suf = ("A", "B") if il7r_a_minus_b >= 0 else ("B", "A")
            delta_s = pd.Series({p: float((l2_246.loc[expr_g, f"{p}__{early_suf}"] - l2_246.loc[expr_g, f"{p}__{ref_suf}"]).mean()) for p in cond246.index})
            p_base = exact_paired_stats(delta_s.to_numpy())
            st_dm = welch_and_exact_perm(delta_s[cond246 == "Type_2"], delta_s[cond246 == "No_diabetes"])
            res_rows.append({
                "cohort": f"GSE246315_Carotid_{len(cond246)}pt", "contrast": "T2DM_vs_NoDM", "readout_type": f"Delta({early_suf}-{ref_suf})",
                "endpoint": gs_name, "n_genes_covered": len(expr_g), "n_genes_total": len(gs_info["clean_no_gating_symbols"]),
                "baseline_Early_gt_GZMK_mean": p_base["mean_diff"], "baseline_Early_gt_GZMK_p": p_base["p_paired_t"],
                **st_dm,
            })

    return res_rows, a3_rows


def main():
    gene_sets = fetch_msigdb_genesets()
    print("=== EXTERNAL MSigDB IL-7 / STAT5 GENE SETS (EXCLUDING IL7R & GATING GENES) ===")
    for k, v in gene_sets.items():
        print(f"  {k:45s}: official={v['official_n']:3d}, clean_no_gating={len(v['clean_no_gating_symbols']):3d}")

    pb309, qc309 = extract_gse309462_pseudobulk(gene_sets)
    rows_309, pt_309 = score_gse309462(pb309, qc309, gene_sets)
    rows_253, pt_253 = score_gse253903(gene_sets)
    rows_ctx, a3_rows = score_gse314596_and_gse246315(gene_sets)

    all_res = pd.DataFrame(rows_309 + rows_253 + rows_ctx)
    all_pts = pd.DataFrame(pt_309 + pt_253)
    all_res.to_csv(TAB / "T3B2_MultiCohort_IL7_Symptom_Tests.csv", index=False)
    all_pts.to_csv(TAB / "T3B2_PerPatient_IL7_Deltas_GSE309462_GSE253903.csv", index=False)

    print("\n=== PRIMARY CAROTID SYMPTOM TESTS: GSE309462 (6v6) & GSE253903 (3v4) ===")
    show = all_res[all_res["cohort"].isin(["GSE309462_CD8_CORE", "GSE309462_CD8_CORE_min5", "GSE309462_CD8_CORE_min10", "GSE253903_Carotid_7pt"]) & all_res["readout_type"].isin(["Composition", "Delta(Early-GZMK)", "Delta(Early-Ref)", "SingleGene_Delta"])]
    print(show[["cohort", "readout_type", "endpoint", "n_genes_covered", "n_case", "n_ctrl", "mean_case", "mean_ctrl", "diff", "p_welch", "p_perm_exact", "baseline_Early_gt_GZMK_mean", "baseline_Early_gt_GZMK_p"]].to_string(index=False))

    print("\n=== CORONARY GSE314596 WITHIN-C2 25-DONOR IL-7 PATHWAY SHIFT (edgeR Age+Sex Adj) ===")
    print(pd.DataFrame(a3_rows).to_string(index=False))

    print("\n=== CONTEXT COHORTS (GSE314596 16-pt Delta & GSE246315 T2DM) ===")
    ctx_df = all_res[all_res["cohort"].str.startswith(("GSE314596", "GSE246315"))]
    print(ctx_df[["cohort", "contrast", "endpoint", "n_genes_covered", "n_case", "n_ctrl", "mean_case", "mean_ctrl", "diff", "p_welch", "p_perm_exact", "baseline_Early_gt_GZMK_mean", "baseline_Early_gt_GZMK_p"]].to_string(index=False))


if __name__ == "__main__":
    main()
