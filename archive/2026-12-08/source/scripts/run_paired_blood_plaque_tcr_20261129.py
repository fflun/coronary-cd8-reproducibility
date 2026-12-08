# -*- coding: utf-8 -*-
"""Strict, Pre-Specified, Patient-Paired External Validation of Coronary C2 / C2b Biology:
  1. GSE330825 (Public Nov 2, 2026): 6 human carotid patients (A-F), paired Blood + Stable + Unstable Plaque,
     5,596 author CD8 T cells & 2,753 paired TRA+TRB scTCR-seq cells.
  2. GSE196943 (Chowdhury et al., Circ Res 2022): 12 human coronary artery plaques (A-L) + 3 paired Blood (F, J, K).

Zero model retraining / zero parameter peeking:
  - Applies FROZEN coronary R7_C2_NoCognate_41g deployment parameters (ref_mean, ref_sd, beta, intercept, threshold)
    directly on log1p(CP10K) so Blood and Plaque stay on the EXACT same absolute scale.
  - Applies FROZEN non-ribosomal C2b-vs-C2a pseudobulk DE signature derived strictly from coronary GSE314596
    (M1_PairedPB_C2b_dissection_all.csv.gz, excluding RP[SL]/MT- and with a strict version also excluding CD69/FAS).
  - All statistical tests operate at the PATIENT level (paired t-test + exact sign test + within-patient TCR permutation).

Output isolated under: results/PAIRED_BLOOD_PLAQUE_TCR_VALIDATION_20261129_v1/
"""

import gzip
import math
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(r"C:\Users\CYZ20\Documents\单细胞测序")
sys.path.insert(0, str(ROOT / "scripts"))
from validate_plaque_bulk_20261128 import bh_fdr, paired_ttest_and_sign, t_pval_2sided  # noqa: E402

DL = ROOT / "results" / "PAIRED_BLOOD_PLAQUE_TCR_VALIDATION_20261129_v1" / "downloads"
OUT = ROOT / "results" / "PAIRED_BLOOD_PLAQUE_TCR_VALIDATION_20261129_v1"
TAB = OUT / "tables"
TAB.mkdir(parents=True, exist_ok=True)

PARAMS_CSV = ROOT / "results" / "tables" / "LUO_RNA_SURROGATE_BENCHMARK_v2" / "B4_v2_Frozen_Coronary_Model_Full_Deployment_Params.csv"
PB_C2B_CSV = ROOT / "results" / "tables" / "LUO_DISCOVERY_REFINEMENT_v1" / "M1_PairedPB_C2b_dissection_all.csv.gz"

T25_GENE_SET = {
    "TCF7", "LEF1", "CCR7", "SELL", "MAL", "CD27", "CD28", "CXCR3", "XCL1",
    "GZMK", "GZMA", "CCL5", "IFNG", "PRF1", "GZMB", "GZMH", "GNLY", "NKG7",
    "CXCR6", "PDCD1", "TIGIT", "LAG3", "CTLA4", "TOX", "ITGAE",
}


def load_frozen_models():
    """Load strictly frozen coronary models (zero tuning on external cohorts)."""
    df = pd.read_csv(PARAMS_CSV)
    r7 = df[df["model_id"] == "R7_C2_NoCognate_41g"].copy()
    r7_params = {
        "genes": list(r7["gene"].astype(str)),
        "beta": {str(r["gene"]): float(r["beta"]) for _, r in r7.iterrows()},
        "ref_mean": {str(r["gene"]): float(r["coronary_ref_mean"]) for _, r in r7.iterrows()},
        "ref_sd": {str(r["gene"]): float(r["coronary_ref_sd"]) for _, r in r7.iterrows()},
        "intercept": float(r7["intercept_b0"].iloc[0]),
        "threshold_logit": float(r7["coronary_f1_threshold"].iloc[0]),
    }

    pb = pd.read_csv(PB_C2B_CSV)
    sub = pb[(pb["comparison"] == "PairedPB_C2b_TrStem_vs_C2a_Naive") & (pb["FDR"] < 0.05)].copy()
    ribo_re = re.compile(r"^(RPS|RPL|MRPS|MRPL|MT-|EEF1|TPT1|FAU|UBA52)")
    sub["is_housekeeping"] = sub["gene"].astype(str).apply(lambda g: bool(ribo_re.match(g)))
    clean = sub[~sub["is_housekeeping"]].copy()

    # Pre-specified top 30 non-ribosomal C2b-up and top 30 non-ribosomal C2a-up genes by FDR
    c2b_up_all = list(clean[clean["logFC"] > 0].sort_values("FDR").head(30)["gene"].astype(str))
    c2a_up_all = list(clean[clean["logFC"] < 0].sort_values("FDR").head(30)["gene"].astype(str))
    c2b_up_no69 = [g for g in c2b_up_all if g not in ("CD69", "FAS")]
    c2a_up_no69 = [g for g in c2a_up_all if g not in ("CD69", "FAS")]

    print(f"[Frozen] R7_41g: {len(r7_params['genes'])} genes, logit_thr={r7_params['threshold_logit']:.4f}")
    print(f"[Frozen] C2b_up (non-ribo, n={len(c2b_up_all)}): {c2b_up_all[:15]}")
    print(f"[Frozen] C2a_up (non-ribo, n={len(c2a_up_all)}): {c2a_up_all[:15]}")
    return r7_params, c2b_up_all, c2a_up_all, c2b_up_no69, c2a_up_no69


def get_target_gene_universe(r7_params, c2b_up, c2a_up):
    core = {
        "CD3D", "CD3E", "CD3G", "TRAC", "CD4", "CD40LG", "CD8A", "CD8B",
        "TCF7", "LEF1", "CCR7", "SELL", "IL7R", "MAL", "LTB", "CD27", "CD28",
        "CD69", "FAS", "DPP4", "ITGA6", "CCR5", "PDCD1", "CXCR6", "ITGAE",
        "GZMK", "GZMB", "GZMH", "GZMA", "PRF1", "GNLY", "NKG7", "CCL5", "IFNG", "XCL1",
        "TOX", "LAG3", "TIGIT", "CTLA4", "CX3CR1", "KLRG1", "EOMES", "TBX21", "PRDM1",
        "FOXO1", "RUNX3", "NR4A1", "NR4A2", "FOS", "JUN", "DUSP1", "ZNF683", "RGS1", "CXCR4",
        "MKI67", "ISG15", "IFIT3",
    }
    return sorted(core | set(r7_params["genes"]) | set(c2b_up) | set(c2a_up))


def score_cells_frozen(cp10k_df: pd.DataFrame, raw_df: pd.DataFrame, r7_params, c2b_up, c2a_up, c2b_up_no69, c2a_up_no69):
    """Apply frozen coronary models and explicit biological rules on a cell x gene DataFrame."""
    cols = set(cp10k_df.columns)
    n = len(cp10k_df)
    out = pd.DataFrame(index=cp10k_df.index)

    # 1. Exact frozen coronary R7_41g logistic probability (deployed on absolute log1p(CP10K) scale!)
    logit = np.full(n, r7_params["intercept"], dtype=float)
    for g in r7_params["genes"]:
        if g in cols:
            x = cp10k_df[g].to_numpy(dtype=float, copy=True)
            sd = r7_params["ref_sd"][g]
            z = (x - r7_params["ref_mean"][g]) / (sd if sd > 1e-8 else 1.0)
            logit += r7_params["beta"][g] * z
    prob = 1.0 / (1.0 + np.exp(-np.clip(logit, -30.0, 30.0)))
    out["R7_C2_logit"] = logit
    out["R7_C2_prob"] = prob
    out["is_C2_R7frozen"] = (logit >= r7_params["threshold_logit"]).astype(int)

    # 2. T25_Balance (same frozen 9-pos / 16-neg zero-sum balance on log1p(CP10K))
    pos_w = {g: w for g, w in r7_params["beta"].items() if g in T25_GENE_SET and w > 0 and g in cols}
    neg_w = {g: w for g, w in r7_params["beta"].items() if g in T25_GENE_SET and w < 0 and g in cols}
    sp = sum(pos_w.values())
    sn = sum(abs(v) for v in neg_w.values())
    t25 = np.zeros(n, dtype=float)
    for g, w in pos_w.items():
        t25 += (w / sp) * cp10k_df[g].to_numpy(dtype=float, copy=True)
    for g, w in neg_w.items():
        t25 += (w / sn) * cp10k_df[g].to_numpy(dtype=float, copy=True)
    out["T25_Balance"] = t25

    # 3. Explicit Luo-aligned RNA rule (zero model parameters): TCF7>0 & (CCR7|LEF1|SELL|IL7R)>0 & GZMB=PRF1=GNLY=0
    def raw_pos(g):
        return (raw_df[g].to_numpy(dtype=float) > 0) if g in raw_df.columns else np.zeros(n, dtype=bool)

    tcf7_p = raw_pos("TCF7")
    mem_any = raw_pos("CCR7") | raw_pos("LEF1") | raw_pos("SELL") | raw_pos("IL7R")
    cyto_any = raw_pos("GZMB") | raw_pos("PRF1") | raw_pos("GNLY")
    out["is_C2_LuoRule"] = (tcf7_p & mem_any & (~cyto_any)).astype(int)
    out["is_Effector_Cyto"] = cyto_any.astype(int)
    out["is_GZMK_pos"] = raw_pos("GZMK").astype(int)
    out["is_CD69_pos"] = raw_pos("CD69").astype(int)
    out["is_FAS_pos"] = raw_pos("FAS").astype(int)
    out["is_CD69_FAS_DP"] = (raw_pos("CD69") & raw_pos("FAS")).astype(int)
    out["is_CD69_FAS_DN"] = ((~raw_pos("CD69")) & (~raw_pos("FAS"))).astype(int)

    # 4. Frozen coronary C2b-vs-C2a non-ribosomal scores (both full and strictly excluding CD69/FAS!)
    def mean_g(gl):
        pres = [g for g in gl if g in cols]
        return cp10k_df[pres].mean(axis=1).to_numpy(dtype=float, copy=True) if pres else np.full(n, np.nan)

    out["C2b_up_NonRibo"] = mean_g(c2b_up)
    out["C2a_up_NonRibo"] = mean_g(c2a_up)
    out["C2b_minus_C2a_NonRibo"] = out["C2b_up_NonRibo"] - out["C2a_up_NonRibo"]
    out["C2b_minus_C2a_NoCD69FAS"] = mean_g(c2b_up_no69) - mean_g(c2a_up_no69)
    out["Naive_Core_4g"] = mean_g(["TCF7", "LEF1", "CCR7", "SELL"])
    out["Residency_4g"] = mean_g(["CD69", "NR4A1", "FOS", "RGS1"])
    out["Eff_Cyto_6g"] = mean_g(["GZMB", "GZMH", "PRF1", "GNLY", "NKG7", "GZMK"])

    for g in ["TCF7", "LEF1", "CCR7", "SELL", "IL7R", "CD69", "FAS", "XCL1", "CXCR6", "GZMK", "GZMB", "PRF1", "GNLY", "NR4A1", "FOS", "PRDM1", "GATA3", "ARID5B", "ALOX5AP"]:
        out[f"g_{g}"] = cp10k_df[g].to_numpy(dtype=float, copy=True) if g in cols else np.nan

    return out


# ===================== LOAD GSE330825 (6 HUMAN CAROTID PATIENTS) =====================

def load_gse330825(target_genes):
    d330 = DL / "gse330825"
    tgt_set = set(target_genes)
    meta_all, cp_all, raw_all = [], [], []

    for pref in ["AB", "AP", "BB", "BP", "C", "D", "E", "F"]:
        m_df = pd.read_csv(d330 / f"GSE330825_{pref}_cell_metadata.tsv.gz", sep="\t")
        with gzip.open(d330 / f"GSE330825_{pref}_barcodes.tsv.gz", "rt", encoding="utf-8") as f:
            bcs = [l.strip() for l in f if l.strip()]
        with gzip.open(d330 / f"GSE330825_{pref}_features.tsv.gz", "rt", encoding="utf-8") as f:
            # Handle 1-col or 2/3-col features.tsv
            genes = []
            for l in f:
                if not l.strip():
                    continue
                ps = l.rstrip("\n").split("\t")
                genes.append(ps[1] if len(ps) >= 2 else ps[0])

        # Metadata barcode has prefix like "AB_AAAC..." whereas barcodes.tsv has "AAAC..." or prefixed
        bc_to_idx = {}
        for i, b in enumerate(bcs):
            bc_to_idx[b] = i
            bc_to_idx[f"{pref}_{b}"] = i

        m_df["col_idx"] = [bc_to_idx.get(str(b), -1) for b in m_df["barcode"]]
        matched = (m_df["col_idx"] >= 0).sum()
        assert matched == len(m_df), f"{pref}: barcode mismatch {matched}/{len(m_df)}"

        row_to_gene = {gi: g for gi, g in enumerate(genes, start=1) if g in tgt_set}
        pres_genes = sorted(set(row_to_gene.values()))
        n_bcs = len(bcs)
        tot_umi = np.zeros(n_bcs, dtype=float)
        gcounts = {g: np.zeros(n_bcs, dtype=float) for g in pres_genes}

        with gzip.open(d330 / f"GSE330825_{pref}_matrix.mtx.gz", "rt", encoding="utf-8") as f:
            hdr = False
            for line in f:
                if line.startswith("%"):
                    continue
                if not hdr:
                    hdr = True
                    continue
                gi_s, ci_s, v_s = line.split()
                gi, ci, val = int(gi_s), int(ci_s) - 1, float(v_s)
                tot_umi[ci] += val
                if gi in row_to_gene:
                    gcounts[row_to_gene[gi]][ci] += val

        keep_ci = m_df["col_idx"].to_numpy(dtype=int)
        denom = np.maximum(tot_umi[keep_ci], 1.0)
        raw_sub = pd.DataFrame({g: gcounts[g][keep_ci] for g in pres_genes}, index=m_df["barcode"])
        cp_sub = pd.DataFrame({g: np.log1p(gcounts[g][keep_ci] / denom * 10000.0) for g in pres_genes}, index=m_df["barcode"])
        m_df["total_umi"] = tot_umi[keep_ci]
        m_df["file_prefix"] = pref
        meta_all.append(m_df.set_index("barcode"))
        raw_all.append(raw_sub)
        cp_all.append(cp_sub)
        print(f"  [GSE330825] loaded {pref}: n={len(m_df)}, med_umi={np.median(tot_umi[keep_ci]):.0f}")

    meta = pd.concat(meta_all, axis=0)
    raw = pd.concat(raw_all, axis=0).fillna(0.0)
    cp = pd.concat(cp_all, axis=0).fillna(0.0)
    return meta, raw, cp


# ===================== LOAD GSE196943 (12 CORONARY PLAQUES + 3 PAIRED BLOOD) =====================

def load_gse196943(target_genes):
    p = DL / "gse196943" / "GSE196943_counts_matrix.txt.gz"
    tgt_set = set(target_genes)
    with gzip.open(p, "rt", encoding="utf-8", errors="replace") as f:
        bcs = [c.strip('"') for c in f.readline().strip().split()]
        n_cells = len(bcs)
        tot_umi = np.zeros(n_cells, dtype=float)
        gcounts = {}
        for line in f:
            parts = line.rstrip("\n").split()
            if len(parts) < n_cells + 1:
                continue
            gene = parts[0].strip('"')
            vals = np.fromiter((float(x) for x in parts[1 : n_cells + 1]), dtype=float, count=n_cells)
            tot_umi += vals
            if gene in tgt_set:
                gcounts[gene] = vals

    pids = [b.split("_")[1] for b in bcs]
    tissues = [b.split("_")[2].capitalize() for b in bcs]  # Blood or Plaque
    meta = pd.DataFrame({"PID": pids, "PB": tissues, "total_umi": tot_umi}, index=bcs)
    denom = np.maximum(tot_umi, 1.0)
    raw = pd.DataFrame(gcounts, index=bcs)
    cp = pd.DataFrame({g: np.log1p(v / denom * 10000.0) for g, v in gcounts.items()}, index=bcs)
    print(f"  [GSE196943] loaded n={n_cells}, matched target genes={len(gcounts)}/{len(tgt_set)}, med_umi={np.median(tot_umi):.0f}")
    return meta, raw, cp


# ===================== PAIRED PATIENT-LEVEL TEST HELPERS =====================

def exact_sign_p_2sided(k_pos, n_tot):
    if n_tot <= 0:
        return np.nan
    k = min(k_pos, n_tot - k_pos)
    p = sum(math.comb(n_tot, i) for i in range(k + 1)) * (0.5 ** n_tot) * 2.0
    return min(p, 1.0)


def summarize_paired_contrast(per_pat_df, group_col, case_val, ctrl_val, metrics, cohort_label, subset_label, min_cells=3):
    """Strict patient-level paired analysis (one observation per patient per compartment)."""
    rows = []
    for m_col, m_desc in metrics:
        piv = per_pat_df.pivot(index="PID", columns=group_col, values=m_col)
        piv_n = per_pat_df.pivot(index="PID", columns=group_col, values="n_cells")
        if case_val not in piv.columns or ctrl_val not in piv.columns:
            continue
        valid = piv[[case_val, ctrl_val]].dropna().index
        valid = [p for p in valid if piv_n.loc[p, case_val] >= min_cells and piv_n.loc[p, ctrl_val] >= min_cells]
        if len(valid) < 2:
            continue
        a = piv.loc[valid, case_val].to_numpy(dtype=float)
        b = piv.loc[valid, ctrl_val].to_numpy(dtype=float)
        diff, dz, p_t, n_neg, n_pairs = paired_ttest_and_sign(a, b)
        n_pos = int(np.sum(a > b))
        p_sign = exact_sign_p_2sided(n_pos, n_pairs)
        rows.append(
            {
                "cohort": cohort_label,
                "subset": subset_label,
                "contrast": f"{case_val}_vs_{ctrl_val}",
                "metric": m_col,
                "description": m_desc,
                "n_paired_patients": n_pairs,
                "patients_included": ";".join(sorted(valid)),
                "mean_case": float(np.mean(a)),
                "mean_ctrl": float(np.mean(b)),
                "mean_diff_case_minus_ctrl": diff,
                "paired_dz": dz,
                "n_case_gt_ctrl": n_pos,
                "direction_consistency": f"{n_pos}/{n_pairs} up" if diff >= 0 else f"{n_pairs - n_pos}/{n_pairs} down",
                "p_paired_ttest": p_t,
                "p_exact_sign": p_sign,
            }
        )
    return pd.DataFrame(rows)


def compute_patient_metrics(df_cells, group_col):
    """Aggregate cell-level dataframe to strict patient x compartment means/fractions."""
    rows = []
    for (pid, grp), sub in df_cells.groupby(["PID", group_col], sort=True):
        n = len(sub)
        row = {
            "PID": pid,
            group_col: grp,
            "n_cells": n,
            "pct_C2_R7frozen": float(sub["is_C2_R7frozen"].mean() * 100.0),
            "pct_C2_LuoRule": float(sub["is_C2_LuoRule"].mean() * 100.0),
            "pct_Effector_Cyto": float(sub["is_Effector_Cyto"].mean() * 100.0),
            "pct_GZMK_pos": float(sub["is_GZMK_pos"].mean() * 100.0),
            "pct_CD69_pos": float(sub["is_CD69_pos"].mean() * 100.0),
            "pct_FAS_pos": float(sub["is_FAS_pos"].mean() * 100.0),
            "pct_CD69_FAS_DP": float(sub["is_CD69_FAS_DP"].mean() * 100.0),
            "pct_CD69_FAS_DN": float(sub["is_CD69_FAS_DN"].mean() * 100.0),
            "mean_R7_C2_prob": float(sub["R7_C2_prob"].mean()),
            "mean_T25_Balance": float(sub["T25_Balance"].mean()),
            "mean_C2b_minus_C2a_NonRibo": float(sub["C2b_minus_C2a_NonRibo"].mean()),
            "mean_C2b_minus_C2a_NoCD69FAS": float(sub["C2b_minus_C2a_NoCD69FAS"].mean()),
            "mean_Naive_Core_4g": float(sub["Naive_Core_4g"].mean()),
            "mean_Residency_4g": float(sub["Residency_4g"].mean()),
            "mean_Eff_Cyto_6g": float(sub["Eff_Cyto_6g"].mean()),
            "mean_g_CD69": float(sub["g_CD69"].mean()),
            "mean_g_FAS": float(sub["g_FAS"].mean()),
            "mean_g_TCF7": float(sub["g_TCF7"].mean()),
            "mean_g_CCR7": float(sub["g_CCR7"].mean()),
            "mean_g_SELL": float(sub["g_SELL"].mean()),
            "mean_g_LEF1": float(sub["g_LEF1"].mean()),
            "mean_g_IL7R": float(sub["g_IL7R"].mean()),
            "mean_g_XCL1": float(sub["g_XCL1"].mean()),
            "mean_g_GZMK": float(sub["g_GZMK"].mean()),
            "mean_g_GZMB": float(sub["g_GZMB"].mean()),
            "mean_g_NR4A1": float(sub["g_NR4A1"].mean()),
            "mean_g_FOS": float(sub["g_FOS"].mean()),
        }
        if "celltype" in sub.columns:
            for ct in ["CD8 TN", "CD8 TM", "CD8 Tc1DM", "CD8 TCTLDM", "CD8 Tc1-CTLDM"]:
                row[f"pct_author_{ct.replace(' ', '_').replace('-', '_')}"] = float((sub["celltype"] == ct).mean() * 100.0)
        if "has_paired_TCR" in sub.columns:
            tcr_sub = sub[sub["has_paired_TCR"] == 1]
            row["n_tcr_cells"] = len(tcr_sub)
            row["pct_expanded_ge2"] = float((tcr_sub["clone_size_patient"] >= 2).mean() * 100.0) if len(tcr_sub) >= 3 else np.nan
            row["pct_expanded_ge3"] = float((tcr_sub["clone_size_patient"] >= 3).mean() * 100.0) if len(tcr_sub) >= 3 else np.nan
        rows.append(row)
    return pd.DataFrame(rows)


# ===================== MULTI-PATIENT SINGLE-CELL TCR AUDIT (GSE330825) =====================

def run_multipath_tcr_audit(cd8_330: pd.DataFrame):
    """Per-patient (n=6 real human carotid plaque patients) paired TRA+TRB TCR audit:
      1. Clonal sharing between C2-like (Def A / Def B) and Effector/Cytotoxic CD8 within each patient
         + within-patient clone-size-preserving permutation (B=2,000).
      2. Clonal expansion & effector-clone sharing: Plaque C2b-like (CD69+) vs Plaque C2a-like (CD69-) vs Blood C2-like.
      3. SAME-CLONE Blood vs Plaque phenotype transition: holding exact patient & exact paired TRA+TRB clone constant!
    """
    tcr = cd8_330[cd8_330["has_paired_TCR"] == 1].copy()
    rng = np.random.default_rng(20261129)

    # Part A: Per-patient sharing & permutation (Plaque-only AND All-compartments)
    share_rows = []
    for scope, df_sc in [("Plaque_Only", tcr[tcr["PB"] == "Plaque"]), ("All_BloodPlusPlaque", tcr)]:
        for c2_col in ["is_C2_R7frozen", "is_C2_LuoRule"]:
            for pid, sub in df_sc.groupby("PID", sort=True):
                clones = sub["CTaa"].to_numpy(str)
                is_c2 = sub[c2_col].to_numpy(int) == 1
                is_eff = (sub["is_Effector_Cyto"].to_numpy(int) == 1) & (~is_c2)
                # Restrict to expanded clones (>=2 cells in this scope)
                vc = pd.Series(clones).value_counts()
                exp_set = set(vc[vc >= 2].index)
                c2_clones = set(clones[is_c2]) & exp_set
                eff_clones = set(clones[is_eff]) & exp_set
                obs_shared = len(c2_clones & eff_clones)

                # Within-patient clone-size-preserving permutation (permute state labels across cells, B=2000)
                n_perm = 2000
                st_arr = np.zeros(len(sub), dtype=int)
                st_arr[is_c2] = 1
                st_arr[is_eff] = 2
                # Pre-index cells by expanded clone for fast exact permutation
                exp_mask = np.array([c in exp_set for c in clones], dtype=bool)
                exp_clones_u = sorted(exp_set)
                c_to_i = {c: idx for idx, c in enumerate(exp_clones_u)}
                cell_cid = np.array([c_to_i.get(c, -1) for c in clones], dtype=int)
                n_ec = len(exp_clones_u)

                if len(c2_clones) >= 1 and n_ec >= 2:
                    perm_shared = np.zeros(n_perm, dtype=float)
                    for bi in range(n_perm):
                        sp = rng.permutation(st_arr)
                        has1 = np.zeros(n_ec, dtype=bool)
                        has2 = np.zeros(n_ec, dtype=bool)
                        m1 = (sp == 1) & exp_mask
                        m2 = (sp == 2) & exp_mask
                        if m1.any():
                            has1[cell_cid[m1]] = True
                        if m2.any():
                            has2[cell_cid[m2]] = True
                        perm_shared[bi] = int((has1 & has2).sum())
                    exp_mean = float(perm_shared.mean())
                    p_ge = float((np.sum(perm_shared >= obs_shared) + 1.0) / (n_perm + 1.0))
                else:
                    exp_mean, p_ge = np.nan, np.nan

                share_rows.append(
                    {
                        "scope": scope,
                        "c2_definition": c2_col,
                        "PID": pid,
                        "n_tcr_cells": len(sub),
                        "n_c2_tcr_cells": int(is_c2.sum()),
                        "n_eff_tcr_cells": int(is_eff.sum()),
                        "n_expanded_clones_ge2": len(exp_set),
                        "n_expanded_c2_clones": len(c2_clones),
                        "n_shared_c2_and_eff_clones": obs_shared,
                        "pct_exp_c2_clones_shared_with_eff": round(100.0 * obs_shared / len(c2_clones), 2) if len(c2_clones) > 0 else np.nan,
                        "perm2000_expected_shared": round(exp_mean, 3) if np.isfinite(exp_mean) else np.nan,
                        "perm2000_p_ge": round(p_ge, 4) if np.isfinite(p_ge) else np.nan,
                    }
                )
    tcr_share_df = pd.DataFrame(share_rows)

    # Part B: Per-patient clonal expansion & plaque-effector sharing comparing:
    #   (1) Blood C2-like, (2) Plaque C2a-like (CD69==0), (3) Plaque C2b-like (CD69>0)
    sub_rows = []
    for c2_col in ["is_C2_R7frozen", "is_C2_LuoRule"]:
        for pid, sub_p in tcr.groupby("PID", sort=True):
            plq_eff_clones = set(sub_p.loc[(sub_p["PB"] == "Plaque") & (sub_p["is_Effector_Cyto"] == 1) & (sub_p[c2_col] == 0), "CTaa"])
            blood_clones = set(sub_p.loc[sub_p["PB"] == "Blood", "CTaa"])
            plq_clones = set(sub_p.loc[sub_p["PB"] == "Plaque", "CTaa"])
            groups = {
                "1_Blood_C2like": sub_p[(sub_p["PB"] == "Blood") & (sub_p[c2_col] == 1)],
                "2_Plaque_C2a_like_CD69neg": sub_p[(sub_p["PB"] == "Plaque") & (sub_p[c2_col] == 1) & (sub_p["is_CD69_pos"] == 0)],
                "3_Plaque_C2b_like_CD69pos": sub_p[(sub_p["PB"] == "Plaque") & (sub_p[c2_col] == 1) & (sub_p["is_CD69_pos"] == 1)],
                "4_Plaque_NonC2_Effector": sub_p[(sub_p["PB"] == "Plaque") & (sub_p[c2_col] == 0)],
            }
            for gname, gdf in groups.items():
                n_g = len(gdf)
                sub_rows.append(
                    {
                        "c2_definition": c2_col,
                        "PID": pid,
                        "group": gname,
                        "n_tcr_cells": n_g,
                        "pct_expanded_ge2_patient": round(100.0 * (gdf["clone_size_patient"] >= 2).mean(), 2) if n_g > 0 else np.nan,
                        "pct_in_plaque_effector_clone": round(100.0 * gdf["CTaa"].isin(plq_eff_clones).mean(), 2) if n_g > 0 else np.nan,
                        "pct_shared_blood_and_plaque_clone": round(100.0 * (gdf["CTaa"].isin(blood_clones & plq_clones)).mean(), 2) if n_g > 0 else np.nan,
                        "mean_clone_size": round(float(gdf["clone_size_patient"].mean()), 2) if n_g > 0 else np.nan,
                    }
                )
    tcr_sub_df = pd.DataFrame(sub_rows)

    # Part C: EXACT SAME CLONE (TRA+TRB) sitting in Blood vs Plaque of the SAME patient!
    same_clone_rows = []
    for pid, sub_p in tcr.groupby("PID", sort=True):
        b_cl = set(sub_p.loc[sub_p["PB"] == "Blood", "CTaa"])
        p_cl = set(sub_p.loc[sub_p["PB"] == "Plaque", "CTaa"])
        shared = sorted(b_cl & p_cl)
        for cl in shared:
            sb = sub_p[(sub_p["PB"] == "Blood") & (sub_p["CTaa"] == cl)]
            sp = sub_p[(sub_p["PB"] == "Plaque") & (sub_p["CTaa"] == cl)]
            same_clone_rows.append(
                {
                    "PID": pid,
                    "CTaa": cl,
                    "n_blood": len(sb),
                    "n_plaque": len(sp),
                    "blood_pct_CD69": float(sb["is_CD69_pos"].mean() * 100.0),
                    "plaque_pct_CD69": float(sp["is_CD69_pos"].mean() * 100.0),
                    "blood_g_CD69": float(sb["g_CD69"].mean()),
                    "plaque_g_CD69": float(sp["g_CD69"].mean()),
                    "blood_C2b_No69": float(sb["C2b_minus_C2a_NoCD69FAS"].mean()),
                    "plaque_C2b_No69": float(sp["C2b_minus_C2a_NoCD69FAS"].mean()),
                    "blood_Residency_4g": float(sb["Residency_4g"].mean()),
                    "plaque_Residency_4g": float(sp["Residency_4g"].mean()),
                    "blood_Naive_4g": float(sb["Naive_Core_4g"].mean()),
                    "plaque_Naive_4g": float(sp["Naive_Core_4g"].mean()),
                    "blood_Eff_Cyto_6g": float(sb["Eff_Cyto_6g"].mean()),
                    "plaque_Eff_Cyto_6g": float(sp["Eff_Cyto_6g"].mean()),
                    "blood_g_GZMK": float(sb["g_GZMK"].mean()),
                    "plaque_g_GZMK": float(sp["g_GZMK"].mean()),
                    "blood_g_GZMB": float(sb["g_GZMB"].mean()),
                    "plaque_g_GZMB": float(sp["g_GZMB"].mean()),
                    "blood_T25": float(sb["T25_Balance"].mean()),
                    "plaque_T25": float(sp["T25_Balance"].mean()),
                    "blood_has_C2_R7": int((sb["is_C2_R7frozen"] == 1).any()),
                    "plaque_has_C2_R7": int((sp["is_C2_R7frozen"] == 1).any()),
                }
            )
    same_clone_df = pd.DataFrame(same_clone_rows)
    return tcr_share_df, tcr_sub_df, same_clone_df


def main():
    r7_params, c2b_up, c2a_up, c2b_up_no69, c2a_up_no69 = load_frozen_models()
    tgt_genes = get_target_gene_universe(r7_params, c2b_up, c2a_up)

    # ---------------- 1. GSE330825 ----------------
    print("\n=== Loading & Scoring GSE330825 (6 Human Carotid Patients) ===")
    m330, raw330, cp330 = load_gse330825(tgt_genes)
    sc330 = score_cells_frozen(cp330, raw330, r7_params, c2b_up, c2a_up, c2b_up_no69, c2a_up_no69)
    full330 = pd.concat([m330, sc330], axis=1)
    full330["raw_CD8AB_pos"] = ((raw330["CD8A"] > 0) | (raw330["CD8B"] > 0)).astype(int)
    full330["raw_CD4_pos"] = (raw330["CD4"] > 0).astype(int)
    # Valid paired TRA+TRB TCR check
    ctaa = full330["CTaa"].fillna("").astype(str)
    full330["has_paired_TCR"] = ctaa.apply(lambda s: int("_" in s and "NA" not in s.split("_") and len(s) > 5))

    # Author CD8 vs Strict RNA-purified CD8
    cd8_330_author = full330[full330["celltype"].astype(str).str.startswith("CD8")].copy()
    cd8_330_strict = cd8_330_author[(cd8_330_author["raw_CD8AB_pos"] == 1) & (cd8_330_author["raw_CD4_pos"] == 0)].copy()
    print(f"[GSE330825] Author CD8={len(cd8_330_author)}, Strict RNA-pure CD8={len(cd8_330_strict)} ({100*len(cd8_330_strict)/len(cd8_330_author):.1f}%)")

    # Compute exact patient-level TCR clone size on strict CD8 (and author CD8)
    for df_c in (cd8_330_strict, cd8_330_author):
        cs = df_c[df_c["has_paired_TCR"] == 1].groupby(["PID", "CTaa"]).size().rename("clone_size_patient")
        df_c["clone_size_patient"] = df_c.set_index(["PID", "CTaa"]).index.map(cs).fillna(0).astype(int)

    # P1: Characterize GSE330825 author CD8 subsets
    p1_rows = []
    for ct, sub in cd8_330_strict.groupby("celltype", sort=True):
        tcr_s = sub[sub["has_paired_TCR"] == 1]
        p1_rows.append(
            {
                "author_celltype": ct,
                "n_strict_cd8": len(sub),
                "n_blood": int((sub["PB"] == "Blood").sum()),
                "n_stable_plaque": int((sub["Tissue"] == "Stable").sum()),
                "n_unstable_plaque": int((sub["Tissue"] == "Unstable").sum()),
                "pct_C2_R7frozen": round(100.0 * sub["is_C2_R7frozen"].mean(), 2),
                "pct_C2_LuoRule": round(100.0 * sub["is_C2_LuoRule"].mean(), 2),
                "pct_CD69_pos": round(100.0 * sub["is_CD69_pos"].mean(), 2),
                "pct_FAS_pos": round(100.0 * sub["is_FAS_pos"].mean(), 2),
                "pct_GZMK_pos": round(100.0 * sub["is_GZMK_pos"].mean(), 2),
                "pct_Effector_Cyto": round(100.0 * sub["is_Effector_Cyto"].mean(), 2),
                "mean_g_TCF7": round(float(sub["g_TCF7"].mean()), 3),
                "mean_g_CCR7": round(float(sub["g_CCR7"].mean()), 3),
                "mean_g_SELL": round(float(sub["g_SELL"].mean()), 3),
                "mean_g_CD69": round(float(sub["g_CD69"].mean()), 3),
                "mean_g_XCL1": round(float(sub["g_XCL1"].mean()), 3),
                "mean_C2b_minus_C2a_No69": round(float(sub["C2b_minus_C2a_NoCD69FAS"].mean()), 3),
                "mean_T25_Balance": round(float(sub["T25_Balance"].mean()), 3),
                "n_paired_TCR": len(tcr_s),
                "pct_TCR_expanded_ge2": round(100.0 * (tcr_s["clone_size_patient"] >= 2).mean(), 2) if len(tcr_s) > 0 else np.nan,
            }
        )
    p1_df = pd.DataFrame(p1_rows)
    p1_df.to_csv(TAB / "P1_GSE330825_AuthorCD8_Characterization.csv", index=False, encoding="utf-8-sig")

    # ---------------- 2. GSE196943 ----------------
    print("\n=== Loading & Scoring GSE196943 (12 Human Coronary Plaques + 3 Paired Blood) ===")
    m196, raw196, cp196 = load_gse196943(tgt_genes)
    sc196 = score_cells_frozen(cp196, raw196, r7_params, c2b_up, c2a_up, c2b_up_no69, c2a_up_no69)
    full196 = pd.concat([m196, sc196], axis=1)
    is_t196 = (raw196["CD3D"] > 0) | (raw196["CD3E"] > 0) | (raw196["TRAC"] > 0)
    is_cd8_196 = is_t196 & ((raw196["CD8A"] > 0) | (raw196["CD8B"] > 0)) & (raw196["CD4"] == 0) & (raw196["CD40LG"] == 0)
    cd8_196 = full196[is_cd8_196].copy()
    print(f"[GSE196943] Pure RNA CD8={len(cd8_196)} / {len(full196)} total T cells")
    p5_196 = compute_patient_metrics(cd8_196, "PB")
    p5_196.to_csv(TAB / "P5_GSE196943_All12CoronaryPlaques_and_3Blood.csv", index=False, encoding="utf-8-sig")

    # ---------------- 3. PAIRED PLAQUE vs BLOOD ACROSS BOTH COHORTS (6 CAROTID + 3 CORONARY = 9 PAIRED PATIENTS!) ----------------
    metrics_all_cd8 = [
        ("pct_C2_R7frozen", "Frozen R7_41g C2-like % of CD8"),
        ("pct_C2_LuoRule", "Explicit Luo-rule C2-like % of CD8"),
        ("pct_CD69_pos", "CD69+ % of all CD8"),
        ("pct_FAS_pos", "FAS/CD95+ % of all CD8"),
        ("pct_CD69_FAS_DP", "CD69+FAS+ RNA double-pos % of all CD8"),
        ("mean_C2b_minus_C2a_NonRibo", "Frozen Coronary C2b-vs-C2a (non-ribo) score"),
        ("mean_C2b_minus_C2a_NoCD69FAS", "Frozen Coronary C2b-vs-C2a (excl CD69/FAS)"),
        ("mean_Residency_4g", "Residency 4-gene (CD69/NR4A1/FOS/RGS1)"),
        ("mean_Naive_Core_4g", "Naive/EarlyMem 4-gene (TCF7/LEF1/CCR7/SELL)"),
        ("mean_T25_Balance", "Frozen T25_Balance score"),
        ("mean_Eff_Cyto_6g", "Effector/Cytotoxic 6-gene score"),
        ("mean_g_CD69", "CD69 log1p(CP10K)"),
        ("mean_g_XCL1", "XCL1 log1p(CP10K)"),
        ("mean_g_GZMK", "GZMK log1p(CP10K)"),
        ("mean_g_GZMB", "GZMB log1p(CP10K)"),
    ]
    metrics_within_c2 = [
        ("pct_CD69_pos", "CD69+ % within C2-like CD8 (C2b proxy)"),
        ("pct_FAS_pos", "FAS/CD95+ % within C2-like CD8"),
        ("pct_CD69_FAS_DP", "CD69+FAS+ RNA DP % within C2-like CD8"),
        ("pct_CD69_FAS_DN", "CD69-FAS- RNA DN % within C2-like CD8 (C2a core)"),
        ("mean_C2b_minus_C2a_NonRibo", "Frozen Coronary C2b-vs-C2a (non-ribo) within C2-like"),
        ("mean_C2b_minus_C2a_NoCD69FAS", "Frozen Coronary C2b-vs-C2a (excl CD69/FAS) within C2-like"),
        ("mean_Residency_4g", "Residency 4-gene within C2-like"),
        ("mean_Naive_Core_4g", "Naive 4-gene (TCF7/LEF1/CCR7/SELL) within C2-like"),
        ("mean_g_CD69", "CD69 expression within C2-like"),
        ("mean_g_FAS", "FAS expression within C2-like"),
        ("mean_g_SELL", "SELL (CD62L) expression within C2-like"),
        ("mean_g_CCR7", "CCR7 expression within C2-like"),
        ("mean_g_LEF1", "LEF1 expression within C2-like"),
        ("mean_g_TCF7", "TCF7 expression within C2-like"),
        ("mean_g_IL7R", "IL7R expression within C2-like"),
        ("mean_g_XCL1", "XCL1 expression within C2-like"),
        ("mean_g_NR4A1", "NR4A1 expression within C2-like"),
        ("mean_g_FOS", "FOS expression within C2-like"),
        ("mean_g_GZMK", "GZMK expression within C2-like"),
    ]
    metrics_author_330 = [
        ("pct_author_CD8_TN", "Author CD8 TN (Naive) %"),
        ("pct_author_CD8_TM", "Author CD8 TM (Memory) %"),
        ("pct_author_CD8_Tc1DM", "Author CD8 Tc1DM %"),
        ("pct_author_CD8_TCTLDM", "Author CD8 TCTLDM (Cytotoxic) %"),
        ("pct_author_CD8_Tc1_CTLDM", "Author CD8 Tc1-CTLDM %"),
        ("pct_expanded_ge2", "TCR Clonal Expansion (>=2 cells) %"),
    ]

    p2_list = []
    per_pat_exports = []

    def add_pb_block(df_cells, cohort_name, subset_name, mlist, min_c=3):
        pm = compute_patient_metrics(df_cells, "PB")
        pm["cohort"] = cohort_name
        pm["subset"] = subset_name
        per_pat_exports.append(pm)
        res = summarize_paired_contrast(pm, "PB", "Plaque", "Blood", mlist, cohort_name, subset_name, min_cells=min_c)
        if len(res) > 0:
            res["BH_FDR_within_block"] = bh_fdr(res["p_paired_ttest"])
            p2_list.append(res)
        return pm

    # GSE330825 Strict CD8 + Author CD8 sensitivity
    pm330_all = add_pb_block(cd8_330_strict, "GSE330825_Carotid_6pt", "All_Strict_CD8", metrics_all_cd8 + metrics_author_330)
    pm330_c2r7 = add_pb_block(cd8_330_strict[cd8_330_strict["is_C2_R7frozen"] == 1], "GSE330825_Carotid_6pt", "Within_C2_R7frozen", metrics_within_c2, min_c=3)
    pm330_c2luo = add_pb_block(cd8_330_strict[cd8_330_strict["is_C2_LuoRule"] == 1], "GSE330825_Carotid_6pt", "Within_C2_LuoRule", metrics_within_c2, min_c=3)
    add_pb_block(cd8_330_author[cd8_330_author["is_C2_R7frozen"] == 1], "GSE330825_Carotid_6pt_AuthorCD8", "Within_C2_R7frozen", metrics_within_c2, min_c=3)

    # GSE196943 Paired 3 Coronary Patients (F, J, K)
    cd8_196_3p = cd8_196[cd8_196["PID"].isin(["F", "J", "K"])].copy()
    pm196_all = add_pb_block(cd8_196_3p, "GSE196943_Coronary_3pt", "All_Strict_CD8", metrics_all_cd8)
    pm196_c2r7 = add_pb_block(cd8_196_3p[cd8_196_3p["is_C2_R7frozen"] == 1], "GSE196943_Coronary_3pt", "Within_C2_R7frozen", metrics_within_c2, min_c=3)
    pm196_c2luo = add_pb_block(cd8_196_3p[cd8_196_3p["is_C2_LuoRule"] == 1], "GSE196943_Coronary_3pt", "Within_C2_LuoRule", metrics_within_c2, min_c=3)

    # Combined 9-patient paired meta-test (6 carotid + 3 coronary; PIDs prefixed by cohort)
    def combine_9pt(pm_a, pm_b, subset_name, mlist):
        a = pm_a.copy(); a["PID"] = "Car_" + a["PID"].astype(str)
        b = pm_b.copy(); b["PID"] = "Cor_" + b["PID"].astype(str)
        comb = pd.concat([a, b], ignore_index=True)
        res = summarize_paired_contrast(comb, "PB", "Plaque", "Blood", mlist, "Combined_9PairedPatients_Carotid6_Coronary3", subset_name, min_cells=3)
        if len(res) > 0:
            res["BH_FDR_within_block"] = bh_fdr(res["p_paired_ttest"])
            p2_list.append(res)

    combine_9pt(pm330_all, pm196_all, "All_Strict_CD8", metrics_all_cd8)
    combine_9pt(pm330_c2r7, pm196_c2r7, "Within_C2_R7frozen", metrics_within_c2)
    combine_9pt(pm330_c2luo, pm196_c2luo, "Within_C2_LuoRule", metrics_within_c2)

    p2_df = pd.concat(p2_list, ignore_index=True)
    p2_df.to_csv(TAB / "P2_Paired_Plaque_vs_Blood_Tests.csv", index=False, encoding="utf-8-sig")
    pd.concat(per_pat_exports, ignore_index=True).to_csv(TAB / "P2b_PerPatient_Plaque_vs_Blood_Values.csv", index=False, encoding="utf-8-sig")

    # ---------------- 4. PAIRED UNSTABLE vs STABLE PLAQUE (GSE330825, 5 PAIRED PATIENTS B-F) ----------------
    plq330 = cd8_330_strict[cd8_330_strict["Tissue"].isin(["Stable", "Unstable"])].copy()
    p3_list = []
    for sub_nm, sub_df, mlist in [
        ("All_Strict_CD8", plq330, metrics_all_cd8 + metrics_author_330),
        ("Within_C2_R7frozen", plq330[plq330["is_C2_R7frozen"] == 1], metrics_within_c2),
        ("Within_C2_LuoRule", plq330[plq330["is_C2_LuoRule"] == 1], metrics_within_c2),
    ]:
        pm_us = compute_patient_metrics(sub_df, "Tissue")
        res_us = summarize_paired_contrast(pm_us, "Tissue", "Unstable", "Stable", mlist, "GSE330825_Carotid_5Paired", sub_nm, min_cells=3)
        if len(res_us) > 0:
            res_us["BH_FDR_within_block"] = bh_fdr(res_us["p_paired_ttest"])
            p3_list.append(res_us)
    p3_df = pd.concat(p3_list, ignore_index=True)
    p3_df.to_csv(TAB / "P3_GSE330825_Paired_Unstable_vs_Stable.csv", index=False, encoding="utf-8-sig")

    # ---------------- 5. MULTI-PATIENT SINGLE-CELL TCR AUDIT (GSE330825, n=6) ----------------
    tcr_share, tcr_sub, same_clone = run_multipath_tcr_audit(cd8_330_strict)
    tcr_share.to_csv(TAB / "P4a_GSE330825_6Patients_TCR_C2_Effector_Sharing.csv", index=False, encoding="utf-8-sig")
    tcr_sub.to_csv(TAB / "P4b_GSE330825_6Patients_TCR_C2a_vs_C2b_Expansion.csv", index=False, encoding="utf-8-sig")
    same_clone.to_csv(TAB / "P4c_GSE330825_SameClone_Blood_vs_Plaque_Shift.csv", index=False, encoding="utf-8-sig")

    # Summarize P4c strictly at PATIENT level (average across each patient's shared Blood<->Plaque clones!)
    if len(same_clone) > 0:
        pat_cl = same_clone.groupby("PID", sort=True).agg(
            n_shared_clones=("CTaa", "count"),
            blood_pct_CD69=("blood_pct_CD69", "mean"),
            plaque_pct_CD69=("plaque_pct_CD69", "mean"),
            blood_g_CD69=("blood_g_CD69", "mean"),
            plaque_g_CD69=("plaque_g_CD69", "mean"),
            blood_C2b_No69=("blood_C2b_No69", "mean"),
            plaque_C2b_No69=("plaque_C2b_No69", "mean"),
            blood_Residency_4g=("blood_Residency_4g", "mean"),
            plaque_Residency_4g=("plaque_Residency_4g", "mean"),
            blood_Naive_4g=("blood_Naive_4g", "mean"),
            plaque_Naive_4g=("plaque_Naive_4g", "mean"),
            blood_T25=("blood_T25", "mean"),
            plaque_T25=("plaque_T25", "mean"),
        ).reset_index()
        pat_cl.to_csv(TAB / "P4d_GSE330825_SameClone_PatientLevel_Summary.csv", index=False, encoding="utf-8-sig")

    # Print crisp executive summary to stdout
    print("\n================ EXECUTIVE SUMMARY OF KEY VERIFIED FINDINGS ================")
    print("\n--- P1: GSE330825 Author CD8 Subsets ---")
    print(p1_df[["author_celltype", "n_strict_cd8", "n_blood", "n_stable_plaque", "n_unstable_plaque", "pct_C2_R7frozen", "pct_C2_LuoRule", "pct_CD69_pos", "mean_C2b_minus_C2a_No69", "pct_TCR_expanded_ge2"]].to_string(index=False))

    print("\n--- P2: Combined 9 Paired Patients (6 Carotid + 3 Coronary) WITHIN C2_R7frozen: Plaque vs Blood ---")
    k_c2 = p2_df[(p2_df["cohort"] == "Combined_9PairedPatients_Carotid6_Coronary3") & (p2_df["subset"] == "Within_C2_R7frozen")]
    print(k_c2[["metric", "n_paired_patients", "mean_case", "mean_ctrl", "paired_dz", "direction_consistency", "p_paired_ttest", "BH_FDR_within_block"]].to_string(index=False))

    print("\n--- P2: GSE196943 CORONARY 3 Paired Patients WITHIN C2_R7frozen: Plaque vs Blood ---")
    k_cor = p2_df[(p2_df["cohort"] == "GSE196943_Coronary_3pt") & (p2_df["subset"] == "Within_C2_R7frozen")]
    print(k_cor[["metric", "n_paired_patients", "mean_case", "mean_ctrl", "paired_dz", "direction_consistency", "p_paired_ttest"]].head(10).to_string(index=False))

    print("\n--- P3: GSE330825 Paired Unstable vs Stable Plaque (5 patients) Top Hits ---")
    print(p3_df.sort_values("p_paired_ttest").head(12)[["subset", "metric", "n_paired_patients", "mean_case", "mean_ctrl", "paired_dz", "direction_consistency", "p_paired_ttest", "BH_FDR_within_block"]].to_string(index=False))

    print("\n--- P4b: Multi-Patient TCR Clonal Expansion (Blood C2 vs Plaque C2a vs Plaque C2b, R7frozen) ---")
    print(tcr_sub[tcr_sub["c2_definition"] == "is_C2_R7frozen"].to_string(index=False))

    if len(same_clone) > 0:
        print(f"\n--- P4d: EXACT SAME TCR CLONE in Blood vs Plaque (total shared clones={len(same_clone)}) ---")
        print(pat_cl.to_string(index=False))
        for m in ["pct_CD69", "g_CD69", "C2b_No69", "Residency_4g", "Naive_4g", "T25"]:
            diff, dz, p_t, n_neg, n_p = paired_ttest_and_sign(pat_cl[f"plaque_{m}"].to_numpy(), pat_cl[f"blood_{m}"].to_numpy())
            n_pos = int((pat_cl[f"plaque_{m}"] > pat_cl[f"blood_{m}"]).sum())
            print(f"  SameClone {m}: Plaque={pat_cl[f'plaque_{m}'].mean():.3f} vs Blood={pat_cl[f'blood_{m}'].mean():.3f}, dz={dz:+.2f}, {n_pos}/{n_p} up, paired P={p_t:.4g}")


if __name__ == "__main__":
    main()
