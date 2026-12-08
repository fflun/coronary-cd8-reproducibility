# -*- coding: utf-8 -*-
"""Decisive Deconfounded Re-Analysis (v2) Answering the Independent Audit Question:
  "Within the SAME patient, SAME early-memory / naive CD8 cell state, and MATCHED sequencing depth,
   are the UNGATED C2b-side genes still higher in arterial plaque than in peripheral blood?"

Key upgrades addressing EVERY point of the 2026-11-29 independent audit:
  1. Matrix & Depth Audit: checks non-integer fraction, tiny SoupX/DecontX entries (0 < v < 0.5),
     total_umi, and detected gene count (nnz) across every patient x compartment.
  2. Strict Decomposition: reports UNGATED C2b_up_30 separately from C2a_up_30, PLUS C2a_up_26_NoGating
     (excluding CCR7, SELL, TCF7, LEF1) so NEITHER side overlaps with the TCF7 project-adapted gating rule.
  3. Exact Tie-Aware Statistics: reports n_up / n_down / n_tie, drops zero-ties in exact sign test,
     and adds exact 2^n paired sign-flip randomization P-value alongside paired t-test and BH-FDR.
  4. 4-Layer Deconfounding Suite:
     - Layer 1: Baseline + SoupX >= 0.5 threshold sensitivity (GSE330825).
     - Layer 2: Same-Cell-State stratification (Author CD8 TN / TM / Tc1DM / TCTLDM in Carotid;
                symmetric PureNaive / TCF7+GZMK+ / NonC2_GZMK+ / CytoEff states in Coronary).
     - Layer 3: Strict 1:1 nearest-neighbor caliper matching within each patient on:
                (a) Depth only (log10_total_umi, log10_n_genes),
                (b) Joint State + Depth (Naive_Core_4g, is_GZMK_pos, log10_total_umi, log10_n_genes).
     - Layer 4: Within-patient OLS covariate adjustment (Plaque effect on C2b_up_30 adjusting for
                log10_total_umi + log10_n_genes + Naive_Core_4g + is_GZMK_pos),
                AND exact UMI binomial downsampling (to uniform 1,500 UMI/cell) on integer Coronary counts.

Strictly isolated output: results/PAIRED_BLOOD_PLAQUE_DECONFOUNDED_20261129_v2/
Never modifies v1 or any prior sealed directory.
"""

import gzip
import itertools
import math
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(r"C:\Users\CYZ20\Documents\单细胞测序")
sys.path.insert(0, str(ROOT / "scripts"))
from validate_plaque_bulk_20261128 import bh_fdr, t_pval_2sided  # noqa: E402

DL = ROOT / "results" / "PAIRED_BLOOD_PLAQUE_TCR_VALIDATION_20261129_v1" / "downloads"
OUT = ROOT / "results" / "PAIRED_BLOOD_PLAQUE_DECONFOUNDED_20261129_v2"
TAB = OUT / "tables"
TAB.mkdir(parents=True, exist_ok=True)

PARAMS_CSV = ROOT / "results" / "tables" / "LUO_RNA_SURROGATE_BENCHMARK_v2" / "B4_v2_Frozen_Coronary_Model_Full_Deployment_Params.csv"
PB_C2B_CSV = ROOT / "results" / "tables" / "LUO_DISCOVERY_REFINEMENT_v1" / "M1_PairedPB_C2b_dissection_all.csv.gz"

GATING_GENES = {"TCF7", "CCR7", "LEF1", "SELL", "IL7R", "GZMB", "PRF1", "GNLY"}


def load_frozen_models():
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
    clean = sub[~sub["gene"].astype(str).apply(lambda g: bool(ribo_re.match(g)))].copy()

    c2b_30 = list(clean[clean["logFC"] > 0].sort_values("FDR").head(30)["gene"].astype(str))
    c2a_30 = list(clean[clean["logFC"] < 0].sort_values("FDR").head(30)["gene"].astype(str))
    c2b_nogate = [g for g in c2b_30 if g not in GATING_GENES]
    c2a_nogate = [g for g in c2a_30 if g not in GATING_GENES]
    # Also ultra-strict C2b excluding UBC & RGS1 (just to check translation/immediate-regulator sensitivity)
    c2b_28_nostress = [g for g in c2b_30 if g not in {"RGS1", "UBC"}]
    c2a_21_notrans = [g for g in c2a_nogate if g not in {"EEF2", "RACK1", "PABPC1", "EIF2S3", "EIF3E"}]

    assert len(c2b_nogate) == 30, f"Unexpected gating gene in C2b_30: {set(c2b_30) & GATING_GENES}"
    print(f"[Genes] C2b_30 (0 gating overlap): {len(c2b_30)}; C2a_30: {len(c2a_30)}; C2a_26_NoGating: {len(c2a_nogate)}")
    print(f"[Genes] Overlap C2a_30 & Gating: {sorted(set(c2a_30) & GATING_GENES)}")
    return r7_params, c2b_30, c2a_30, c2a_nogate, c2b_28_nostress, c2a_21_notrans


def get_target_genes(r7_params, c2b_30, c2a_30):
    core = {
        "CD3D", "CD3E", "CD3G", "TRAC", "CD4", "CD40LG", "CD8A", "CD8B",
        "TCF7", "LEF1", "CCR7", "SELL", "IL7R", "MAL", "LTB", "CD27", "CD28",
        "CD69", "FAS", "XCL1", "GZMK", "GZMB", "GZMH", "GZMA", "PRF1", "GNLY",
        "NKG7", "CCL5", "IFNG", "NR4A1", "FOS", "RGS1", "PRDM1", "ID2", "GATA3",
        "ARID5B", "ALOX5AP", "IL32", "S100A4", "CD99", "CD2", "KLF2", "FOXP1",
    }
    return sorted(core | set(r7_params["genes"]) | set(c2b_30) | set(c2a_30))


# ===================== LOADERS WITH FULL DEPTH & NON-INTEGER AUDIT =====================

def load_gse330825_full(target_genes):
    d330 = DL / "gse330825"
    tgt_set = set(target_genes)
    meta_all, cp_all, raw_all = [], [], []
    audit_rows = []

    for pref in ["AB", "AP", "BB", "BP", "C", "D", "E", "F"]:
        m_df = pd.read_csv(d330 / f"GSE330825_{pref}_cell_metadata.tsv.gz", sep="\t")
        with gzip.open(d330 / f"GSE330825_{pref}_barcodes.tsv.gz", "rt", encoding="utf-8") as f:
            bcs = [l.strip() for l in f if l.strip()]
        with gzip.open(d330 / f"GSE330825_{pref}_features.tsv.gz", "rt", encoding="utf-8") as f:
            genes = [l.rstrip("\n").split("\t")[1] if "\t" in l else l.strip() for l in f if l.strip()]

        bc_to_idx = {}
        for i, b in enumerate(bcs):
            bc_to_idx[b] = i
            bc_to_idx[f"{pref}_{b}"] = i
        m_df["col_idx"] = [bc_to_idx[str(b)] for b in m_df["barcode"]]

        row_to_gene = {gi: g for gi, g in enumerate(genes, start=1) if g in tgt_set}
        pres_genes = sorted(set(row_to_gene.values()))
        n_bcs = len(bcs)
        tot_umi = np.zeros(n_bcs, dtype=float)
        n_genes_gt0 = np.zeros(n_bcs, dtype=int)
        n_genes_ge05 = np.zeros(n_bcs, dtype=int)
        gcounts = {g: np.zeros(n_bcs, dtype=float) for g in pres_genes}

        n_entries = 0
        n_nonint = 0
        n_tiny = 0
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
                if val > 0:
                    n_entries += 1
                    if abs(val - round(val)) > 1e-6:
                        n_nonint += 1
                    if val < 0.5:
                        n_tiny += 1
                    tot_umi[ci] += val
                    n_genes_gt0[ci] += 1
                    if val >= 0.5:
                        n_genes_ge05[ci] += 1
                    if gi in row_to_gene:
                        gcounts[row_to_gene[gi]][ci] += val

        keep_ci = m_df["col_idx"].to_numpy(dtype=int)
        denom = np.maximum(tot_umi[keep_ci], 1.0)
        raw_sub = pd.DataFrame({g: gcounts[g][keep_ci] for g in pres_genes}, index=m_df["barcode"])
        cp_sub = pd.DataFrame({g: np.log1p(gcounts[g][keep_ci] / denom * 10000.0) for g in pres_genes}, index=m_df["barcode"])

        m_df["total_umi"] = tot_umi[keep_ci]
        m_df["n_genes_gt0"] = n_genes_gt0[keep_ci]
        m_df["n_genes_ge05"] = n_genes_ge05[keep_ci]
        m_df["file_prefix"] = pref
        audit_rows.append({
            "cohort": "GSE330825_Carotid",
            "file": pref,
            "n_nonzero_entries": n_entries,
            "frac_noninteger": n_nonint / max(n_entries, 1),
            "frac_tiny_lt0p5": n_tiny / max(n_entries, 1),
        })
        meta_all.append(m_df.set_index("barcode"))
        raw_all.append(raw_sub)
        cp_all.append(cp_sub)
        print(f"  [GSE330825] {pref}: n={len(m_df)}, med_umi={np.median(tot_umi[keep_ci]):.0f}, med_nnz={np.median(n_genes_gt0[keep_ci]):.0f}, tiny<0.5={n_tiny/max(n_entries,1):.3f}")

    return pd.concat(meta_all), pd.concat(raw_all).fillna(0.0), pd.concat(cp_all).fillna(0.0), pd.DataFrame(audit_rows)


def load_gse196943_full(target_genes):
    p = DL / "gse196943" / "GSE196943_counts_matrix.txt.gz"
    tgt_set = set(target_genes)
    n_nonint = 0
    n_entries = 0
    with gzip.open(p, "rt", encoding="utf-8", errors="replace") as f:
        bcs = [c.strip('"') for c in f.readline().strip().split()]
        n_cells = len(bcs)
        tot_umi = np.zeros(n_cells, dtype=float)
        n_genes_gt0 = np.zeros(n_cells, dtype=int)
        gcounts = {}
        for line in f:
            parts = line.rstrip("\n").split()
            if len(parts) < n_cells + 1:
                continue
            gene = parts[0].strip('"')
            vals = np.fromiter((float(x) for x in parts[1 : n_cells + 1]), dtype=float, count=n_cells)
            pos = vals > 0
            n_entries += int(np.sum(pos))
            if np.any(np.abs(vals[pos] - np.round(vals[pos])) > 1e-6):
                n_nonint += int(np.sum(np.abs(vals[pos] - np.round(vals[pos])) > 1e-6))
            tot_umi += vals
            n_genes_gt0 += pos.astype(int)
            if gene in tgt_set:
                gcounts[gene] = vals

    pids = [b.split("_")[1] for b in bcs]
    tissues = [b.split("_")[2].capitalize() for b in bcs]
    meta = pd.DataFrame({
        "PID": pids, "PB": tissues, "total_umi": tot_umi,
        "n_genes_gt0": n_genes_gt0, "n_genes_ge05": n_genes_gt0,
    }, index=bcs)
    denom = np.maximum(tot_umi, 1.0)
    raw = pd.DataFrame(gcounts, index=bcs)
    cp = pd.DataFrame({g: np.log1p(v / denom * 10000.0) for g, v in gcounts.items()}, index=bcs)
    audit = pd.DataFrame([{
        "cohort": "GSE196943_Coronary",
        "file": "GSE196943_counts_matrix.txt.gz",
        "n_nonzero_entries": n_entries,
        "frac_noninteger": n_nonint / max(n_entries, 1),
        "frac_tiny_lt0p5": 0.0,
    }])
    print(f"  [GSE196943] n={n_cells}, nonint={n_nonint/max(n_entries,1):.5f}, med_umi={np.median(tot_umi):.0f}, med_nnz={np.median(n_genes_gt0):.0f}")
    return meta, raw, cp, audit


# ===================== SCORING =====================

def score_cells(cp_df, raw_df, r7_params, c2b_30, c2a_30, c2a_nogate, c2b_28, c2a_21, det_thr=0.0):
    cols = set(cp_df.columns)
    n = len(cp_df)
    out = pd.DataFrame(index=cp_df.index)

    logit = np.full(n, r7_params["intercept"], dtype=float)
    for g in r7_params["genes"]:
        if g in cols:
            x = cp_df[g].to_numpy(dtype=float, copy=True)
            sd = r7_params["ref_sd"][g]
            z = (x - r7_params["ref_mean"][g]) / (sd if sd > 1e-8 else 1.0)
            logit += r7_params["beta"][g] * z
    out["R7_C2_logit"] = logit
    out["is_C2_R7frozen"] = (logit >= r7_params["threshold_logit"]).astype(int)

    def pos(g, thr=det_thr):
        if g not in raw_df.columns:
            return np.zeros(n, dtype=bool)
        arr = raw_df[g].to_numpy(dtype=float)
        return (arr > 0.0) if thr == 0.0 else (arr >= thr)

    tcf7_p = pos("TCF7")
    mem_any = pos("CCR7") | pos("LEF1") | pos("SELL") | pos("IL7R")
    naive_any = pos("CCR7") | pos("LEF1") | pos("SELL")
    cyto_any = pos("GZMB") | pos("PRF1") | pos("GNLY")
    gzmk_p = pos("GZMK")

    out["is_C2_AdaptedRule"] = (tcf7_p & mem_any & (~cyto_any)).astype(int)
    out["is_PureNaive_RNA"] = (tcf7_p & naive_any & (~gzmk_p) & (~cyto_any)).astype(int)
    out["is_TCF7_GZMK_EarlyMem"] = (tcf7_p & gzmk_p & (~cyto_any)).astype(int)
    out["is_NonC2_GZMK_Mem"] = ((~tcf7_p) & gzmk_p & (~cyto_any)).astype(int)
    out["is_CytoEff_RNA"] = cyto_any.astype(int)
    out["is_GZMK_pos"] = gzmk_p.astype(int)
    out["is_CD69_pos"] = pos("CD69").astype(int)

    def m_g(gl):
        pres = [g for g in gl if g in cols]
        return cp_df[pres].mean(axis=1).to_numpy(dtype=float, copy=True)

    out["C2b_up_30"] = m_g(c2b_30)
    out["C2a_up_30"] = m_g(c2a_30)
    out["C2a_up_26_NoGating"] = m_g(c2a_nogate)
    out["C2b_minus_C2a_30v30"] = out["C2b_up_30"] - out["C2a_up_30"]
    out["C2b_minus_C2a_NoGating"] = out["C2b_up_30"] - out["C2a_up_26_NoGating"]
    out["C2b_up_28_NoRGS1UBC"] = m_g(c2b_28)
    out["C2a_up_21_NoGateNoTrans"] = m_g(c2a_21)
    out["C2b_minus_C2a_UltraClean"] = out["C2b_up_28_NoRGS1UBC"] - out["C2a_up_21_NoGateNoTrans"]
    out["Naive_Core_4g"] = m_g(["TCF7", "LEF1", "CCR7", "SELL"])
    for g in ["SELL", "CCR7", "LEF1", "TCF7", "CD69", "XCL1", "GZMK", "PRDM1", "ID2", "ARID5B", "ALOX5AP", "IL32", "RGS1", "S100A4"]:
        out[f"g_{g}"] = cp_df[g].to_numpy(dtype=float, copy=True) if g in cols else np.nan
    return out


# ===================== TIE-AWARE EXACT PAIRED STATISTICS =====================

def exact_paired_stats(case_vals, ctrl_vals, tol=1e-12):
    a = np.asarray(case_vals, dtype=float)
    b = np.asarray(ctrl_vals, dtype=float)
    d = a - b
    n = len(d)
    mean_d = float(np.mean(d))
    sd_d = float(np.std(d, ddof=1)) if n > 1 else np.nan
    dz = mean_d / sd_d if (n > 1 and sd_d > 1e-12) else (0.0 if n > 1 else np.nan)
    if n > 1 and sd_d > 1e-12:
        t_stat = mean_d / (sd_d / math.sqrt(n))
        p_t = float(t_pval_2sided(t_stat, n - 1))
    else:
        p_t = 1.0 if n > 1 else np.nan

    n_up = int(np.sum(d > tol))
    n_dn = int(np.sum(d < -tol))
    n_tie = n - n_up - n_dn
    n_nz = n_up + n_dn
    if n_nz > 0:
        k = min(n_up, n_dn)
        p_sign = min(sum(math.comb(n_nz, i) for i in range(k + 1)) * (0.5 ** n_nz) * 2.0, 1.0)
    else:
        p_sign = 1.0

    # Exact 2^n two-sided paired sign-flip randomization P-value (for n <= 16)
    if 1 <= n <= 16:
        obs = abs(mean_d)
        ge = 0
        tot = 2 ** n
        for signs in itertools.product((-1.0, 1.0), repeat=n):
            m = abs(float(np.mean(d * np.array(signs))))
            if m >= obs - 1e-12:
                ge += 1
        p_flip = ge / tot
    else:
        p_flip = np.nan

    return {
        "n_patients": n,
        "mean_plaque": float(np.mean(a)),
        "mean_blood": float(np.mean(b)),
        "mean_diff": mean_d,
        "paired_dz": dz,
        "n_up": n_up,
        "n_down": n_dn,
        "n_tie": n_tie,
        "direction_str": f"{n_up}↑/{n_dn}↓" + (f"/{n_tie}=" if n_tie > 0 else ""),
        "p_paired_t": p_t,
        "p_sign_noties": p_sign,
        "p_exact_signflip": p_flip,
    }


def eval_patient_table(df_cells, mask_col, metrics, cohort_label, stratum_label, min_cells=3):
    sub = df_cells[df_cells[mask_col] == 1] if mask_col is not None else df_cells
    per_pat = []
    for (pid, pb), g in sub.groupby(["PID", "PB"], sort=True):
        row = {
            "PID": pid, "PB": pb, "n_cells": len(g),
            "med_umi": float(np.median(g["total_umi"])),
            "med_nnz": float(np.median(g["n_genes_gt0"])),
            "mean_Naive_Core_4g": float(g["Naive_Core_4g"].mean()),
        }
        for m in metrics:
            row[m] = float(g[m].mean())
        per_pat.append(row)
    if not per_pat:
        return pd.DataFrame(), pd.DataFrame()
    pp = pd.DataFrame(per_pat)
    piv_n = pp.pivot(index="PID", columns="PB", values="n_cells")
    if "Plaque" not in piv_n.columns or "Blood" not in piv_n.columns:
        return pd.DataFrame(), pp
    valid = sorted([
        p for p in piv_n.dropna().index
        if piv_n.loc[p, "Plaque"] >= min_cells and piv_n.loc[p, "Blood"] >= min_cells
    ])
    if len(valid) < 2:
        return pd.DataFrame(), pp

    pp_valid = pp[pp["PID"].isin(valid)].copy()
    pp_valid["cohort"] = cohort_label
    pp_valid["stratum"] = stratum_label

    rows = []
    for m in metrics:
        piv = pp_valid.pivot(index="PID", columns="PB", values=m)
        st = exact_paired_stats(piv.loc[valid, "Plaque"], piv.loc[valid, "Blood"])
        st.update({
            "cohort": cohort_label,
            "stratum": stratum_label,
            "metric": m,
            "patients": ";".join(valid),
            "min_n_blood": int(piv_n.loc[valid, "Blood"].min()),
            "min_n_plaque": int(piv_n.loc[valid, "Plaque"].min()),
            "med_umi_blood": float(pp_valid[pp_valid["PB"] == "Blood"]["med_umi"].mean()),
            "med_umi_plaque": float(pp_valid[pp_valid["PB"] == "Plaque"]["med_umi"].mean()),
            "med_nnz_blood": float(pp_valid[pp_valid["PB"] == "Blood"]["med_nnz"].mean()),
            "med_nnz_plaque": float(pp_valid[pp_valid["PB"] == "Plaque"]["med_nnz"].mean()),
        })
        rows.append(st)
    res = pd.DataFrame(rows)
    return res, pp_valid


# ===================== 1:1 NEAREST-NEIGHBOR CALIPER MATCHING =====================

def match_cells_within_patient(df_sub, feat_cols, calipers, seed=20261129):
    """Exact greedy 1:1 nearest-neighbor matching between Blood and Plaque within each patient.
    Returns matched subset DataFrame with exact equal cell counts in Blood and Plaque per patient.
    """
    matched_parts = []
    for pid, g in df_sub.groupby("PID", sort=True):
        gb = g[g["PB"] == "Blood"]
        gp = g[g["PB"] == "Plaque"]
        if len(gb) < 3 or len(gp) < 3:
            continue
        # Match smaller side to larger side
        xb = gb[feat_cols].to_numpy(dtype=float)
        xp = gp[feat_cols].to_numpy(dtype=float)
        cal = np.array(calipers, dtype=float)

        # Pairwise scaled distance matrix (n_b x n_p)
        diff = np.abs(xb[:, None, :] - xp[None, :, :]) / cal[None, None, :]
        ok = np.all(diff <= 1.0, axis=2)
        dist = np.sqrt(np.mean(diff ** 2, axis=2))

        # Sort all valid pairs by ascending distance and greedily assign 1:1
        bi, pi = np.where(ok)
        if len(bi) == 0:
            continue
        order = np.argsort(dist[bi, pi], kind="mergesort")
        used_b, used_p = set(), set()
        sel_b, sel_p = [], []
        for idx in order:
            b_i, p_i = int(bi[idx]), int(pi[idx])
            if b_i not in used_b and p_i not in used_p:
                used_b.add(b_i)
                used_p.add(p_i)
                sel_b.append(b_i)
                sel_p.append(p_i)
        if len(sel_b) >= 3:
            matched_parts.append(gb.iloc[sel_b])
            matched_parts.append(gp.iloc[sel_p])
    if not matched_parts:
        return pd.DataFrame(columns=df_sub.columns)
    return pd.concat(matched_parts, axis=0)


# ===================== WITHIN-PATIENT OLS COVARIATE ADJUSTMENT =====================

def within_patient_ols_adjusted(df_cells, mask_col, outcomes, cov_cols, cohort_label, stratum_label, min_cells=5):
    """Fit per-patient OLS: y ~ 1 + is_Plaque + cov_cols, collect beta_Plaque per patient,
    then run exact patient-level one-sample t-test & sign-flip test on beta_Plaque!"""
    sub = df_cells[df_cells[mask_col] == 1] if mask_col is not None else df_cells
    per_pat_betas = {y: [] for y in outcomes}
    valid_pids = []
    for pid, g in sub.groupby("PID", sort=True):
        nb = int((g["PB"] == "Blood").sum())
        np_ = int((g["PB"] == "Plaque").sum())
        if nb < min_cells or np_ < min_cells:
            continue
        X_list = [np.ones(len(g), dtype=float), (g["PB"] == "Plaque").to_numpy(dtype=float)]
        for c in cov_cols:
            v = g[c].to_numpy(dtype=float)
            sd = np.std(v)
            X_list.append((v - np.mean(v)) / (sd if sd > 1e-8 else 1.0))
        X = np.column_stack(X_list)
        # Check rank
        if np.linalg.matrix_rank(X) < 2:
            continue
        valid_pids.append(pid)
        for y in outcomes:
            yv = g[y].to_numpy(dtype=float)
            beta, *_ = np.linalg.lstsq(X, yv, rcond=None)
            per_pat_betas[y].append(float(beta[1]))
    if len(valid_pids) < 2:
        return pd.DataFrame(), pd.DataFrame()

    rows = []
    pat_rows = []
    for y in outcomes:
        bvec = np.array(per_pat_betas[y], dtype=float)
        st = exact_paired_stats(bvec, np.zeros_like(bvec))
        st.update({
            "cohort": cohort_label,
            "stratum": stratum_label,
            "covariates": "+".join(cov_cols),
            "metric": y,
            "patients": ";".join(valid_pids),
        })
        rows.append(st)
        for pid, bv in zip(valid_pids, bvec):
            pat_rows.append({"cohort": cohort_label, "stratum": stratum_label, "covariates": "+".join(cov_cols),
                             "metric": y, "PID": pid, "beta_Plaque_adj": bv})
    return pd.DataFrame(rows), pd.DataFrame(pat_rows)


# ===================== EXACT BINOMIAL UMI DOWNSAMPLING (CORONARY INTEGER COUNTS) =====================

def run_coronary_downsampling(meta_cor, raw_cor, r7_params, c2b_30, c2a_30, c2a_nogate, c2b_28, c2a_21, target_umi=1500, n_rep=5):
    """Exact binomial thinning of every paired coronary cell with total_umi >= target_umi to exact target_umi."""
    paired_mask = meta_cor["PID"].isin(["F", "J", "K"])
    m_sub = meta_cor[paired_mask].copy()
    r_sub = raw_cor.loc[m_sub.index].copy()

    # Keep strict CD8 cells with total_umi >= target_umi
    keep = m_sub["total_umi"] >= target_umi
    m_sub = m_sub[keep].copy()
    r_sub = r_sub.loc[m_sub.index].copy()
    probs = (target_umi / m_sub["total_umi"].to_numpy(dtype=float))[:, None]
    mat = np.round(r_sub.to_numpy(dtype=float)).astype(np.int64)
    cols = list(r_sub.columns)

    rep_results = []
    for rep in range(n_rep):
        rng = np.random.default_rng(20261129 + rep * 97)
        ds_mat = rng.binomial(mat, np.clip(probs, 0.0, 1.0)).astype(float)
        ds_raw = pd.DataFrame(ds_mat, index=r_sub.index, columns=cols)
        ds_cp = pd.DataFrame(np.log1p(ds_mat / float(target_umi) * 10000.0), index=r_sub.index, columns=cols)
        sc = score_cells(ds_cp, ds_raw, r7_params, c2b_30, c2a_30, c2a_nogate, c2b_28, c2a_21)
        df_rep = pd.concat([m_sub[["PID", "PB", "total_umi", "n_genes_gt0"]], sc], axis=1)
        df_rep["total_umi"] = float(target_umi)
        for strat_name, mcol in [
            ("Downsampled1500_AllStrictCD8", None),
            ("Downsampled1500_AdaptedRule", "is_C2_AdaptedRule"),
            ("Downsampled1500_R7frozen", "is_C2_R7frozen"),
            ("Downsampled1500_PureNaive", "is_PureNaive_RNA"),
            ("Downsampled1500_TCF7_GZMK_EarlyMem", "is_TCF7_GZMK_EarlyMem"),
        ]:
            sub = df_rep[df_rep[mcol] == 1] if mcol else df_rep
            for (pid, pb), g in sub.groupby(["PID", "PB"]):
                rep_results.append({
                    "rep": rep, "stratum": strat_name, "PID": pid, "PB": pb, "n_cells": len(g),
                    "C2b_up_30": g["C2b_up_30"].mean(),
                    "C2a_up_30": g["C2a_up_30"].mean(),
                    "C2a_up_26_NoGating": g["C2a_up_26_NoGating"].mean(),
                    "C2b_minus_C2a_30v30": g["C2b_minus_C2a_30v30"].mean(),
                    "C2b_minus_C2a_NoGating": g["C2b_minus_C2a_NoGating"].mean(),
                    "g_CD69": g["g_CD69"].mean(),
                    "is_CD69_pos": g["is_CD69_pos"].mean() * 100.0,
                    "g_XCL1": g["g_XCL1"].mean(),
                    "g_SELL": g["g_SELL"].mean(),
                })
    rep_df = pd.DataFrame(rep_results)
    # Average across the 5 thinning replicates per (stratum, PID, PB), then run patient-level paired test!
    avg = rep_df.groupby(["stratum", "PID", "PB"], as_index=False).mean(numeric_only=True)
    out_rows = []
    for strat, gs in avg.groupby("stratum"):
        piv_n = gs.pivot(index="PID", columns="PB", values="n_cells")
        if "Plaque" not in piv_n.columns or "Blood" not in piv_n.columns:
            continue
        valid = sorted([p for p in piv_n.dropna().index if piv_n.loc[p, "Plaque"] >= 3 and piv_n.loc[p, "Blood"] >= 3])
        if len(valid) < 2:
            continue
        for m in ["C2b_up_30", "C2a_up_30", "C2a_up_26_NoGating", "C2b_minus_C2a_30v30", "C2b_minus_C2a_NoGating",
                  "g_CD69", "is_CD69_pos", "g_XCL1", "g_SELL"]:
            piv = gs.pivot(index="PID", columns="PB", values=m)
            st = exact_paired_stats(piv.loc[valid, "Plaque"], piv.loc[valid, "Blood"])
            st.update({
                "cohort": "GSE196943_Coronary_Downsampled1500UMI",
                "stratum": strat,
                "metric": m,
                "patients": ";".join(valid),
                "mean_n_blood": float(piv_n.loc[valid, "Blood"].mean()),
                "mean_n_plaque": float(piv_n.loc[valid, "Plaque"].mean()),
            })
            out_rows.append(st)
    return pd.DataFrame(out_rows), avg


# ===================== MAIN =====================

def main():
    r7_params, c2b_30, c2a_30, c2a_nogate, c2b_28, c2a_21 = load_frozen_models()
    tgt = get_target_genes(r7_params, c2b_30, c2a_30)

    print("\n=== Loading GSE330825 (Carotid) ===")
    m330, r330, c330, aud330 = load_gse330825_full(tgt)
    # Apply EXACT same strict RNA-pure CD8 filter as v1
    is_author_cd8 = m330["celltype"].astype(str).str.startswith("CD8")
    strict_cd8_330 = is_author_cd8 & ((r330["CD8A"] > 0) | (r330["CD8B"] > 0)) & (r330["CD4"] == 0)
    m330_s = m330[strict_cd8_330].copy()
    r330_s = r330.loc[m330_s.index]
    c330_s = c330.loc[m330_s.index]
    m330_s["PID"] = m330_s["PID"].astype(str)
    m330_s["PB"] = m330_s["PB"].astype(str)
    m330_s["log10_umi"] = np.log10(np.maximum(m330_s["total_umi"], 1.0))
    m330_s["log10_nnz"] = np.log10(np.maximum(m330_s["n_genes_gt0"], 1.0))

    print("\n=== Loading GSE196943 (Coronary) ===")
    m196, r196, c196, aud196 = load_gse196943_full(tgt)
    cd3_p = (r196["CD3D"] > 0) | (r196["CD3E"] > 0) | (r196["TRAC"] > 0)
    strict_cd8_196 = cd3_p & ((r196["CD8A"] > 0) | (r196["CD8B"] > 0)) & (r196["CD4"] == 0) & (r196["CD40LG"] == 0)
    m196_s = m196[strict_cd8_196].copy()
    r196_s = r196.loc[m196_s.index]
    c196_s = c196.loc[m196_s.index]
    m196_s["log10_umi"] = np.log10(np.maximum(m196_s["total_umi"], 1.0))
    m196_s["log10_nnz"] = np.log10(np.maximum(m196_s["n_genes_gt0"], 1.0))
    print(f"  [Coronary Denominators] Total strict CD8={len(m196_s)} = Plaque {(m196_s['PB']=='Plaque').sum()} (12 plaques) + Blood {(m196_s['PB']=='Blood').sum()} (3 blood)")

    # Save matrix audit + per-patient depth audit
    aud = pd.concat([aud330, aud196], ignore_index=True)
    aud.to_csv(TAB / "D1a_Matrix_Numeric_Audit.csv", index=False)

    # Score cells (default >0) + sensitivity (>=0.5 for GSE330825)
    sc330 = score_cells(c330_s, r330_s, r7_params, c2b_30, c2a_30, c2a_nogate, c2b_28, c2a_21, det_thr=0.0)
    sc330_05 = score_cells(c330_s, r330_s, r7_params, c2b_30, c2a_30, c2a_nogate, c2b_28, c2a_21, det_thr=0.5)
    sc196 = score_cells(c196_s, r196_s, r7_params, c2b_30, c2a_30, c2a_nogate, c2b_28, c2a_21, det_thr=0.0)

    df330 = pd.concat([m330_s[["PID", "PB", "celltype", "total_umi", "n_genes_gt0", "n_genes_ge05", "log10_umi", "log10_nnz"]], sc330], axis=1)
    df330["is_C2_AdaptedRule_ge05"] = sc330_05["is_C2_AdaptedRule"]
    df330["is_Author_TN"] = (df330["celltype"] == "CD8 TN").astype(int)
    df330["is_Author_TM"] = (df330["celltype"] == "CD8 TM").astype(int)
    df330["is_Author_Tc1DM"] = (df330["celltype"] == "CD8 Tc1DM").astype(int)
    df330["is_Author_TCTLDM"] = (df330["celltype"] == "CD8 TCTLDM").astype(int)
    df330["is_Author_TM_TCF7pos"] = ((df330["celltype"] == "CD8 TM") & (r330_s["TCF7"] > 0)).astype(int)

    df196_paired = pd.concat([m196_s[m196_s["PID"].isin(["F", "J", "K"])][["PID", "PB", "total_umi", "n_genes_gt0", "n_genes_ge05", "log10_umi", "log10_nnz"]],
                              sc196.loc[m196_s["PID"].isin(["F", "J", "K"])]], axis=1)

    # Combined dataframe (unique PID labels)
    c_car = df330.copy()
    c_car["PID"] = "Car_" + c_car["PID"]
    c_cor = df196_paired.copy()
    c_cor["PID"] = "Cor_" + c_cor["PID"]
    common_cols = sorted(set(c_car.columns) & set(c_cor.columns))
    df_comb = pd.concat([c_car[common_cols], c_cor[common_cols]], axis=0)

    # Depth audit per patient x compartment
    depth_rows = []
    for coh, dfx in [("GSE330825_Carotid", df330), ("GSE196943_Coronary", df196_paired)]:
        for (pid, pb), g in dfx.groupby(["PID", "PB"], sort=True):
            g_ad = g[g["is_C2_AdaptedRule"] == 1]
            depth_rows.append({
                "cohort": coh, "PID": pid, "PB": pb,
                "n_strict_CD8": len(g),
                "med_umi_allCD8": float(np.median(g["total_umi"])),
                "med_nnz_allCD8": float(np.median(g["n_genes_gt0"])),
                "n_AdaptedRule": len(g_ad),
                "med_umi_AdaptedRule": float(np.median(g_ad["total_umi"])) if len(g_ad) else np.nan,
                "med_nnz_AdaptedRule": float(np.median(g_ad["n_genes_gt0"])) if len(g_ad) else np.nan,
                "n_R7frozen": int(g["is_C2_R7frozen"].sum()),
                "pct_R7frozen": float(g["is_C2_R7frozen"].mean() * 100.0),
            })
    pd.DataFrame(depth_rows).to_csv(TAB / "D1b_PerPatient_Depth_And_Counts.csv", index=False)

    CORE_METRICS = [
        "C2b_up_30",
        "C2b_up_28_NoRGS1UBC",
        "C2a_up_30",
        "C2a_up_26_NoGating",
        "C2a_up_21_NoGateNoTrans",
        "C2b_minus_C2a_30v30",
        "C2b_minus_C2a_NoGating",
        "C2b_minus_C2a_UltraClean",
        "Naive_Core_4g",
        "g_SELL", "g_CD69", "g_XCL1", "g_GZMK",
        "g_PRDM1", "g_ID2", "g_ARID5B", "g_ALOX5AP", "g_IL32", "g_RGS1", "g_S100A4",
    ]

    all_res = []
    all_pp = []

    def run_block(dfx, mcol, coh_lbl, str_lbl, min_cells=3):
        r, pp = eval_patient_table(dfx, mcol, CORE_METRICS, coh_lbl, str_lbl, min_cells=min_cells)
        if len(r):
            all_res.append(r)
        if len(pp):
            all_pp.append(pp)

    # ---------- LAYER 1: UNADJUSTED BASELINE + SOUPX >=0.5 SENSITIVITY ----------
    print("\n=== Layer 1: Unadjusted Decomposed Baseline ===")
    for coh_lbl, dfx in [("GSE196943_Coronary", df196_paired), ("GSE330825_Carotid", df330), ("Combined_Carotid_Coronary", df_comb)]:
        run_block(dfx, None, coh_lbl, "L1_All_Strict_CD8")
        run_block(dfx, "is_C2_AdaptedRule", coh_lbl, "L1_AdaptedRule_TCF7")
        run_block(dfx, "is_C2_R7frozen", coh_lbl, "L1_R7frozen_41g")
    run_block(df330, "is_C2_AdaptedRule_ge05", "GSE330825_Carotid", "L1_AdaptedRule_SoupX_ge0p5")

    # ---------- LAYER 2: SAME-CELL-STATE STRATIFICATION (WITH NEIGHBORING CONTROLS) ----------
    print("\n=== Layer 2: Same-Cell-State Stratification ===")
    # Carotid author-annotated states
    for col, lbl in [
        ("is_Author_TN", "L2_Carotid_Author_CD8_TN_Naive"),
        ("is_Author_TM", "L2_Carotid_Author_CD8_TM_Memory"),
        ("is_Author_TM_TCF7pos", "L2_Carotid_Author_CD8_TM_TCF7pos"),
        ("is_Author_Tc1DM", "L2_Carotid_Author_CD8_Tc1DM_Ctrl"),
        ("is_Author_TCTLDM", "L2_Carotid_Author_CD8_TCTLDM_Ctrl"),
    ]:
        run_block(df330, col, "GSE330825_Carotid", lbl, min_cells=3)

    # Symmetric RNA states in Coronary, Carotid, and Combined
    for coh_lbl, dfx in [("GSE196943_Coronary", df196_paired), ("GSE330825_Carotid", df330), ("Combined_Carotid_Coronary", df_comb)]:
        run_block(dfx, "is_PureNaive_RNA", coh_lbl, "L2_Symmetric_PureNaive_NoGZMK")
        run_block(dfx, "is_TCF7_GZMK_EarlyMem", coh_lbl, "L2_Symmetric_TCF7pos_GZMKpos_EarlyMem")
        run_block(dfx, "is_NonC2_GZMK_Mem", coh_lbl, "L2_Neighbor_NonC2_GZMK_Mem_Ctrl")
        run_block(dfx, "is_CytoEff_RNA", coh_lbl, "L2_Neighbor_CytoEff_Ctrl")

    # ---------- LAYER 3: 1:1 CALIPER MATCHING (DEPTH ONLY & JOINT STATE + DEPTH) ----------
    print("\n=== Layer 3: Strict 1:1 Within-Patient Matching (Depth & Joint State+Depth) ===")
    for coh_lbl, dfx in [("GSE196943_Coronary", df196_paired), ("GSE330825_Carotid", df330), ("Combined_Carotid_Coronary", df_comb)]:
        # 3a: Depth-matched inside AdaptedRule (caliper ±0.20 log10 UMI ~ 1.58x, ±0.20 log10 nnz)
        m_ad_d = match_cells_within_patient(dfx[dfx["is_C2_AdaptedRule"] == 1], ["log10_umi", "log10_nnz"], [0.20, 0.20])
        run_block(m_ad_d, None, coh_lbl, "L3a_MatchedDepth_AdaptedRule")

        # 3b: Depth-matched inside R7frozen
        m_r7_d = match_cells_within_patient(dfx[dfx["is_C2_R7frozen"] == 1], ["log10_umi", "log10_nnz"], [0.20, 0.20])
        run_block(m_r7_d, None, coh_lbl, "L3a_MatchedDepth_R7frozen")

        # 3c: Depth-matched inside PureNaive
        m_pn_d = match_cells_within_patient(dfx[dfx["is_PureNaive_RNA"] == 1], ["log10_umi", "log10_nnz"], [0.20, 0.20])
        run_block(m_pn_d, None, coh_lbl, "L3a_MatchedDepth_PureNaive")

        # 3d: JOINT State + Depth matching inside AdaptedRule (Naive_Core_4g ±0.35, exact GZMK status, depth ±0.25)
        m_ad_sd = match_cells_within_patient(
            dfx[dfx["is_C2_AdaptedRule"] == 1],
            ["Naive_Core_4g", "is_GZMK_pos", "log10_umi", "log10_nnz"],
            [0.35, 0.01, 0.25, 0.25],
        )
        run_block(m_ad_sd, None, coh_lbl, "L3b_MatchedStateAndDepth_AdaptedRule")

        # 3e: JOINT State + Depth matching across ALL Strict CD8 (holding Naive_Core_4g, GZMK, Cyto, and Depth identical!)
        m_all_sd = match_cells_within_patient(
            dfx,
            ["Naive_Core_4g", "is_GZMK_pos", "is_CytoEff_RNA", "log10_umi", "log10_nnz"],
            [0.25, 0.01, 0.01, 0.15, 0.15],
        )
        run_block(m_all_sd, None, coh_lbl, "L3b_MatchedStateAndDepth_AllStrictCD8")

    # Depth-matched inside Carotid Author CD8 TM & Author CD8 TN
    m_tm_d = match_cells_within_patient(df330[df330["is_Author_TM"] == 1], ["log10_umi", "log10_nnz"], [0.20, 0.20])
    run_block(m_tm_d, None, "GSE330825_Carotid", "L3a_MatchedDepth_Author_CD8_TM")
    m_tn_d = match_cells_within_patient(df330[df330["is_Author_TN"] == 1], ["log10_umi", "log10_nnz"], [0.20, 0.20])
    run_block(m_tn_d, None, "GSE330825_Carotid", "L3a_MatchedDepth_Author_CD8_TN")

    res_df = pd.concat(all_res, ignore_index=True)
    # BH-FDR within each (cohort, stratum) block for the 8 core summary scores
    res_df["BH_FDR_block"] = np.nan
    for (coh, st), idx in res_df.groupby(["cohort", "stratum"]).groups.items():
        res_df.loc[idx, "BH_FDR_block"] = bh_fdr(res_df.loc[idx, "p_paired_t"].to_numpy())
    res_df.to_csv(TAB / "D2_Deconfounded_Stratified_And_Matched_Tests.csv", index=False)
    pd.concat(all_pp, ignore_index=True).to_csv(TAB / "D2b_PerPatient_Deconfounded_Details.csv", index=False)

    # ---------- LAYER 4A: WITHIN-PATIENT OLS COVARIATE ADJUSTMENT ----------
    print("\n=== Layer 4a: Within-Patient OLS Covariate Adjustment ===")
    ols_outcomes = ["C2b_up_30", "C2b_up_28_NoRGS1UBC", "C2a_up_26_NoGating", "C2b_minus_C2a_NoGating",
                    "C2b_minus_C2a_UltraClean", "g_CD69", "g_XCL1", "g_PRDM1", "g_ID2", "g_ALOX5AP", "g_IL32"]
    ols_all, ols_pats = [], []
    for coh_lbl, dfx in [("GSE196943_Coronary", df196_paired), ("GSE330825_Carotid", df330), ("Combined_Carotid_Coronary", df_comb)]:
        for mcol, slbl, covs in [
            ("is_C2_AdaptedRule", "L4_OLS_AdaptedRule_AdjDepth", ["log10_umi", "log10_nnz"]),
            ("is_C2_AdaptedRule", "L4_OLS_AdaptedRule_AdjDepthAndState", ["log10_umi", "log10_nnz", "Naive_Core_4g", "is_GZMK_pos"]),
            (None, "L4_OLS_AllCD8_AdjDepthAndState", ["log10_umi", "log10_nnz", "Naive_Core_4g", "is_GZMK_pos", "is_CytoEff_RNA"]),
        ]:
            r, p = within_patient_ols_adjusted(dfx, mcol, ols_outcomes, covs, coh_lbl, slbl, min_cells=4)
            if len(r):
                ols_all.append(r)
            if len(p):
                ols_pats.append(p)
    ols_df = pd.concat(ols_all, ignore_index=True)
    ols_df.to_csv(TAB / "D3_WithinPatient_OLS_Adjusted_PlaqueEffect.csv", index=False)
    pd.concat(ols_pats, ignore_index=True).to_csv(TAB / "D3b_WithinPatient_OLS_PerPatient_Betas.csv", index=False)

    # ---------- LAYER 4B: EXACT UMI DOWNSAMPLING ON CORONARY INTEGER COUNTS ----------
    print("\n=== Layer 4b: Exact Uniform 1,500-UMI Downsampling (Coronary GSE196943) ===")
    ds_res, ds_pp = run_coronary_downsampling(m196_s, r196_s, r7_params, c2b_30, c2a_30, c2a_nogate, c2b_28, c2a_21, target_umi=1500, n_rep=5)
    ds_res.to_csv(TAB / "D4_Coronary_Downsampled1500UMI_Tests.csv", index=False)
    ds_pp.to_csv(TAB / "D4b_Coronary_Downsampled1500UMI_PerPatient.csv", index=False)

    # ---------- CONCISE CONSOLE DIGEST ----------
    print("\n" + "=" * 95)
    print("DECISIVE DIGEST: UNGATED C2b_up_30 (Plaque vs Blood) ACROSS ALL DECONFOUNDING LAYERS")
    print("=" * 95)
    key = res_df[res_df["metric"].isin(["C2b_up_30", "C2b_up_28_NoRGS1UBC", "C2a_up_26_NoGating", "C2b_minus_C2a_NoGating"])]
    for (coh, strat), g in key.groupby(["cohort", "stratum"], sort=False):
        r_b = g[g["metric"] == "C2b_up_30"].iloc[0]
        r_a = g[g["metric"] == "C2a_up_26_NoGating"].iloc[0]
        r_d = g[g["metric"] == "C2b_minus_C2a_NoGating"].iloc[0]
        print(
            f"{coh:25s} | {strat:36s} | n={r_b['n_patients']} "
            f"| C2b_30: {r_b['mean_diff']:+.3f} ({r_b['direction_str']}, P={r_b['p_paired_t']:.4f}, flip={r_b['p_exact_signflip']:.4f}) "
            f"| C2a_26: {r_a['mean_diff']:+.3f} ({r_a['direction_str']}, P={r_a['p_paired_t']:.4f}) "
            f"| NetNoGate: {r_d['mean_diff']:+.3f} ({r_d['direction_str']}, P={r_d['p_paired_t']:.4f})"
        )

    print("\n--- OLS ADJUSTED (Within-Patient Covariate Regression) ---")
    for _, r in ols_df[ols_df["metric"].isin(["C2b_up_30", "C2b_up_28_NoRGS1UBC", "C2a_up_26_NoGating", "C2b_minus_C2a_NoGating"])].iterrows():
        print(f"{r['cohort']:25s} | {r['stratum']:36s} | {r['metric']:22s} | n={r['n_patients']} | beta={r['mean_diff']:+.3f} ({r['direction_str']}, P={r['p_paired_t']:.4f}, flip={r['p_exact_signflip']:.4f})")

    print("\n--- CORONARY EXACT 1500-UMI DOWNSAMPLING ---")
    for _, r in ds_res[ds_res["metric"].isin(["C2b_up_30", "C2a_up_26_NoGating", "C2b_minus_C2a_NoGating", "is_CD69_pos", "g_XCL1"])].iterrows():
        print(f"{r['stratum']:34s} | {r['metric']:22s} | n={r['n_patients']} | {r['mean_blood']:.3f}->{r['mean_plaque']:.3f} ({r['direction_str']}, P={r['p_paired_t']:.4f})")


if __name__ == "__main__":
    main()
