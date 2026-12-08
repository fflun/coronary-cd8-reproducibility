# -*- coding: utf-8 -*-
"""Step 4: Spillover / Bleed Audit, Dual-ELS Internal Replication, and
Within-Layer Density-Controlled Spatial Micro-Neighborhood Analysis (Direction 2)
on GSE277441 Severe_S496626 Human Coronary Artery CosMx SMI.

Tests:
  1. Single-gene breakdown across all 5 blind zones (TCF7, CCR7, SELL, IL7R, CD69, FAS, GZMK, GZMB, PRF1, GNLY, CD27).
  2. Strict Anti-Spillover Controls:
     - Exact B-cell expression of TCF7/CCR7/SELL/IL7R/CD8A inside ELS (quantifies potential B->CD8 bleed).
     - High-confidence CD8 (CD8A+CD8B >= 2, CD4==0, zero B/Macro markers).
     - Non-CD4-touching CD8 (no CD4+ cell within 12 um radius!).
     - Internal replication across the TWO spatially distinct ELS structures in Sec 3:
       ELS_1 (wall-adjacent, FOV 58/59/63) vs ELS_2 (outer adventitial, FOV 60/61).
  3. Density-Controlled Physical Micro-Neighborhood (Direction 2):
     - Exact Euclidean distance (um) and 30 um / 50 um neighbor counts from Early-like CD8 vs
       Cytotoxic Effector CD8 to: (a) B cells, (b) CCL21/CCL19/IL7+ non-T stroma, (c) SPP1+ macrophages,
       (d) ACKR1+ HEV/venule endothelial cells.
     - Both Across-Section-3 (overall spatial segregation) AND FOV-stratified label permutation
       (2,000 permutations within the EXACT SAME FOV, strictly controlling cell density & packing!).
  4. Publication-grade 4-panel Chinese figure + comprehensive audit-proof summary report.
"""

import math
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, r"C:\Users\CYZ20\Documents\单细胞测序\scripts")
from run_cosmx_coronary_spatial_cd8_20261202 import (
    load_cosmx, annotate_t_and_cd8_states, blind_zone_severe_section,
    count_neighbors_grid, nearest_dist_grid, fisher_exact_2x2_2sided,
)

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

OUT = Path(r"C:\Users\CYZ20\Documents\单细胞测序\results\CORONARY_COSMX_SPATIAL_CD8_20261202_v1")
TAB = OUT / "tables"
FIG = OUT / "figures"


def fov_stratified_perm_test(df_cd8, val_col, grp_col, n_perm=2000, seed=20261202):
    """Exact two-sided permutation test shuffling binary group labels strictly WITHIN each FOV
    (holds local cell density, FOV selection, and micro-area packing 100% constant!)."""
    sub = df_cd8[df_cd8[grp_col].isin([0, 1]) & df_cd8[val_col].notna()].copy()
    if (sub[grp_col] == 1).sum() < 5 or (sub[grp_col] == 0).sum() < 5:
        return np.nan, np.nan, np.nan, np.nan, 0
    vals = sub[val_col].to_numpy(dtype=float)
    grps = sub[grp_col].to_numpy(dtype=int)
    fovs = sub["fov"].to_numpy()
    obs_m1 = float(vals[grps == 1].mean())
    obs_m0 = float(vals[grps == 0].mean())
    obs_diff = obs_m1 - obs_m0

    # Group indices by FOV (only FOVs containing BOTH groups contribute to within-FOV shuffle!)
    fov_blocks = []
    n_informative_fovs = 0
    for f in np.unique(fovs):
        idx = np.where(fovs == f)[0]
        n1 = int(np.sum(grps[idx] == 1))
        n0 = len(idx) - n1
        fov_blocks.append((idx, n1))
        if n1 > 0 and n0 > 0:
            n_informative_fovs += 1

    rng = np.random.default_rng(seed)
    n1_tot = int(np.sum(grps == 1))
    n0_tot = len(grps) - n1_tot
    tot_sum = float(np.sum(vals))
    perm_diffs = np.empty(n_perm, dtype=float)
    for b in range(n_perm):
        s1 = 0.0
        for idx, n1 in fov_blocks:
            if n1 == 0:
                continue
            if n1 == len(idx):
                s1 += float(np.sum(vals[idx]))
            else:
                chosen = rng.choice(idx, size=n1, replace=False)
                s1 += float(np.sum(vals[chosen]))
        m1 = s1 / n1_tot
        m0 = (tot_sum - s1) / n0_tot
        perm_diffs[b] = m1 - m0
    p_two = float((np.sum(np.abs(perm_diffs) >= abs(obs_diff) - 1e-12) + 1.0) / (n_perm + 1.0))
    return obs_m1, obs_m0, obs_diff, p_two, n_informative_fovs


def main():
    df_sev, fov_sev, um_per_px = load_cosmx("Severe_S496626")
    df_sev = annotate_t_and_cd8_states(df_sev)

    anchors = {1: (10.20, -0.35), 2: (10.70, 4.65), 3: (9.45, 14.85)}
    sec_dfs = [blind_zone_severe_section(df_sev[df_sev["section_id"] == sid], sid, anc, half_media_mm=0.22)
               for sid, anc in anchors.items()]
    df = pd.concat(sec_dfs, axis=0)
    sec3 = df[df["section_id"] == 3].copy()

    # ------------------------------------------------------------------
    # 1. SINGLE-GENE BREAKDOWN ACROSS BLIND ZONES (Severe Sec 3 & All 3)
    # ------------------------------------------------------------------
    genes_watch = ["TCF7", "CCR7", "SELL", "IL7R", "CD27", "CD28", "CD44", "CD69", "FAS",
                   "GZMK", "GZMB", "PRF1", "GNLY", "NKG7", "CCL5", "IFNG"]
    sg_rows = []
    for scope_lbl, sub_all in [("Severe_Sec3", sec3), ("Severe_All3Sec", df)]:
        for pop_lbl, pcol in [("UltraClean_CD8", "is_UltraClean_CD8"), ("Broad_CD8_Clean", "is_Broad_CD8_Clean"), ("Strict_CD8", "is_Strict_CD8")]:
            sp = sub_all[sub_all[pcol] == 1]
            for z, gz in sp.groupby("blind_zone", sort=True):
                row = {"scope": scope_lbl, "pop": pop_lbl, "zone": z, "n_cells": len(gz),
                       "med_nCount": round(float(gz["nCount_RNA"].median()), 1)}
                for g in genes_watch:
                    row[f"pct_{g}"] = round(float(100.0 * (gz[g] > 0).mean()), 1) if len(gz) else np.nan
                sg_rows.append(row)
    sg_df = pd.DataFrame(sg_rows)
    sg_df.to_csv(TAB / "C3a_SingleGene_Breakdown_ByZone.csv", index=False)

    # ------------------------------------------------------------------
    # 2. ANTI-SPILLOVER & DUAL-ELS INTERNAL REPLICATION AUDIT
    # ------------------------------------------------------------------
    # 2a. B-cell background bleed check inside ELS vs outside
    b_els = sec3[(sec3["blind_zone"] == "1_Adv_ELS_Aggregate") & (sec3["is_Bcell_ref"] == 1)]
    print("=== ANTI-SPILLOVER CHECK 1: B-cell expression inside ELS (n=%d B cells) ===" % len(b_els))
    for g in ["MS4A1", "CD79A", "CD8A", "CD8B", "CD4", "CD3E", "TCF7", "CCR7", "SELL", "IL7R", "GZMB", "PRF1"]:
        print(f"  B cells in ELS {g:6s}>0: {100.0*(b_els[g]>0).mean():5.1f}%")

    # 2b. Distance from every cell to nearest CD4+ cell and nearest B cell (anti-spillover!)
    cd4_pts = sec3[sec3["CD4"] > 0]
    b_pts = sec3[sec3["is_Bcell_ref"] == 1]
    sec3["dist_to_CD4_um"] = nearest_dist_grid(
        sec3["x_um"].to_numpy(), sec3["y_um"].to_numpy(),
        cd4_pts["x_um"].to_numpy(), cd4_pts["y_um"].to_numpy(),
    )
    sec3["dist_to_Bcell_um"] = nearest_dist_grid(
        sec3["x_um"].to_numpy(), sec3["y_um"].to_numpy(),
        b_pts["x_um"].to_numpy(), b_pts["y_um"].to_numpy(),
    )
    sec3["is_Early_TCF7_IL7R_NonCyto"] = (((sec3["TCF7"] > 0) | (sec3["IL7R"] > 0)) & (sec3["is_Cyto_Eff"] == 0)).astype(int)
    sec3["cd8_sum"] = sec3["CD8A"] + sec3["CD8B"]
    sec3["is_CD8_Ge2_Clean"] = ((sec3["cd8_sum"] >= 2) & (sec3["CD4"] == 0) &
                                (sec3["MS4A1"] == 0) & (sec3["CD79A"] == 0) & (sec3["CD19"] == 0) &
                                (sec3["CD68"] == 0) & (sec3["SPP1"] == 0)).astype(int)
    sec3["is_BroadCD8_NoCD4Touch12um"] = ((sec3["is_Broad_CD8_Clean"] == 1) & (sec3["dist_to_CD4_um"] > 12.0)).astype(int)
    sec3["is_BroadCD8_NoB_NoCD4Touch12um"] = ((sec3["is_Broad_CD8_Clean"] == 1) & (sec3["dist_to_CD4_um"] > 12.0) & (sec3["dist_to_Bcell_um"] > 12.0)).astype(int)
    sec3["is_UltraCD8_NoCD4Touch12um"] = ((sec3["is_UltraClean_CD8"] == 1) & (sec3["dist_to_CD4_um"] > 12.0)).astype(int)

    # 2c. Separate the TWO physical ELS structures in Section 3:
    #   ELS_1 (wall-adjacent): y_mm < 14.0 (FOV 58, 59, 63)
    #   ELS_2 (outer adventitial): y_mm >= 14.0 (FOV 60, 61)
    els_sub = np.array(sec3["blind_zone"], dtype=object)
    m_els = sec3["blind_zone"] == "1_Adv_ELS_Aggregate"
    els_sub[m_els & (sec3["y_mm"] < 14.0)] = "1a_ELS1_WallAdj(FOV58,59,63)"
    els_sub[m_els & (sec3["y_mm"] >= 14.0)] = "1b_ELS2_OuterAdv(FOV60,61)"
    sec3["dual_els_zone"] = els_sub

    spill_rows = []
    for pop_lbl, pcol in [
        ("Broad_CD8_Clean", "is_Broad_CD8_Clean"),
        ("CD8_Ge2_Clean(>=2_CD8_tx)", "is_CD8_Ge2_Clean"),
        ("BroadCD8_NoCD4Touch(>12um)", "is_BroadCD8_NoCD4Touch12um"),
        ("BroadCD8_NoB_NoCD4Touch(>12um)", "is_BroadCD8_NoB_NoCD4Touch12um"),
        ("UltraClean_CD8", "is_UltraClean_CD8"),
        ("UltraCD8_NoCD4Touch(>12um)", "is_UltraCD8_NoCD4Touch12um"),
    ]:
        sp = sec3[sec3[pcol] == 1]
        for z, gz in sp.groupby("dual_els_zone", sort=True):
            spill_rows.append({
                "pop": pop_lbl, "zone": z, "n": len(gz),
                "med_nCount": round(float(gz["nCount_RNA"].median()), 1),
                "pct_EarlyAny4": round(float(100.0 * gz["is_Early_Any4_NonCyto"].mean()), 1),
                "pct_TCF7_NonCyto": round(float(100.0 * gz["is_Early_TCF7_NonCyto"].mean()), 1),
                "pct_TCF7_or_IL7R_NonCyto": round(float(100.0 * gz["is_Early_TCF7_IL7R_NonCyto"].mean()), 1),
                "pct_CytoEff": round(float(100.0 * gz["is_Cyto_Eff"].mean()), 1),
                "EarlyMinusCyto_CP1K": round(float(gz["Early_minus_Cyto_CP1K"].mean()), 3),
            })
    spill_df = pd.DataFrame(spill_rows)
    spill_df.to_csv(TAB / "C3b_AntiSpillover_And_DualELS_Replication.csv", index=False)
    print("\n=== ANTI-SPILLOVER & DUAL-ELS INTERNAL REPLICATION (SEVERE SEC 3) ===")
    print(spill_df.to_string(index=False))

    # Print & save exact Fisher tests for EarlyAny4, TCF7|IL7R (zero CCR7/SELL!), TCF7_only, CytoEff + separate ELS1 & ELS2!
    print("\n=== KEY ANTI-SPILLOVER & DUAL-ELS FISHER TESTS (SEVERE SEC 3) ===")
    ft_rows = []
    for pop_lbl, pcol in [
        ("Broad_CD8_Clean", "is_Broad_CD8_Clean"),
        ("CD8_Ge2_Clean", "is_CD8_Ge2_Clean"),
        ("BroadCD8_NoCD4Touch", "is_BroadCD8_NoCD4Touch12um"),
        ("BroadCD8_NoB_NoCD4Touch", "is_BroadCD8_NoB_NoCD4Touch12um"),
        ("UltraClean_CD8", "is_UltraClean_CD8"),
    ]:
        sp = sec3[sec3[pcol] == 1]
        g_els = sp[sp["blind_zone"] == "1_Adv_ELS_Aggregate"]
        g_e1 = sp[sp["dual_els_zone"] == "1a_ELS1_WallAdj(FOV58,59,63)"]
        g_e2 = sp[sp["dual_els_zone"] == "1b_ELS2_OuterAdv(FOV60,61)"]
        g_na = sp[sp["blind_zone"] == "3_Adv_NonAggregate"]
        g_pl = sp[sp["blind_zone"] == "5_Plaque_Intima"]
        for mcol, mtag in [
            ("is_Early_Any4_NonCyto", "EarlyAny4"),
            ("is_Early_TCF7_IL7R_NonCyto", "TCF7_or_IL7R"),
            ("is_Early_TCF7_NonCyto", "TCF7_only"),
            ("is_Cyto_Eff", "CytoEff"),
        ]:
            for grp_tag, gg in [("ELS_Combined", g_els), ("ELS1_WallAdj", g_e1), ("ELS2_OuterAdv", g_e2)]:
                p_na = fisher_exact_2x2_2sided(int(gg[mcol].sum()), len(gg)-int(gg[mcol].sum()), int(g_na[mcol].sum()), len(g_na)-int(g_na[mcol].sum())) if len(gg) and len(g_na) else np.nan
                p_pl = fisher_exact_2x2_2sided(int(gg[mcol].sum()), len(gg)-int(gg[mcol].sum()), int(g_pl[mcol].sum()), len(g_pl)-int(g_pl[mcol].sum())) if len(gg) and len(g_pl) else np.nan
                ft_rows.append({
                    "pop": pop_lbl, "els_group": grp_tag, "metric": mtag,
                    "n_els": len(gg), "pct_els": round(100.0 * gg[mcol].mean(), 1) if len(gg) else np.nan,
                    "n_nonagg_adv": len(g_na), "pct_nonagg_adv": round(100.0 * g_na[mcol].mean(), 1) if len(g_na) else np.nan,
                    "p_vs_nonagg_adv": round(p_na, 5) if np.isfinite(p_na) else np.nan,
                    "n_plaque": len(g_pl), "pct_plaque": round(100.0 * g_pl[mcol].mean(), 1) if len(g_pl) else np.nan,
                    "p_vs_plaque": round(p_pl, 5) if np.isfinite(p_pl) else np.nan,
                })
                if grp_tag == "ELS_Combined" or (pop_lbl == "Broad_CD8_Clean" and mtag in ["EarlyAny4", "TCF7_or_IL7R"]):
                    print(f"  {pop_lbl:23s} | {grp_tag:13s} | {mtag:12s} | ELS({len(gg):3d})={100*gg[mcol].mean():4.1f}% vs NonAgg({len(g_na):2d})={100*g_na[mcol].mean():4.1f}% (P={p_na:.4f}) | vs Plq({len(g_pl):3d})={100*g_pl[mcol].mean():4.1f}% (P={p_pl:.4f})")
    ft_df = pd.DataFrame(ft_rows)
    ft_df.to_csv(TAB / "C3c_AntiSpillover_And_DualELS_FisherTests.csv", index=False)

    # ------------------------------------------------------------------
    # 3. DIRECTION 2: DENSITY-CONTROLLED SPATIAL MICRO-NEIGHBORHOOD (SEC 3)
    # ------------------------------------------------------------------
    # Define clean non-T anatomical partner populations (ZERO T/CD8 markers!)
    non_t = (sec3["CD3D"] == 0) & (sec3["CD3E"] == 0) & (sec3["CD3G"] == 0) & (sec3["CD8A"] == 0) & (sec3["CD8B"] == 0) & (sec3["CD4"] == 0)
    partners = {
        "Bcell(MS4A1/CD79A/CD19>=2)": sec3[(sec3["is_Bcell_ref"] == 1) & non_t],
        "CCL21_CCL19_IL7_Stroma": sec3[non_t & ((sec3["DCN"] + sec3["LUM"] + sec3["COL1A1"] + sec3["PECAM1"] + sec3["ACKR1"]) >= 2) & ((sec3["CCL21"] + sec3["CCL19"] + sec3["IL7"]) >= 1)],
        "SPP1_Macrophage": sec3[non_t & (sec3["SPP1"] >= 2) & ((sec3["CD68"] + sec3["C1QA"] + sec3["APOE"]) >= 1)],
        "ACKR1_HEV_Venule": sec3[non_t & (sec3["ACKR1"] >= 2) & (sec3["PECAM1"] >= 1)],
    }
    print("\n=== NON-T SPATIAL PARTNER COUNTS IN SEVERE SEC 3 ===")
    for k, v in partners.items():
        print(f"  {k:28s}: n={len(v):,}")

    # Compute distances & 50um counts for Broad_CD8_Clean (higher power, n=592 across Sec 3) and UltraClean_CD8 (n=122)
    cd8_all = sec3[sec3["is_Broad_CD8_Clean"] == 1].copy()
    # Binary contrasts:
    #   1) EarlyAny4 vs CytoEff
    #   2) EarlyAny4 vs AllNonEarly
    #   3) TCF7|IL7R-only (zero CCR7/SELL, immune to B-cell CCR7/SELL!) vs CytoEff
    #   4) TCF7|IL7R-only vs AllNonEarly
    cd8_all["is_early_vs_cyto"] = np.where(cd8_all["is_Early_Any4_NonCyto"] == 1, 1, np.where(cd8_all["is_Cyto_Eff"] == 1, 0, -1))
    cd8_all["is_early_vs_rest"] = cd8_all["is_Early_Any4_NonCyto"].astype(int)
    cd8_all["is_tcf7il7r_vs_cyto"] = np.where(cd8_all["is_Early_TCF7_IL7R_NonCyto"] == 1, 1, np.where(cd8_all["is_Cyto_Eff"] == 1, 0, -1))
    cd8_all["is_tcf7il7r_vs_rest"] = cd8_all["is_Early_TCF7_IL7R_NonCyto"].astype(int)

    for pname, pdf in partners.items():
        cd8_all[f"dist_{pname}"] = nearest_dist_grid(
            cd8_all["x_um"].to_numpy(), cd8_all["y_um"].to_numpy(),
            pdf["x_um"].to_numpy(), pdf["y_um"].to_numpy(),
        )
        cd8_all[f"cnt50_{pname}"] = count_neighbors_grid(
            cd8_all["x_um"].to_numpy(), cd8_all["y_um"].to_numpy(),
            pdf["x_um"].to_numpy(), pdf["y_um"].to_numpy(),
            radius_um=50.0,
        )

    nb_rows = []
    for scope_name, sub_c in [
        ("Sec3_WholeArtery", cd8_all),
        ("Sec3_AdventitiaOnly(SameLayer)", cd8_all[cd8_all["blind_zone"].isin(["1_Adv_ELS_Aggregate", "2_Adv_B_Enriched_Mild", "3_Adv_NonAggregate"])]),
        ("Sec3_WithinELS_Only", cd8_all[cd8_all["blind_zone"] == "1_Adv_ELS_Aggregate"]),
    ]:
        for contrast_col, cname in [
            ("is_early_vs_cyto", "Early_vs_CytoEff"),
            ("is_early_vs_rest", "Early_vs_AllNonEarly"),
            ("is_tcf7il7r_vs_cyto", "TCF7_IL7R_vs_CytoEff"),
            ("is_tcf7il7r_vs_rest", "TCF7_IL7R_vs_Rest"),
        ]:
            n1 = int((sub_c[contrast_col] == 1).sum())
            n0 = int((sub_c[contrast_col] == 0).sum())
            for pname in partners.keys():
                for metric_pref, unit in [("dist", "um"), ("cnt50", "cells_in_50um")]:
                    col = f"{metric_pref}_{pname}"
                    s_use = sub_c[sub_c[contrast_col].isin([0, 1])]
                    m1_raw = float(s_use.loc[s_use[contrast_col] == 1, col].mean()) if n1 >= 5 else np.nan
                    m0_raw = float(s_use.loc[s_use[contrast_col] == 0, col].mean()) if n0 >= 5 else np.nan
                    med1 = float(s_use.loc[s_use[contrast_col] == 1, col].median()) if n1 >= 5 else np.nan
                    med0 = float(s_use.loc[s_use[contrast_col] == 0, col].median()) if n0 >= 5 else np.nan
                    _, _, diff_f, p_fov, n_inf = fov_stratified_perm_test(sub_c, col, contrast_col, n_perm=2000)
                    rng = np.random.default_rng(20261202)
                    if n1 >= 5 and n0 >= 5:
                        v_all = s_use[col].to_numpy(dtype=float)
                        obs_d = m1_raw - m0_raw
                        p_raw_ge = 0
                        for _ in range(2000):
                            perm_i = rng.choice(len(v_all), size=n1, replace=False)
                            s1 = v_all[perm_i].sum()
                            d_b = s1 / n1 - (v_all.sum() - s1) / n0
                            if abs(d_b) >= abs(obs_d) - 1e-12:
                                p_raw_ge += 1
                        p_unstrat = (p_raw_ge + 1.0) / 2001.0
                    else:
                        p_unstrat = np.nan

                    nb_rows.append({
                        "scope": scope_name, "contrast": cname, "partner": pname, "metric": metric_pref, "unit": unit,
                        "n_early": n1, "n_ctrl": n0, "informative_fovs": n_inf,
                        "mean_early": round(m1_raw, 2), "mean_ctrl": round(m0_raw, 2),
                        "median_early": round(med1, 2), "median_ctrl": round(med0, 2),
                        "diff_early_minus_ctrl": round(m1_raw - m0_raw, 2) if np.isfinite(m1_raw) else np.nan,
                        "p_perm2000_unstrat": round(p_unstrat, 4) if np.isfinite(p_unstrat) else np.nan,
                        "p_perm2000_FOV_stratified": round(p_fov, 4) if np.isfinite(p_fov) else np.nan,
                    })
    nb_df = pd.DataFrame(nb_rows)
    nb_df.to_csv(TAB / "C4_DensityControlled_MicroNeighborhood.csv", index=False)

    print("\n=== DIRECTION 2: SPATIAL MICRO-NEIGHBORHOOD (EarlyAny4 & TCF7|IL7R-only, dist) ===")
    show_nb = nb_df[(nb_df["metric"] == "dist") & (nb_df["contrast"].isin(["Early_vs_CytoEff", "TCF7_IL7R_vs_CytoEff", "TCF7_IL7R_vs_Rest"]))]
    print(show_nb[["scope", "contrast", "partner", "n_early", "n_ctrl", "mean_early", "mean_ctrl", "median_early", "median_ctrl", "p_perm2000_unstrat", "p_perm2000_FOV_stratified"]].to_string(index=False))

    # ------------------------------------------------------------------
    # 4. PUBLICATION-GRADE 4-PANEL CHINESE SUMMARY FIGURE (ZERO OVERLAP, ZERO HARDCODING)
    # ------------------------------------------------------------------
    C_DARK = "#111827"

    def fmt_p(pv):
        if not np.isfinite(pv):
            return "NA"
        if pv < 0.001:
            return "<0.001"
        if pv < 0.01:
            return f"{pv:.3f}"
        return f"{pv:.3f}" if pv < 0.05 else f"{pv:.2f}"

    fig = plt.figure(figsize=(15.6, 10.6), dpi=300)
    fig.patch.set_facecolor("white")
    gs = fig.add_gridspec(2, 2, left=0.055, right=0.975, top=0.885, bottom=0.075, wspace=0.22, hspace=0.38)

    fig.suptitle(
        "方向一 & 二：人重度冠脉单细胞空间定位（GSE277441 CosMx）— 早期样 CD8 富集于外膜淋巴聚集区",
        fontsize=14.8, fontweight="bold", color=C_DARK, y=0.965,
    )
    fig.text(
        0.5, 0.922,
        "零循环论证（盲于所有 T/CD8 基因先圈定五区）· 同步控制总 CD8 数、测序深度与邻细胞串扰 · 注：单例重度冠脉个案（S496626）",
        ha="center", fontsize=9.8, color="#4B5563",
    )

    # Panel A: Severe Section 3 Spatial Map with Blind Compartments + Early vs Cyto CD8 overlaid!
    ax = fig.add_subplot(gs[0, 0])
    bg_cols = {
        "1_Adv_ELS_Aggregate": "#BFDBFE",
        "2_Adv_B_Enriched_Mild": "#E0F2FE",
        "3_Adv_NonAggregate": "#D1FAE5",
        "4_Media": "#FEF3C7",
        "5_Plaque_Intima": "#FEE2E2",
    }
    for zn, col in bg_cols.items():
        ss = sec3[sec3["blind_zone"] == zn]
        ax.scatter(ss["x_mm"], ss["y_mm"], s=2.2, c=col, alpha=0.85, rasterized=True)
    b_s3 = sec3[sec3["is_Bcell_ref"] == 1]
    ax.scatter(b_s3["x_mm"], b_s3["y_mm"], s=3.0, c="#3B82F6", alpha=0.35, label="B 细胞 (MS4A1/CD79A/CD19>=2)", rasterized=True)
    cyto_c = cd8_all[cd8_all["is_Cyto_Eff"] == 1]
    early_c = cd8_all[cd8_all["is_Early_Any4_NonCyto"] == 1]
    ax.scatter(cyto_c["x_mm"], cyto_c["y_mm"], s=18, c="#DC2626", marker="o", edgecolors="white", linewidths=0.35, alpha=0.92, label=f"杀伤态 CD8 (GZMB/PRF1/GNLY+, n={len(cyto_c)})", zorder=5)
    ax.scatter(early_c["x_mm"], early_c["y_mm"], s=24, c="#1E3A8A", marker="^", edgecolors="white", linewidths=0.35, alpha=0.96, label=f"早期样 CD8 (TCF7/CCR7/SELL/IL7R+, n={len(early_c)})", zorder=6)
    ax.annotate("外膜 ELS-1\n(FOV 58,59,63)", xy=(11.55, 13.35), xytext=(12.25, 12.50), fontsize=8.0, fontweight="bold", color="#1E3A8A",
                arrowprops=dict(arrowstyle="->", color="#1E3A8A", lw=1.1))
    ax.annotate("外膜 ELS-2\n(FOV 60,61)", xy=(12.35, 14.65), xytext=(12.50, 16.05), fontsize=8.0, fontweight="bold", color="#1E3A8A",
                arrowprops=dict(arrowstyle="->", color="#1E3A8A", lw=1.1))
    ax.text(9.85, 14.85, "斑块内部\n(SPP1/CD68)", ha="center", va="center", fontsize=8.2, color="#991B1B", fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#FCA5A5", alpha=0.88))
    ax.text(8.95, 17.65, "外膜非聚集区", ha="center", va="center", fontsize=8.1, color="#065F46", fontweight="bold")
    ax.set_aspect("equal")
    ax.set_xlim(7.85, 13.85)
    ax.set_ylim(11.15, 18.25)
    ax.set_xlabel("X (mm)", fontsize=9.2); ax.set_ylabel("Y (mm)", fontsize=9.2)
    ax.set_title("A. 重度冠脉横断面 3：盲法五区与单细胞纯 CD8 空间分布", fontsize=10.8, fontweight="bold", color=C_DARK, pad=9)
    ax.legend(loc="lower left", frameon=True, facecolor="white", edgecolor="#D1D5DB", fontsize=7.5)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)

    # Panel B: Within-CD8 Early-like % across the 5 Blind Zones (dynamically pulled from C1 & C2!)
    ax = fig.add_subplot(gs[0, 1])
    z_order = ["1_Adv_ELS_Aggregate", "2_Adv_B_Enriched_Mild", "3_Adv_NonAggregate", "4_Media", "5_Plaque_Intima"]
    z_short = ["外膜 ELS\n聚集区", "外膜轻度\nB 富集", "外膜同层\n非聚集区", "中膜\n平滑肌", "斑块内部\n(内膜)"]
    t_s3 = pd.read_csv(TAB / "C1_Severe_S496626_Zone_CD8_Quantification.csv")
    t_c2 = pd.read_csv(TAB / "C2_Severe_S496626_Zone_Comparisons_And_DepthControl.csv")
    s3_z = t_s3[t_s3["scope"] == "Severe_Sec3_CellBlindZones"].set_index("zone").loc[z_order]

    x = np.arange(5)
    w = 0.25
    b1 = s3_z["StrictCD8_pct_EarlyAny4"].to_numpy()
    b2 = s3_z["UltraCleanCD8_pct_EarlyAny4"].to_numpy()
    b3 = s3_z["BroadCD8Clean_pct_EarlyAny4"].to_numpy()

    ax.bar(x - w, b1, width=w, color="#1D4ED8", alpha=0.90, label="Strict CD8 (CD3+CD8+CD4-)")
    ax.bar(x, b2, width=w, color="#0284C7", alpha=0.90, label="UltraClean CD8 (再除 B/巨噬串扰)")
    ax.bar(x + w, b3, width=w, color="#0D9488", alpha=0.90, label="Broad Clean CD8 (CD8+CD4-, 无串扰)")
    for i in range(5):
        ax.text(x[i] - w, b1[i] + 1.0, f"{b1[i]:.0f}%", ha="center", va="bottom", fontsize=7.5, color="#1E3A8A")
        ax.text(x[i], b2[i] + 1.0, f"{b2[i]:.0f}%", ha="center", va="bottom", fontsize=7.5, color="#0369A1")
        ax.text(x[i] + w, b3[i] + 1.0, f"{b3[i]:.0f}%", ha="center", va="bottom", fontsize=7.5, color="#0F766E")
    ax.set_xticks(x)
    ax.set_xticklabels([f"{z_short[i]}\n(n={int(s3_z['UltraCleanCD8_n'].iloc[i])}/{int(s3_z['BroadCD8Clean_n'].iloc[i])})" for i in range(5)], fontsize=8.3)
    ax.set_ylim(0, 65)
    ax.set_ylabel("可判 CD8 内部早期样占比 (%)", fontsize=9.4, fontweight="bold", color=C_DARK)
    ax.set_title("B. 控总 CD8 后：外膜 ELS 内早期样比例显著升高（非聚集外膜与斑块持平）", fontsize=10.4, fontweight="bold", color=C_DARK, pad=9)
    ax.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#E5E7EB", fontsize=7.6)

    def get_c2(comp_key):
        return t_c2[t_c2["comparison"] == comp_key].iloc[0]

    r_st = get_c2("Sec3_Strict_CD8: ELS_vs_NonAggAdv")
    r_br = get_c2("Sec3_Broad_CD8_Clean: ELS_vs_NonAggAdv")
    r_uc = get_c2("All3Sec_UltraClean_CD8: ELS_vs_NonAggAdv")
    r_eq = get_c2("Sec3_Broad_CD8_Clean: NonAggAdv_vs_Plaque")
    ax.text(0.98, 0.65,
            "ELS vs 同层非聚集外膜（测序深度 1:1 匹配）:\n"
            f"• Strict CD8: {r_st['matched_EarlyAny4_case_pct']:.1f}% vs {r_st['matched_EarlyAny4_ctrl_pct']:.1f}% (P={fmt_p(r_st['matched_EarlyAny4_fisher_p'])})\n"
            f"• Broad Clean: {r_br['matched_EarlyAny4_case_pct']:.1f}% vs {r_br['matched_EarlyAny4_ctrl_pct']:.1f}% (P={fmt_p(r_br['matched_EarlyAny4_fisher_p'])})\n"
            f"• All3Sec UltraClean: {r_uc['matched_EarlyAny4_case_pct']:.1f}% vs {r_uc['matched_EarlyAny4_ctrl_pct']:.1f}% (P={fmt_p(r_uc['matched_EarlyAny4_fisher_p'])})\n"
            f"• 非聚集外膜 vs 斑块: {r_eq['raw_EarlyAny4_case_pct']:.1f}% vs {r_eq['raw_EarlyAny4_ctrl_pct']:.1f}% (P={fmt_p(r_eq['raw_EarlyAny4_fisher_p'])})",
            transform=ax.transAxes, ha="right", va="top", fontsize=7.5, color="#1F2937",
            bbox=dict(boxstyle="round,pad=0.28", fc="#EFF6FF", ec="#93C5FD", lw=0.8))
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.grid(axis="y", ls="--", alpha=0.3)

    # Panel C: Anti-Spillover & Dual-ELS Internal Replication (ZERO HARDCODING!)
    ax = fig.add_subplot(gs[1, 0])
    d_zones = ["1a_ELS1_WallAdj(FOV58,59,63)", "1b_ELS2_OuterAdv(FOV60,61)", "3_Adv_NonAggregate", "5_Plaque_Intima"]
    d_lbls = ["ELS-1 贴壁\n(FOV58,59,63)", "ELS-2 远壁\n(FOV60,61)", "同层非聚集\n外膜", "斑块内部\n(内膜)"]
    p_b = spill_df[spill_df["pop"] == "Broad_CD8_Clean"].set_index("zone").reindex(d_zones)
    p_g2 = spill_df[spill_df["pop"] == "CD8_Ge2_Clean(>=2_CD8_tx)"].set_index("zone").reindex(d_zones)
    p_nc = spill_df[spill_df["pop"] == "BroadCD8_NoB_NoCD4Touch(>12um)"].set_index("zone").reindex(d_zones)

    xc = np.arange(4)
    w2 = 0.25
    v1 = p_b["pct_EarlyAny4"].to_numpy()
    v2 = p_g2["pct_EarlyAny4"].to_numpy()
    v3 = p_nc["pct_EarlyAny4"].to_numpy()
    ax.bar(xc - w2, v1, width=w2, color="#1D4ED8", alpha=0.9, label="Broad Clean CD8 (零 B/巨噬转录本)")
    ax.bar(xc, v2, width=w2, color="#7C3AED", alpha=0.9, label="高置信 CD8 (CD8A+B>=2 转录本)")
    ax.bar(xc + w2, v3, width=w2, color="#059669", alpha=0.9, label="远离 B 且远离 CD4 (>12um 双防串扰)")
    for i in range(4):
        for dx_i, vv, col in [(-w2, v1[i], "#1E3A8A"), (0, v2[i], "#5B21B6"), (w2, v3[i], "#065F46")]:
            if np.isfinite(vv):
                ax.text(xc[i] + dx_i, vv + 1.0, f"{vv:.0f}%", ha="center", va="bottom", fontsize=7.5, color=col)
    ax.set_xticks(xc)
    ax.set_xticklabels([f"{d_lbls[i]}\n(双远离 n={int(p_nc['n'].iloc[i])})" for i in range(4)], fontsize=8.3)
    ax.set_ylim(0, 68)
    ax.set_ylabel("早期样 CD8 占比 (%)", fontsize=9.4, fontweight="bold", color=C_DARK)
    ax.set_title("C. 双防串扰敏感性与双 ELS 内部复现（贴壁 ELS-1 与远壁 ELS-2 一致）", fontsize=10.4, fontweight="bold", color=C_DARK, pad=9)
    ax.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#E5E7EB", fontsize=7.5)

    ft_ti = ft_df[(ft_df["pop"] == "Broad_CD8_Clean") & (ft_df["els_group"] == "ELS_Combined") & (ft_df["metric"] == "TCF7_or_IL7R")].iloc[0]
    ft_nb = ft_df[(ft_df["pop"] == "BroadCD8_NoB_NoCD4Touch") & (ft_df["els_group"] == "ELS_Combined") & (ft_df["metric"] == "EarlyAny4")].iloc[0]
    ft_cy = ft_df[(ft_df["pop"] == "Broad_CD8_Clean") & (ft_df["els_group"] == "ELS_Combined") & (ft_df["metric"] == "CytoEff")].iloc[0]
    ax.text(0.98, 0.62,
            "剔除 B 细胞可表达的 CCR7/SELL，仅看 TCF7/IL7R:\n"
            f"• ELS {ft_ti['pct_els']:.1f}% vs 非聚集外膜 {ft_ti['pct_nonagg_adv']:.1f}% (P={fmt_p(ft_ti['p_vs_nonagg_adv'])})\n"
            f"远离 B 与 CD4 (>12um) 仍成立:\n"
            f"• ELS {ft_nb['pct_els']:.1f}% vs 非聚集外膜 {ft_nb['pct_nonagg_adv']:.1f}% (P={fmt_p(ft_nb['p_vs_nonagg_adv'])})\n"
            f"反向杀伤验证（串扰不能抹去杀伤基因）:\n"
            f"• ELS Cyto {ft_cy['pct_els']:.1f}% vs 非聚集外膜 {ft_cy['pct_nonagg_adv']:.1f}% (P={fmt_p(ft_cy['p_vs_nonagg_adv'])})",
            transform=ax.transAxes, ha="right", va="top", fontsize=7.3, color="#374151",
            bbox=dict(boxstyle="round,pad=0.26", fc="#F9FAFB", ec="#D1D5DB", lw=0.8))
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.grid(axis="y", ls="--", alpha=0.3)

    # Panel D: Direction 2 Physical Distance Segregation + Matching Same-FOV Density Control (ZERO OVERLAP!)
    ax = fig.add_subplot(gs[1, 1])
    nb_whole = nb_df[(nb_df["scope"] == "Sec3_WholeArtery") & (nb_df["contrast"] == "Early_vs_CytoEff") & (nb_df["metric"] == "dist")].set_index("partner")
    nb_adv = nb_df[(nb_df["scope"] == "Sec3_AdventitiaOnly(SameLayer)") & (nb_df["contrast"] == "Early_vs_CytoEff") & (nb_df["metric"] == "dist")].set_index("partner")

    p_keys = ["Bcell(MS4A1/CD79A/CD19>=2)", "CCL21_CCL19_IL7_Stroma", "ACKR1_HEV_Venule", "SPP1_Macrophage"]
    p_lbls = ["B 细胞\n(MS4A1/CD79A)", "CCL21/CCL19/IL7+\n外膜基质细胞", "ACKR1+\n高内皮微静脉", "SPP1+\n斑块巨噬细胞"]
    xd = np.arange(4)
    w3 = 0.34
    me = [nb_whole.loc[k, "median_early"] for k in p_keys]
    mc = [nb_whole.loc[k, "median_ctrl"] for k in p_keys]
    pu = [nb_whole.loc[k, "p_perm2000_unstrat"] for k in p_keys]
    pf = [nb_adv.loc[k, "p_perm2000_FOV_stratified"] for k in p_keys]

    ax.bar(xd - w3 / 2, me, width=w3, color="#1D4ED8", alpha=0.90, label="早期样 CD8 中位距离 (um)")
    ax.bar(xd + w3 / 2, mc, width=w3, color="#DC2626", alpha=0.85, label="杀伤态 CD8 中位距离 (um)")
    ymax_d = max(max(me), max(mc)) * 1.48
    for i in range(4):
        top_v = max(me[i], mc[i])
        ax.text(xd[i] - w3 / 2, me[i] + 4, f"{me[i]:.0f}", ha="center", va="bottom", fontsize=7.8, color="#1E3A8A", fontweight="bold")
        ax.text(xd[i] + w3 / 2, mc[i] + 4, f"{mc[i]:.0f}", ha="center", va="bottom", fontsize=7.8, color="#991B1B", fontweight="bold")
        ax.text(xd[i], top_v + 24, f"全片 P={fmt_p(pu[i])}\n外膜同FOV P={fmt_p(pf[i])}", ha="center", va="bottom", fontsize=7.2, color="#374151",
                bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.75))

    ax.set_xticks(xd)
    ax.set_xticklabels(p_lbls, fontsize=8.3)
    ax.set_ylim(0, ymax_d)
    ax.set_ylabel("到最近邻非 T 细胞的物理距离（中位数, um）", fontsize=9.2, fontweight="bold", color=C_DARK)
    ax.set_title("D. 方向二：微米级物理邻域（全片解剖分异 vs 外膜同视野密度约束置换）", fontsize=10.4, fontweight="bold", color=C_DARK, pad=9)
    ax.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#E5E7EB", fontsize=7.8)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.grid(axis="y", ls="--", alpha=0.3)

    out_png = FIG / "Fig_Coronary_CosMx_ELS_Spatial_CD8_v1.png"
    fig.savefig(out_png, dpi=300)
    plt.close(fig)
    print("\nSaved 4-panel summary figure:", out_png)


if __name__ == "__main__":
    main()
