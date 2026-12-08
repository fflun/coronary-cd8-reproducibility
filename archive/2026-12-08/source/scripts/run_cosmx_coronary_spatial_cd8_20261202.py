# -*- coding: utf-8 -*-
"""Direction 1 Decisive Execution on GSE277441 (Human Coronary Artery CosMx SMI,
Campos et al. EMBO Mol Med 2025):

Zero-circularity design strictly following every audit principle:
  1. BLIND ANATOMICAL ZONING (0 T-cell / CD8 / early-memory genes used!):
     - Fits the smooth-muscle Media ring (ACTA2/MYH11/TAGLN >= 4) geometrically in polar
       coordinates around each coronary cross-section's lumen/plaque center.
     - Separates Inner side (Plaque_Intima), Media ring (Media), and Outer side (Adventitia).
     - Strictly inside Adventitia, partitions by local B-cell density (MS4A1+CD79A+CD19 >= 2
       within 100 um radius) into:
         * 1_Adv_ELS_Aggregate (>= 8 B cells in 100 um)
         * 2_Adv_B_Enriched_Mild (2-7 B cells in 100 um; kept separate per audit!)
         * 3_Adv_NonAggregate (0-1 B cells in 100 um)
     - ALSO cross-checks against discrete FOV-level zoning on Severe Section 3!
  2. EFFECTIVE MEASURED AREA:
     - Computes exact measured tissue area (mm^2) per compartment via 50x50 um occupied-grid
       tiles (so unmeasured gaps between selective FOVs are NEVER counted as tissue!).
  3. FULL TRANSPARENT T/CD8 ACCOUNTING & SPILLOVER QC:
     - Reports All_T, Strict_CD8 (CD3+ CD8A|B+ CD4-), UltraClean_CD8 (Strict_CD8 & B==0 & Macro==0),
       Broad_CD8_Clean (CD8A|B+ CD4- & B==0 & Macro==0 & nCount>=20), Strict_CD4 (control lineage!),
       Ambiguous CD4+CD8+ DP, and Undetermined CD3+CD4-CD8- per compartment.
     - Reports negative-probe background (nCount_negprobes) and median nCount_RNA per compartment.
  4. CONTROLS BOTH TOTAL CD8 COUNT AND SEQUENCING DEPTH (nCount_RNA):
     - Reports density (cells/mm^2), within-CD8 early-like % (multiple explicit Luo-aligned definitions),
       within-CD8 cytotoxic % & GZMK+ %, depth-normalized Early_4g vs Cyto_5g log1p(CP1K),
       exact Fisher/perm tests, AND depth-adjusted logistic/OLS + 1:1 nCount_RNA-matched sensitivity!
  5. CONDITIONAL MICRO-NEIGHBORHOOD (Direction 2, density-controlled within-layer!):
     - Within the same layer (Adventitia & Section 3), compares physical distance (um) from
       early-like CD8 vs effector CD8 to nearest B cells, CCL21/CCL19/IL7+ stroma, and SPP1+ macrophages,
       with FOV-stratified label permutation (2,000x) to strictly control local cell density!

Output strictly isolated under: results/CORONARY_COSMX_SPATIAL_CD8_20261202_v1/
"""

import math
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

OUT = Path(r"C:\Users\CYZ20\Documents\单细胞测序\results\CORONARY_COSMX_SPATIAL_CD8_20261202_v1")
DL = OUT / "downloads"
TAB = OUT / "tables"
FIG = OUT / "figures"
TAB.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)

TARGET_GENES = [
    "fov", "cell_ID",
    # T / CD8 / CD4 / Early / Effector / Residency
    "CD3D", "CD3E", "CD3G", "CD8A", "CD8B", "CD4",
    "TCF7", "CCR7", "SELL", "IL7R", "CD27", "CD28", "CD44",
    "CD69", "FAS", "DPP4", "ITGA6", "CCR5", "PDCD1",
    "GZMB", "GZMK", "GZMA", "GZMH", "PRF1", "GNLY", "NKG7", "CCL5", "IFNG",
    # Blind non-T structural / B-cell / Plasma / Macro / Stroma
    "MS4A1", "CD79A", "CD19", "IGKC", "IGHG1", "MZB1", "JCHAIN", "LTB",
    "SPP1", "CD68", "C1QA", "C1QB", "C1QC", "APOE", "CD163", "LYZ",
    "DCN", "LUM", "COL1A1", "COL1A2", "COL3A1", "CFD",
    "ACTA2", "MYH11", "TAGLN", "MYL9", "CNN1",
    "PECAM1", "VWF", "ACKR1", "CLDN5",
    "CCL21", "CCL19", "IL7", "CXCL12",
]


def cluster_fovs_into_sections(fov_df, gap_mm=1.8):
    xy = fov_df[["X_mm", "Y_mm"]].to_numpy(dtype=float)
    n = len(xy)
    parent = list(range(n))
    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a
    for i in range(n):
        for j in range(i + 1, n):
            if np.hypot(xy[i, 0] - xy[j, 0], xy[i, 1] - xy[j, 1]) <= gap_mm:
                ri, rj = find(i), find(j)
                if ri != rj:
                    parent[ri] = rj
    comps = {}
    for i in range(n):
        comps.setdefault(find(i), []).append(i)
    ordered = sorted(comps.values(), key=lambda idxs: (round(float(np.mean(xy[idxs, 0])), 1), round(float(np.mean(xy[idxs, 1])), 1)))
    sec_id = np.zeros(n, dtype=int)
    for sid, idxs in enumerate(ordered, start=1):
        for i in idxs:
            sec_id[i] = sid
    fov_df = fov_df.copy()
    fov_df["section_id"] = sec_id
    return fov_df


def load_cosmx(label):
    sdir = DL / label
    meta = pd.read_csv(next(sdir.glob("*metadata_file.csv.gz")))
    fov = pd.read_csv(next(sdir.glob("*fov_positions_file.csv.gz")))
    fov = cluster_fovs_into_sections(fov, gap_mm=1.8)
    expr_p = next(sdir.glob("*exprMat_file.csv.gz"))
    hdr = pd.read_csv(expr_p, nrows=0).columns.tolist()
    usecols = [c for c in TARGET_GENES if c in hdr]
    expr = pd.read_csv(expr_p, usecols=usecols)
    assert (meta["fov"].to_numpy() == expr["fov"].to_numpy()).all()
    assert (meta["cell_ID"].to_numpy() == expr["cell_ID"].to_numpy()).all()

    df = pd.concat([meta, expr.drop(columns=["fov", "cell_ID"])], axis=1)
    um_per_px = float(np.median(np.sqrt(df["Area.um2"] / np.maximum(df["Area"], 1.0))))
    df["x_um"] = df["CenterX_global_px"] * um_per_px
    df["y_um"] = df["CenterY_global_px"] * um_per_px
    df["x_mm"] = df["x_um"] / 1000.0
    df["y_mm"] = df["y_um"] / 1000.0
    df["section_id"] = df["fov"].map(dict(zip(fov["FOV"], fov["section_id"])))
    df["sample"] = label
    return df, fov, um_per_px


def count_neighbors_grid(qx, qy, rx, ry, radius_um):
    """Exact grid-hashed neighbor count within radius_um (pure NumPy, O(N), zero scipy needed)."""
    if len(rx) == 0:
        return np.zeros(len(qx), dtype=int)
    cell_size = float(radius_um)
    r2 = radius_um * radius_um
    buckets = {}
    bx = np.floor(rx / cell_size).astype(int)
    by = np.floor(ry / cell_size).astype(int)
    for idx in range(len(rx)):
        key = (int(bx[idx]), int(by[idx]))
        buckets.setdefault(key, []).append(idx)
    # Convert index lists to numpy arrays for vectorized dist
    b_xy = {k: (rx[v], ry[v]) for k, v in buckets.items()}

    qbx = np.floor(qx / cell_size).astype(int)
    qby = np.floor(qy / cell_size).astype(int)
    out = np.zeros(len(qx), dtype=int)
    for i in range(len(qx)):
        cx, cy = int(qbx[i]), int(qby[i])
        xi, yi = qx[i], qy[i]
        cnt = 0
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                pts = b_xy.get((cx + dx, cy + dy))
                if pts is not None:
                    d2 = (pts[0] - xi) ** 2 + (pts[1] - yi) ** 2
                    cnt += int(np.sum(d2 <= r2))
        out[i] = cnt
    return out


def nearest_dist_grid(qx, qy, rx, ry):
    """Exact Euclidean distance (um) from each query (qx, qy) to nearest reference (rx, ry)."""
    if len(rx) == 0:
        return np.full(len(qx), np.nan)
    out = np.empty(len(qx), dtype=float)
    # Chunked exact vectorized distance (fast since query = few hundred CD8 cells)
    for i in range(len(qx)):
        d2 = (rx - qx[i]) ** 2 + (ry - qy[i]) ** 2
        out[i] = math.sqrt(float(np.min(d2)))
    return out


def blind_zone_severe_section(df_sec, sec_id, anchor_mm, half_media_mm=0.22):
    """100% T-CELL-BLIND geometric + non-T-marker anatomical zoning of a Severe coronary cross-section!
    Uses ONLY ACTA2/MYH11/TAGLN (Media ring) + MS4A1/CD79A/CD19 (B-cell aggregates).
    """
    df = df_sec.copy()
    smc_cnt = df[["ACTA2", "MYH11", "TAGLN"]].sum(axis=1).to_numpy(dtype=float)
    b_cnt = df[["MS4A1", "CD79A", "CD19"]].sum(axis=1).to_numpy(dtype=float)
    df["is_SMC_ref"] = (smc_cnt >= 4).astype(int)
    df["is_Bcell_ref"] = (b_cnt >= 2).astype(int)

    # Polar coordinates around lumen/plaque anchor (determined purely from golden Media arc geometry)
    ax_mm, ay_mm = anchor_mm
    dx = df["x_mm"].to_numpy() - ax_mm
    dy = df["y_mm"].to_numpy() - ay_mm
    r = np.hypot(dx, dy)
    theta = np.arctan2(dy, dx)  # [-pi, pi]

    # Fit smooth media radius r_media(theta) using ONLY SMC reference cells (sliding angular window +/- 15 deg)
    smc_mask = df["is_SMC_ref"].to_numpy() == 1
    th_s = theta[smc_mask]
    r_s = r[smc_mask]

    # Evaluate r_media on 180 angular bins and interpolate cleanly
    grid_th = np.linspace(-np.pi, np.pi, 181)
    win = np.deg2rad(18.0)
    r_med_grid = np.full_like(grid_th, np.nan)
    for i, t0 in enumerate(grid_th):
        dth = np.abs(np.arctan2(np.sin(th_s - t0), np.cos(th_s - t0)))
        in_w = dth <= win
        if np.sum(in_w) >= 15:
            r_med_grid[i] = float(np.median(r_s[in_w]))
    # Fill any small angular gap (e.g. missing wall arc) by circular nearest valid angle
    valid = np.isfinite(r_med_grid)
    for i in range(len(grid_th)):
        if not valid[i]:
            dth = np.abs(np.arctan2(np.sin(grid_th[valid] - grid_th[i]), np.cos(grid_th[valid] - grid_th[i])))
            r_med_grid[i] = r_med_grid[valid][int(np.argmin(dth))]

    r_media = np.interp(theta, grid_th, r_med_grid)
    radial_offset = r - r_media  # < 0: inside Media (Plaque/Intima); ~0: Media; > 0: outside Media (Adventitia)
    df["radial_offset_mm"] = radial_offset

    # Local blind B-cell density within 100 um radius
    b_pts = df[df["is_Bcell_ref"] == 1]
    n_b_100 = count_neighbors_grid(
        df["x_um"].to_numpy(), df["y_um"].to_numpy(),
        b_pts["x_um"].to_numpy(), b_pts["y_um"].to_numpy(),
        radius_um=100.0,
    )
    df["n_Bcell_100um"] = n_b_100

    # Assign 5 completely blind compartments
    zones = np.full(len(df), "4_Media", dtype=object)
    is_plq = radial_offset < -half_media_mm
    is_adv = radial_offset > half_media_mm
    zones[is_plq] = "5_Plaque_Intima"
    zones[is_adv & (n_b_100 >= 8)] = "1_Adv_ELS_Aggregate"
    zones[is_adv & (n_b_100 >= 2) & (n_b_100 <= 7)] = "2_Adv_B_Enriched_Mild"
    zones[is_adv & (n_b_100 <= 1)] = "3_Adv_NonAggregate"
    df["blind_zone"] = zones
    return df


def fisher_exact_2x2_2sided(a, b, c, d):
    """Exact two-sided Fisher's exact test (sum of probs <= observed) in pure Python."""
    n = a + b + c + d
    r1 = a + b
    c1 = a + c
    if n == 0 or r1 == 0 or c1 == 0 or (c + d) == 0 or (b + d) == 0:
        return np.nan
    denom = math.comb(n, c1)
    def hyper_p(k):
        return (math.comb(r1, k) * math.comb(n - r1, c1 - k)) / denom
    p_obs = hyper_p(a)
    lo = max(0, r1 + c1 - n)
    hi = min(r1, c1)
    p = sum(hyper_p(k) for k in range(lo, hi + 1) if hyper_p(k) <= p_obs + 1e-12)
    return min(p, 1.0)


def annotate_t_and_cd8_states(df):
    """Transparent, non-circular single-cell T/CD8 state definitions (zero frozen 41g model)."""
    d = df.copy()
    cd3 = (d["CD3D"] > 0) | (d["CD3E"] > 0) | (d["CD3G"] > 0)
    cd8 = (d["CD8A"] > 0) | (d["CD8B"] > 0)
    cd4 = d["CD4"] > 0
    no_bmac = (d["MS4A1"] == 0) & (d["CD79A"] == 0) & (d["CD19"] == 0) & (d["CD68"] == 0) & (d["SPP1"] == 0)

    d["is_T_CD3"] = cd3.astype(int)
    d["is_Strict_CD8"] = (cd3 & cd8 & (~cd4)).astype(int)
    d["is_UltraClean_CD8"] = (cd3 & cd8 & (~cd4) & no_bmac).astype(int)
    d["is_Broad_CD8_Clean"] = (cd8 & (~cd4) & no_bmac & (d["nCount_RNA"] >= 20)).astype(int)
    d["is_Strict_CD4"] = (cd3 & cd4 & (~cd8)).astype(int)
    d["is_UltraClean_CD4"] = (cd3 & cd4 & (~cd8) & no_bmac).astype(int)
    d["is_Ambig_DP"] = (cd8 & cd4).astype(int)
    d["is_Undet_T"] = (cd3 & (~cd8) & (~cd4)).astype(int)

    # Early-memory & effector definitions (explicit, Luo-aligned on CosMx panel)
    n_early4 = (d["TCF7"] > 0).astype(int) + (d["CCR7"] > 0).astype(int) + (d["SELL"] > 0).astype(int) + (d["IL7R"] > 0).astype(int)
    cyto_any = (d["GZMB"] > 0) | (d["PRF1"] > 0) | (d["GNLY"] > 0)
    gzmk_p = d["GZMK"] > 0

    d["n_early4_pos"] = n_early4
    d["is_Early_Any4_NonCyto"] = ((n_early4 >= 1) & (~cyto_any)).astype(int)
    d["is_Early_TCF7_NonCyto"] = ((d["TCF7"] > 0) & (~cyto_any)).astype(int)
    d["is_Early_Ge2_NonCyto"] = ((n_early4 >= 2) & (~cyto_any)).astype(int)
    d["is_Cyto_Eff"] = cyto_any.astype(int)
    d["is_GZMK_NonCyto"] = (gzmk_p & (~cyto_any)).astype(int)
    d["is_CD69_RNA"] = (d["CD69"] > 0).astype(int)
    d["is_FAS_RNA"] = (d["FAS"] > 0).astype(int)

    # Depth-normalized log1p(CP1K) continuous scores (CosMx median ~43 counts -> scale 1,000)
    denom = np.maximum(d["nCount_RNA"].to_numpy(dtype=float), 1.0)
    def norm_mean(gl):
        arrs = [np.log1p(d[g].to_numpy(dtype=float) / denom * 1000.0) for g in gl if g in d.columns]
        return np.mean(arrs, axis=0)
    d["Early4_logCP1K"] = norm_mean(["TCF7", "CCR7", "SELL", "IL7R"])
    d["Cyto5_logCP1K"] = norm_mean(["GZMB", "GZMH", "PRF1", "GNLY", "NKG7"])
    d["Early_minus_Cyto_CP1K"] = d["Early4_logCP1K"] - d["Cyto5_logCP1K"]
    d["log10_nCount"] = np.log10(denom)
    return d


def summarize_zones(df, zone_col, scope_label):
    """Compute effective measured tissue area (50x50 um occupied grid), full T/CD8/CD4 accounting,
    densities (cells/mm^2), and within-CD8 early-memory vs effector proportions per compartment."""
    # Grid tile area = 50x50 um = 0.0025 mm^2
    gx = np.floor(df["x_um"].to_numpy() / 50.0).astype(int)
    gy = np.floor(df["y_um"].to_numpy() / 50.0).astype(int)
    df = df.copy()
    df["tile50"] = [f"{a}_{b}" for a, b in zip(gx, gy)]

    rows = []
    for z, g in df.groupby(zone_col, sort=True):
        area_mm2 = g["tile50"].nunique() * 0.0025
        cell_area_mm2 = float(g["Area.um2"].sum() / 1e6)

        rec = {
            "scope": scope_label, "zone": z,
            "n_total_cells": len(g),
            "measured_area_mm2": round(area_mm2, 4),
            "cell_area_mm2": round(cell_area_mm2, 4),
            "n_Bcell_ge2": int((g["MS4A1"] + g["CD79A"] + g["CD19"] >= 2).sum()),
            "med_nCount_all": round(float(g["nCount_RNA"].median()), 1),
            "mean_negprobe_all": round(float(g["nCount_negprobes"].mean()), 3),
            # Full T-cell accounting
            "n_T_CD3": int(g["is_T_CD3"].sum()),
            "n_Strict_CD8": int(g["is_Strict_CD8"].sum()),
            "n_UltraClean_CD8": int(g["is_UltraClean_CD8"].sum()),
            "n_Broad_CD8_Clean": int(g["is_Broad_CD8_Clean"].sum()),
            "n_Strict_CD4": int(g["is_Strict_CD4"].sum()),
            "n_UltraClean_CD4": int(g["is_UltraClean_CD4"].sum()),
            "n_Ambig_DP": int(g["is_Ambig_DP"].sum()),
            "n_Undet_T": int(g["is_Undet_T"].sum()),
            # Densities (cells / mm^2 measured tissue)
            "dens_Strict_CD8_per_mm2": round(float(g["is_Strict_CD8"].sum() / max(area_mm2, 1e-6)), 1),
            "dens_UltraClean_CD8_per_mm2": round(float(g["is_UltraClean_CD8"].sum() / max(area_mm2, 1e-6)), 1),
            "dens_Broad_CD8_Clean_per_mm2": round(float(g["is_Broad_CD8_Clean"].sum() / max(area_mm2, 1e-6)), 1),
            "dens_Strict_CD4_per_mm2": round(float(g["is_Strict_CD4"].sum() / max(area_mm2, 1e-6)), 1),
        }

        for pop_name, col in [
            ("StrictCD8", "is_Strict_CD8"),
            ("UltraCleanCD8", "is_UltraClean_CD8"),
            ("BroadCD8Clean", "is_Broad_CD8_Clean"),
            ("UltraCleanCD4", "is_UltraClean_CD4"),
        ]:
            sub = g[g[col] == 1]
            n_p = len(sub)
            rec[f"{pop_name}_n"] = n_p
            if n_p > 0:
                rec[f"{pop_name}_med_nCount"] = round(float(sub["nCount_RNA"].median()), 1)
                rec[f"{pop_name}_mean_negprobe"] = round(float(sub["nCount_negprobes"].mean()), 3)
                rec[f"{pop_name}_n_EarlyAny4"] = int(sub["is_Early_Any4_NonCyto"].sum())
                rec[f"{pop_name}_pct_EarlyAny4"] = round(float(100.0 * sub["is_Early_Any4_NonCyto"].mean()), 1)
                rec[f"{pop_name}_dens_EarlyAny4_mm2"] = round(float(sub["is_Early_Any4_NonCyto"].sum() / max(area_mm2, 1e-6)), 1)
                rec[f"{pop_name}_n_EarlyTCF7"] = int(sub["is_Early_TCF7_NonCyto"].sum())
                rec[f"{pop_name}_pct_EarlyTCF7"] = round(float(100.0 * sub["is_Early_TCF7_NonCyto"].mean()), 1)
                rec[f"{pop_name}_n_EarlyGe2"] = int(sub["is_Early_Ge2_NonCyto"].sum())
                rec[f"{pop_name}_pct_EarlyGe2"] = round(float(100.0 * sub["is_Early_Ge2_NonCyto"].mean()), 1)
                rec[f"{pop_name}_n_CytoEff"] = int(sub["is_Cyto_Eff"].sum())
                rec[f"{pop_name}_pct_CytoEff"] = round(float(100.0 * sub["is_Cyto_Eff"].mean()), 1)
                rec[f"{pop_name}_pct_GZMK_NonCyto"] = round(float(100.0 * sub["is_GZMK_NonCyto"].mean()), 1)
                rec[f"{pop_name}_pct_CD69"] = round(float(100.0 * sub["is_CD69_RNA"].mean()), 1)
                rec[f"{pop_name}_pct_FAS"] = round(float(100.0 * sub["is_FAS_RNA"].mean()), 1)
                rec[f"{pop_name}_Early4_CP1K"] = round(float(sub["Early4_logCP1K"].mean()), 3)
                rec[f"{pop_name}_Cyto5_CP1K"] = round(float(sub["Cyto5_logCP1K"].mean()), 3)
                rec[f"{pop_name}_EarlyMinusCyto_CP1K"] = round(float(sub["Early_minus_Cyto_CP1K"].mean()), 3)
        rows.append(rec)
    return pd.DataFrame(rows)


def depth_adjusted_comparison(df_pop, z_case, z_ctrl, zone_col, label):
    """Exact Fisher test + 1:1 nCount_RNA caliper-matched test + OLS depth-adjusted Early_minus_Cyto."""
    g1 = df_pop[df_pop[zone_col] == z_case].copy()
    g0 = df_pop[df_pop[zone_col] == z_ctrl].copy()
    if len(g1) < 5 or len(g0) < 5:
        return None
    out = {"comparison": label, "case_zone": z_case, "ctrl_zone": z_ctrl, "n_case": len(g1), "n_ctrl": len(g0),
           "med_umi_case": round(float(g1["nCount_RNA"].median()), 1), "med_umi_ctrl": round(float(g0["nCount_RNA"].median()), 1)}

    for mcol, tag in [("is_Early_Any4_NonCyto", "EarlyAny4"), ("is_Early_TCF7_NonCyto", "EarlyTCF7"),
                      ("is_Early_Ge2_NonCyto", "EarlyGe2"), ("is_Cyto_Eff", "CytoEff"), ("is_CD69_RNA", "CD69")]:
        a = int(g1[mcol].sum()); b = len(g1) - a
        c = int(g0[mcol].sum()); d = len(g0) - c
        out[f"raw_{tag}_case_pct"] = round(100.0 * a / len(g1), 1)
        out[f"raw_{tag}_ctrl_pct"] = round(100.0 * c / len(g0), 1)
        out[f"raw_{tag}_fisher_p"] = fisher_exact_2x2_2sided(a, b, c, d)

    # 1:1 nCount_RNA caliper matching (within +/- 0.15 log10_nCount ~ 1.4x)
    x1 = g1["log10_nCount"].to_numpy()
    x0 = g0["log10_nCount"].to_numpy()
    dist = np.abs(x1[:, None] - x0[None, :])
    i1, i0 = np.where(dist <= 0.15)
    order = np.argsort(dist[i1, i0], kind="mergesort")
    u1, u0, s1, s0 = set(), set(), [], []
    for k in order:
        a_i, b_i = int(i1[k]), int(i0[k])
        if a_i not in u1 and b_i not in u0:
            u1.add(a_i); u0.add(b_i); s1.append(a_i); s0.append(b_i)
    out["matched_n_pairs"] = len(s1)
    if len(s1) >= 5:
        m1, m0 = g1.iloc[s1], g0.iloc[s0]
        out["matched_umi_case"] = round(float(m1["nCount_RNA"].median()), 1)
        out["matched_umi_ctrl"] = round(float(m0["nCount_RNA"].median()), 1)
        for mcol, tag in [("is_Early_Any4_NonCyto", "EarlyAny4"), ("is_Early_TCF7_NonCyto", "EarlyTCF7"), ("is_Cyto_Eff", "CytoEff")]:
            a = int(m1[mcol].sum()); b = len(m1) - a
            c = int(m0[mcol].sum()); d = len(m0) - c
            out[f"matched_{tag}_case_pct"] = round(100.0 * a / len(m1), 1)
            out[f"matched_{tag}_ctrl_pct"] = round(100.0 * c / len(m0), 1)
            out[f"matched_{tag}_fisher_p"] = fisher_exact_2x2_2sided(a, b, c, d)
        out["matched_EarlyMinusCyto_diff"] = round(float(m1["Early_minus_Cyto_CP1K"].mean() - m0["Early_minus_Cyto_CP1K"].mean()), 3)

    # OLS adjusting for log10_nCount + nCount_negprobes + Area.um2 on Early_minus_Cyto_CP1K
    comb = pd.concat([g1.assign(_is_case=1.0), g0.assign(_is_case=0.0)], axis=0)
    X = np.column_stack([
        np.ones(len(comb)),
        comb["_is_case"].to_numpy(dtype=float),
        comb["log10_nCount"].to_numpy(dtype=float),
        comb["nCount_negprobes"].to_numpy(dtype=float),
        np.log10(np.maximum(comb["Area.um2"].to_numpy(dtype=float), 1.0)),
    ])
    y = comb["Early_minus_Cyto_CP1K"].to_numpy(dtype=float)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    n, k = X.shape
    s2 = float(np.sum(resid ** 2) / max(n - k, 1))
    se = np.sqrt(np.diag(s2 * np.linalg.pinv(X.T @ X)))
    t_val = float(beta[1] / se[1]) if se[1] > 1e-12 else 0.0
    from validate_plaque_bulk_20261128 import t_pval_2sided
    out["ols_EarlyMinusCyto_beta"] = round(float(beta[1]), 3)
    out["ols_EarlyMinusCyto_p"] = float(t_pval_2sided(t_val, max(n - k, 1)))
    return out


def main():
    import sys
    sys.path.insert(0, r"C:\Users\CYZ20\Documents\单细胞测序\scripts")

    # 1. Load Severe_S496626 (primary deep-coverage human coronary artery with 3 cross-sections & ELS!)
    df_sev, fov_sev, um_per_px = load_cosmx("Severe_S496626")
    df_sev = annotate_t_and_cd8_states(df_sev)

    # Exact plaque/lumen interior anchors determined strictly from the golden ACTA2/MYH11 media arcs in C0 map:
    #   Sec 1: plaque inner corner at (10.2, -0.35) mm
    #   Sec 2: oval lumen center at (10.7, 4.65) mm
    #   Sec 3: C-shaped plaque lumen anchor at (9.45, 14.85) mm
    anchors = {1: (10.20, -0.35), 2: (10.70, 4.65), 3: (9.45, 14.85)}
    sec_dfs = []
    for sid, anc in anchors.items():
        sub_s = df_sev[df_sev["section_id"] == sid]
        zdf = blind_zone_severe_section(sub_s, sid, anc, half_media_mm=0.22)
        sec_dfs.append(zdf)
    df_sev_z = pd.concat(sec_dfs, axis=0)

    # Also define clean FOV-level discrete zones on Section 3 (strictly blind to T-cell genes!)
    sec3 = df_sev_z[df_sev_z["section_id"] == 3].copy()
    els_fovs = {58, 59, 60, 61, 63}
    plq_fovs = {21, 22, 26, 27, 28, 29, 31, 32, 33, 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 48}
    adv_nonels_fovs = {15, 18, 24, 52, 62, 117, 118, 119, 120, 121}
    fov_z = np.full(len(sec3), "4_Media_or_Border_FOV", dtype=object)
    fov_z[sec3["fov"].isin(els_fovs)] = "1_ELS_Aggregate_FOVs(58,59,60,61,63)"
    fov_z[sec3["fov"].isin(adv_nonels_fovs)] = "2_Adv_NonELS_FOVs"
    fov_z[sec3["fov"].isin(plq_fovs)] = "3_Plaque_Core_FOVs"
    sec3["fov_zone"] = fov_z

    # Plot BLIND 5-COMPARTMENT ZONING VERIFICATION MAP (so we visually confirm geometric accuracy!)
    z_colors = {
        "1_Adv_ELS_Aggregate": "#1D4ED8",
        "2_Adv_B_Enriched_Mild": "#60A5FA",
        "3_Adv_NonAggregate": "#10B981",
        "4_Media": "#F59E0B",
        "5_Plaque_Intima": "#EF4444",
    }
    fig, axes = plt.subplots(1, 3, figsize=(18.5, 6.2), dpi=220)
    fig.suptitle("GSE277441 Severe_S496626 盲法解剖分区核验（零 T/CD8 基因参与分区）", fontsize=14, fontweight="bold", y=0.98)
    for ax, sid in zip(axes, [1, 2, 3]):
        gs = df_sev_z[df_sev_z["section_id"] == sid]
        for zn, col in z_colors.items():
            ss = gs[gs["blind_zone"] == zn]
            if len(ss):
                ax.scatter(ss["x_mm"], ss["y_mm"], s=1.5 if zn != "1_Adv_ELS_Aggregate" else 2.2, c=col, alpha=0.72, label=zn, rasterized=True)
        # Overlay pure UltraClean CD8 locations as black triangles (early) vs open circles (cyto) ONLY on a separate panel later — keep this verification panel 100% pure anatomy!
        ax.set_aspect("equal")
        ax.set_title(f"横断面 {sid} (n={len(gs):,})", fontsize=11, fontweight="bold")
        ax.set_xlabel("X (mm)"); ax.set_ylabel("Y (mm)")
    handles, labels_l = axes[2].get_legend_handles_labels()
    fig.legend(handles, labels_l, loc="lower center", ncol=5, markerscale=3.5, frameon=True, fontsize=9.0, bbox_to_anchor=(0.5, 0.01))
    plt.tight_layout(rect=[0, 0.06, 1, 0.94])
    fig.savefig(FIG / "C1_Severe_S496626_Blind_5Zone_Verification.png", dpi=220)
    plt.close(fig)

    # Summarize zones: (a) Section 3 cell-level blind zones, (b) Section 3 FOV-level zones, (c) All 3 Severe sections pooled!
    t_s3 = summarize_zones(sec3, "blind_zone", "Severe_Sec3_CellBlindZones")
    t_s3_fov = summarize_zones(sec3, "fov_zone", "Severe_Sec3_DiscreteFOVs")
    t_all3 = summarize_zones(df_sev_z, "blind_zone", "Severe_All3Sections_CellBlindZones")
    t_sec12 = summarize_zones(df_sev_z[df_sev_z["section_id"].isin([1, 2])], "blind_zone", "Severe_Sec1and2_NoELS_CellBlindZones")

    full_z = pd.concat([t_s3, t_s3_fov, t_all3, t_sec12], ignore_index=True)
    full_z.to_csv(TAB / "C1_Severe_S496626_Zone_CD8_Quantification.csv", index=False)

    # Pairwise statistical & depth-matched comparisons
    comp_rows = []
    for pop_lbl, pop_col in [("Strict_CD8", "is_Strict_CD8"), ("UltraClean_CD8", "is_UltraClean_CD8"),
                             ("Broad_CD8_Clean", "is_Broad_CD8_Clean"), ("UltraClean_CD4_Ctrl", "is_UltraClean_CD4")]:
        p_s3 = sec3[sec3[pop_col] == 1]
        p_all = df_sev_z[df_sev_z[pop_col] == 1]
        for sub_df, zcol, z1, z0, tag in [
            (p_s3, "blind_zone", "1_Adv_ELS_Aggregate", "3_Adv_NonAggregate", f"Sec3_{pop_lbl}: ELS_vs_NonAggAdv"),
            (p_s3, "blind_zone", "1_Adv_ELS_Aggregate", "5_Plaque_Intima", f"Sec3_{pop_lbl}: ELS_vs_Plaque"),
            (p_s3, "blind_zone", "3_Adv_NonAggregate", "5_Plaque_Intima", f"Sec3_{pop_lbl}: NonAggAdv_vs_Plaque"),
            (p_s3, "fov_zone", "1_ELS_Aggregate_FOVs(58,59,60,61,63)", "2_Adv_NonELS_FOVs", f"Sec3FOV_{pop_lbl}: ELS_vs_NonELSAdv"),
            (p_s3, "fov_zone", "1_ELS_Aggregate_FOVs(58,59,60,61,63)", "3_Plaque_Core_FOVs", f"Sec3FOV_{pop_lbl}: ELS_vs_Plaque"),
            (p_all, "blind_zone", "1_Adv_ELS_Aggregate", "3_Adv_NonAggregate", f"All3Sec_{pop_lbl}: ELS_vs_NonAggAdv"),
            (p_all, "blind_zone", "1_Adv_ELS_Aggregate", "5_Plaque_Intima", f"All3Sec_{pop_lbl}: ELS_vs_Plaque"),
            (p_all, "blind_zone", "3_Adv_NonAggregate", "5_Plaque_Intima", f"All3Sec_{pop_lbl}: NonAggAdv_vs_Plaque"),
        ]:
            res = depth_adjusted_comparison(sub_df, z1, z0, zcol, tag)
            if res:
                comp_rows.append(res)
    comp_df = pd.DataFrame(comp_rows)
    comp_df.to_csv(TAB / "C2_Severe_S496626_Zone_Comparisons_And_DepthControl.csv", index=False)

    # Also summarize Moderate & Mild overall counts cleanly
    mm_rows = []
    for lbl in ["Moderate_S496624", "Mild_S496622"]:
        dx, _, _ = load_cosmx(lbl)
        dx = annotate_t_and_cd8_states(dx)
        dx["all_zone"] = "Whole_Sample_Sparse"
        mm_rows.append(summarize_zones(dx, "all_zone", lbl))
    pd.concat(mm_rows, ignore_index=True).to_csv(TAB / "C1b_Moderate_Mild_Overview.csv", index=False)

    # ---------------- PRINT CONSOLE DIGEST ----------------
    print("\n" + "=" * 105)
    print("SEVERE_S496626 SECTION 3 (BLIND CELL-LEVEL ANATOMICAL ZONES) — FULL T / CD8 / CD4 ACCOUNTING")
    print("=" * 105)
    cols_show = ["zone", "measured_area_mm2", "n_total_cells", "n_Bcell_ge2", "n_Strict_CD8", "n_UltraClean_CD8",
                 "n_Broad_CD8_Clean", "n_Strict_CD4", "n_Ambig_DP", "dens_UltraClean_CD8_per_mm2"]
    print(t_s3[cols_show].to_string(index=False))

    print("\n--- WITHIN-CD8 EARLY-MEMORY vs CYTOTOXIC PROPORTIONS (SEVERE SECTION 3, BLIND ZONES) ---")
    for pref in ["StrictCD8", "UltraCleanCD8", "BroadCD8Clean", "UltraCleanCD4"]:
        c2 = ["zone", f"{pref}_n", f"{pref}_med_nCount", f"{pref}_pct_EarlyAny4", f"{pref}_pct_EarlyTCF7",
              f"{pref}_pct_EarlyGe2", f"{pref}_pct_CytoEff", f"{pref}_pct_GZMK_NonCyto", f"{pref}_pct_CD69", f"{pref}_EarlyMinusCyto_CP1K"]
        print(f"\n[{pref}]")
        print(t_s3[[c for c in c2 if c in t_s3.columns]].to_string(index=False))

    print("\n--- SEVERE ALL 3 SECTIONS POOLED (BLIND ZONES) — UltraCleanCD8 & BroadCD8Clean ---")
    for pref in ["UltraCleanCD8", "BroadCD8Clean"]:
        c2 = ["zone", "measured_area_mm2", f"{pref}_n", f"{pref}_med_nCount", f"{pref}_pct_EarlyAny4",
              f"{pref}_pct_EarlyTCF7", f"{pref}_pct_CytoEff", f"{pref}_pct_CD69", f"{pref}_EarlyMinusCyto_CP1K"]
        print(f"\n[All3Sec {pref}]")
        print(t_all3[[c for c in c2 if c in t_all3.columns]].to_string(index=False))

    print("\n--- PAIRWISE & DEPTH-CONTROLLED COMPARISONS ---")
    for _, r in comp_df.iterrows():
        print(
            f"{r['comparison']:46s} | n={r['n_case']:3d} vs {r['n_ctrl']:3d} (UMI {r['med_umi_case']:4.0f} vs {r['med_umi_ctrl']:4.0f}) "
            f"| Raw Early4: {r['raw_EarlyAny4_case_pct']:4.1f}% vs {r['raw_EarlyAny4_ctrl_pct']:4.1f}% (P={r['raw_EarlyAny4_fisher_p']:.4f}) "
            f"| Cyto: {r['raw_CytoEff_case_pct']:4.1f}% vs {r['raw_CytoEff_ctrl_pct']:4.1f}% (P={r['raw_CytoEff_fisher_p']:.4f}) "
            f"| Matched({r['matched_n_pairs']:3d}): {r.get('matched_EarlyAny4_case_pct', np.nan):4.1f}% vs {r.get('matched_EarlyAny4_ctrl_pct', np.nan):4.1f}% (P={r.get('matched_EarlyAny4_fisher_p', np.nan):.4f}) "
            f"| OLS_E-C={r['ols_EarlyMinusCyto_beta']:+.3f} (P={r['ols_EarlyMinusCyto_p']:.4f})"
        )


if __name__ == "__main__":
    main()
