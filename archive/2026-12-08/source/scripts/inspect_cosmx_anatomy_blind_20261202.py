# -*- coding: utf-8 -*-
"""Blind anatomical reconstruction of GSE277441 Human Coronary CosMx SMI
(ZERO T-cell / CD8 / early-memory genes used in map construction or zone assignment!).

Checks:
  1. Exact pixel-to-micron scale & FOV physical footprint (mm^2) from Area/Area.um2 and fov_positions.
  2. Clustering of FOVs into the 3 distinct coronary cross-sections per donor.
  3. Mean.CD45 / Mean.CD68 fluorescence distributions vs RNA markers (sanity check on protein channels).
  4. Renders high-resolution BLIND anatomical maps (ACTA2 Media, DCN Adventitia, SPP1/CD68 Plaque,
     MS4A1/CD79A/CD19 B-cell clusters, Mean.CD45 density) with FOV IDs overlaid for Severe S496626
     (and Moderate S496624 / Mild S496622) so we can visually verify the exact ELS/TLS & anatomical layers!
"""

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
FIG = OUT / "figures"
TAB = OUT / "tables"
FIG.mkdir(parents=True, exist_ok=True)
TAB.mkdir(parents=True, exist_ok=True)

BLIND_GENES = [
    "fov", "cell_ID",
    # Non-T structural, myeloid, and B-cell markers ONLY (strictly blind to T/CD8/early-mem!)
    "MS4A1", "CD79A", "CD19", "IGKC", "IGHG1", "MZB1", "JCHAIN",
    "SPP1", "CD68", "C1QA", "C1QB", "C1QC", "APOE", "CD163", "LYZ", "HLA-DRA",
    "DCN", "LUM", "COL1A1", "COL1A2", "COL3A1", "CFD", "ADH1B",
    "ACTA2", "MYH11", "TAGLN", "MYL9", "CNN1",
    "PECAM1", "VWF", "ACKR1", "CLDN5",
    "CCL21", "CCL19", "IL7", "CXCL12",
]


def load_blind_sample(label):
    sdir = DL / label
    meta = pd.read_csv(next(sdir.glob("*metadata_file.csv.gz")))
    fov = pd.read_csv(next(sdir.glob("*fov_positions_file.csv.gz")))
    expr_p = next(sdir.glob("*exprMat_file.csv.gz"))
    hdr = pd.read_csv(expr_p, nrows=0).columns.tolist()
    usecols = [c for c in BLIND_GENES if c in hdr]
    expr = pd.read_csv(expr_p, usecols=usecols)
    assert len(meta) == len(expr)
    # Verify row alignment on (fov, cell_ID)
    assert (meta["fov"].to_numpy() == expr["fov"].to_numpy()).all()
    assert (meta["cell_ID"].to_numpy() == expr["cell_ID"].to_numpy()).all()

    df = pd.concat([meta, expr.drop(columns=["fov", "cell_ID"])], axis=1)
    # Exact um/px scale from Area.um2 / Area
    um_per_px = float(np.median(np.sqrt(df["Area.um2"] / np.maximum(df["Area"], 1.0))))
    df["x_mm"] = df["CenterX_global_px"] * um_per_px / 1000.0
    df["y_mm"] = df["CenterY_global_px"] * um_per_px / 1000.0

    # Non-T cell scores (log1p raw counts per cell, strictly blind to T cells!)
    def gsum(gl):
        pres = [g for g in gl if g in df.columns]
        return df[pres].sum(axis=1).to_numpy(dtype=float)

    df["cnt_Bcell"] = gsum(["MS4A1", "CD79A", "CD19"])
    df["cnt_Plasma"] = gsum(["IGKC", "IGHG1", "MZB1", "JCHAIN"])
    df["cnt_Macro"] = gsum(["SPP1", "CD68", "C1QA", "C1QB", "C1QC", "CD163", "LYZ"])
    df["cnt_SPP1"] = df["SPP1"].to_numpy(dtype=float) if "SPP1" in df.columns else 0.0
    df["cnt_AdvFib"] = gsum(["DCN", "LUM", "COL1A1", "COL1A2", "COL3A1", "CFD"])
    df["cnt_SMC"] = gsum(["ACTA2", "MYH11", "TAGLN", "MYL9", "CNN1"])
    df["cnt_Endo"] = gsum(["PECAM1", "VWF", "ACKR1", "CLDN5"])
    df["cnt_ACKR1"] = df["ACKR1"].to_numpy(dtype=float) if "ACKR1" in df.columns else 0.0
    return df, fov, um_per_px


def cluster_fovs_into_sections(fov_df, gap_mm=2.0):
    """Simple connected-components clustering of FOV centers into physical tissue cross-sections."""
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
        r = find(i)
        comps.setdefault(r, []).append(i)
    # Order sections left-to-right / top-to-bottom
    ordered = sorted(comps.values(), key=lambda idxs: (round(float(np.mean(xy[idxs, 0])), 1), round(float(np.mean(xy[idxs, 1])), 1)))
    sec_id = np.zeros(n, dtype=int)
    for sid, idxs in enumerate(ordered, start=1):
        for i in idxs:
            sec_id[i] = sid
    fov_df = fov_df.copy()
    fov_df["section_id"] = sec_id
    return fov_df


# Process all 3 arteries and save FOV-level blind summary
for label in ["Severe_S496626", "Moderate_S496624", "Mild_S496622"]:
    df, fov, um_per_px = load_blind_sample(label)
    fov = cluster_fovs_into_sections(fov, gap_mm=1.8)
    fov_sec_map = dict(zip(fov["FOV"], fov["section_id"]))
    df["section_id"] = df["fov"].map(fov_sec_map)

    print(f"\n=== {label}: um_per_px={um_per_px:.5f}, sections={fov['section_id'].value_counts().sort_index().to_dict()} ===")
    # Check Mean.CD45 and Mean.CD68 fluorescence vs Bcell/Macro/SMC (protein channel audit!)
    b_mask = df["cnt_Bcell"] >= 2
    m_mask = (df["cnt_Macro"] >= 3) & (~b_mask)
    s_mask = (df["cnt_SMC"] >= 3) & (df["cnt_Bcell"] == 0) & (df["cnt_Macro"] == 0)
    print(f"  Protein channel check (Mean.CD45 median): Bcell={df.loc[b_mask,'Mean.CD45'].median():.1f}, Macro={df.loc[m_mask,'Mean.CD45'].median():.1f}, SMC={df.loc[s_mask,'Mean.CD45'].median():.1f}")
    print(f"  Protein channel check (Mean.CD68 median): Bcell={df.loc[b_mask,'Mean.CD68'].median():.1f}, Macro={df.loc[m_mask,'Mean.CD68'].median():.1f}, SMC={df.loc[s_mask,'Mean.CD68'].median():.1f}")

    # FOV-level blind summary
    fov_rows = []
    for fid, g in df.groupby("fov", sort=True):
        # Measure actual FOV area covered by cells (local span in mm^2, or standard CosMx FOV 0.51x0.51 mm = 0.260 mm^2)
        dx = (g["CenterX_local_px"].max() - g["CenterX_local_px"].min()) * um_per_px / 1000.0
        dy = (g["CenterY_local_px"].max() - g["CenterY_local_px"].min()) * um_per_px / 1000.0
        fov_rows.append({
            "sample": label, "section_id": int(g["section_id"].iloc[0]), "fov": int(fid),
            "n_cells": len(g),
            "x_mm_mean": float(g["x_mm"].mean()), "y_mm_mean": float(g["y_mm"].mean()),
            "cell_area_sum_mm2": float(g["Area.um2"].sum() / 1e6),
            "bbox_area_mm2": float(dx * dy),
            "med_nCount": float(g["nCount_RNA"].median()),
            "n_Bcell_ge2": int((g["cnt_Bcell"] >= 2).sum()),
            "n_Bcell_ge1": int((g["cnt_Bcell"] >= 1).sum()),
            "pct_Bcell_ge2": float(100.0 * (g["cnt_Bcell"] >= 2).mean()),
            "n_Plasma_ge3": int((g["cnt_Plasma"] >= 3).sum()),
            "mean_SPP1": float(g["cnt_SPP1"].mean()),
            "mean_Macro": float(g["cnt_Macro"].mean()),
            "mean_AdvFib": float(g["cnt_AdvFib"].mean()),
            "mean_SMC": float(g["cnt_SMC"].mean()),
            "mean_CD45_prot": float(g["Mean.CD45"].mean()),
            "pct_CD45_hi": float(100.0 * (g["Mean.CD45"] > df["Mean.CD45"].quantile(0.85)).mean()),
        })
    fdf = pd.DataFrame(fov_rows)
    fdf.to_csv(TAB / f"C0_Blind_FOV_Summary_{label}.csv", index=False)

    # Show top B-cell-enriched FOVs (potential ELS/TLS!)
    top_b = fdf.sort_values("n_Bcell_ge2", ascending=False).head(12)
    print(f"  Top 12 B-cell FOVs in {label}:")
    print(top_b[["section_id", "fov", "n_cells", "n_Bcell_ge2", "pct_Bcell_ge2", "n_Plasma_ge3", "mean_AdvFib", "mean_SMC", "mean_SPP1", "mean_CD45_prot"]].to_string(index=False))

    # Plot BLIND spatial anatomical map for Severe_S496626 (all 3 cross-sections side-by-side)
    if label == "Severe_S496626":
        secs = sorted(fdf["section_id"].unique())
        fig, axes = plt.subplots(1, len(secs), figsize=(6.2 * len(secs), 6.2), dpi=220)
        if len(secs) == 1:
            axes = [axes]
        fig.suptitle("GSE277441 Severe_S496626（3 个冠脉横断面）：盲于 T/CD8 基因的纯解剖与 B 细胞聚集图", fontsize=13.5, fontweight="bold", y=0.98)
        for ax, sid in zip(axes, secs):
            gs = df[df["section_id"] == sid]
            # Assign blind non-T dominant display category per cell
            bg = gs
            ax.scatter(bg["x_mm"], bg["y_mm"], s=0.8, c="#E5E7EB", alpha=0.5, rasterized=True)
            smc = gs[gs["cnt_SMC"] >= 3]
            adv = gs[(gs["cnt_AdvFib"] >= 3) & (gs["cnt_SMC"] < 3)]
            mac = gs[(gs["cnt_Macro"] >= 3) & (gs["cnt_Bcell"] < 2)]
            bcl = gs[gs["cnt_Bcell"] >= 2]
            ax.scatter(smc["x_mm"], smc["y_mm"], s=1.2, c="#F59E0B", alpha=0.55, label="中膜平滑肌 (ACTA2/MYH11)", rasterized=True)
            ax.scatter(adv["x_mm"], adv["y_mm"], s=1.2, c="#10B981", alpha=0.50, label="外膜成纤维 (DCN/LUM/COL1A1)", rasterized=True)
            ax.scatter(mac["x_mm"], mac["y_mm"], s=1.6, c="#EF4444", alpha=0.65, label="斑块巨噬 (SPP1/CD68/C1Q)", rasterized=True)
            ax.scatter(bcl["x_mm"], bcl["y_mm"], s=5.0, c="#1D4ED8", alpha=0.92, label="B 细胞 (MS4A1/CD79A/CD19≥2)", rasterized=True)
            # Annotate FOV numbers cleanly
            fsub = fdf[fdf["section_id"] == sid]
            for _, fr in fsub.iterrows():
                col = "#1E3A8A" if fr["n_Bcell_ge2"] >= 20 else "#374151"
                fw = "bold" if fr["n_Bcell_ge2"] >= 20 else "normal"
                ax.text(fr["x_mm_mean"], fr["y_mm_mean"], str(int(fr["fov"])), fontsize=5.8, color=col, fontweight=fw, ha="center", va="center")
            ax.set_aspect("equal")
            ax.set_title(f"横断面 {sid} (FOV={len(fsub)}, 细胞={len(gs):,}, B≥2={len(bcl):,})", fontsize=10.5, fontweight="bold")
            ax.set_xlabel("X (mm)")
            ax.set_ylabel("Y (mm)")
        handles, labels_l = axes[0].get_legend_handles_labels()
        fig.legend(handles, labels_l, loc="lower center", ncol=4, markerscale=3.0, frameon=True, fontsize=9.0, bbox_to_anchor=(0.5, 0.01))
        plt.tight_layout(rect=[0, 0.06, 1, 0.94])
        out_p = FIG / "C0_Severe_S496626_Blind_Anatomy_Map.png"
        fig.savefig(out_p, dpi=220)
        plt.close(fig)
        print("Saved blind anatomy map:", out_p)
