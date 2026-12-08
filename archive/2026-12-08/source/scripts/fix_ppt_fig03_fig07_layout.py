# -*- coding: utf-8 -*-
"""生成仅修正图例遮挡与点大小的 PPT 专用干净版 Fig03 与 Fig07（不改动任何已封存 v1-v4 文件）。"""

from pathlib import Path
import sys
import json
import numpy as np
import pandas as pd

ROOT = Path(r"C:\Users\CYZ20\Documents\单细胞测序")
sys.path.insert(0, str(ROOT / "results/LUO_SINGLE_COHORT_v1/run01/local_site"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D

R_V2 = ROOT / "results/LUO_CLOSURE_ERRATA_v2/run01"
T_V2 = ROOT / "results/tables/LUO_CLOSURE_ERRATA_v2"
T_V1_NICHE = ROOT / "results/tables/LUO_NICHE_REGULON_CLOSURE_v1"
T_V1_DISC = ROOT / "results/tables/LUO_DISCOVERY_REFINEMENT_v1"
OUT_FIG = ROOT / "reports/给老师检查的阶段汇报_20261124/figures_ppt_clean"
OUT_FIG.mkdir(parents=True, exist_ok=True)


def set_cn_style():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Microsoft YaHei", "SimHei", "Arial", "DejaVu Sans"],
        "axes.unicode_minus": False,
        "axes.edgecolor": "#334155",
        "axes.linewidth": 0.9,
        "xtick.labelsize": 8.2,
        "ytick.labelsize": 8.2,
        "axes.labelsize": 9.2,
        "axes.titlesize": 10.2,
        "figure.facecolor": "white",
        "savefig.facecolor": "white",
    })


def set_en_style():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "DejaVu Sans", "Liberation Sans"],
        "axes.unicode_minus": False,
        "axes.edgecolor": "#334155",
        "axes.linewidth": 0.9,
        "xtick.labelsize": 8.2,
        "ytick.labelsize": 8.2,
        "axes.labelsize": 9.2,
        "axes.titlesize": 10.0,
        "figure.facecolor": "white",
        "savefig.facecolor": "white",
    })


def style_ax(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


r_done = json.loads((R_V2 / "remote/r_compute_done.json").read_text(encoding="utf-8"))

# ==============================================================================
# 1. CLEAN FIG03 (Zero legend overlap on Panel A and Panel C!)
# ==============================================================================
set_cn_style()
print("Rendering clean Fig03 for PPT...")
cor_cells = pd.read_csv(T_V1_DISC / "M2_coronary4_3029_cells_3methods_and_programs.csv.gz")
cor_bench = pd.read_csv(T_V1_DISC / "M2_coronary_3methods_benchmark.csv")
cor_cl_mk = pd.read_csv(T_V1_DISC / "M2_coronary_3methods_cluster_markers.csv")
cor_cond = pd.read_csv(T_V1_DISC / "M2_coronary_condition_state_and_program_summary.csv")
cor_unit = pd.read_csv(T_V1_DISC / "M2_coronary_sample_and_unit_summary.csv")

fig = plt.figure(figsize=(19.2, 11.6))
gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.40, wspace=0.34)
ds_palette = {"GSE198750": "#457B9D", "GSE184073": "#D62828", "GSE131778": "#E76F51", "GSE317680": "#2A9D8F"}

ax = fig.add_subplot(gs[0, 0]); style_ax(ax)
for ds_nm, col_c in ds_palette.items():
    m = cor_cells["dataset"] == ds_nm
    ax.scatter(cor_cells.loc[m, "M1_UMAP1"], cor_cells.loc[m, "M1_UMAP2"], s=5.5, alpha=0.65, c=col_c, edgecolors="none", label=f"{ds_nm} (n={int(m.sum())})")
ax.set_xlabel("M1_Luo UMAP_1 (Harmony按sample_batch)", fontsize=9.0)
ax.set_ylabel("M1_Luo UMAP_2", fontsize=9.0)
ax.set_title("A. 问题诊断：直接套用 Harmony 致跨平台队列割裂\n(kNN跨队列混合熵仅 0.073，3'/5'/分选批次未融合)", fontsize=10.0, fontweight="bold", loc="left", color="#9B2226")
# Move legend to completely empty upper-left quadrant!
ax.legend(loc="upper left", fontsize=7.6, markerscale=2.0, frameon=True, facecolor="white", framealpha=0.95)

ax = fig.add_subplot(gs[0, 1]); style_ax(ax)
for ds_nm, col_c in ds_palette.items():
    m = cor_cells["dataset"] == ds_nm
    ax.scatter(cor_cells.loc[m, "M3_UMAP1"], cor_cells.loc[m, "M3_UMAP2"], s=5.5, alpha=0.65, c=col_c, edgecolors="none", label=ds_nm)
c6_m = cor_cells["M3_RPCA_cluster"] == "RPCA_C6"
cx, cy = float(cor_cells.loc[c6_m, "M3_UMAP1"].median()), float(cor_cells.loc[c6_m, "M3_UMAP2"].median())
ax.scatter(cor_cells.loc[c6_m, "M3_UMAP1"], cor_cells.loc[c6_m, "M3_UMAP2"], s=14, facecolors="none", edgecolors="#111111", lw=0.45, alpha=0.55)
ax.set_xlim(-6.5, 4.8); ax.set_ylim(5.5, 19.3)
ax.annotate("四队列共聚 RPCA_C6\nTCF7hi 记忆样簇 (n=197)\n(4/4 冠脉队列均汇入)", xy=(cx + 0.25, cy), xytext=(0.15, 16.4),
            fontsize=7.8, fontweight="bold", color="#111111",
            bbox=dict(boxstyle="round,pad=0.25", fc="#FFFBEB", ec="#D97706", alpha=0.95),
            arrowprops=dict(arrowstyle="->", color="#D97706", lw=1.3))
ax.set_xlabel("M3_RPCA UMAP_1 (Seurat v5 Anchor RPCA + 罗参数)", fontsize=9.0)
ax.set_ylabel("M3_RPCA UMAP_2", fontsize=9.0)
ax.set_title("B. 方法改进：Seurat v5 RPCA 实现四冠脉队列整合\n(kNN跨队列混合熵由 0.073 升至 0.510)", fontsize=10.0, fontweight="bold", loc="left", color="#1D3557")

ax = fig.add_subplot(gs[0, 2]); style_ax(ax)
cor_cells["Clean_Coronary_State"] = np.where(
    cor_cells["M3_RPCA_cluster"] == "RPCA_C6", "RPCA_C6: TCF7hi 记忆样簇 (n=197)",
    np.where(cor_cells["M3_RPCA_state"] == "GZMK+ Transitional CD8+ T", "GZMK+ 过渡效应 CD8+ T (n=1,468)",
    np.where(cor_cells["M3_RPCA_state"] == "Proliferating CD8+ T", "MKI67+ 增殖型 CD8+ T (n=68)",
             "PRF1+GZMB+ 细胞毒性 CD8+ T (n=1,296)"))
)
st_cor_pal = {
    "RPCA_C6: TCF7hi 记忆样簇 (n=197)": "#D62828",
    "GZMK+ 过渡效应 CD8+ T (n=1,468)": "#457B9D",
    "PRF1+GZMB+ 细胞毒性 CD8+ T (n=1,296)": "#2A9D8F",
    "MKI67+ 增殖型 CD8+ T (n=68)": "#8E44AD",
}
for st_nm, col_c in st_cor_pal.items():
    m = cor_cells["Clean_Coronary_State"] == st_nm
    ax.scatter(cor_cells.loc[m, "M3_UMAP1"], cor_cells.loc[m, "M3_UMAP2"], s=10.5 if "RPCA_C6" in st_nm else 5.5,
               alpha=0.78, c=col_c, edgecolors="none", label=st_nm, zorder=4 if "RPCA_C6" in st_nm else 2)
# Expand bottom margin cleanly so legend sits in 100% white space below every cell!
ax.set_xlim(-6.5, 4.8); ax.set_ylim(2.4, 19.3)
ax.set_xlabel("纯冠脉壁/斑块 UMAP_1 (n=3,029 LUO_CD8AB)", fontsize=9.0)
ax.set_ylabel("纯冠脉壁/斑块 UMAP_2", fontsize=9.0)
ax.set_title("C. 四套纯冠脉队列共聚出 TCF7hi 记忆样簇 (RPCA_C6)", fontsize=10.0, fontweight="bold", loc="left")
ax.legend(loc="lower center", ncol=2, fontsize=7.0, markerscale=1.8, frameon=True, facecolor="white", framealpha=0.96, columnspacing=0.9, handletextpad=0.35)

ax = fig.add_subplot(gs[1, 0]); style_ax(ax)
m_names = ["M1: 罗标准流程\n(Harmony)", "M2: 陆瑶式去噪+周期\n(Harmony)", "M3: 锚点RPCA整合\n(引入罗参数)"]
x_m = np.arange(3)
mix_e = cor_bench["dataset_kNN_mixing_entropy"].to_numpy()
il7r_p = cor_bench["TCF7hi_IL7R_detection_pct"].to_numpy() / 100.0
clean_p = 1.0 - cor_bench["TCF7hi_GZMB_contamination_pct"].to_numpy() / 100.0
ax.bar(x_m - 0.25, mix_e, width=0.24, color="#264653", label="跨队列kNN混合熵")
ax.bar(x_m, il7r_p, width=0.24, color="#2A9D8F", label="TCF7hi簇 IL7R+ 比例")
ax.bar(x_m + 0.25, clean_p, width=0.24, color="#E76F51", label="TCF7hi簇 非杀伤纯度 (1-GZMB%)")
for i in range(3):
    ax.text(i - 0.25, mix_e[i] + 0.02, f"{mix_e[i]:.2f}", ha="center", fontsize=7.3, fontweight="bold")
    ax.text(i, il7r_p[i] + 0.02, f"{il7r_p[i]*100:.0f}%", ha="center", fontsize=7.3, fontweight="bold")
    ax.text(i + 0.25, clean_p[i] + 0.02, f"{clean_p[i]*100:.0f}%", ha="center", fontsize=7.3, fontweight="bold")
ax.set_xticks(x_m); ax.set_xticklabels(m_names, fontsize=7.9); ax.set_ylim(0, 1.15)
ax.set_ylabel("方法学评估指标 (0–1)", fontsize=9.2)
ax.set_title("D. 三种整合方法在 3,029 纯冠脉细胞上的定量对比", fontsize=10.2, fontweight="bold", loc="left")
ax.legend(loc="upper left", fontsize=7.3, frameon=True, facecolor="white")

ax = fig.add_subplot(gs[1, 1])
rpca_mk = cor_cl_mk[cor_cl_mk["method"] == "M3_Seurat5_RPCA"].copy()
c_ord = ["RPCA_C6", "RPCA_C8", "RPCA_C0", "RPCA_C2", "RPCA_C4", "RPCA_C1", "RPCA_C3", "RPCA_C5", "RPCA_C9", "RPCA_C7"]
rpca_mk = rpca_mk.set_index("cluster").loc[c_ord]
mk_cols = [("TCF7_pct", "TCF7"), ("LEF1_pct", "LEF1"), ("SELL_pct", "SELL"), ("CCR7_pct", "CCR7"),
           ("IL7R_pct", "IL7R"), ("CD69_pct", "CD69"), ("GZMK_pct", "GZMK"), ("GZMB_pct", "GZMB"),
           ("PRF1_pct", "PRF1"), ("GNLY_pct", "GNLY"), ("IFNG_pct", "IFNG"), ("MKI67_pct", "MKI67")]
mat_r = rpca_mk[[c for c, _ in mk_cols]].to_numpy(dtype=float)
z_r = (mat_r - mat_r.mean(axis=0, keepdims=True)) / np.maximum(mat_r.std(axis=0, keepdims=True), 1e-6)
ax.imshow(z_r, aspect="auto", cmap="RdBu_r", vmin=-1.8, vmax=2.0)
ax.set_yticks(np.arange(len(c_ord)))
ax.set_yticklabels([f"{c} ({int(rpca_mk.loc[c,'cells'])})" + (" ★" if c == "RPCA_C6" else "") for c in c_ord], fontsize=7.7)
ax.set_xticks(np.arange(len(mk_cols)))
ax.set_xticklabels([lbl for _, lbl in mk_cols], fontsize=7.7, rotation=35, ha="right")
ax.add_patch(mpatches.Rectangle((-0.48, -0.48), len(mk_cols) - 0.04, 0.96, fill=False, edgecolor="#D62828", lw=2.2))
for j in range(len(mk_cols)):
    ax.text(j, 0, f"{mat_r[0, j]:.0f}", ha="center", va="center", fontsize=6.7, fontweight="bold",
            color="white" if abs(z_r[0, j]) > 1.0 else "#111111")
ax.set_title("E. 冠脉 RPCA 10簇标志物谱 (RPCA_C6: TCF7 36% / GZMB 5%)", fontsize=10.0, fontweight="bold", loc="left")

ax = fig.add_subplot(gs[1, 2]); style_ax(ax)
cond_order = [
    ("GSE198750", "Non_Lesion_Coronary", "非病变冠脉\nGSE198750\n(3患者/5库)", "#457B9D"),
    ("GSE184073", "Plaque_SAP", "SAP 单混池\nGSE184073\n(1库, df=0)", "#60A5FA"),
    ("GSE184073", "Plaque_ACS", "ACS 单混池\nGSE184073\n(1库, df=0)", "#F87171"),
    ("GSE131778", "Coronary_Plaque_RCA", "病变右冠斑块\nGSE131778\n(rca1-3, n=292)", "#E76F51"),
]
cc_map = cor_cond.set_index(["dataset", "condition_detail"])
y_vals = [float(cc_map.loc[(ds, cd), "M3_RPCA_PureStem_C6_pct"]) for ds, cd, _, _ in cond_order]
y_rna = [float(cc_map.loc[(ds, cd), "RNA_stem_rule_pct"]) for ds, cd, _, _ in cond_order]
xc = np.arange(len(cond_order))
b_c6 = ax.bar(xc - 0.18, y_vals, width=0.34, color=[c for _, _, _, c in cond_order], alpha=0.92, label="RPCA_C6 聚类比例 (%)")
b_rn = ax.bar(xc + 0.18, y_rna, width=0.34, color="#264653", alpha=0.78, label="去聚类 RNA 记忆规则 (%)")
for i, (r1, r2) in enumerate(zip(b_c6, b_rn)):
    dy_c6 = 4.2 if i == 0 else 0.8
    ax.text(r1.get_x() + r1.get_width()/2, r1.get_height() + dy_c6, f"{r1.get_height():.1f}%", ha="center", fontsize=7.5, fontweight="bold", color="#1E293B")
    ax.text(r2.get_x() + r2.get_width()/2, r2.get_height() + 0.8, f"{r2.get_height():.1f}%", ha="center", fontsize=7.3, color="#264653")
u_198 = cor_unit[(cor_unit["dataset"] == "GSE198750") & (cor_unit["cells"] >= 15)]["M3_RPCA_PureStem_C6_pct"].to_numpy()
u_131 = cor_unit[(cor_unit["dataset"] == "GSE131778") & (cor_unit["cells"] >= 15)]["M3_RPCA_PureStem_C6_pct"].to_numpy()
ax.scatter(np.full(len(u_198), 0 - 0.25), u_198, s=20, c="white", edgecolors="#111111", zorder=5)
ax.scatter(np.full(len(u_131), 3 - 0.25), u_131, s=20, c="white", edgecolors="#111111", zorder=5)
ax.text(1.22, 33.2, "GSE184073 每组仅 1 混池 (df=0)\n簇比例 14.7% vs 3.2%；RNA规则 10.6% vs 10.1%\n仅作两份文库描述性对比，不足以推断 ACS 人群增加",
        ha="center", va="center", fontsize=6.9, color="#7C2D12", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.25", fc="#FFF7ED", ec="#F97316", alpha=0.96))
ax.set_xticks(xc); ax.set_xticklabels([lbl for _, _, lbl, _ in cond_order], fontsize=7.5); ax.set_ylim(0, 46)
ax.set_ylabel("冠脉纯 CD8αβ+ 中目标比例 (%)", fontsize=9.0)
ax.set_title("F. 各冠脉队列存在性展示（GSE184073 限描述性混池对比）", fontsize=9.8, fontweight="bold", loc="left")
ax.legend(loc="upper left", fontsize=7.2, frameon=True, facecolor="white")

fig.suptitle("图3 (排版洁净版) | 纯人冠状动脉血管壁与斑块整合基准 (3,029细胞/4队列)：RPCA共聚 RPCA_C6 与混池探索性边界\n数据源: GSE198750 (n=2,097) + GSE184073 (SAP/ACS各1混池, df=0, 不可作人群推断) + GSE131778 (n=292) + GSE317680 (n=100)",
             fontsize=11.8, fontweight="bold", y=0.995)
fig.savefig(OUT_FIG / "Fig03_clean_layout_for_PPT.png", dpi=300, bbox_inches="tight", pad_inches=0.14)
plt.close(fig)
print("Saved Fig03_clean_layout_for_PPT.png")

# ==============================================================================
# 2. CLEAN FIG07 (Panel A legend completely OUTSIDE plot; realistic point sizes!)
# ==============================================================================
set_en_style()
print("Rendering clean Fig07 for PPT...")
umap_eco = pd.read_csv(T_V2 / "N1_whole_coronary_umap_plot_coords_v2.csv.gz")
eco26 = pd.read_csv(T_V2 / "N1_coronary_26sample_ecosystem_proportions_v2.csv")
cc_cd8 = pd.read_csv(T_V2 / "N2_GSE314596_AdaptedCellChat_CD8_states_focused_LR_v2.csv")
cc_wirka = pd.read_csv(T_V2 / "N3_GSE131778_WirkaPlaque_CD8_Stem_focused_LR_v2.csv")
pb_niche = pd.read_csv(T_V1_NICHE / "N2_GSE314596_donor26_niche_pseudobulk.csv.gz")

fig = plt.figure(figsize=(23.2, 12.2))
gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.40, wspace=0.56, width_ratios=[1.48, 0.94, 1.02])

# Split gs[0, 0] cleanly into UMAP canvas + dedicated external legend panel (ZERO overlap!)
gs_a = gs[0, 0].subgridspec(1, 2, width_ratios=[1.0, 0.58], wspace=0.04)
axA = fig.add_subplot(gs_a[0, 0])
axA_leg = fig.add_subplot(gs_a[0, 1])
axA_leg.axis("off")

# Realistic point sizes so C2b/ISG/cDC1 are clearly highlighted WITHOUT covering all background T cells!
broad_map = {
    "CD8_C2b_TrStem": ("CD8 C2b: Tr-Stem (704)", "#DC2626", 5.8, 7),
    "CD8_ISG": ("CD8 ISG+ (188, Closed)", "#0284C7", 5.8, 6),
    "CD8_C2a_Naive": ("CD8 C2a: Naive (1,449)", "#38BDF8", 3.0, 4),
    "CD8_GZMK_Trans": ("CD8 GZMK+/Cyto/Prolif (13,632)", "#93C5FD", 1.8, 2),
    "CD8_PRF1_GZMB_Cyto": ("CD8 GZMK+/Cyto/Prolif (13,632)", "#93C5FD", 1.8, 2),
    "CD8_Prolif": ("CD8 GZMK+/Cyto/Prolif (13,632)", "#93C5FD", 1.8, 2),
    "CD4_Tconv": ("CD4+ T / Treg / NK (30,048)", "#CBD5E1", 1.5, 1),
    "CD4_Treg": ("CD4+ T / Treg / NK (30,048)", "#CBD5E1", 1.5, 1),
    "NK_Innate": ("CD4+ T / Treg / NK (30,048)", "#CBD5E1", 1.5, 1),
    "T_Other_Unassigned": ("CD4+ T / Treg / NK (30,048)", "#CBD5E1", 1.5, 1),
    "cDC1_XCR1_CLEC9A": ("cDC1: XCR1+CLEC9A+ (258)", "#7C3AED", 6.2, 5),
    "cDC2_CD1C": ("cDC2 / pDC (2,600)", "#C084FC", 2.4, 3),
    "pDC": ("cDC2 / pDC (2,600)", "#C084FC", 2.4, 3),
    "Macro_Foamy_TREM2": ("Macrophages / Mono (21,196)", "#F59E0B", 1.8, 2),
    "Macro_Inflam_IL1B": ("Macrophages / Mono (21,196)", "#F59E0B", 1.8, 2),
    "Macro_Resident_LYVE1": ("Macrophages / Mono (21,196)", "#F59E0B", 1.8, 2),
    "Mono_CD14_CD16": ("Macrophages / Mono (21,196)", "#F59E0B", 1.8, 2),
    "Endothelium": ("Vascular Endothelium (19,241)", "#10B981", 1.8, 2),
    "Lymphatic": ("Lymphatic IL7+CCL21+ (780)", "#047857", 4.5, 4),
    "SMCPericyte": ("SMC / Pericyte (20,302)", "#64748B", 1.8, 1),
    "ModSMC": ("FAP+ Modulated SMC (6,199)", "#EC4899", 2.2, 3),
    "Fibroblast1": ("Fibroblast 1/2 (21,162)", "#FDBA74", 1.8, 1),
    "Fibroblast2": ("Fibroblast 1/2 (21,162)", "#FDBA74", 1.8, 1),
    "BCells": ("B / Plasma / Mast / Glia (12,580)", "#94A3B8", 1.6, 1),
    "PlasmaCells": ("B / Plasma / Mast / Glia (12,580)", "#94A3B8", 1.6, 1),
    "Mast": ("B / Plasma / Mast / Glia (12,580)", "#94A3B8", 1.6, 1),
    "Glia": ("B / Plasma / Mast / Glia (12,580)", "#94A3B8", 1.6, 1),
    "Proliferating": ("B / Plasma / Mast / Glia (12,580)", "#94A3B8", 1.6, 1),
}
umap_eco["plot_label"] = umap_eco["fine_compartment"].map(lambda k: broad_map.get(k, ("Other", "#E2E8F0", 1.0, 1))[0])
seen_leg = {}
for fc, (lbl, col, sz, z) in sorted(broad_map.items(), key=lambda x: x[1][3]):
    if lbl not in seen_leg:
        seen_leg[lbl] = (col, sz, z)

legend_handles = []
# Plot low-z first, highlight high-z on top; order legend cleanly with highlighted focal populations on top
for lbl, (col, sz, z) in sorted(seen_leg.items(), key=lambda x: x[1][2]):
    sub = umap_eco[umap_eco["plot_label"] == lbl]
    if len(sub) > 0:
        axA.scatter(sub["wnnUMAP_1"], sub["wnnUMAP_2"], s=sz, c=col, alpha=0.86 if z >= 4 else 0.55,
                    edgecolors="black" if z >= 5 else "none", linewidths=0.18 if z >= 5 else 0.0,
                    zorder=z, rasterized=True)

for lbl, (col, sz, z) in sorted(seen_leg.items(), key=lambda x: -x[1][2]):
    legend_handles.append(
        Line2D([0], [0], marker="o", color="none", label=lbl,
               markerfacecolor=col, markeredgecolor="black" if z >= 5 else "none",
               markeredgewidth=0.5 if z >= 5 else 0.0, markersize=6.2 if z >= 4 else 5.2)
    )

# Add subtle clean island labels directly on open space so reader immediately recognizes major compartments
island_notes = [
    (-2.8, 10.6, "T / NK"),
    (8.8, 11.1, "B Cells"),
    (11.3, 2.2, "Myeloid\n+ cDC1"),
    (-9.5, -3.1, "SMC /\nPericyte"),
    (2.8, -7.8, "Fibroblasts"),
    (-6.8, -11.6, "Endothelium"),
    (1.8, -9.2, "Lymphatic"),
]
for tx, ty, tlbl in island_notes:
    axA.text(tx, ty, tlbl, fontsize=6.8, fontweight="bold", color="#1E293B", ha="center", va="center",
             bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.72), zorder=10)

axA.set_xlim(-15.5, 15.2); axA.set_ylim(-14.2, 12.6)
axA.set_title("A  Closed 150,339/150,339 Whole-Coronary WNN Atlas\n(28 Compartments incl. CD8_ISG=188; Legend Moved Outside)", fontweight="bold", loc="left", fontsize=9.4)
axA.set_xlabel("WNN UMAP 1 (RNA + 279 CITE-seq ADTs)", fontsize=8.8)
axA.set_ylabel("WNN UMAP 2", fontsize=8.8)
axA_leg.legend(handles=legend_handles, loc="center left", bbox_to_anchor=(0.0, 0.5),
               fontsize=7.0, frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1",
               title="14 Display Groups\n(Exact 150,339 Cells)", title_fontsize=7.4, labelspacing=0.62)

# Panel B
axB = fig.add_subplot(gs[0, 1])
comp_groups = [
    ("Endothelium/Lymph", ["pct_Endothelium", "pct_Lymphatic"], "#10B981"),
    ("SMC/Pericyte", ["pct_SMCPericyte"], "#64748B"),
    ("FAP+ ModSMC", ["pct_ModSMC"], "#EC4899"),
    ("Fibroblasts", ["pct_Fibroblast1", "pct_Fibroblast2"], "#F97316"),
    ("Macrophages/Mono", ["pct_Macro_Foamy_TREM2", "pct_Macro_Inflam_IL1B", "pct_Macro_Resident_LYVE1", "pct_Mono_CD14_CD16"], "#F59E0B"),
    ("cDC1/cDC2/pDC", ["pct_cDC1_XCR1_CLEC9A", "pct_cDC2_CD1C", "pct_pDC"], "#8B5CF6"),
    ("CD4/NK/B/Other", ["pct_CD4_Tconv", "pct_CD4_Treg", "pct_NK_Innate", "pct_T_Other_Unassigned", "pct_BCells", "pct_PlasmaCells", "pct_Mast", "pct_Glia", "pct_Proliferating"], "#94A3B8"),
    ("CD8 Other (incl. ISG)", ["pct_CD8_GZMK_Trans", "pct_CD8_PRF1_GZMB_Cyto", "pct_CD8_C2a_Naive", "pct_CD8_Prolif", "pct_CD8_ISG"], "#3B82F6"),
    ("CD8 C2b (Tr-Stem)", ["pct_CD8_C2b_TrStem"], "#DC2626"),
]
hf_order = ["Donor", "NICM", "ICM"]
x_pos = np.arange(3); bottoms = np.zeros(3)
for lbl_c, cols_c, col_hex in comp_groups:
    p_cols = [c for c in cols_c if c in eco26.columns]
    vals = np.array([float(eco26[eco26["HF_group"] == hfg][p_cols].sum(axis=1).mean()) for hfg in hf_order])
    axB.bar(x_pos, vals, bottom=bottoms, width=0.56, color=col_hex, edgecolor="white", linewidth=0.6, label=lbl_c)
    bottoms += vals
axB.set_xticks(x_pos); axB.set_xticklabels(["Non-Failing\nDonor (n=5)", "NICM Coronary\n(n=9)", "ICM Coronary\n(n=12)"])
axB.set_ylabel("Mean % of Total Coronary Cells (Exact 150,339)"); axB.set_ylim(0, 118)
axB.set_title("B  26-Artery Ecosystem Composition (100.0% Closed)\n(All 26 Samples Sum Exactly to Author 150,339 Denominator)", fontweight="bold", loc="left", fontsize=9.3)
axB.legend(loc="upper center", bbox_to_anchor=(0.5, 0.995), fontsize=6.3, frameon=True, ncol=3)

# Panel C
axC = fig.add_subplot(gs[0, 2])
cd8_cols = ["CD8_C2a_Naive", "CD8_C2b_TrStem", "CD8_GZMK_Trans", "CD8_PRF1_GZMB_Cyto", "CD8_ISG"]
cd8_short = ["C2a\nNaive", "C2b\nTr-Stem", "GZMK+\nTrans", "PRF1+\nCyto", "ISG+\nCD8"]
in_cd8 = cc_cd8[cc_cd8["target"].isin(cd8_cols)].copy()
curated_in = [
    ("Lymphatic", "IL7_IL7R_IL2RG", "Lymph: IL7 -> (IL7R+IL2RG)"),
    ("Lymphatic", "CCL21_CCR7", "Lymph: CCL21 -> CCR7"),
    ("Fibroblast1", "CXCL12_CXCR4", "Fibro1: CXCL12 -> CXCR4"),
    ("ModSMC", "CXCL12_CXCR4", "ModSMC: CXCL12 -> CXCR4"),
    ("Endothelium", "CXCL12_CXCR4", "Endo: CXCL12 -> CXCR4"),
    ("Fibroblast1", "LAMA2_ITGA6_ITGB1", "Fibro1: LAMA2 -> (ITGA6+ITGB1)"),
    ("Lymphatic", "LAMA4_ITGA6_ITGB1", "Lymph: LAMA4 -> (ITGA6+ITGB1)"),
    ("Fibroblast1", "LAMC1_ITGA6_ITGB1", "Fibro1: LAMC1 -> (ITGA6+ITGB1)"),
    ("Endothelium", "LAMB2_ITGA6_ITGB1", "Endo: LAMB2 -> (ITGA6+ITGB1)"),
    ("ModSMC", "FN1_CD44", "ModSMC: FN1 -> CD44"),
]
mat_in = np.zeros((len(curated_in), len(cd8_cols)))
ylabels_c = []
for i, (src_nm, inter_nm, disp_p) in enumerate(curated_in):
    c2b_hit = in_cd8[(in_cd8["source"] == src_nm) & (in_cd8["interaction_name"] == inter_nm) & (in_cd8["target"] == "CD8_C2b_TrStem")]
    art_tag = ""
    if len(c2b_hit) > 0:
        rh = c2b_hit.iloc[0]
        ds_ok = "*" if float(rh["fdr_donor_strat"]) <= 0.05 else ""
        art_tag = f" [{int(rh['n_donors_both_expressed'])}/{int(rh['n_donors_both_present'])}{ds_ok}]"
    ylabels_c.append(disp_p + art_tag)
    for j, ct in enumerate(cd8_cols):
        m = in_cd8[(in_cd8["source"] == src_nm) & (in_cd8["interaction_name"] == inter_nm) & (in_cd8["target"] == ct)]
        if len(m) > 0:
            mat_in[i, j] = float(m["prob"].max())
mat_in_rel = mat_in / np.maximum(mat_in.max(axis=1, keepdims=True), 1e-9)
imC = axC.imshow(mat_in_rel, aspect="auto", cmap="YlOrRd", vmin=0, vmax=1.0)
axC.set_xticks(range(len(cd8_short))); axC.set_xticklabels(cd8_short, fontweight="bold", fontsize=7.8)
axC.set_yticks(range(len(ylabels_c))); axC.set_yticklabels(ylabels_c, fontsize=7.2)
axC.set_title(f"C  Candidate Incoming Axes -> CD8 (n={r_done['g314_cellchat_cells_used_sketched']:,} sketched)\n([co-expr / present arteries: 25 Lymph, 26 others; *FDR_strat<=0.05])",
              fontweight="bold", loc="left", fontsize=8.9)
cbC = plt.colorbar(imC, ax=axC, fraction=0.045, pad=0.03); cbC.set_label("Rel. Candidate Prob.", fontsize=8)

# Panel D
axD = fig.add_subplot(gs[1, 0])
out_cd8 = cc_cd8[cc_cd8["source"].isin(cd8_cols)].copy()
curated_out = [
    ("FLT3L_FLT3", "cDC1_XCR1_CLEC9A", "CD8_C2b_TrStem", "FLT3L -> FLT3 (cDC1)"),
    ("CD40LG_CD40", "cDC1_XCR1_CLEC9A", "CD8_C2b_TrStem", "CD40LG -> CD40 (cDC1)"),
    ("LTA_LTB_LTBR", "cDC1_XCR1_CLEC9A", "CD8_C2b_TrStem", "LTa1b2 (LTA+LTB) -> LTBR (cDC1)"),
    ("XCL1_XCR1", "cDC1_XCR1_CLEC9A", "CD8_C2b_TrStem", "XCL1 -> XCR1 (cDC1)"),
    ("XCL2_XCR1", "cDC1_XCR1_CLEC9A", "CD8_C2b_TrStem", "XCL2 -> XCR1 (cDC1)"),
    ("IFNG_IFNGR1_IFNGR2", "cDC1_XCR1_CLEC9A", "CD8_PRF1_GZMB_Cyto", "IFNG -> IFNGR1/2 (cDC1)"),
    ("IFNG_IFNGR1_IFNGR2", "Macro_Foamy_TREM2", "CD8_PRF1_GZMB_Cyto", "IFNG -> IFNGR1/2 (FoamyMac)"),
    ("IFNG_IFNGR1_IFNGR2", "Macro_Inflam_IL1B", "CD8_PRF1_GZMB_Cyto", "IFNG -> IFNGR1/2 (InflamMac)"),
    ("IFNG_IFNGR1_IFNGR2", "ModSMC", "CD8_PRF1_GZMB_Cyto", "IFNG -> IFNGR1/2 (ModSMC)"),
    ("CCL5_CCR1", "Macro_Foamy_TREM2", "CD8_PRF1_GZMB_Cyto", "CCL5 -> CCR1 (FoamyMac)"),
    ("CCL5_CCR5", "Macro_Inflam_IL1B", "CD8_PRF1_GZMB_Cyto", "CCL5 -> CCR5 (InflamMac)"),
]
mat_out = np.zeros((len(curated_out), len(cd8_cols)))
ylabels_d = []
for i, (inter_nm, tgt_nm, pref_src, disp_lbl) in enumerate(curated_out):
    sub_ol = out_cd8[(out_cd8["interaction_name"] == inter_nm) & (out_cd8["target"] == tgt_nm)]
    pref_rows = sub_ol[sub_ol["source"] == pref_src]
    best_r = pref_rows.iloc[0] if len(pref_rows) > 0 else sub_ol.sort_values("prob", ascending=False).iloc[0]
    ds_ok = "*" if float(best_r["fdr_donor_strat"]) <= 0.05 else ""
    ylabels_d.append(f"{disp_lbl} [{int(best_r['n_donors_both_expressed'])}/{int(best_r['n_donors_both_present'])}{ds_ok}]")
    for j, cs in enumerate(cd8_cols):
        m = sub_ol[sub_ol["source"] == cs]
        if len(m) > 0:
            mat_out[i, j] = float(m["prob"].max())
mat_out_rel = mat_out / np.maximum(mat_out.max(axis=1, keepdims=True), 1e-9)
imD = axD.imshow(mat_out_rel, aspect="auto", cmap="PuBuGn", vmin=0, vmax=1.0)
axD.set_xticks(range(len(cd8_short))); axD.set_xticklabels(cd8_short, fontweight="bold", fontsize=7.8)
axD.set_yticks(range(len(ylabels_d))); axD.set_yticklabels(ylabels_d, fontsize=7.2)
axD.set_title("D  Candidate Outgoing Divergence: C2b->cDC1 Axes\n(Verified Complex: LTa1b2 [LTA+LTB] -> LTBR; P_min=0.000999)",
              fontweight="bold", loc="left", fontsize=9.2)
cbD = plt.colorbar(imD, ax=axD, fraction=0.045, pad=0.03); cbD.set_label("Rel. Candidate Prob.", fontsize=8)

# Panel E
axE = fig.add_subplot(gs[1, 1])
w_sub = cc_wirka[(~cc_wirka["pathway_name"].isin(["MHC-I", "CD99"])) &
                 ((cc_wirka["target"] == "Plaque_CD8_RPCA_C6_Stem") | (cc_wirka["source"] == "Plaque_CD8_RPCA_C6_Stem"))].copy()
w_sub["src_short"] = (w_sub["source"].str.replace("ModSMC_Fibromyocyte", "ModSMC", regex=False)
                      .str.replace("SMC_Contractile", "SMC", regex=False).str.replace("Fibroblast", "Fibro", regex=False)
                      .str.replace("Endothelium", "Endo", regex=False))
w_sub["tgt_short"] = (w_sub["target"].str.replace("cDC1_XCR1_CLEC9A", "cDC1", regex=False)
                      .str.replace("cDC2_CD1C", "cDC2", regex=False).str.replace("Macro_Foamy_TREM2", "FoamyMac", regex=False)
                      .str.replace("Macro_Inflam_IL1B", "InflamMac", regex=False).str.replace("BCells_Plasma", "BCell", regex=False)
                      .str.replace("Endothelium", "Endo", regex=False))
w_sub["inter_short"] = w_sub["interaction_name_2"].fillna(w_sub["interaction_name"]).str.replace(" - ", "->", regex=False)
w_sub["dir_lbl"] = np.where(w_sub["target"] == "Plaque_CD8_RPCA_C6_Stem",
                            "[In] " + w_sub["src_short"] + ": " + w_sub["inter_short"],
                            "[Out] " + w_sub["inter_short"] + " (" + w_sub["tgt_short"] + ")")
w_top = w_sub.sort_values("prob", ascending=False).drop_duplicates("dir_lbl").head(11).iloc[::-1]
axE.barh(range(len(w_top)), w_top["prob"], color=["#DC2626" if s.startswith("[Out]") else "#2563EB" for s in w_top["dir_lbl"]],
         alpha=0.86, edgecolor="#1E293B", linewidth=0.6)
for idx_w, (_, rw) in enumerate(w_top.iterrows()):
    axE.text(float(rw["prob"]) + 0.002, idx_w, f"FDR={rw['fdr_global']:.3f}", va="center", fontsize=6.9, color="#1E293B")
axE.set_yticks(range(len(w_top))); axE.set_yticklabels(w_top["dir_lbl"].tolist(), fontsize=7.2)
axE.set_xlabel("Candidate Prob. (Global 1,000-perm Phipson-Smyth, p<=0.05)")
axE.set_title("E  Wirka RCA Plaque Candidate Replication (GSE131778)\n(Single orig.ident Label -> Global 1,000-Perm Only, No Donor-Strat)",
              fontweight="bold", loc="left", fontsize=9.0)
axE.set_xlim(0, max(float(w_top["prob"].max()) * 1.38, 0.06))

# Panel F
axF = fig.add_subplot(gs[1, 2])
niche_order = ["Lymphatic", "Endothelium", "Fibroblast1", "ModSMC", "cDC1_XCR1_CLEC9A", "Macro_Foamy_TREM2", "CD8_C2b_TrStem", "CD8_PRF1_GZMB_Cyto"]
niche_genes_f = [g for g in ["IL7", "CCL21", "CXCL12", "LAMA4", "XCR1", "CLEC9A", "XCL1", "IFNG"] if g in pb_niche.columns]
mat_f = np.zeros((len(niche_order), len(niche_genes_f)))
for i, nc in enumerate(niche_order):
    sub_n = pb_niche[pb_niche["compartment"] == nc]
    if len(sub_n) > 0:
        mat_f[i, :] = [float(sub_n[g].mean()) for g in niche_genes_f]
mat_fz = (mat_f - mat_f.mean(axis=0, keepdims=True)) / np.maximum(mat_f.std(axis=0, keepdims=True), 1e-6)
imF = axF.imshow(mat_fz, aspect="auto", cmap="RdBu_r", vmin=-2.0, vmax=2.0)
axF.set_xticks(range(len(niche_genes_f))); axF.set_xticklabels(niche_genes_f, rotation=35, ha="right", fontweight="bold")
axF.set_yticks(range(len(niche_order)))
axF.set_yticklabels([n.replace("_XCR1_CLEC9A", " (cDC1)").replace("Macro_Foamy_TREM2", "Foamy Mac").replace("CD8_", "") for n in niche_order], fontsize=7.9)
axF.set_title("F  26-Artery Donor Pseudobulk mRNA Localization\n(Transcriptional Support Only; Spatial & Functional = TBD)", fontweight="bold", loc="left", fontsize=9.2)
cbF = plt.colorbar(imF, ax=axF, fraction=0.045, pad=0.03); cbF.set_label("Z-score (26 Arteries)", fontsize=8)

fig.suptitle("Figure 7 (Clean Layout) | Closed 150,339-Cell Ecosystem & Adapted CellChatDB Candidate Niche (38,955/40,632 Exported-Global Intersection; Spatial/Func = TBD)",
             fontsize=12.0, fontweight="bold", y=0.995)
fig.savefig(OUT_FIG / "Fig07_clean_layout_for_PPT.png", dpi=300, bbox_inches="tight", pad_inches=0.14)
plt.close(fig)
print("Saved Fig07_clean_layout_for_PPT.png")
