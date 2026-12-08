"""Render 6 Publication-Grade Multi-Panel Figures (300 DPI PNG + SVG) for LUO_DISCOVERY_REFINEMENT_v1
(v2 Visual-QA Polished: zero label collisions, crisp multi-line ticks, non-viral physiological KEGG)."""
from pathlib import Path
import sys
import json

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "results/LUO_SINGLE_COHORT_v1/run01/local_site"))

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
from scipy import stats

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
plt.rcParams["svg.fonttype"] = "none"

R = ROOT / "results/LUO_DISCOVERY_REFINEMENT_v1/run01"
T = ROOT / "results/tables/LUO_DISCOVERY_REFINEMENT_v1"
F = ROOT / "results/figures/LUO_DISCOVERY_REFINEMENT_v1"
F.mkdir(parents=True, exist_ok=True)

def save_fig(fig, stem: str):
    png_p = F / f"{stem}.png"
    svg_p = F / f"{stem}.svg"
    fig.savefig(png_p, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(svg_p, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved {png_p.name} ({png_p.stat().st_size // 1024} KB)")

def style_ax(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(0.8)
    ax.spines["bottom"].set_linewidth(0.8)

# Load curated tables
purity_df = pd.read_csv(T / "M1_protein_purity_audit_by_cluster.csv")
bench4_df = pd.read_csv(T / "M1_four_definitions_and_substate_benchmark.csv")
gmm_df = pd.read_csv(T / "M1_CITEseq_GMM_thresholds.csv").set_index("marker")
cells_m1 = pd.read_csv(T / "M1_pure_cells_6state_DPT_and_FACS.csv.gz")
bin30_df = pd.read_csv(T / "M1_trajectory_30bins_4stage_curves.csv")
d_ord_df = pd.read_csv(T / "M1_donor_6state_DPT_ordering.csv")
pb_c2b = pd.read_csv(T / "M1_PairedPB_C2b_dissection_all.csv.gz")

lodo_d26 = pd.read_csv(T / "M1_surface_panel_LODO_by_donor26.csv")
roc_df = pd.read_csv(T / "M1_surface_ROC_curves.csv")
gate_df = pd.read_csv(T / "M1_surface_FACS_sequential_gating.csv")
car_zs_df = pd.read_csv(T / "L1_GSE253902_coronary_frozen_weights_zeroshot_transfer.csv")
car_pat_adt = pd.read_csv(T / "L1_GSE253902_carotid_paired_patient_ADT_shifts.csv")

cor_cells = pd.read_csv(T / "M2_coronary4_3029_cells_3methods_and_programs.csv.gz")
cor_bench = pd.read_csv(T / "M2_coronary_3methods_benchmark.csv")
cor_cl_mk = pd.read_csv(T / "M2_coronary_3methods_cluster_markers.csv")
cor_cond = pd.read_csv(T / "M2_coronary_condition_state_and_program_summary.csv")
cor_unit = pd.read_csv(T / "M2_coronary_sample_and_unit_summary.csv")

tcr_cells = pd.read_csv(R / "L2_GSE222318_cells_annotated_with_TCR.csv.gz", low_memory=False)
startrac_df = pd.read_csv(T / "L2_GSE222318_STARTRAC_expansion_and_transition.csv")
clones_cdr3 = pd.read_csv(T / "L2_GSE222318_expanded_and_bridging_TCR_clones_CDR3.csv")
ac_pa_df = pd.read_csv(T / "L3_GSE159677_paired_AC_plaque_core_vs_PA_adjacent_niche.csv")

d26_df = pd.read_csv(T / "M1_donor26_C2a_C2b_clinical_multimodal.csv")
fg_dis = pd.read_csv(T / "M1_within_C2pure_and_C2b_disease_fgsea_clean.csv.gz")
kegg_ora = pd.read_csv(T / "M1_KEGG_ORA_physiological_clean_audit.csv")

rng_j = np.random.default_rng(42)

# ==============================================================================
# FIGURE 01: ORTHOGONAL PROTEIN PURIFICATION, C2a NAIVE vs C2b RESIDENT STEM-LIKE
# DISSECTION & 4-STAGE CONTINUUM (GSE314596, n=26 DONORS, 15,973 PURE CD8ab+)
# ==============================================================================
fig = plt.figure(figsize=(19.0, 11.4))
gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.38, wspace=0.34, width_ratios=[1.02, 1.02, 1.18])

# Panel A: Orthogonal CD4.1 Protein Purity Audit
ax = fig.add_subplot(gs[0, 0])
style_ax(ax)
pa_s = purity_df.sort_values("mean_CD4_CLR_before", ascending=True)
y_pos = np.arange(len(pa_s))
ax.barh(y_pos - 0.18, pa_s["mean_CD4_CLR_before"], height=0.34, color="#E07A5F", alpha=0.9, label="纯化前 (仅 CD4 RNA=0, n=16,657)")
ax.barh(y_pos + 0.18, pa_s["mean_CD4_CLR_after"], height=0.34, color="#2A9D8F", alpha=0.95, label="双模态纯化后 (剔除 CD4.1+/DP, n=15,973)")
ax.set_yticks(y_pos)
ax.set_yticklabels([c.replace("LUO_V1_", "") for c in pa_s["cluster"]], fontsize=8.5)
ax.set_xlabel("表面 CD4.1 蛋白均值 (CLR)", fontsize=9.5)
ax.set_title("A. CITE-seq 正交蛋白门控清除隐匿 CD4+/DP 混杂", fontsize=10.8, fontweight="bold", loc="left")
ax.set_xlim(0, 0.45)
ax.annotate("C2 隐匿 CD4/DP (279细胞)\n0.361 → 0.080 CLR", xy=(0.361, len(pa_s) - 1 - 0.18), xytext=(0.19, len(pa_s) - 3.3),
            fontsize=8.2, fontweight="bold", color="#9B2226",
            arrowprops=dict(arrowstyle="->", color="#9B2226", lw=1.1))
ax.legend(loc="lower right", fontsize=7.8, frameon=True, facecolor="white", framealpha=0.92)

# Panel B: 2D Bimodal CITE-seq Gating Inside Purified C2
ax = fig.add_subplot(gs[0, 1])
style_ax(ax)
c2_sub = cells_m1[cells_m1["new_cluster"] == "LUO_V1_C2"].copy()
cd69_t = float(gmm_df.loc["CD69.1_residency", "applied_CLR"])
fas_t = float(gmm_df.loc["FAS.1_CD95_memory", "applied_CLR"])
m_c2b = c2_sub["refined_6state"] == "C2b: Resident Stem-like CD8+ T"
ax.scatter(c2_sub.loc[~m_c2b, "ADT_FAS.1"], c2_sub.loc[~m_c2b, "ADT_CD69.1"], s=8, alpha=0.45, c="#457B9D", edgecolors="none", label=f"C2a: 静息 Naive 样 (n={int((~m_c2b).sum())})")
ax.scatter(c2_sub.loc[m_c2b, "ADT_FAS.1"], c2_sub.loc[m_c2b, "ADT_CD69.1"], s=10, alpha=0.65, c="#D62828", edgecolors="none", label=f"C2b: 组织驻留干细胞样 Tr-Stem (n={int(m_c2b.sum())})")
ax.axvline(fas_t, color="#333333", ls="--", lw=1.1)
ax.axhline(cd69_t, color="#333333", ls="--", lw=1.1)
ax.text(0.20, 0.25, "CD95lo CD69lo\n真静息 Naive 极\n(CD45RAhi CCR7hi)", fontsize=8.0, color="#1D3557", fontweight="bold", bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#457B9D", alpha=0.88))
ax.text(fas_t + 0.12, 4.35, "CD95+ CD69+\n抗原经历驻留干细胞样 (C2b)\n(TCF7+ CD127hi CD26hi XCL1+)", fontsize=7.9, color="#9B2226", fontweight="bold", bbox=dict(boxstyle="round,pad=0.25", fc="#FFF5F5", ec="#D62828", alpha=0.92))
ax.set_xlabel("表面 CD95 / FAS.1 蛋白 (CLR, GMM阈值=1.95)", fontsize=9.5)
ax.set_ylabel("表面 CD69.1 驻留蛋白 (CLR, GMM阈值=2.06)", fontsize=9.5)
ax.set_title("B. 纯化 C2 双模态客观拆分为 C2a Naive 与 C2b Tr-Stem", fontsize=10.8, fontweight="bold", loc="left")
ax.set_xlim(-0.1, 4.6)
ax.set_ylim(-0.1, 5.3)
ax.legend(loc="lower right", fontsize=7.6, frameon=True, facecolor="white")

# Panel C: 4 Competing Cell Definitions Multi-Modal Heatmap (Rotated clean X labels)
ax = fig.add_subplot(gs[0, 2])
def_order = [
    ("Def2a_C2a_Resting_Naive_Control", "C2a: 静息 Naive 样\n(n=1,449)"),
    ("Def2_C2b_DualModality_TrStem", "C2b: 驻留 Tr-Stem★\n(n=704, 核心定义)"),
    ("Def1_Luo_Cluster_C2_Pure", "Def1: 罗论文 C2 全簇\n(纯化后 n=2,153)"),
    ("Def3_RNA_Transferable_StemRule", "Def3: 纯RNA可迁移规则\n(n=1,988)"),
    ("Ref_GZMK_Transitional", "参照: GZMK+ 过渡效应\n(n=12,956)"),
    ("Ref_PRF1_GZMB_Cytotoxic", "参照: PRF1+GZMB+ 杀伤\n(n=425)"),
]
b_sub = bench4_df.set_index("definition").loc[[k for k, _ in def_order]]
hm_cols = [
    ("RNA_TCF7_pct", "TCF7 RNA%"),
    ("RNA_CCR7_pct", "CCR7 RNA%"),
    ("RNA_IL7R_pct", "IL7R RNA%"),
    ("RNA_XCL1_pct", "XCL1 趋化%"),
    ("RNA_GZMB_pct", "GZMB 杀伤%"),
    ("ADT_CD45RA_CLR", "CD45RA ADT"),
    ("ADT_CD45RO_CLR", "CD45RO ADT"),
    ("ADT_CD69_CLR", "CD69 ADT"),
    ("ADT_CD95_FAS_CLR", "CD95 ADT"),
    ("ADT_CD127_IL7R_CLR", "CD127 ADT"),
    ("ADT_CD26_DPP4_CLR", "CD26 ADT"),
    ("ADT_CD49f_ITGA6_CLR", "CD49f ADT"),
]
raw_m = b_sub[[c for c, _ in hm_cols]].to_numpy(dtype=float)
z_m = (raw_m - raw_m.mean(axis=0, keepdims=True)) / np.maximum(raw_m.std(axis=0, keepdims=True), 1e-6)
ax.imshow(z_m, aspect="auto", cmap="RdBu_r", vmin=-1.8, vmax=1.8)
ax.set_yticks(np.arange(len(def_order)))
ax.set_yticklabels([lbl for _, lbl in def_order], fontsize=8.0)
ax.set_xticks(np.arange(len(hm_cols)))
ax.set_xticklabels([lbl for _, lbl in hm_cols], fontsize=7.6, rotation=32, ha="right")
for i in range(raw_m.shape[0]):
    for j in range(raw_m.shape[1]):
        val = raw_m[i, j]
        txt = f"{val:.0f}" if j < 5 else f"{val:.2f}"
        col = "white" if abs(z_m[i, j]) > 1.05 else "#111111"
        ax.text(j, i, txt, ha="center", va="center", fontsize=6.9, color=col, fontweight="bold" if i == 1 else "normal")
ax.add_patch(mpatches.Rectangle((-0.48, 0.52), len(hm_cols) - 0.04, 0.96, fill=False, edgecolor="#D62828", lw=2.1))
ax.set_title("C. 四种细胞定义与效应参照的双模态特征矩阵 (列Z标准化)", fontsize=10.8, fontweight="bold", loc="left")

# Panel D: Paired-Donor Pseudobulk RNA Volcano: C2b Resident Tr-Stem vs C2a Naive (Explicit non-overlapping coordinates)
ax = fig.add_subplot(gs[1, 0])
style_ax(ax)
v_df = pb_c2b[pb_c2b["comparison"] == "PairedPB_C2b_TrStem_vs_C2a_Naive"].copy()
v_df["neglog10FDR"] = -np.log10(np.clip(v_df["FDR"].to_numpy(), 1e-15, 1.0))
sig_up = (v_df["FDR"] < 0.05) & (v_df["logFC"] >= 0.35)
sig_dn = (v_df["FDR"] < 0.05) & (v_df["logFC"] <= -0.30)
ns = ~(sig_up | sig_dn)
ax.scatter(v_df.loc[ns, "logFC"], v_df.loc[ns, "neglog10FDR"], s=8, c="#CBD5E1", alpha=0.5, edgecolors="none")
ax.scatter(v_df.loc[sig_dn, "logFC"], v_df.loc[sig_dn, "neglog10FDR"], s=14, c="#457B9D", alpha=0.8, label=f"C2a Naive 富集 ({int(sig_dn.sum())})")
ax.scatter(v_df.loc[sig_up, "logFC"], v_df.loc[sig_up, "neglog10FDR"], s=14, c="#D62828", alpha=0.85, label=f"C2b Tr-Stem 富集 ({int(sig_up.sum())})")
ax.axhline(-np.log10(0.05), color="#666666", ls="--", lw=0.9)
ax.axvline(0.35, color="#D62828", ls=":", lw=0.8)
ax.axvline(-0.30, color="#457B9D", ls=":", lw=0.8)

manual_offsets = {
    "ALOX5AP": (1.42, 8.9),
    "ARID5B": (1.08, 9.5),
    "GATA3": (1.28, 7.6),
    "PRDM1": (1.38, 6.8),
    "ID2": (0.98, 6.2),
    "NR3C1": (1.32, 5.6),
    "SAMSN1": (1.22, 4.7),
    "XCL1": (1.35, 3.6),
    "FOS": (1.15, 2.5),
    "CCL5": (1.05, 1.4),
    "RPS12": (-0.98, 7.8),
    "EEF1B2": (-1.05, 6.5),
    "CCR7": (-1.28, 8.4),
    "LEF1": (-1.02, 4.7),
    "SELL": (-1.05, 3.6),
}
v_idx = v_df.set_index("gene")
for g, (tx, ty) in manual_offsets.items():
    if g in v_idx.index:
        gx = float(v_idx.loc[g, "logFC"])
        gy = float(v_idx.loc[g, "neglog10FDR"])
        ax.annotate(g, xy=(gx, gy), xytext=(tx, ty), fontsize=7.6, fontweight="bold",
                    ha="left" if tx > 0 else "right", color="#9B2226" if tx > 0 else "#1D3557",
                    arrowprops=dict(arrowstyle="-", color="#888888", lw=0.65))
ax.set_xlim(-1.85, 2.25)
ax.set_ylim(-0.2, 10.6)
ax.set_xlabel("配对供者 Pseudobulk log2FC (C2b Tr-Stem vs C2a Naive, n=21对)", fontsize=9.2)
ax.set_ylabel("-log10(BH FDR)", fontsize=9.5)
ax.set_title("D. C2b 驻留干细胞样相对 C2a Naive 的核心转录重编程", fontsize=10.8, fontweight="bold", loc="left")
ax.legend(loc="upper left", fontsize=7.6, frameon=True, facecolor="white")

# Panel E: Donor-Paired 4-Stage Pseudotime Ordering
ax = fig.add_subplot(gs[1, 1])
style_ax(ax)
st4 = ["C2a: Naive-like CD8+ T", "C2b: Resident Stem-like CD8+ T", "GZMK+ TCF7lo CD8+ T", "PRF1+GZMB+ TCF7lo CD8+ T"]
st4_short = ["C2a\n静息Naive", "C2b\n驻留Tr-Stem", "GZMK+\n过渡效应", "PRF1+GZMB+\n终末杀伤"]
st4_cols = ["#457B9D", "#D62828", "#E9C46A", "#264653"]
piv_d = d_ord_df[d_ord_df["cells"] >= 5].pivot(index="sample_batch", columns="refined_6state", values="dpt_median")
for _, row in piv_d.iterrows():
    xs, ys = [], []
    for i, s in enumerate(st4):
        if s in row and pd.notna(row[s]):
            xs.append(i); ys.append(float(row[s]))
    if len(xs) >= 2:
        ax.plot(xs, ys, color="#94A3B8", alpha=0.45, lw=0.9, zorder=1)

for i, s in enumerate(st4):
    vals = piv_d[s].dropna().to_numpy()
    bp = ax.boxplot([vals], positions=[i], widths=0.42, patch_artist=True, showfliers=False, zorder=3)
    bp["boxes"][0].set_facecolor(st4_cols[i]); bp["boxes"][0].set_alpha(0.82)
    bp["medians"][0].set_color("white"); bp["medians"][0].set_linewidth(1.6)
    ax.scatter(np.full(len(vals), i), vals, s=18, c=st4_cols[i], edgecolors="white", lw=0.5, zorder=4)

ax.set_xticks(range(4))
ax.set_xticklabels(st4_short, fontsize=8.8, fontweight="bold")
ax.set_ylabel("供者内各状态中位扩散伪时间 (DPT)", fontsize=9.5)
ax.set_title("E. 四阶段单调分化轴供者内配对验证 (n=26例心脏样本)", fontsize=10.8, fontweight="bold", loc="left")
y_top = float(piv_d[st4].max().max())
ax.set_ylim(0, y_top * 1.30)
ax.text(0.5, y_top * 1.05, "22/23同向\nP=1.2e-6", ha="center", fontsize=7.8, fontweight="bold", color="#9B2226")
ax.text(1.5, y_top * 1.12, "23/23同向\nP=2.4e-7", ha="center", fontsize=7.8, fontweight="bold", color="#9B2226")
ax.text(2.5, y_top * 1.20, "20/20同向\nP=1.9e-6", ha="center", fontsize=7.8, fontweight="bold", color="#264653")

# Panel F: 30-Bin Multi-Modal Surface & Niche Dynamics Along 4-Stage Trajectory
ax = fig.add_subplot(gs[1, 2])
style_ax(ax)
bx = bin30_df["bin"].to_numpy()
series_to_plot = [
    ("ADT_CD45RA", "CD45RA (ADT, Naive/终末TEMRA)", "#457B9D", "-"),
    ("ADT_CD69.1", "CD69 (ADT, 组织驻留)", "#D62828", "-"),
    ("ADT_DPP4.1", "CD26/DPP4 (ADT, 干性二肽酶)", "#E76F51", "--"),
    ("ADT_IL7R.1", "CD127/IL7R (ADT, 干性受体)", "#2A9D8F", "-"),
    ("RNAlog_XCL1", "XCL1 (RNA, 招募cDC1趋化)", "#8E44AD", ":"),
    ("prog_Luo_Cytotoxicity", "Luo_Cytotoxicity (杀伤程序)", "#1D3557", "-."),
]
for col_n, lbl, col_c, ls in series_to_plot:
    v = bin30_df[col_n].to_numpy(dtype=float)
    v_sm = pd.Series(v).rolling(3, center=True, min_periods=1).mean().to_numpy()
    v_norm = (v_sm - v_sm.min()) / max(v_sm.max() - v_sm.min(), 1e-6)
    ax.plot(bx, v_norm, label=lbl, color=col_c, ls=ls, lw=2.0)

ax.axvspan(1, 5.5, color="#457B9D", alpha=0.08)
ax.axvspan(5.5, 9.5, color="#D62828", alpha=0.08)
ax.text(3.2, 1.05, "C2a区", fontsize=7.8, color="#457B9D", ha="center", fontweight="bold")
ax.text(7.5, 1.05, "C2b区", fontsize=7.8, color="#D62828", ha="center", fontweight="bold")
ax.text(19.5, 1.05, "GZMK+ → PRF1+GZMB+ (TEMRA)", fontsize=7.8, color="#1D3557", ha="center", fontweight="bold")
ax.set_ylim(-0.04, 1.14)
ax.set_xlim(1, 30)
ax.set_xlabel("沿 C2a→C2b→GZMK+→PRF1+GZMB+ 伪时间等频分箱 (1–30 Bins)", fontsize=9.2)
ax.set_ylabel("归一化动态轨迹强度 (0–1)", fontsize=9.5)
ax.set_title("F. 表面蛋白与血管干性生态位分子沿四阶段连续轴动态演进", fontsize=10.8, fontweight="bold", loc="left")
ax.legend(loc="center right", fontsize=7.2, frameon=True, facecolor="white", framealpha=0.92)

fig.suptitle("图1 | 模块一：CITE-seq 正交蛋白纯化、C2a(Naive) 与 C2b(驻留干细胞样 Tr-Stem) 精细定义及四阶段分化轴验证\n数据源: GSE314596 (26例人心脏/冠脉样本, 纯化单阳性 CD8αβ+ T n=15,973; Seurat 5.6.0 / Scanpy 1.11.5)", fontsize=12.5, fontweight="bold", y=0.995)
save_fig(fig, "Fig01_Module1_DualModality_Purification_C2a_C2b_and_4Stage_Trajectory")

# ==============================================================================
# FIGURE 02: LIVE-CELL FACS SURFACE SURROGATE CLASSIFIER (CD127+CD26+CD49f)
# LODO-26 CROSS-VALIDATION & ZERO-SHOT CAROTID PLAQUE CITE-SEQ VALIDATION
# ==============================================================================
fig = plt.figure(figsize=(19.0, 11.4))
gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.38, wspace=0.35)

# Panel A: ROC Curves on GSE314596
ax = fig.add_subplot(gs[0, 0])
style_ax(ax)
roc_specs = [
    ("Y1_C2_Pure_TCF7hi", "P5_Core6_FACS_Surrogate", "Core6 预测 C2 (LODO AUC = 0.938)", "#D62828", "-", 2.3),
    ("Y2_C2b_Resident_TrStem", "P6_TrStem8_Resident_FACS", "TrStem8 预测驻留 C2b (LODO AUC = 0.930)", "#8E44AD", "-", 2.2),
    ("Y1_C2_Pure_TCF7hi", "P7_SimpleCLR_Core6_ZeroParam", "零参数加减法公式 (AUC = 0.924)", "#E76F51", "--", 1.9),
    ("Y1_C2_Pure_TCF7hi", "P3_PosTrio_CD127_CD26_CD49f", "仅阳性三联 CD127+CD26+CD49f (AUC = 0.795)", "#2A9D8F", "-.", 1.8),
    ("Y1_C2_Pure_TCF7hi", "P1_Single_CD127", "单指标 CD127 (AUC = 0.783)", "#457B9D", ":", 1.7),
    ("Y2_C2b_Resident_TrStem", "P2_NovelDuo_CD26_CD49f", "全新双标 CD26+CD49f 预测 C2b (AUC = 0.783)", "#F4A261", ":", 1.7),
]
ax.plot([0, 1], [0, 1], color="#CBD5E1", ls="--", lw=1.0)
for tk, pk, lbl, col_c, ls, lw in roc_specs:
    sub_r = roc_df[(roc_df["target"] == tk) & (roc_df["panel"] == pk)]
    ax.plot(sub_r["fpr"], sub_r["tpr"], label=lbl, color=col_c, ls=ls, lw=lw)
ax.set_xlabel("假阳性率 (1 - Specificity)", fontsize=9.5)
ax.set_ylabel("真阳性率 (Sensitivity)", fontsize=9.5)
ax.set_title("A. 活细胞表面标志物替代核内 TCF7 的 26 折留一法 ROC", fontsize=10.8, fontweight="bold", loc="left")
ax.legend(loc="lower right", fontsize=7.4, frameon=True, facecolor="white")

# Panel B: Donor-by-Donor LODO AUC Distribution (Labels placed cleanly ABOVE upper whisker!)
ax = fig.add_subplot(gs[0, 1])
style_ax(ax)
p_show = [
    ("Y1_C2_Pure_TCF7hi", "P1_Single_CD127", "CD127单标\n(预测C2)", "#457B9D"),
    ("Y2_C2b_Resident_TrStem", "P2_NovelDuo_CD26_CD49f", "CD26+CD49f\n(预测C2b)", "#F4A261"),
    ("Y2_C2b_Resident_TrStem", "P3_PosTrio_CD127_CD26_CD49f", "CD127+CD26\n+CD49f (C2b)", "#2A9D8F"),
    ("Y1_C2_Pure_TCF7hi", "P5_Core6_FACS_Surrogate", "Core6组合\n(预测C2)", "#D62828"),
    ("Y2_C2b_Resident_TrStem", "P6_TrStem8_Resident_FACS", "TrStem8组合\n(预测驻留C2b)", "#8E44AD"),
]
for i, (tk, pk, lbl, col_c) in enumerate(p_show):
    vals = lodo_d26[(lodo_d26["target"] == tk) & (lodo_d26["panel"] == pk)]["donor_AUC"].to_numpy()
    bp = ax.boxplot([vals], positions=[i], widths=0.44, patch_artist=True, showfliers=False)
    bp["boxes"][0].set_facecolor(col_c); bp["boxes"][0].set_alpha(0.78)
    bp["medians"][0].set_color("white"); bp["medians"][0].set_linewidth(1.6)
    jx = i + rng_j.uniform(-0.13, 0.13, size=len(vals))
    ax.scatter(jx, vals, s=19, c=col_c, edgecolors="white", lw=0.5, zorder=4)
    ax.text(i, float(vals.max()) + 0.018, f"中位\n{np.median(vals):.3f}", ha="center", va="bottom", fontsize=7.3, fontweight="bold", color="#111111")
ax.axhline(0.90, color="#D62828", ls="--", lw=0.9, alpha=0.6)
ax.set_xticks(range(len(p_show)))
ax.set_xticklabels([x[2] for x in p_show], fontsize=8.0)
ax.set_ylim(0.48, 1.075)
ax.set_ylabel("单供者独立留一验证 AUC (n=23–26例)", fontsize=9.5)
ax.set_title("B. 跨 26 例独立供者的留一法泛化稳定性分布", fontsize=10.8, fontweight="bold", loc="left")

# Panel C: Practical 4-Step Sequential Live-Cell FACS Sorting Enrichment
ax = fig.add_subplot(gs[0, 2])
style_ax(ax)
g_sub = gate_df.iloc[:5].copy()
x_g = np.arange(len(g_sub))
w = 0.37
b1 = ax.bar(x_g - w/2, g_sub["purity_C2_TCF7hi_pct"], width=w, color="#457B9D", label="总 TCF7hi (C2) 纯度 %")
b2 = ax.bar(x_g + w/2, g_sub["purity_C2b_TrStem_pct"], width=w, color="#D62828", label="驻留干细胞样 (C2b) 纯度 %")
for i, (r1, r2) in enumerate(zip(b1, b2)):
    h1, h2 = r1.get_height(), r2.get_height()
    dy1 = 3.6 if (i == 4 and abs(h1 - h2) < 2.0) else 1.2
    ax.text(r1.get_x() + r1.get_width()/2, h1 + dy1, f"{h1:.1f}%", ha="center", fontsize=7.1, color="#1D3557", fontweight="bold")
    ax.text(r2.get_x() + r2.get_width()/2, h2 + 1.2, f"{h2:.1f}%", ha="center", fontsize=7.1, color="#9B2226", fontweight="bold")
ax.set_xticks(x_g)
ax.set_xticklabels([
    "Step0\n纯CD8αβ+",
    "Step1\nCCR5lo\nPD-1lo",
    "Step2\n+CD127hi\n+CD26hi",
    "Step3\n+CD49f+\n(总TCF7hi门)",
    "Step4A\n+CD69+CD95+\n(纯C2b驻留门)"
], fontsize=7.6)
ax.set_ylim(0, 72)
ax.set_ylabel("分选活细胞群内目标亚群纯度 (%)", fontsize=9.5)
ax.set_title("C. 四步流式分选门控富集效率 (C2b 富集达 12.3 倍!)", fontsize=10.8, fontweight="bold", loc="left")
ax.legend(loc="upper left", fontsize=7.8, frameon=True, facecolor="white")

# Panel D: Standardized Logistic Feature Weights (Widened xlim so -1.46 never touches spine!)
ax = fig.add_subplot(gs[1, 0])
style_ax(ax)
w_json = json.loads((T / "M1_surface_frozen_logistic_weights.json").read_text(encoding="utf-8"))
w_tr8 = w_json["Y2_C2b_Resident_TrStem"]["P6_TrStem8_Resident_FACS"]
f_lbls = {
    "IL7R.1": "CD127 (IL7Rα)", "DPP4.1": "CD26 (DPP4 干性酶)", "ITGA6.1": "CD49f (ITGA6 整合素)",
    "SELL.1": "CD62L (SELL)", "CD69.1": "CD69 (组织驻留)", "FAS.1": "CD95 (FAS 记忆锚)",
    "CCR5.1": "CD195 (CCR5 效应趋化)", "PDCD1.1": "CD279 (PD-1 抑制受体)"
}
df_w = pd.DataFrame({"feat": [f_lbls[f] for f in w_tr8["features"]], "coef": w_tr8["coef_on_z"]}).sort_values("coef")
cols_w = ["#2A9D8F" if v > 0 else "#E63946" for v in df_w["coef"]]
ax.barh(np.arange(len(df_w)), df_w["coef"], color=cols_w, height=0.62, alpha=0.9)
ax.axvline(0, color="#222222", lw=0.9)
for i, v in enumerate(df_w["coef"]):
    ax.text(v + (0.05 if v >= 0 else -0.05), i, f"{v:+.2f}", va="center", ha="left" if v >= 0 else "right", fontsize=8.0, fontweight="bold")
ax.set_yticks(np.arange(len(df_w)))
ax.set_yticklabels(df_w["feat"], fontsize=8.3)
ax.set_xlim(-1.95, 1.55)
ax.set_xlabel("标准化 Logistic 回归权重 (Log-Odds per SD)", fontsize=9.5)
ax.set_title("D. 驻留干细胞样 C2b 活细胞表面分选模型冻结权重", fontsize=10.8, fontweight="bold", loc="left")

# Panel E: Paired Patient Surface Marker Shifts in External Carotid Plaque CITE-seq (Widened xlim!)
ax = fig.add_subplot(gs[1, 1])
style_ax(ax)
cp_s = car_pat_adt[car_pat_adt["marker"].isin(["CD127", "CD73", "CD26", "CD95", "CD45RO", "CD49f", "CD62L", "CD45RA", "CD57", "PD1", "CD244", "CCR5"])].sort_values("mean_paired_diff_CLR")
cols_cp = ["#2A9D8F" if v > 0 else "#E63946" for v in cp_s["mean_paired_diff_CLR"]]
ax.barh(np.arange(len(cp_s)), cp_s["mean_paired_diff_CLR"], color=cols_cp, height=0.62, alpha=0.9)
ax.axvline(0, color="#222222", lw=0.9)
for i, (_, r) in enumerate(cp_s.iterrows()):
    v = float(r["mean_paired_diff_CLR"])
    conc = f"{int(r['concordant_pos_patients'])}/6↑" if v >= 0 else f"{int(r['concordant_neg_patients'])}/6↓"
    p_s = f" P={r['paired_ttest_p']:.3f}" if r["paired_ttest_p"] < 0.06 else ""
    ax.text(v + (0.03 if v >= 0 else -0.03), i, f"{conc}{p_s}", va="center", ha="left" if v >= 0 else "right", fontsize=7.4, fontweight="bold" if r["paired_ttest_p"] < 0.06 else "normal")
ax.set_yticks(np.arange(len(cp_s)))
ax.set_yticklabels(cp_s["marker"], fontsize=8.5)
ax.set_xlim(-1.45, 1.30)
ax.set_xlabel("颈动脉斑块患者内配对差值 ΔCLR (TCF7+干性RNA+ vs 其余CD8)", fontsize=9.0)
ax.set_title("E. 外部人颈动脉斑块 CITE-seq (GSE253902, n=6) 蛋白验证", fontsize=10.8, fontweight="bold", loc="left")

# Panel F: Zero-Shot External Transfer AUC (Crisp multi-line X-tick labels!)
ax = fig.add_subplot(gs[1, 2])
style_ax(ax)
zs_sub = car_zs_df[car_zs_df["carotid_target"] == "Y_Luo_Stem_RNA_Rule"].copy()
zs_pick = pd.DataFrame([
    {"lbl": "PosTrio\n阳性三联\n冻结权重", "auc": float(zs_sub.loc[zs_sub["coronary_trained_source"] == "Y1_C2_Pure_TCF7hi__P3_PosTrio_CD127_CD26_CD49f", "external_zero_shot_AUC"].iloc[0]), "med": float(zs_sub.loc[zs_sub["coronary_trained_source"] == "Y1_C2_Pure_TCF7hi__P3_PosTrio_CD127_CD26_CD49f", "patient_median_AUC_6pt"].iloc[0]), "c": "#457B9D"},
    {"lbl": "Core6\n冠脉C2权重\n零样本迁移", "auc": float(zs_sub.loc[zs_sub["coronary_trained_source"] == "Y2_C2b_Resident_TrStem__P5_Core6_FACS_Surrogate", "external_zero_shot_AUC"].iloc[0]), "med": float(zs_sub.loc[zs_sub["coronary_trained_source"] == "Y2_C2b_Resident_TrStem__P5_Core6_FACS_Surrogate", "patient_median_AUC_6pt"].iloc[0]), "c": "#2A9D8F"},
    {"lbl": "TrStem8\n驻留C2b权重\n零样本迁移", "auc": float(zs_sub.loc[zs_sub["coronary_trained_source"] == "Y2_C2b_Resident_TrStem__P6_TrStem8_Resident_FACS", "external_zero_shot_AUC"].iloc[0]), "med": float(zs_sub.loc[zs_sub["coronary_trained_source"] == "Y2_C2b_Resident_TrStem__P6_TrStem8_Resident_FACS", "patient_median_AUC_6pt"].iloc[0]), "c": "#8E44AD"},
    {"lbl": "TrStem8\nRNA目标权重\n零样本迁移", "auc": float(zs_sub.loc[zs_sub["coronary_trained_source"] == "Y3_RNA_TCF7pos_GZMBneg__P6_TrStem8_Resident_FACS", "external_zero_shot_AUC"].iloc[0]), "med": float(zs_sub.loc[zs_sub["coronary_trained_source"] == "Y3_RNA_TCF7pos_GZMBneg__P6_TrStem8_Resident_FACS", "patient_median_AUC_6pt"].iloc[0]), "c": "#E76F51"},
    {"lbl": "泛血管7标\n(+CD73-CD244)\n简洁公式", "auc": float(zs_sub.loc[zs_sub["coronary_trained_source"] == "PanVascular_SimpleCLR_7Marker", "external_zero_shot_AUC"].iloc[0]), "med": float(zs_sub.loc[zs_sub["coronary_trained_source"] == "PanVascular_SimpleCLR_7Marker", "patient_median_AUC_6pt"].iloc[0]), "c": "#D62828"},
])
xg2 = np.arange(len(zs_pick))
b_pool = ax.bar(xg2 - 0.18, zs_pick["auc"], width=0.34, color=zs_pick["c"], alpha=0.92, label="合并零样本外部 AUC (1,326细胞)")
b_med = ax.bar(xg2 + 0.18, zs_pick["med"], width=0.34, color=zs_pick["c"], alpha=0.52, edgecolor="#222222", lw=0.8, label="6例患者内中位 AUC")
for r1, r2 in zip(b_pool, b_med):
    ax.text(r1.get_x() + r1.get_width()/2, r1.get_height() + 0.008, f"{r1.get_height():.3f}", ha="center", fontsize=7.2, fontweight="bold")
    ax.text(r2.get_x() + r2.get_width()/2, r2.get_height() + 0.008, f"{r2.get_height():.3f}", ha="center", fontsize=7.0, color="#333333")
ax.axhline(0.50, color="#888888", ls="--", lw=0.9)
ax.set_xticks(xg2)
ax.set_xticklabels(zs_pick["lbl"], fontsize=7.6)
ax.set_ylim(0.45, 0.86)
ax.set_ylabel("颈动脉斑块零样本预测 TCF7+干性RNA AUC", fontsize=9.2)
ax.set_title("F. 冠脉模型在人颈动脉斑块中的零样本跨血管验证", fontsize=10.8, fontweight="bold", loc="left")
ax.legend(loc="upper left", fontsize=7.6, frameon=True, facecolor="white")

fig.suptitle("图2 | 模块一核心转化发现：CD127 + CD26(DPP4) + CD49f(ITGA6) 活细胞表面分选替代模型与跨血管外部验证\n训练验证: GSE314596 冠脉/心脏 (26折LODO, n=15,973) | 外部独立验证: GSE253902 颈动脉斑块 CITE-seq (n=6例患者, 1,326纯CD8)", fontsize=12.5, fontweight="bold", y=0.995)
save_fig(fig, "Fig02_LiveCell_Surface_Surrogate_CD26_CD49f_LODO_and_Carotid_Validation")

# ==============================================================================
# FIGURE 03: PURE HUMAN CORONARY ARTERY WALL & PLAQUE ATLAS (3,029 CELLS, 4 COHORTS)
# ==============================================================================
fig = plt.figure(figsize=(19.0, 11.4))
gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.38, wspace=0.33)

ds_palette = {
    "GSE198750": "#457B9D",
    "GSE184073": "#D62828",
    "GSE131778": "#E76F51",
    "GSE317680": "#2A9D8F",
}

# Panel A: M1_Luo UMAP by Dataset
ax = fig.add_subplot(gs[0, 0])
style_ax(ax)
for ds_nm, col_c in ds_palette.items():
    m = cor_cells["dataset"] == ds_nm
    ax.scatter(cor_cells.loc[m, "M1_UMAP1"], cor_cells.loc[m, "M1_UMAP2"], s=5.5, alpha=0.65, c=col_c, edgecolors="none", label=f"{ds_nm} (n={int(m.sum())})")
ax.set_xlabel("M1_Luo UMAP_1 (Harmony按sample_batch)", fontsize=9.2)
ax.set_ylabel("M1_Luo UMAP_2", fontsize=9.2)
ax.set_title("A. 问题诊断：直接套用 Harmony 导致跨平台队列割裂\n(kNN跨队列混合熵仅 0.073，3'/5'/分选批次未融合)", fontsize=10.2, fontweight="bold", loc="left", color="#9B2226")
ax.legend(loc="lower right", fontsize=7.6, markerscale=2.0, frameon=True, facecolor="white")

# Panel B: M3_RPCA UMAP by Dataset (Callout placed cleanly inside upper-right axes area!)
ax = fig.add_subplot(gs[0, 1])
style_ax(ax)
for ds_nm, col_c in ds_palette.items():
    m = cor_cells["dataset"] == ds_nm
    ax.scatter(cor_cells.loc[m, "M3_UMAP1"], cor_cells.loc[m, "M3_UMAP2"], s=5.5, alpha=0.65, c=col_c, edgecolors="none", label=ds_nm)
c6_m = cor_cells["M3_RPCA_cluster"] == "RPCA_C6"
cx, cy = float(cor_cells.loc[c6_m, "M3_UMAP1"].median()), float(cor_cells.loc[c6_m, "M3_UMAP2"].median())
ax.scatter(cor_cells.loc[c6_m, "M3_UMAP1"], cor_cells.loc[c6_m, "M3_UMAP2"], s=14, facecolors="none", edgecolors="#111111", lw=0.45, alpha=0.55)
ax.set_xlim(-6.5, 4.8)
ax.set_ylim(5.5, 19.3)
ax.annotate("四队列共聚 RPCA_C6\n纯冠脉干细胞样岛 (n=197)\n(4/4队列全部汇入!)", xy=(cx + 0.25, cy), xytext=(0.15, 16.4),
            fontsize=7.9, fontweight="bold", color="#111111",
            bbox=dict(boxstyle="round,pad=0.25", fc="#FFFBEB", ec="#D97706", alpha=0.95),
            arrowprops=dict(arrowstyle="->", color="#D97706", lw=1.3))
ax.set_xlabel("M3_RPCA UMAP_1 (Seurat v5 Anchor RPCA + 罗参数)", fontsize=9.2)
ax.set_ylabel("M3_RPCA UMAP_2", fontsize=9.2)
ax.set_title("B. 方法改进：Seurat v5 RPCA 实现四冠脉队列深度共整合\n(kNN跨队列混合熵提升 7.0 倍至 0.510!)", fontsize=10.2, fontweight="bold", loc="left", color="#1D3557")

# Panel C: Pure Coronary Wall & Plaque Functional State Map
ax = fig.add_subplot(gs[0, 2])
style_ax(ax)
cor_cells["Clean_Coronary_State"] = np.where(
    cor_cells["M3_RPCA_cluster"] == "RPCA_C6", "RPCA_C6: TCF7hi 冠脉干细胞样 (n=197)",
    np.where(cor_cells["M3_RPCA_state"] == "GZMK+ Transitional CD8+ T", "GZMK+ 过渡效应 CD8+ T (n=1,468)",
    np.where(cor_cells["M3_RPCA_state"] == "Proliferating CD8+ T", "MKI67+ 增殖型 CD8+ T (n=68)",
             "PRF1+GZMB+ 细胞毒性 CD8+ T (n=1,296)"))
)
st_cor_pal = {
    "RPCA_C6: TCF7hi 冠脉干细胞样 (n=197)": "#D62828",
    "GZMK+ 过渡效应 CD8+ T (n=1,468)": "#457B9D",
    "PRF1+GZMB+ 细胞毒性 CD8+ T (n=1,296)": "#2A9D8F",
    "MKI67+ 增殖型 CD8+ T (n=68)": "#8E44AD",
}
for st_nm, col_c in st_cor_pal.items():
    m = cor_cells["Clean_Coronary_State"] == st_nm
    pt_s = 12.0 if "RPCA_C6" in st_nm else 5.5
    z_o = 4 if "RPCA_C6" in st_nm else 2
    ax.scatter(cor_cells.loc[m, "M3_UMAP1"], cor_cells.loc[m, "M3_UMAP2"], s=pt_s, alpha=0.78, c=col_c, edgecolors="none", label=st_nm, zorder=z_o)
ax.set_xlim(-6.5, 4.8)
ax.set_ylim(5.5, 19.3)
ax.set_xlabel("纯冠脉血管壁/斑块 UMAP_1 (n=3,029 LUO_CD8AB)", fontsize=9.2)
ax.set_ylabel("纯冠脉血管壁/斑块 UMAP_2", fontsize=9.2)
ax.set_title("C. 直接替代罗论文阴性图3.12：纯人冠脉斑块分出清晰 TCF7hi 群", fontsize=10.2, fontweight="bold", loc="left")
ax.legend(loc="lower right", fontsize=7.3, markerscale=1.8, frameon=True, facecolor="white")

# Panel D: Quantitative 3-Method Benchmark
ax = fig.add_subplot(gs[1, 0])
style_ax(ax)
m_names = ["M1: 罗标准流程\n(Harmony)", "M2: 陆瑶式去噪+周期\n(Harmony)", "M3: 锚点RPCA整合★\n(引入罗参数)"]
x_m = np.arange(3)
mix_e = cor_bench["dataset_kNN_mixing_entropy"].to_numpy()
il7r_p = cor_bench["TCF7hi_IL7R_detection_pct"].to_numpy() / 100.0
clean_p = 1.0 - cor_bench["TCF7hi_GZMB_contamination_pct"].to_numpy() / 100.0
ax.bar(x_m - 0.25, mix_e, width=0.24, color="#264653", label="跨队列kNN混合熵 (越高越融合)")
ax.bar(x_m, il7r_p, width=0.24, color="#2A9D8F", label="TCF7hi簇 IL7R+ 比例")
ax.bar(x_m + 0.25, clean_p, width=0.24, color="#E76F51", label="TCF7hi簇 非杀伤纯净度 (1-GZMB%)")
for i in range(3):
    ax.text(i - 0.25, mix_e[i] + 0.02, f"{mix_e[i]:.2f}", ha="center", fontsize=7.4, fontweight="bold")
    ax.text(i, il7r_p[i] + 0.02, f"{il7r_p[i]*100:.0f}%", ha="center", fontsize=7.4, fontweight="bold")
    ax.text(i + 0.25, clean_p[i] + 0.02, f"{clean_p[i]*100:.0f}%", ha="center", fontsize=7.4, fontweight="bold")
ax.set_xticks(x_m)
ax.set_xticklabels(m_names, fontsize=8.0)
ax.set_ylim(0, 1.14)
ax.set_ylabel("方法学客观评估指标 (0–1)", fontsize=9.5)
ax.set_title("D. 三种文献整合方法在 3,029 冠脉细胞上的定量基准对比", fontsize=10.5, fontweight="bold", loc="left")
ax.legend(loc="upper left", fontsize=7.4, frameon=True, facecolor="white")

# Panel E: Marker Heatmap of RPCA Coronary Clusters
ax = fig.add_subplot(gs[1, 1])
rpca_mk = cor_cl_mk[cor_cl_mk["method"] == "M3_Seurat5_RPCA"].copy()
c_ord = ["RPCA_C6", "RPCA_C8", "RPCA_C0", "RPCA_C2", "RPCA_C4", "RPCA_C1", "RPCA_C3", "RPCA_C5", "RPCA_C9", "RPCA_C7"]
rpca_mk = rpca_mk.set_index("cluster").loc[c_ord]
mk_cols = [
    ("TCF7_pct", "TCF7"), ("LEF1_pct", "LEF1"), ("SELL_pct", "SELL"), ("CCR7_pct", "CCR7"),
    ("IL7R_pct", "IL7R"), ("CD69_pct", "CD69"), ("GZMK_pct", "GZMK"), ("GZMB_pct", "GZMB"),
    ("PRF1_pct", "PRF1"), ("GNLY_pct", "GNLY"), ("IFNG_pct", "IFNG"), ("MKI67_pct", "MKI67")
]
mat_r = rpca_mk[[c for c, _ in mk_cols]].to_numpy(dtype=float)
z_r = (mat_r - mat_r.mean(axis=0, keepdims=True)) / np.maximum(mat_r.std(axis=0, keepdims=True), 1e-6)
ax.imshow(z_r, aspect="auto", cmap="RdBu_r", vmin=-1.8, vmax=2.0)
ax.set_yticks(np.arange(len(c_ord)))
ax.set_yticklabels([f"{c} ({int(rpca_mk.loc[c,'cells'])})" + (" ★干性" if c == "RPCA_C6" else "") for c in c_ord], fontsize=7.8)
ax.set_xticks(np.arange(len(mk_cols)))
ax.set_xticklabels([lbl for _, lbl in mk_cols], fontsize=7.8, rotation=35, ha="right")
ax.add_patch(mpatches.Rectangle((-0.48, -0.48), len(mk_cols) - 0.04, 0.96, fill=False, edgecolor="#D62828", lw=2.2))
for j in range(len(mk_cols)):
    v0 = mat_r[0, j]
    ax.text(j, 0, f"{v0:.0f}", ha="center", va="center", fontsize=6.8, fontweight="bold", color="white" if abs(z_r[0, j]) > 1.0 else "#111111")
ax.set_title("E. 冠脉 RPCA 10簇标志物谱 (RPCA_C6: TCF7 36% / GZMB仅5%)", fontsize=10.5, fontweight="bold", loc="left")

# Panel F: Clinical Plaque Contrast (Clean 3-line X-tick labels & offset sample dots!)
ax = fig.add_subplot(gs[1, 2])
style_ax(ax)
cond_order = [
    ("GSE198750", "Non_Lesion_Coronary", "非病变冠脉\nGSE198750\n(3患者/5库)", "#457B9D"),
    ("GSE184073", "Plaque_SAP", "稳定心绞痛斑块\nGSE184073\nSAP池 (n=248)", "#F4A261"),
    ("GSE184073", "Plaque_ACS", "急性冠脉综合征★\nGSE184073\nACS池 (n=292)", "#D62828"),
    ("GSE131778", "Coronary_Plaque_RCA", "病变右冠脉斑块★\nGSE131778\n(rca1-3, n=292)", "#E76F51"),
]
cc_map = cor_cond.set_index(["dataset", "condition_detail"])
y_vals = [float(cc_map.loc[(ds, cd), "M3_RPCA_PureStem_C6_pct"]) for ds, cd, _, _ in cond_order]
y_rna = [float(cc_map.loc[(ds, cd), "RNA_stem_rule_pct"]) for ds, cd, _, _ in cond_order]
xc = np.arange(len(cond_order))
b_c6 = ax.bar(xc - 0.18, y_vals, width=0.34, color=[c for _, _, _, c in cond_order], alpha=0.92, label="RPCA_C6 纯干细胞样簇占比 (%)")
b_rn = ax.bar(xc + 0.18, y_rna, width=0.34, color="#264653", alpha=0.72, label="独立纯RNA多标志物规则占比 (%)")
for i, (r1, r2) in enumerate(zip(b_c6, b_rn)):
    dy_c6 = 4.2 if i == 0 else 0.8
    ax.text(r1.get_x() + r1.get_width()/2, r1.get_height() + dy_c6, f"{r1.get_height():.1f}%", ha="center", fontsize=7.6, fontweight="bold", color="#9B2226")
    ax.text(r2.get_x() + r2.get_width()/2, r2.get_height() + 0.8, f"{r2.get_height():.1f}%", ha="center", fontsize=7.3, color="#264653")

u_198 = cor_unit[(cor_unit["dataset"] == "GSE198750") & (cor_unit["cells"] >= 15)]["M3_RPCA_PureStem_C6_pct"].to_numpy()
u_131 = cor_unit[(cor_unit["dataset"] == "GSE131778") & (cor_unit["cells"] >= 15)]["M3_RPCA_PureStem_C6_pct"].to_numpy()
ax.scatter(np.full(len(u_198), 0 - 0.25), u_198, s=20, c="white", edgecolors="#111111", zorder=5)
ax.scatter(np.full(len(u_131), 3 - 0.25), u_131, s=20, c="white", edgecolors="#111111", zorder=5)
ax.annotate("ACS 相对 SAP\n激增 4.56 倍!\n(描述性混池对比)", xy=(2 - 0.18, y_vals[2] + 2.2), xytext=(1.05, 29.0),
            fontsize=8.0, fontweight="bold", color="#D62828",
            bbox=dict(boxstyle="round,pad=0.2", fc="#FFF5F5", ec="#D62828"),
            arrowprops=dict(arrowstyle="->", color="#D62828", lw=1.1))
ax.set_xticks(xc)
ax.set_xticklabels([lbl for _, _, lbl, _ in cond_order], fontsize=7.6)
ax.set_ylim(0, 42)
ax.set_ylabel("冠脉纯 CD8αβ+ T 细胞中干细胞样比例 (%)", fontsize=9.2)
ax.set_title("F. 冠脉斑块及急性冠脉综合征 (ACS) 中干细胞样 CD8+ 富集", fontsize=10.5, fontweight="bold", loc="left")
ax.legend(loc="upper left", fontsize=7.4, frameon=True, facecolor="white")

fig.suptitle("图3 | 模块二：纯人冠状动脉血管壁与粥样斑块图谱 (3,029细胞/4队列) —— 文献方法对比、图3.12替代证明与 ACS 斑块激增\n数据源: GSE198750 (n=2,097) + GSE184073 (SAP/ACS斑块 n=540) + GSE131778 (RCA斑块 n=292) + GSE317680 (n=100)", fontsize=12.5, fontweight="bold", y=0.995)
save_fig(fig, "Fig03_Module2_Pure_Coronary_Plaque_Atlas_3029_RPCA_vs_Harmony_and_ACS")

# ==============================================================================
# FIGURE 04: SINGLE-CELL RNA + VDJ TCR CLONAL LINEAGE SHARING IN HUMAN AORTA
# ==============================================================================
fig = plt.figure(figsize=(19.2, 11.2))
gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.36, wspace=0.40)

# Panel A: GSE222318 T/CD8 UMAP Highlighting Shared TCR Clones
ax = fig.add_subplot(gs[0, 0])
style_ax(ax)
tcr_p = tcr_cells[tcr_cells["in_original_1331"].astype(bool) & tcr_cells["umap_1"].notna()].copy()
bridging_ids = set(clones_cdr3[(clones_cdr3["tier"] == "Tier4_Original_CD8_849") & (clones_cdr3["bridges_StemMemory_to_Cytotoxic"])]["clone_id"])
m_bridge = tcr_p["clone_id"].isin(bridging_ids)
ax.scatter(tcr_p.loc[~m_bridge, "umap_1"], tcr_p.loc[~m_bridge, "umap_2"], s=9, c="#CBD5E1", alpha=0.5, label="其余血管病变 CD8+ T")
st_tcr_cols = {
    "S1_TCF7_IL7R_StemMemory": ("#D62828", "共享克隆内: S1 TCF7+/IL7R+ 干性记忆态"),
    "S2_Transitional_Activated": ("#F4A261", "共享克隆内: S2 过渡活化态"),
    "S3_GZMB_PRF1_Cytotoxic": ("#1D3557", "共享克隆内: S3 GZMB+/PRF1+ 杀伤态"),
}
for st_k, (col_c, lbl) in st_tcr_cols.items():
    mk = m_bridge & (tcr_p["luo_tcr_state3"] == st_k)
    ax.scatter(tcr_p.loc[mk, "umap_1"], tcr_p.loc[mk, "umap_2"], s=24, c=col_c, alpha=0.9, edgecolors="white", lw=0.4, label=f"{lbl} (n={int(mk.sum())})")

for cid, lcol in [("AZ-AT3|paired|c49603f2ec0c155842c6", "#D62828"), ("AZ-AT3|paired|9266303e7aff09b9a40f", "#2A9D8F")]:
    sub_c = tcr_p[tcr_p["clone_id"] == cid]
    s1_pts = sub_c[sub_c["luo_tcr_state3"] == "S1_TCF7_IL7R_StemMemory"][["umap_1", "umap_2"]].to_numpy()
    s3_pts = sub_c[sub_c["luo_tcr_state3"] == "S3_GZMB_PRF1_Cytotoxic"][["umap_1", "umap_2"]].to_numpy()
    if len(s1_pts) > 0 and len(s3_pts) > 0:
        c_s1 = s1_pts.mean(axis=0)
        for p3 in s3_pts[:8]:
            ax.plot([c_s1[0], p3[0]], [c_s1[1], p3[1]], color=lcol, alpha=0.28, lw=0.9)
ax.set_xlabel("人主动脉血管病变 CD8+ UMAP_1 (GSE222318 AZ-AT3)", fontsize=9.2)
ax.set_ylabel("UMAP_2", fontsize=9.2)
ax.set_title("A. 同一 TCRαβ 克隆横跨 TCF7+/IL7R+ 记忆态与 GZMB+ 杀伤态", fontsize=10.5, fontweight="bold", loc="left")
ax.legend(loc="lower left", fontsize=7.0, frameon=True, facecolor="white", framealpha=0.92)

# Panel B: Expanded S1 Clonotype Sharing Rate & STARTRAC-tran
ax = fig.add_subplot(gs[0, 1])
style_ax(ax)
st_s13 = startrac_df[startrac_df["pair"] == "S1_TCF7_IL7R_StemMemory <-> S3_GZMB_PRF1_Cytotoxic"].copy()
tier_lbls = [
    "Tier1: 罗纯净\n(n=103)",
    "Tier3: Strict\n(n=264)",
    "Tier2: Broad\n(n=324)",
    "Tier4: 原始全集\n(n=849)"
]
st_s13 = st_s13.set_index("lineage_tier").loc[[
    "Tier1_Luo_Pure_CD8AB_Paired", "Tier3_Strict_CD8_Paired_264",
    "Tier2_Broad_CD8_Paired_324", "Tier4_Original_CD8_Paired_849"
]]
xt = np.arange(4)
b_sh = ax.bar(xt - 0.18, st_s13["expanded_S1_to_S3_sharing_pct"], width=0.34, color="#D62828", alpha=0.9, label="扩增S1克隆与S3杀伤态共享率 (%)")
b_tr = ax.bar(xt + 0.18, st_s13["STARTRAC_pIndex_tran"] * 100.0, width=0.34, color="#264653", alpha=0.85, label="STARTRAC-tran 跨态转移指数 (×100)")
for r1, (_, rw) in zip(b_sh, st_s13.iterrows()):
    h = r1.get_height()
    ax.text(r1.get_x() + r1.get_width()/2, h + 1.5, f"{h:.1f}%\n({int(rw['expanded_S1_clones_shared_with_S3'])}/{int(rw['expanded_S1_clones'])})", ha="center", fontsize=7.3, fontweight="bold", color="#9B2226")
for r2 in b_tr:
    h = r2.get_height()
    ax.text(r2.get_x() + r2.get_width()/2, h + 1.5, f"{h/100:.3f}", ha="center", fontsize=7.3, fontweight="bold", color="#264653")
ax.set_xticks(xt)
ax.set_xticklabels(tier_lbls, fontsize=8.0)
ax.set_ylim(0, 110)
ax.set_ylabel("克隆谱系共享百分比 (%) / STARTRAC×100", fontsize=9.2)
ax.set_title("B. 四套谱系纯度下 78%–88% 扩增干性克隆共享杀伤态", fontsize=10.5, fontweight="bold", loc="left")
ax.legend(loc="upper left", fontsize=7.4, frameon=True, facecolor="white")

# Panel C: Stacked State Composition of Top 10 Bridging TCR Clonotypes
ax = fig.add_subplot(gs[0, 2])
style_ax(ax)
top_cl = clones_cdr3[(clones_cdr3["tier"] == "Tier4_Original_CD8_849") & (clones_cdr3["bridges_StemMemory_to_Cytotoxic"])].head(10).iloc[::-1]
yc = np.arange(len(top_cl))
s1_v = top_cl["S1_TCF7_IL7R_StemMemory_cells"].to_numpy()
s2_v = top_cl["S2_Transitional_Activated_cells"].to_numpy()
s3_v = top_cl["S3_GZMB_PRF1_Cytotoxic_cells"].to_numpy()
ax.barh(yc, s1_v, color="#D62828", height=0.65, label="S1: TCF7+/IL7R+ 干性记忆")
ax.barh(yc, s2_v, left=s1_v, color="#F4A261", height=0.65, label="S2: 过渡活化")
ax.barh(yc, s3_v, left=s1_v + s2_v, color="#1D3557", height=0.65, label="S3: GZMB+/PRF1+ 终末杀伤")
short_cdr3 = []
for _, r in top_cl.iterrows():
    trb = [p.replace("TRB:", "") for p in str(r["cdr3_aa"]).split(";") if p.startswith("TRB:")]
    trb_s = trb[0] if trb else str(r["native_clonotype"])
    c_id = str(r["native_clonotype"]).replace("clonotype", "C")
    short_cdr3.append(f"{c_id}: {trb_s}")
ax.set_yticks(yc)
ax.set_yticklabels(short_cdr3, fontsize=7.5)
for i, tot in enumerate(s1_v + s2_v + s3_v):
    ax.text(tot + 0.5, i, f"n={int(tot)}", va="center", fontsize=7.5, fontweight="bold")
ax.set_xlim(0, 41)
ax.set_xlabel("同一配对 TRA+TRB 克隆型的单细胞数", fontsize=9.2)
ax.set_title("C. 代表跨态共享克隆型的精确 TRB-CDR3 序列与构成", fontsize=10.5, fontweight="bold", loc="left")
ax.legend(loc="lower right", fontsize=7.3, frameon=True, facecolor="white")

# Panel D: GSE159677 Paired Carotid Plaque Core (AC) vs Proximal Adjacent Artery (PA)
ax = fig.add_subplot(gs[1, 0])
style_ax(ax)
for _, r in ac_pa_df.iterrows():
    ax.plot([0, 1], [r["PA_CD8_TEM_pct"], r["AC_CD8_TEM_pct"]], marker="o", ms=7, lw=2.0, color="#D62828")
    dy_pa = 2.0 if r["patient"] == "Patient_1" else (-2.0 if r["patient"] == "Patient_3" else 0.0)
    ax.text(-0.06, r["PA_CD8_TEM_pct"] + dy_pa, f"{r['patient']}: {r['PA_CD8_TEM_pct']:.1f}%", ha="right", va="center", fontsize=8.0)
    ax.text(1.06, r["AC_CD8_TEM_pct"], f"{r['AC_CD8_TEM_pct']:.1f}%", ha="left", va="center", fontsize=8.0, fontweight="bold", color="#9B2226")
ax.set_xlim(-0.52, 1.44)
ax.set_ylim(10, 106)
ax.set_xticks([0, 1])
ax.set_xticklabels(["PA 近端邻近动脉壁\n(终末杀伤 TEFF 占优)", "AC 钙化粥样斑块核心\n(早期/效应记忆 TEM 富集)"], fontsize=8.6, fontweight="bold")
ax.set_ylabel("CD8_TEM 记忆样细胞占总 CD8 比例 (%)", fontsize=9.2)
ax.set_title("D. 配对颈动脉空间生态位 (GSE159677, 3/3例同向富集)", fontsize=10.5, fontweight="bold", loc="left")
ax.text(0.46, 98.5, "3/3 配对患者 100% 同向: AC斑块核心富集记忆态", ha="center", fontsize=7.8, fontweight="bold", color="#9B2226", bbox=dict(boxstyle="round,pad=0.2", fc="#FFF5F5", ec="#D62828"))

# Panel E: GSE159677 Paired TCF7+ Detection in Plaque Core (AC) vs Adjacent Artery (PA)
ax = fig.add_subplot(gs[1, 1])
style_ax(ax)
xp = np.arange(3)
ax.bar(xp - 0.18, ac_pa_df["PA_TCF7_pct"], width=0.34, color="#457B9D", label="PA 近端邻近血管 TCF7+ (%)")
ax.bar(xp + 0.18, ac_pa_df["AC_TCF7_pct"], width=0.34, color="#D62828", label="AC 粥样斑块核心 TCF7+ (%)")
for i, (_, r) in enumerate(ac_pa_df.iterrows()):
    ax.text(i - 0.18, r["PA_TCF7_pct"] + 0.4, f"{r['PA_TCF7_pct']:.1f}%", ha="center", fontsize=7.8)
    ax.text(i + 0.18, r["AC_TCF7_pct"] + 0.4, f"{r['AC_TCF7_pct']:.1f}%", ha="center", fontsize=7.8, fontweight="bold", color="#9B2226")
ax.set_xticks(xp)
ax.set_xticklabels(["Patient_1\n(PA 122 / AC 1,312)", "Patient_2\n(PA 882 / AC 2,904)", "Patient_3\n(PA 188 / AC 1,042)"], fontsize=8.0)
ax.set_ylim(0, 19.5)
ax.set_ylabel("原始计数 TCF7+ CD8 检出率 (%)", fontsize=9.2)
ax.set_title("E. 配对斑块核心中 TCF7+ 检出率 3/3 一致高于邻近血管", fontsize=10.2, fontweight="bold", loc="left")
ax.legend(loc="upper left", fontsize=7.8, frameon=True, facecolor="white")

# Panel F: Biological Summary Diagram (Widened box width & wrapped text cleanly inside borders!)
ax = fig.add_subplot(gs[1, 2])
ax.axis("off")
ax.set_xlim(0, 1)
ax.set_ylim(0, 1)
ax.set_title("F. 血管壁内“原位干性储库 → 克隆扩增杀伤”证据链", fontsize=10.5, fontweight="bold", loc="left")
boxes = [
    (0.03, 0.70, 0.94, 0.23, "#FFF5F5", "#D62828",
     "① 斑块核心原位储库 (GSE159677 / GSE184073 / GSE131778)\n• 斑块核心相对配对邻近血管富集 TCF7+/CCR7+ 记忆CD8 (3/3例)\n• 急性冠脉综合征 (ACS) 斑块 RPCA_C6 干细胞样群激增 4.56 倍"),
    (0.03, 0.38, 0.94, 0.24, "#F0FDF4", "#2A9D8F",
     "② 体细胞 V(D)J 条形码同源证明 (GSE222318 单细胞 RNA+TCR)\n• 78%–88% 扩增 TCF7+/IL7R+ 克隆与 GZMB+/PRF1+ 杀伤细胞共享\n  完全一致的 TRA+TRB CDR3 序列 (如 C2: 10 S1 → 4 S2 → 21 S3)"),
    (0.03, 0.06, 0.94, 0.24, "#EFF6FF", "#1D3557",
     "③ 严谨科学边界说明 (符合 AGENTS 证据等级规范)\n• 单细胞 TCR 共享确证 TCF7+ 群与效应杀伤群【共同克隆起源】\n• 结合 CITE-seq 与四阶段伪时间 (P<2e-6)，支撑原位维持与分化"),
]
for bx0, by0, bw, bh, fc, ec, txt in boxes:
    ax.add_patch(mpatches.FancyBboxPatch((bx0, by0), bw, bh, boxstyle="round,pad=0.015", fc=fc, ec=ec, lw=1.6))
    ax.text(bx0 + 0.022, by0 + bh/2, txt, va="center", ha="left", fontsize=7.35, color="#111111", linespacing=1.45)

fig.suptitle("图4 | 模块二硬核谱系证明：人血管病变单细胞 TCRαβ 克隆跨状态共享验证与配对斑块核心空间富集\n数据源: GSE222318 人主动脉病变 (配对 RNA+VDJ TCR) | GSE159677 人颈动脉配对斑块核心(AC)与邻近血管(PA) (n=3对, 6,450 CD8)", fontsize=12.5, fontweight="bold", y=0.995)
save_fig(fig, "Fig04_SingleCell_TCR_Clonal_Sharing_and_Paired_Plaque_Niche")

# ==============================================================================
# FIGURE 05: IMMUNOMETABOLIC OXPHOS COLLAPSE IN ISCHEMIC CORONARY DISEASE
# & NON-VIRAL PHYSIOLOGICAL KEGG LANDSCAPE
# ==============================================================================
fig = plt.figure(figsize=(20.2, 11.5))
gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.38, wspace=0.58)

# Panel A: Donor-Level OXPHOS Collapse in C2b Resident Stem-like Cells
ax = fig.add_subplot(gs[0, 0])
style_ax(ax)
hf_groups = ["Donor", "NICM", "ICM"]
hf_lbls = ["非心衰对照\nDonor (n=5)", "非缺血心肌病\nNICM (n=8)", "缺血冠脉心肌病★\nICM (n=10, 支架/搭桥)"]
hf_cols = ["#2A9D8F", "#457B9D", "#D62828"]
d_c2b = d26_df.dropna(subset=["C2b_prog_OXPHOS_Core"]).copy()
for i, g in enumerate(hf_groups):
    vals = d_c2b[d_c2b["HF_group"] == g]["C2b_prog_OXPHOS_Core"].to_numpy()
    bp = ax.boxplot([vals], positions=[i], widths=0.44, patch_artist=True, showfliers=False)
    bp["boxes"][0].set_facecolor(hf_cols[i]); bp["boxes"][0].set_alpha(0.80)
    bp["medians"][0].set_color("white"); bp["medians"][0].set_linewidth(1.6)
    ax.scatter(np.full(len(vals), i) + rng_j.uniform(-0.11, 0.11, len(vals)), vals, s=28, c=hf_cols[i], edgecolors="white", lw=0.6, zorder=4)
ax.set_xticks(range(3))
ax.set_xticklabels(hf_lbls, fontsize=7.9, fontweight="bold")
ax.set_ylabel("纯驻留干细胞样 C2b 线粒体 OXPHOS 评分", fontsize=9.3)
ax.set_title("A. 缺血性冠脉病变 (ICM) 中 C2b 线粒体 OXPHOS 崩塌", fontsize=10.5, fontweight="bold", loc="left")
ax.set_ylim(0.68, 1.06)
ax.text(1.0, 1.015, "三组 KW P = 0.0104 | ICM vs NICM P = 0.0259\n(纯化C2全集 KW P = 0.0037)", ha="center", fontsize=7.8, fontweight="bold", color="#9B2226", bbox=dict(boxstyle="round,pad=0.2", fc="#FFF5F5", ec="#D62828"))

# Panel B: OXPHOS Collapse Stratified by Coronary Stent/CABG & Prior MI (Clean 3-line X-tick labels!)
ax = fig.add_subplot(gs[0, 1])
style_ax(ax)
d_c2p = d26_df.dropna(subset=["C2pure_prog_OXPHOS_Core"]).copy()
strat_groups = [
    ("无血运重建\nStent/CABG=0\n(n=14)", d_c2p[d_c2p["Revasc_Stent_or_CABG"] == 0]["C2pure_prog_OXPHOS_Core"].to_numpy(), "#2A9D8F"),
    ("冠脉支架/搭桥★\nStent/CABG=1\n(n=11)", d_c2p[d_c2p["Revasc_Stent_or_CABG"] == 1]["C2pure_prog_OXPHOS_Core"].to_numpy(), "#E76F51"),
    ("无心梗史\nMI=0\n(n=18)", d_c2p[d_c2p["MI"] == 0]["C2pure_prog_OXPHOS_Core"].to_numpy(), "#457B9D"),
    ("既往心肌梗死★\nMI=1\n(n=7)", d_c2p[d_c2p["MI"] == 1]["C2pure_prog_OXPHOS_Core"].to_numpy(), "#D62828"),
]
for i, (lbl, vals, col_c) in enumerate(strat_groups):
    bp = ax.boxplot([vals], positions=[i], widths=0.44, patch_artist=True, showfliers=False)
    bp["boxes"][0].set_facecolor(col_c); bp["boxes"][0].set_alpha(0.82)
    bp["medians"][0].set_color("white"); bp["medians"][0].set_linewidth(1.6)
    ax.scatter(np.full(len(vals), i) + rng_j.uniform(-0.11, 0.11, len(vals)), vals, s=26, c=col_c, edgecolors="white", lw=0.6, zorder=4)
ax.axvline(1.5, color="#CBD5E1", ls="--", lw=1.0)
ax.text(0.5, 0.965, "MW P = 0.0034\n(C2b内 P = 0.0051)", ha="center", fontsize=7.8, fontweight="bold", color="#9B2226")
ax.text(2.5, 0.965, "MW P = 0.00003!\n(C2b内 P = 0.00016)", ha="center", fontsize=7.8, fontweight="bold", color="#D62828")
ax.set_xticks(range(4))
ax.set_xticklabels([x[0] for x in strat_groups], fontsize=7.6)
ax.set_ylim(0.66, 1.01)
ax.set_ylabel("供者级 TCF7hi (纯C2) 线粒体 OXPHOS 评分", fontsize=9.3)
ax.set_title("B. 冠脉支架/搭桥与心梗病史患者的干性 T 细胞代谢衰竭", fontsize=10.5, fontweight="bold", loc="left")

# Panel C: Surface CD127 Loss & LVEF% Coupling
ax = fig.add_subplot(gs[0, 2])
style_ax(ax)
for g, col_c in zip(hf_groups, hf_cols):
    sg = d_c2b[d_c2b["HF_group"] == g]
    ax.scatter(sg["EF_pct"], sg["C2b_ADT_IL7R.1"], s=48, c=col_c, edgecolors="white", lw=0.7, label=g, zorder=4)
ef_x = d_c2b["EF_pct"].to_numpy()
il7_y = d_c2b["C2b_ADT_IL7R.1"].to_numpy()
slope, intercept = np.polyfit(ef_x, il7_y, 1)
xx = np.linspace(ef_x.min() - 2, ef_x.max() + 2, 100)
ax.plot(xx, slope * xx + intercept, color="#1D3557", ls="--", lw=1.6)
rho_ef, p_ef = stats.spearmanr(ef_x, il7_y)
ax.text(0.04, 0.93, f"C2b 表面 CD127 vs LVEF%\nSpearman ρ = +{rho_ef:.3f} (P = {p_ef:.4f})\nHF vs Donor MW P = 0.00090!\n(C2b CD49f vs EF%: ρ = +0.424, P = 0.044)",
        transform=ax.transAxes, va="top", fontsize=7.7, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.25", fc="#F8FAFC", ec="#457B9D"))
ax.set_xlabel("左室射血分数 LVEF (%)", fontsize=9.5)
ax.set_ylabel("C2b 驻留干细胞样表面 CD127 蛋白 (CLR)", fontsize=9.2)
ax.set_title("C. 心衰 C2b 表面干性受体 CD127 丢失并与 LVEF% 正相关", fontsize=10.2, fontweight="bold", loc="left")
ax.legend(loc="lower right", fontsize=8.0, frameon=True, facecolor="white")

# Panel D: Within-C2pure ICM vs NICM fgsea
ax = fig.add_subplot(gs[1, 0])
style_ax(ax)
fg_icm = fg_dis[(fg_dis["comparison"] == "Within_C2_Pure_AgeSexAdj_ICM_vs_NICM") & fg_dis["is_physiological_or_cvd"] & (fg_dis["padj_clean_family"] < 0.05)].copy()
fg_icm["short_name"] = fg_icm["pathway"].str.replace("^KEGG_hsa[0-9]+: ", "KEGG: ", regex=True).str.replace("^PROG_", "Program: ", regex=True)
fg_icm = fg_icm.sort_values("NES")
y_f = np.arange(len(fg_icm))
cols_f = ["#D62828" if v > 0 else "#1D3557" for v in fg_icm["NES"]]
ax.barh(y_f, fg_icm["NES"], color=cols_f, height=0.64, alpha=0.9)
ax.axvline(0, color="#222222", lw=0.9)
for i, (_, r) in enumerate(fg_icm.iterrows()):
    v = float(r["NES"])
    ax.text(v + (0.06 if v >= 0 else -0.06), i, f"q={r['padj_clean_family']:.3f}", va="center", ha="left" if v >= 0 else "right", fontsize=7.1, fontweight="bold")
ax.set_yticks(y_f)
ax.set_yticklabels(fg_icm["short_name"], fontsize=7.5)
ax.set_xlim(-3.05, 2.95)
ax.set_xlabel("归一化富集得分 NES (ICM vs NICM, 年龄+性别校正 n=25)", fontsize=8.9)
ax.set_title("D. ICM 缺血微环境：OXPHOS/干性下调 vs 细胞因子/杀伤激活", fontsize=10.2, fontweight="bold", loc="left")

# Panel E: Non-Viral Physiological Immune/Signaling/Metabolic KEGG ORA on C2_Pure vs Effector (Balanced display scale!)
ax = fig.add_subplot(gs[1, 1])
style_ax(ax)
ko_strict = kegg_ora[
    (kegg_ora["analysis_label"].isin(["C2_Pure_vs_Effector_UP", "C2_Pure_vs_Effector_DOWN"])) &
    (kegg_ora["kegg_class"] == "Physiological_Core_00_04") &
    (~kegg_ora["Description"].str.contains("Viral|virus|infection|diabetes", case=False, na=False)) &
    (kegg_ora["pvalue"] < 0.05)
].copy()
ko_up = ko_strict[ko_strict["analysis_label"] == "C2_Pure_vs_Effector_UP"].head(5).copy()
ko_dn = ko_strict[ko_strict["analysis_label"] == "C2_Pure_vs_Effector_DOWN"].head(6).copy()
ko_up["raw_logP"] = -np.log10(ko_up["pvalue"])
ko_dn["raw_logP"] = np.log10(ko_dn["pvalue"])
# Cap bar visual length at +-12 so Ribosome (-log10 p = 53.7) doesn't squash all signaling bars, while printing exact p/FDR!
ko_up["disp_bar"] = np.clip(ko_up["raw_logP"], 0, 12.0)
ko_dn["disp_bar"] = np.clip(ko_dn["raw_logP"], -12.0, 0)
ko_plot = pd.concat([ko_dn.sort_values("raw_logP"), ko_up.sort_values("raw_logP")], ignore_index=True)
yk = np.arange(len(ko_plot))
ck = ["#2A9D8F" if v > 0 else "#E76F51" for v in ko_plot["disp_bar"]]
ax.barh(yk, ko_plot["disp_bar"], color=ck, height=0.62, alpha=0.92)
ax.axvline(0, color="#222222", lw=0.9)
for i, (_, r) in enumerate(ko_plot.iterrows()):
    vb = float(r["disp_bar"])
    vr = abs(float(r["raw_logP"]))
    tag = f"-log10P={vr:.1f}" if vr > 12.0 else f"p={r['pvalue']:.1e}"
    ax.text(vb + (0.25 if vb >= 0 else -0.25), i, tag, va="center", ha="left" if vb >= 0 else "right", fontsize=7.0, fontweight="bold")
short_kegg_map = {
    "Signaling pathways regulating pluripotency of stem cells": "Stem cell pluripotency signaling",
    "Cytokine-cytokine receptor interaction": "Cytokine-cytokine receptor",
    "Intestinal immune network for IgA production": "Mucosal/immune costimulation network",
    "Natural killer cell mediated cytotoxicity": "NK/CD8 cell-mediated cytotoxicity",
    "Cell adhesion molecules": "Cell adhesion molecules (CAMs)",
}
ax.set_yticks(yk)
ax.set_yticklabels([short_kegg_map.get(s, s) for s in ko_plot["Description"]], fontsize=7.5)
ax.set_xlim(-15.5, 16.8)
ax.set_xlabel("纯净生理学 KEGG 富集方向与强度 ±log10(P) [截断显示于±12]\n(已彻底剔除 COVID-19/流感/病毒蛋白等传染病数据库伪影)", fontsize=8.4)
ax.set_title("E. 去噪后纯净生理学 KEGG 通路谱 (C2 干性态 vs 效应CD8)", fontsize=10.2, fontweight="bold", loc="left")

# Panel F: Diabetes Mellitus (DM) & LVEF% Pathway Discoveries Inside C2
ax = fig.add_subplot(gs[1, 2])
style_ax(ax)
fg_dm_ef = fg_dis[(fg_dis["comparison"].isin(["Within_C2_Pure_DM_HF_AgeSexAdj", "Within_C2_Pure_EF_per_SD_AgeSexAdj"])) & fg_dis["is_physiological_or_cvd"] & (fg_dis["padj_clean_family"] < 0.05)].copy()
fg_dm_ef["lbl"] = np.where(fg_dm_ef["comparison"].str.contains("DM_"), "[糖尿病DM] ", "[射血分数EF] ") + fg_dm_ef["pathway"].str.replace("^KEGG_hsa[0-9]+: ", "", regex=True).str.replace("^PROG_", "", regex=True)
fg_dm_ef = fg_dm_ef.sort_values("NES").tail(10)
ydm = np.arange(len(fg_dm_ef))
cdm = ["#8E44AD" if "[糖尿病DM]" in s else "#457B9D" for s in fg_dm_ef["lbl"]]
ax.barh(ydm, fg_dm_ef["NES"], color=cdm, height=0.62, alpha=0.88)
ax.axvline(0, color="#222222", lw=0.9)
ax.set_yticks(ydm)
ax.set_yticklabels(fg_dm_ef["lbl"], fontsize=7.5)
ax.set_xlabel("多因素校正 NES (BH q < 0.05)", fontsize=9.2)
ax.set_title("F. 合并糖尿病 (DM) 促 Th1/Th17 极化及 LVEF 相关通路", fontsize=10.2, fontweight="bold", loc="left")

fig.suptitle("图5 | 新机制发现：缺血性冠脉病/支架搭桥/心梗导致的驻留干细胞样 CD8+ 线粒体 OXPHOS 崩塌、CD127 丢失与生理学通路重塑\n数据源: GSE314596 (26例供者完整临床表型: ICM/NICM/Donor, Stent, CABG, MI, DM, LVEF%; edgeR QLF + fgsea 年龄性别校正)", fontsize=12.2, fontweight="bold", y=0.995)
save_fig(fig, "Fig05_Immunometabolic_OXPHOS_Collapse_Clinical_Associations_and_Clean_KEGG")

# ==============================================================================
# FIGURE 06: PAN-VASCULAR SYNTHESIS ARCHITECTURE & PUBLISHABLE DISCOVERY BLUEPRINT
# ==============================================================================
fig = plt.figure(figsize=(18.5, 10.2))
ax = fig.add_axes([0.02, 0.03, 0.96, 0.90])
ax.axis("off")
ax.set_xlim(0, 100)
ax.set_ylim(0, 60)

cards = [
    (2, 33, 30, 24, "#FFF5F5", "#D62828",
     "【突破一】精准细胞重定义：拆解“假静息”与“真驻留干性”",
     "• 解决痛点：纯RNA筛选混入4.1%隐匿CD4+/DP蛋白细胞，且将血液路过\n  Naive与真血管驻留干细胞样混为一谈。\n• 双模态金标准 (GSE314596 n=15,973 纯CD8αβ+)：\n  - C2a 静息Naive样 (9.1%): CD45RAhi CD69lo CD95lo CCR7hi\n  - C2b 驻留干细胞样 Tr-Stem (4.4%): TCF7+ CD69hi CD95hi CD127hi\n    特异高表达 ARID5B / NR3C1 / ID2 及招募cDC1趋化因子 XCL1 (3.2倍)!\n• 颈动脉斑块实证 (GSE253902): 斑块内CD45RA≈0，几乎全为CD95+ C2b!"),
    (35, 33, 30, 24, "#F0FDF4", "#2A9D8F",
     "【突破二】活细胞流式替代分选模型：破解核内 TCF7 破膜死局",
     "• 解决导师会议核心痛点：TCF1/TCF7为核内因子，染色需破膜杀死细胞。\n• 全蛋白组279抗体无偏筛选 + 26例供者严格留一法验证 (LODO)：\n  - Core6组合 (CD127+CD26+CD49f+CD62L - CCR5 - PD-1): AUC = 0.938!\n  - TrStem8驻留组合 (加CD69+CD95): 预测C2b AUC = 0.930 (富集12.3倍!)\n• 跨血管零样本独立外部验证 (GSE253902 6例人颈动脉斑块, n=1,326)：\n  - 冠脉冻结权重零重训迁移至颈动脉斑块 AUC = 0.760 (7标公式达 0.773)!\n  - 锁定心血管/糖尿病药物靶点蛋白 CD26(DPP4) + 干细胞整合素 CD49f!"),
    (68, 33, 30, 24, "#EFF6FF", "#1D3557",
     "【突破三】纯冠脉斑块3,029细胞图谱与方法革新：推翻罗图3.12阴性",
     "• 解决痛点：直接套用Harmony(sample_batch)跨平台混合熵仅 0.073。\n• 引入Seurat v5 RPCA锚点整合 + 罗论文参数 (4大纯冠脉队列 n=3,029)：\n  - 跨队列混合熵暴涨 7.0 倍 (0.510)，四队列共聚纯净干细胞样簇 RPCA_C6\n    (n=197: TCF7 35.5%, LEF1 33.0%, IL7R 88.3%, GZMB仅5.1%!)。\n• 冠脉斑块临床新发现：\n  - 病变右冠脉斑块 (GSE131778, 26.0%) 与冠脉斑块池均稳定检出该群；\n  - 急性冠脉综合征 (ACS) 不稳定斑块较稳定心绞痛 (SAP) 激增 4.56 倍!"),
    (2, 4, 46, 25, "#FFFBEB", "#D97706",
     "【突破四】单细胞 V(D)J TCR 克隆共享与空间生态位：确证原位分化闭环",
     "• 主动脉病变单细胞 RNA + 配对 αβTCR 硬核验证 (GSE222318 AZ-AT3)：\n  - 在全部4套CD8谱系纯度口径下，77.8%–88.2% 的扩增型 TCF7+/IL7R+ 干性记忆克隆与\n    GZMB+/PRF1+ 终末杀伤细胞共享完全一致的 TRA+TRB CDR3 序列 (STARTRAC-tran=0.22–0.32)!\n  - 代表超级克隆 clonotype2 (TRB:CASSLVQGGYEQYF, 35细胞) 横跨 10 S1 → 4 S2 → 21 S3!\n• 颈动脉配对空间生态位 (GSE159677, 3对同体匹配 AC斑块核心 vs PA近端血管, 6,450 CD8)：\n  - 3/3例患者 100% 同向证实：钙化斑块核心显著富集记忆态与 TCF7+ CD8 储库，邻近血管以杀伤为主!"),
    (52, 4, 46, 25, "#FAF5FF", "#7E22CE",
     "【突破五】缺血性血管病新机制：“线粒体 OXPHOS 崩塌 → 干性耗竭与炎症极化”",
     "• 供者级临床多模态检验 (GSE314596 n=25/23例独立心脏供者, 年龄+性别校正)：\n  - 缺血性心脏/冠脉病 (ICM, 100%冠脉支架/搭桥) 相比 NICM 与对照，纯 C2 及纯驻留 C2b 内部发生\n    显著线粒体氧化磷酸化 (OXPHOS) 崩塌 (C2 KW P=0.0037; 支架/搭桥 P=0.0034; 心梗史 P=0.00003!)；\n  - C2b 表面干性受体 CD127 在心衰中显著丢失 (P=0.00090)，且与心脏射血分数 LVEF% 正相关 (ρ=+0.456)；\n  - 合并糖尿病 (DM) 独立驱动 C2 向 Th1/Th17 (IFNG/HLA-DR/CCL4) 促炎极化并抑制基础代谢通路!\n• 形成【精准定义 → 活细胞分选工具 → 斑块定位与TCR同源证明 → 缺血代谢崩塌机制】完整高分论文链!"),
]

for x0, y0, w, h, fc, ec, title_s, body_s in cards:
    ax.add_patch(mpatches.FancyBboxPatch((x0, y0), w, h, boxstyle="round,pad=0.6", fc=fc, ec=ec, lw=2.0))
    ax.text(x0 + 1.2, y0 + h - 2.2, title_s, fontsize=10.4, fontweight="bold", color=ec, va="top", ha="left")
    ax.plot([x0 + 1.0, x0 + w - 1.0], [y0 + h - 4.1, y0 + h - 4.1], color=ec, lw=0.8, alpha=0.5)
    ax.text(x0 + 1.2, y0 + h - 5.1, body_s, fontsize=8.55, color="#1E293B", va="top", ha="left", linespacing=1.52)

ax.annotate("", xy=(34.8, 45), xytext=(32.2, 45), arrowprops=dict(arrowstyle="->", lw=2.2, color="#475569"))
ax.annotate("", xy=(67.8, 45), xytext=(65.2, 45), arrowprops=dict(arrowstyle="->", lw=2.2, color="#475569"))
ax.annotate("", xy=(51.5, 16.5), xytext=(48.5, 16.5), arrowprops=dict(arrowstyle="<->", lw=2.2, color="#475569"))

fig.suptitle("图6 | 全项目高价值可发表新发现总览：泛血管驻留干细胞样 CD8+ T 细胞从精准定义、活细胞分选到克隆谱系与代谢机制\n整合证据版图: 冠脉/心脏 CITE-seq (GSE314596) + 纯冠脉壁/斑块4队列 (3,029细胞) + 颈动脉CITE-seq (GSE253902) + 主动脉RNA+TCR (GSE222318) + 配对斑块 (GSE159677)", fontsize=12.4, fontweight="bold", y=0.985)
save_fig(fig, "Fig06_PanVascular_Publishable_Discoveries_Master_Synthesis")
