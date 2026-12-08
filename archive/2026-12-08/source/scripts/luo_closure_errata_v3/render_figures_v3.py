"""Render All 7 Revised Publication-Grade 300-DPI PNG + SVG Figures into
results/figures/LUO_CLOSURE_ERRATA_v3/:
  - Fig03_v3_PureCoronary_3029_RPCA_Benchmark_and_Exploratory_Pools
  - Fig04_v3_SingleCell_TCR_Clonal_Sharing_737_Official_STARTRAC_and_Paired_Plaque
  - Fig05_v3_Observational_OXPHOS_Transcriptional_Score_CD127_and_Clean_KEGG
  - Fig06_v3_PanVascular_Verified_Findings_and_Scope_Synthesis
  - Fig07_v3_WholeCoronary_150339_Ecosystem_and_AdaptedCellChat_Niche
  - Fig08_v3_MultiCohort_DoRothEA_Decoupler_TF_Regulon_Network
  - Fig09_v3_Five_Reviewer_Defense_Statistical_Sensitivity_Audits
"""
from pathlib import Path
import sys
import json
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "results/LUO_SINGLE_COHORT_v1/run01/local_site"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch
from scipy import stats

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

R_V2 = ROOT / "results/LUO_CLOSURE_ERRATA_v2/run01"
T_V3 = ROOT / "results/tables/LUO_CLOSURE_ERRATA_v3"
T_V2 = ROOT / "results/tables/LUO_CLOSURE_ERRATA_v2"
T_V1_NICHE = ROOT / "results/tables/LUO_NICHE_REGULON_CLOSURE_v1"
T_V1_DISC = ROOT / "results/tables/LUO_DISCOVERY_REFINEMENT_v1"
F = ROOT / "results/figures/LUO_CLOSURE_ERRATA_v3"
F.mkdir(parents=True, exist_ok=True)

def save_pair(fig, stem: str):
    fig.savefig(F / f"{stem}.png", dpi=300, bbox_inches="tight", pad_inches=0.14)
    fig.savefig(F / f"{stem}.svg", bbox_inches="tight", pad_inches=0.14)
    plt.close(fig)
    print(f"Saved {stem}.png & .svg")

def style_ax(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

r_done = json.loads((R_V2 / "remote/r_compute_done.json").read_text(encoding="utf-8"))
rng_j = np.random.default_rng(42)

# ==============================================================================
# FIGURE 03 v3: PURE CORONARY 3,029 ATLAS (NO ACS 4.56x POPULATION INFERENCE!)
# ==============================================================================
set_cn_style()
print("Rendering Fig03_v3...")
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
ax.legend(loc="lower right", fontsize=7.5, markerscale=2.0, frameon=True, facecolor="white")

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
    ax.scatter(cor_cells.loc[m, "M3_UMAP1"], cor_cells.loc[m, "M3_UMAP2"], s=12.0 if "RPCA_C6" in st_nm else 5.5,
               alpha=0.78, c=col_c, edgecolors="none", label=st_nm, zorder=4 if "RPCA_C6" in st_nm else 2)
ax.set_xlim(-6.5, 4.8); ax.set_ylim(5.5, 19.3)
ax.set_xlabel("纯冠脉壁/斑块 UMAP_1 (n=3,029 LUO_CD8AB)", fontsize=9.0)
ax.set_ylabel("纯冠脉壁/斑块 UMAP_2", fontsize=9.0)
ax.set_title("C. 四套纯冠脉队列共聚出 TCF7hi 记忆样簇 (RPCA_C6)", fontsize=10.0, fontweight="bold", loc="left")
ax.legend(loc="lower right", fontsize=7.2, markerscale=1.8, frameon=True, facecolor="white")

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

# Panel F (REVISED v3): Exploratory Pooled Library Description — ZERO ACS population inference!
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

fig.suptitle("图3 (v3修订版) | 纯人冠状动脉血管壁与斑块整合基准 (3,029细胞/4队列)：RPCA共聚 RPCA_C6 与混池探索性边界\n数据源: GSE198750 (n=2,097) + GSE184073 (SAP/ACS各1混池, df=0, 不可作人群推断) + GSE131778 (n=292) + GSE317680 (n=100)",
             fontsize=11.8, fontweight="bold", y=0.995)
save_pair(fig, "Fig03_v3_PureCoronary_3029_RPCA_Benchmark_and_Exploratory_Pools")

# ==============================================================================
# FIGURE 04 v3: FIXED TIER 1 (737) TCR WITH OFFICIAL ZHANG 2018 STARTRAC (0.311)
# ==============================================================================
print("Rendering Fig04_v3...")
tcr_cells = pd.read_csv(R_V2 / "L2_GSE222318_cells_annotated_with_TCR_v2.csv.gz", low_memory=False)
st_v3 = pd.read_csv(T_V3 / "L2_GSE222318_STARTRAC_and_Bhattacharyya_v3.csv")
clones_cdr3 = pd.read_csv(T_V2 / "L2_GSE222318_expanded_and_bridging_TCR_clones_CDR3_v2.csv")
ac_pa_df = pd.read_csv(T_V1_DISC / "L3_GSE159677_paired_AC_plaque_core_vs_PA_adjacent_niche.csv")

fig = plt.figure(figsize=(19.8, 11.6))
gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.40, wspace=0.35)

ax = fig.add_subplot(gs[0, 0]); style_ax(ax)
tcr_p = tcr_cells[tcr_cells["Luo_Pure_CD8AB_v2"].astype(bool) & tcr_cells["paired"].astype(bool) & tcr_cells["umap_1"].notna()].copy()
bridging_ids = set(clones_cdr3[(clones_cdr3["tier"] == "Tier1_Luo_Pure_CD8AB_737") & (clones_cdr3["bridges_S1_to_S3"])]["clone_id"])
m_bridge = tcr_p["clone_id"].isin(bridging_ids)
ax.scatter(tcr_p.loc[~m_bridge, "umap_1"], tcr_p.loc[~m_bridge, "umap_2"], s=11, c="#CBD5E1", alpha=0.55,
           label=f"其余 Tier 1 纯 CD8αβ+ (n={int((~m_bridge).sum())})")
for st_k, (col_c, lbl) in {
    "S1_TCF7_IL7R_StemMemory": ("#D62828", "跨态共享克隆: S1 记忆样"),
    "S2_Transitional_Activated": ("#F4A261", "跨态共享克隆: S2 过渡态"),
    "S3_GZMB_PRF1_Cytotoxic": ("#1D3557", "跨态共享克隆: S3 杀伤样"),
}.items():
    mk = m_bridge & (tcr_p["luo_tcr_state3"] == st_k)
    ax.scatter(tcr_p.loc[mk, "umap_1"], tcr_p.loc[mk, "umap_2"], s=25, c=col_c, alpha=0.92,
               edgecolors="white", lw=0.4, label=f"{lbl} (n={int(mk.sum())})")
for cid, lcol in [("AZ-AT3|paired|c49603f2ec0c155842c6", "#D62828"), ("AZ-AT3|paired|9266303e7aff09b9a40f", "#2A9D8F")]:
    sub_c = tcr_p[tcr_p["clone_id"] == cid]
    s1_pts = sub_c[sub_c["luo_tcr_state3"] == "S1_TCF7_IL7R_StemMemory"][["umap_1", "umap_2"]].to_numpy()
    s3_pts = sub_c[sub_c["luo_tcr_state3"] == "S3_GZMB_PRF1_Cytotoxic"][["umap_1", "umap_2"]].to_numpy()
    if len(s1_pts) > 0 and len(s3_pts) > 0:
        c_s1 = s1_pts.mean(axis=0)
        for p3 in s3_pts[:8]:
            ax.plot([c_s1[0], p3[0]], [c_s1[1], p3[1]], color=lcol, alpha=0.28, lw=0.9)
ax.set_xlabel("人主动脉单病变纯 CD8αβ+ UMAP_1 (修正 Tier 1, n=737)", fontsize=8.9)
ax.set_ylabel("UMAP_2", fontsize=8.9)
ax.set_title("A. 修正 Tier 1 (737细胞): 同一 TCRαβ 克隆横跨 S1 与 S3", fontsize=10.1, fontweight="bold", loc="left")
ax.legend(loc="lower left", fontsize=6.9, frameon=True, facecolor="white", framealpha=0.93)

# Panel B: Official Zhang 2018 STARTRAC pIndex.tran (0.311) alongside sharing %!
ax = fig.add_subplot(gs[0, 1]); style_ax(ax)
st_s13 = st_v3[st_v3["pair"] == "S1_TCF7_IL7R_StemMemory <-> S3_GZMB_PRF1_Cytotoxic"].set_index("lineage_tier").loc[[
    "Tier1_Luo_Pure_CD8AB_Paired_737", "Tier3_Strict_CD8_Paired_264",
    "Tier2_Broad_CD8_Paired_324", "Tier4_Original_CD8_Paired_849"
]]
tier_lbls = ["Tier1 修正★\n罗纯净 (n=737)", "Tier3\nStrict (n=264)", "Tier2\nBroad (n=324)", "Tier4\n原始全集 (n=849)"]
xt = np.arange(4)
b_sh = ax.bar(xt - 0.19, st_s13["expanded_S1_to_S3_sharing_pct"], width=0.35, color="#D62828", alpha=0.90,
              label="扩增 S1 与 S3 共享率 (%)")
b_tr = ax.bar(xt + 0.19, st_s13["STARTRAC_pIndex_tran_author_formula"] * 100.0, width=0.35, color="#264653", alpha=0.86,
              label="官方 STARTRAC-tran 加权熵 (×100)")
for r1, (_, rw) in zip(b_sh, st_s13.iterrows()):
    h = r1.get_height()
    ax.text(r1.get_x() + r1.get_width()/2, h + 1.5,
            f"{h:.1f}%\n({int(rw['expanded_S1_clones_shared_with_S3'])}/{int(rw['expanded_S1_clones'])})",
            ha="center", fontsize=7.2, fontweight="bold", color="#9B2226")
for r2 in b_tr:
    h = r2.get_height()
    ax.text(r2.get_x() + r2.get_width()/2, h + 1.5, f"{h/100:.3f}", ha="center", fontsize=7.2, fontweight="bold", color="#264653")
ax.set_xticks(xt); ax.set_xticklabels(tier_lbls, fontsize=7.8); ax.set_ylim(0, 114)
ax.set_ylabel("扩增克隆共享比例 (%) / 官方 STARTRAC×100", fontsize=8.8)
ax.set_title("B. 四口径一致: 82.6%–88.2% 共享 (官方 STARTRAC=0.311)", fontsize=9.9, fontweight="bold", loc="left")
ax.legend(loc="upper left", fontsize=7.2, frameon=True, facecolor="white")

ax = fig.add_subplot(gs[0, 2]); style_ax(ax)
top_cl = clones_cdr3[(clones_cdr3["tier"] == "Tier1_Luo_Pure_CD8AB_737") & (clones_cdr3["bridges_S1_to_S3"])].head(10).iloc[::-1]
yc = np.arange(len(top_cl))
s1_v = top_cl["S1_TCF7_IL7R_StemMemory_cells"].to_numpy()
s2_v = top_cl["S2_Transitional_Activated_cells"].to_numpy()
s3_v = top_cl["S3_GZMB_PRF1_Cytotoxic_cells"].to_numpy()
ax.barh(yc, s1_v, color="#D62828", height=0.65, label="S1: 记忆样 (非杀伤)")
ax.barh(yc, s2_v, left=s1_v, color="#F4A261", height=0.65, label="S2: 过渡态")
ax.barh(yc, s3_v, left=s1_v + s2_v, color="#1D3557", height=0.65, label="S3: 杀伤样 (GZMB/PRF1/GNLY+)")
short_cdr3 = []
for _, r in top_cl.iterrows():
    trb = [p.replace("TRB:", "") for p in str(r["cdr3_aa"]).split(";") if p.startswith("TRB:")]
    c_id = str(r["native_clonotype"]).replace("clonotype", "C")
    star = "★" if bool(r["bridges_strict_TCF7_noncyto_to_S3"]) else ""
    short_cdr3.append(f"{c_id}{star}: {trb[0] if trb else r['native_clonotype']}")
ax.set_yticks(yc); ax.set_yticklabels(short_cdr3, fontsize=7.3)
for i, tot in enumerate(s1_v + s2_v + s3_v):
    ax.text(tot + 0.5, i, f"n={int(tot)}", va="center", fontsize=7.4, fontweight="bold")
ax.set_xlim(0, 39)
ax.set_xlabel("修正 Tier 1 (737) 内同一配对 TRA+TRB 克隆细胞数", fontsize=8.8)
ax.set_title("C. Tier 1 纯 CD8αβ+ 前 10 跨态克隆 (★含严格 TCF7+非杀伤)", fontsize=9.9, fontweight="bold", loc="left")
ax.legend(loc="lower right", fontsize=7.0, frameon=True, facecolor="white")

ax = fig.add_subplot(gs[1, 0]); style_ax(ax)
for _, r in ac_pa_df.iterrows():
    ax.plot([0, 1], [r["PA_CD8_TEM_pct"], r["AC_CD8_TEM_pct"]], marker="o", ms=7, lw=2.0, color="#D62828")
    dy_pa = 2.0 if r["patient"] == "Patient_1" else (-2.0 if r["patient"] == "Patient_3" else 0.0)
    ax.text(-0.06, r["PA_CD8_TEM_pct"] + dy_pa, f"{r['patient']}: {r['PA_CD8_TEM_pct']:.1f}%", ha="right", va="center", fontsize=7.9)
    ax.text(1.06, r["AC_CD8_TEM_pct"], f"{r['AC_CD8_TEM_pct']:.1f}%", ha="left", va="center", fontsize=7.9, fontweight="bold", color="#9B2226")
ax.set_xlim(-0.54, 1.44); ax.set_ylim(10, 106); ax.set_xticks([0, 1])
ax.set_xticklabels(["PA 邻近动脉壁\n(效应杀伤占优)", "AC 粥样斑块核心\n(记忆样 TEM 更高)"], fontsize=8.4, fontweight="bold")
ax.set_ylabel("CD8_TEM 占总 CD8 比例 (%)", fontsize=9.0)
ax.set_title("D. 配对颈动脉空间生态位 (GSE159677, 3/3 例同向)", fontsize=10.1, fontweight="bold", loc="left")
ax.text(0.45, 98.5, "3/3 配对患者同向: AC 斑块核心记忆比例更高", ha="center", fontsize=7.6, fontweight="bold",
        color="#9B2226", bbox=dict(boxstyle="round,pad=0.2", fc="#FFF5F5", ec="#D62828"))

ax = fig.add_subplot(gs[1, 1]); style_ax(ax)
xp = np.arange(3)
ax.bar(xp - 0.18, ac_pa_df["PA_TCF7_pct"], width=0.34, color="#457B9D", label="PA 邻近血管 TCF7+ (%)")
ax.bar(xp + 0.18, ac_pa_df["AC_TCF7_pct"], width=0.34, color="#D62828", label="AC 斑块核心 TCF7+ (%)")
for i, (_, r) in enumerate(ac_pa_df.iterrows()):
    ax.text(i - 0.18, r["PA_TCF7_pct"] + 0.4, f"{r['PA_TCF7_pct']:.1f}%", ha="center", fontsize=7.7)
    ax.text(i + 0.18, r["AC_TCF7_pct"] + 0.4, f"{r['AC_TCF7_pct']:.1f}%", ha="center", fontsize=7.7, fontweight="bold", color="#9B2226")
ax.set_xticks(xp)
ax.set_xticklabels(["Patient_1\n(PA 122 / AC 1,312)", "Patient_2\n(PA 882 / AC 2,904)", "Patient_3\n(PA 188 / AC 1,042)"], fontsize=7.9)
ax.set_ylim(0, 19.8); ax.set_ylabel("单基因 TCF7+ 检出率 (%)", fontsize=9.0)
ax.set_title("E. 配对斑块核心单基因 TCF7 检出率 3/3 高于邻近血管", fontsize=9.9, fontweight="bold", loc="left")
ax.legend(loc="upper left", fontsize=7.6, frameon=True, facecolor="white")

# Panel F (REVISED v3): Explicit S1/S3 rules + Official STARTRAC vs Bhattacharyya calibration!
ax = fig.add_subplot(gs[1, 2]); ax.axis("off"); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
ax.set_title("F. 细胞规则边界、公式校准与严格科学范围 (v3)", fontsize=10.1, fontweight="bold", loc="left")
boxes4 = [
    (0.02, 0.70, 0.96, 0.25, "#FFF5F5", "#D62828",
     "① 逐细胞状态定义（与冠脉 C2/C2b 不可互换）\n• S1 记忆样: TCF7/LEF1/CCR7/SELL/IL7R 任一>0 且 GZMB=PRF1=GNLY=0\n• S3 杀伤样: GZMB/PRF1/GNLY 任一>0；另核严格单 TCF7>0 非杀伤 (25/29)"),
    (0.02, 0.36, 0.96, 0.28, "#F0FDF4", "#2A9D8F",
     "② 修正 Tier 1 (n=737) 与官方 STARTRAC 公式校准\n• 扩增 S1 与 S3 共享 47/56 (83.9%)；真实三基因全零 2/726 (0.28%)\n• 张泽民 2018 官方加权熵公式 STARTRAC-tran = 0.3109 (expa 0.039/0.024/0.081)\n• 原图 v1/v2 的 0.3745 实为 Bhattacharyya 重叠系数，现已更名并列单列"),
    (0.02, 0.03, 0.96, 0.27, "#EFF6FF", "#1D3557",
     "③ 严格边界声明\n• GSE222318 为单病变 (N=1) 横断面共享（泛混置换 obs=47 vs exp=53.75,\n  p_ge=0.967），支持同源克隆跨状态共存，单靠横断面不能证明分化方向\n• GSE159677 为单基因 TCF7 检出率，不可直接换算为 C2b 丰度"),
]
for bx0, by0, bw, bh, fc, ec, txt in boxes4:
    ax.add_patch(mpatches.FancyBboxPatch((bx0, by0), bw, bh, boxstyle="round,pad=0.015", fc=fc, ec=ec, lw=1.5))
    ax.text(bx0 + 0.022, by0 + bh/2, txt, va="center", ha="left", fontsize=6.9, color="#111111", linespacing=1.40)

fig.suptitle("图4 (v3修订版) | 单病变配对 TCRαβ 克隆跨状态共享 (修正 Tier 1 = 737；官方 STARTRAC-tran = 0.311) 与颈动脉配对观察\nGSE222318 (N=1, 张泽民 2018 加权熵公式独立数值实现；Bhattacharyya 0.374 另列) | GSE159677 (3例配对单基因 TCF7 检出)",
             fontsize=11.7, fontweight="bold", y=0.995)
save_pair(fig, "Fig04_v3_SingleCell_TCR_Clonal_Sharing_737_Official_STARTRAC_and_Paired_Plaque")

# ==============================================================================
# FIGURE 05 v3: NON-CAUSAL OBSERVATIONAL OXPHOS SCORE, CD127 SHIFT & CLEAN KEGG
# ==============================================================================
print("Rendering Fig05_v3...")
d26_df = pd.read_csv(T_V1_DISC / "M1_donor26_C2a_C2b_clinical_multimodal.csv")
fg_dis = pd.read_csv(T_V1_DISC / "M1_within_C2pure_and_C2b_disease_fgsea_clean.csv.gz")
kegg_ora = pd.read_csv(T_V1_DISC / "M1_KEGG_ORA_physiological_clean_audit.csv")

fig = plt.figure(figsize=(20.2, 11.6))
gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.40, wspace=0.58)
hf_groups = ["Donor", "NICM", "ICM"]
hf_lbls = ["非心衰对照\nDonor (n=5)", "非缺血心肌病\nNICM (n=8)", "缺血性心肌病\nICM (n=10, 含4例待核实)"]
hf_cols = ["#2A9D8F", "#457B9D", "#D62828"]

# Panel A: C2b OXPHOS Transcriptional Score by HF Group (Observational, Unique-22 caveat explicit!)
ax = fig.add_subplot(gs[0, 0]); style_ax(ax)
d_c2b = d26_df.dropna(subset=["C2b_prog_OXPHOS_Core"]).copy()
for i, g in enumerate(hf_groups):
    vals = d_c2b[d_c2b["HF_group"] == g]["C2b_prog_OXPHOS_Core"].to_numpy()
    bp = ax.boxplot([vals], positions=[i], widths=0.44, patch_artist=True, showfliers=False)
    bp["boxes"][0].set_facecolor(hf_cols[i]); bp["boxes"][0].set_alpha(0.80)
    bp["medians"][0].set_color("white"); bp["medians"][0].set_linewidth(1.6)
    ax.scatter(np.full(len(vals), i) + rng_j.uniform(-0.11, 0.11, len(vals)), vals, s=28, c=hf_cols[i], edgecolors="white", lw=0.6, zorder=4)
ax.set_xticks(range(3)); ax.set_xticklabels(hf_lbls, fontsize=7.6, fontweight="bold")
ax.set_ylabel("C2b OXPHOS_Core 转录模块评分", fontsize=9.0)
ax.set_title("A. 按临床分组的 C2b OXPHOS 转录评分（横断面观测）", fontsize=10.0, fontweight="bold", loc="left")
ax.set_ylim(0.68, 1.075)
ax.text(1.0, 1.028, "全样本三组 KW P=0.0104 | 仅唯一匹配心衰样本(n=15, MI=4)\n心梗史校正 OLS C2b P=0.160 (未达0.05，临床匹配敏感)",
        ha="center", fontsize=7.2, fontweight="bold", color="#7C2D12",
        bbox=dict(boxstyle="round,pad=0.22", fc="#FFF7ED", ec="#F97316"))

# Panel B: C2 OXPHOS Transcriptional Score Stratified by Revasc & Prior MI (Unique-22 P=0.0561 > 0.05!)
ax = fig.add_subplot(gs[0, 1]); style_ax(ax)
d_c2p = d26_df.dropna(subset=["C2pure_prog_OXPHOS_Core"]).copy()
strat_groups = [
    ("无血运重建\n(n=14)", d_c2p[d_c2p["Revasc_Stent_or_CABG"] == 0]["C2pure_prog_OXPHOS_Core"].to_numpy(), "#2A9D8F"),
    ("支架/搭桥史\n(n=11)", d_c2p[d_c2p["Revasc_Stent_or_CABG"] == 1]["C2pure_prog_OXPHOS_Core"].to_numpy(), "#E76F51"),
    ("无心梗史\n(n=18)", d_c2p[d_c2p["MI"] == 0]["C2pure_prog_OXPHOS_Core"].to_numpy(), "#457B9D"),
    ("既往心梗史\n(n=7; 唯一4)", d_c2p[d_c2p["MI"] == 1]["C2pure_prog_OXPHOS_Core"].to_numpy(), "#D62828"),
]
for i, (lbl, vals, col_c) in enumerate(strat_groups):
    bp = ax.boxplot([vals], positions=[i], widths=0.44, patch_artist=True, showfliers=False)
    bp["boxes"][0].set_facecolor(col_c); bp["boxes"][0].set_alpha(0.82)
    bp["medians"][0].set_color("white"); bp["medians"][0].set_linewidth(1.6)
    ax.scatter(np.full(len(vals), i) + rng_j.uniform(-0.11, 0.11, len(vals)), vals, s=26, c=col_c, edgecolors="white", lw=0.6, zorder=4)
ax.axvline(1.5, color="#CBD5E1", ls="--", lw=1.0)
ax.text(0.5, 0.985, "全样本 MW P=0.0034\n(观察性关联)", ha="center", fontsize=7.3, fontweight="bold", color="#1E293B")
ax.text(2.5, 0.985, "全心衰 OLS P=0.0135\n唯一匹配心衰 P=0.0561(未达0.05)", ha="center", fontsize=7.1, fontweight="bold", color="#991B1B")
ax.set_xticks(range(4)); ax.set_xticklabels([x[0] for x in strat_groups], fontsize=7.5); ax.set_ylim(0.66, 1.035)
ax.set_ylabel("供者级 C2 OXPHOS_Core 转录模块评分", fontsize=9.0)
ax.set_title("B. 血运重建与既往心梗分层下的 C2 OXPHOS 转录评分", fontsize=10.0, fontweight="bold", loc="left")

# Panel C (REVISED v3): Cross-Sectional CD127 Shift — Flat Within-HF Slope (No Two-Group LVEF Fallacy!)
ax = fig.add_subplot(gs[0, 2]); style_ax(ax)
sub_cd = d_c2b.dropna(subset=["C2b_ADT_IL7R.1", "EF_pct"]).copy()
for g, col_c in zip(hf_groups, hf_cols):
    sg = sub_cd[sub_cd["HF_group"] == g]
    ax.scatter(sg["EF_pct"], sg["C2b_ADT_IL7R.1"], s=50, c=col_c, edgecolors="white", lw=0.7, label=f"{g} (n={len(sg)})", zorder=4)
hf_cd = sub_cd[sub_cd["HF_group"].isin(["NICM", "ICM"])]
sl_hf, ic_hf = np.polyfit(hf_cd["EF_pct"], hf_cd["C2b_ADT_IL7R.1"], 1)
xx_hf = np.linspace(5, 42, 50)
ax.plot(xx_hf, sl_hf * xx_hf + ic_hf, color="#475569", ls="--", lw=1.6, label="心衰内回归线 (r=+0.06, P=0.80)")
don_med = float(sub_cd[sub_cd["HF_group"] == "Donor"]["C2b_ADT_IL7R.1"].median())
ax.axhline(don_med, ls=":", color="#2A9D8F", lw=1.5)
ax.text(0.96, 0.94, f"Donor 中位 = {don_med:.2f} CLR\nHF vs Donor 组间差异 MW P=0.00090\n心衰内 LVEF 斜率平坦 (非连续线性关系)\n(横断面组间差异，非纵向丢失证明)",
        transform=ax.transAxes, va="top", ha="right", fontsize=7.1, fontweight="bold", color="#065F46",
        bbox=dict(boxstyle="round,pad=0.25", fc="#ECFDF5", ec="#6EE7B7", alpha=0.94))
ax.set_xlabel("左室射血分数 LVEF (%)", fontsize=9.2)
ax.set_ylabel("C2b 表面 CD127 蛋白 (IL7R.1 CLR)", fontsize=9.0)
ax.set_title("C. 表面 CD127 呈心衰 vs 对照横断面组间差异", fontsize=10.0, fontweight="bold", loc="left")
ax.legend(loc="lower right", fontsize=7.3, frameon=True, facecolor="white")

# Panel D: Within-C2pure ICM vs NICM fgsea (Non-causal observational wording)
ax = fig.add_subplot(gs[1, 0]); style_ax(ax)
fg_icm = fg_dis[(fg_dis["comparison"] == "Within_C2_Pure_AgeSexAdj_ICM_vs_NICM") & fg_dis["is_physiological_or_cvd"] & (fg_dis["padj_clean_family"] < 0.05)].copy()
fg_icm["short_name"] = fg_icm["pathway"].str.replace("^KEGG_hsa[0-9]+: ", "KEGG: ", regex=True).str.replace("^PROG_", "Program: ", regex=True)
fg_icm = fg_icm.sort_values("NES")
y_f = np.arange(len(fg_icm))
ax.barh(y_f, fg_icm["NES"], color=["#D62828" if v > 0 else "#1D3557" for v in fg_icm["NES"]], height=0.64, alpha=0.9)
ax.axvline(0, color="#222222", lw=0.9)
for i, (_, r) in enumerate(fg_icm.iterrows()):
    v = float(r["NES"])
    ax.text(v + (0.06 if v >= 0 else -0.06), i, f"q={r['padj_clean_family']:.3f}", va="center", ha="left" if v >= 0 else "right", fontsize=7.0, fontweight="bold")
ax.set_yticks(y_f); ax.set_yticklabels(fg_icm["short_name"], fontsize=7.4); ax.set_xlim(-3.05, 2.95)
ax.set_xlabel("归一化富集得分 NES (ICM vs NICM, 年龄+性别校正 n=25)", fontsize=8.8)
ax.set_title("D. ICM vs NICM 组间 C2 转录通路差异（横断面富集）", fontsize=10.0, fontweight="bold", loc="left")

# Panel E: Non-Viral Physiological KEGG ORA on C2 vs Effector
ax = fig.add_subplot(gs[1, 1]); style_ax(ax)
ko_strict = kegg_ora[
    (kegg_ora["analysis_label"].isin(["C2_Pure_vs_Effector_UP", "C2_Pure_vs_Effector_DOWN"])) &
    (kegg_ora["kegg_class"] == "Physiological_Core_00_04") &
    (~kegg_ora["Description"].str.contains("Viral|virus|infection|diabetes", case=False, na=False)) &
    (kegg_ora["pvalue"] < 0.05)
].copy()
ko_up = ko_strict[ko_strict["analysis_label"] == "C2_Pure_vs_Effector_UP"].head(5).copy()
ko_dn = ko_strict[ko_strict["analysis_label"] == "C2_Pure_vs_Effector_DOWN"].head(6).copy()
ko_up["raw_logP"] = -np.log10(ko_up["pvalue"]); ko_dn["raw_logP"] = np.log10(ko_dn["pvalue"])
ko_up["disp_bar"] = np.clip(ko_up["raw_logP"], 0, 12.0); ko_dn["disp_bar"] = np.clip(ko_dn["raw_logP"], -12.0, 0)
ko_plot = pd.concat([ko_dn.sort_values("raw_logP"), ko_up.sort_values("raw_logP")], ignore_index=True)
yk = np.arange(len(ko_plot))
ax.barh(yk, ko_plot["disp_bar"], color=["#2A9D8F" if v > 0 else "#E76F51" for v in ko_plot["disp_bar"]], height=0.62, alpha=0.92)
ax.axvline(0, color="#222222", lw=0.9)
for i, (_, r) in enumerate(ko_plot.iterrows()):
    vb, vr = float(r["disp_bar"]), abs(float(r["raw_logP"]))
    ax.text(vb + (0.25 if vb >= 0 else -0.25), i, f"-log10P={vr:.1f}" if vr > 12.0 else f"p={r['pvalue']:.1e}",
            va="center", ha="left" if vb >= 0 else "right", fontsize=6.9, fontweight="bold")
short_kegg_map = {
    "Signaling pathways regulating pluripotency of stem cells": "Stem cell pluripotency signaling",
    "Cytokine-cytokine receptor interaction": "Cytokine-cytokine receptor",
    "Intestinal immune network for IgA production": "Mucosal/immune costimulation network",
    "Natural killer cell mediated cytotoxicity": "NK/CD8 cell-mediated cytotoxicity",
    "Cell adhesion molecules": "Cell adhesion molecules (CAMs)",
}
ax.set_yticks(yk); ax.set_yticklabels([short_kegg_map.get(s, s) for s in ko_plot["Description"]], fontsize=7.4)
ax.set_xlim(-15.5, 16.8)
ax.set_xlabel("生理学 KEGG 富集方向 ±log10(P) [截断显示于±12]\n(已剔除传染病数据库伪影)", fontsize=8.3)
ax.set_title("E. 生理学 KEGG 通路谱 (C2 记忆样 vs 效应 CD8)", fontsize=10.0, fontweight="bold", loc="left")

# Panel F: DM & LVEF Associated Transcriptional Pathways (Non-Causal Wording!)
ax = fig.add_subplot(gs[1, 2]); style_ax(ax)
fg_dm_ef = fg_dis[(fg_dis["comparison"].isin(["Within_C2_Pure_DM_HF_AgeSexAdj", "Within_C2_Pure_EF_per_SD_AgeSexAdj"])) & fg_dis["is_physiological_or_cvd"] & (fg_dis["padj_clean_family"] < 0.05)].copy()
fg_dm_ef["lbl"] = np.where(fg_dm_ef["comparison"].str.contains("DM_"), "[糖尿病DM] ", "[射血分数EF] ") + fg_dm_ef["pathway"].str.replace("^KEGG_hsa[0-9]+: ", "", regex=True).str.replace("^PROG_", "", regex=True)
fg_dm_ef = fg_dm_ef.sort_values("NES").tail(10)
ydm = np.arange(len(fg_dm_ef))
ax.barh(ydm, fg_dm_ef["NES"], color=["#8E44AD" if "[糖尿病DM]" in s else "#457B9D" for s in fg_dm_ef["lbl"]], height=0.62, alpha=0.88)
ax.axvline(0, color="#222222", lw=0.9)
ax.set_yticks(ydm); ax.set_yticklabels(fg_dm_ef["lbl"], fontsize=7.4)
ax.set_xlabel("多因素校正 NES (BH q < 0.05; 探索性横断面关联)", fontsize=8.8)
ax.set_title("F. 与合并糖尿病 (DM) 及 LVEF 相关的转录通路（非因果）", fontsize=9.9, fontweight="bold", loc="left")

fig.suptitle("图5 (v3修订版) | 冠脉 C2/C2b 横断面 OXPHOS 转录评分与 CD127 蛋白组间关联线索及生理学 KEGG 谱\nGSE314596 (26例冠脉暂定临床桥表; 4例 ICM 样本19/26/37/47 非唯一匹配 -> 唯一匹配心衰内 MI 校正 C2 P=0.0561 / C2b P=0.1601 均未达0.05，仅作观察性线索)",
             fontsize=11.3, fontweight="bold", y=0.995)
save_pair(fig, "Fig05_v3_Observational_OXPHOS_Transcriptional_Score_CD127_and_Clean_KEGG")

# ==============================================================================
# FIGURE 06 v3: MASTER VERIFIED FINDINGS, DEFINITION SCOPES & STRICT BOUNDARIES
# ==============================================================================
print("Rendering Fig06_v3...")
fig = plt.figure(figsize=(19.0, 10.8))
ax = fig.add_axes([0.02, 0.03, 0.96, 0.89]); ax.axis("off"); ax.set_xlim(0, 100); ax.set_ylim(0, 62)

cards6 = [
    (2, 34, 30, 25, "#FFF5F5", "#D62828",
     "【已验证一】五层细胞定义边界与 150,339 闭环",
     "• 罗图3.11 簇级逻辑应用于冠脉纯RNA入口 LUO_CD8AB (16,657):\n  C2 (2,440, 26/26例; TCF7 65.5%, CCR7 64.5%, SELL 66.0%, CD44 72.2%)。\n• 本项目蛋白质控 (15,973) + CD69/CD95 辅助细分出 C2b (704, 26/26);\n  未参与分组的 CD45RO 在 20/21 可比样本中 C2b 更高（自我更新待验证）。\n• 全冠脉 28 亚群严格合计 150,339/150,339 (含 CD8_ISG=188, 26/26闭环)。\n• 【未定边界】原 CD8 UMAP 边界紧密主因未增新对照，仍属未定。"),
    (35, 34, 30, 25, "#F0FDF4", "#2A9D8F",
     "【已验证二】活细胞表面替代模型 (零泄漏 vs 门控)",
     "• 279 抗体无偏筛选 + 26 折 LODO (零特征重叠):\n  - Core6 (CD127+CD26+CD49f+CD62L-CCR5-PD1) -> C2 AUC=0.938\n  - Core6 (不含 CD69/CD95) -> C2b AUC=0.897\n  - 第2步驻留门控 (+CD69/+CD95): C2b 纯度 4.4%->54.1% (12.3x)\n• 颈动脉零重训外部验证 (GSE253902, 6例 n=1,326):\n  - Y3_TrStem8=0.760 | Y2_Core6=0.750 | Y1_Core6=0.743 | Pan7=0.773\n• 【待验证】实际活细胞流式分选纯度与自我更新功能。"),
    (68, 34, 30, 25, "#EFF6FF", "#1D3557",
     "【已验证三】纯冠脉 3,029 细胞 RPCA 整合基准",
     "• Seurat v5 RPCA 整合 4 大纯冠脉队列 (n=3,029 纯CD8αβ+):\n  - 跨队列混合熵由 Harmony 0.073 升至 0.510\n  - 四队列共聚 TCF7hi 记忆样簇 RPCA_C6 (n=197: TCF7 35.5%,\n    LEF1 33.0%, IL7R 88.3%, GZMB 仅 5.1%)\n• 独立病变右冠斑块 (Wirka GSE131778) 稳定检出 (26.0%)。\n• 【探索边界】GSE184073 ACS/SAP 每组仅 1 混池 (df=0)，\n  簇比例 14.7% vs 3.2%、RNA规则 10.6% vs 10.1%，不足以推断人群增加。"),
    (2, 4, 46, 26, "#FFFBEB", "#D97706",
     "【已验证四】修正 TCR 共享 (n=737, 官方 STARTRAC=0.311) 与候选网络",
     "• GSE222318 单病变 (N=1) 修正 Tier 1=737（逐细胞 S1/S3 规则与冠脉 C2/C2b 不可互换）:\n  - 扩增 S1 与 S3 共享 47/56 (83.9%); 严格 TCF7+ 非杀伤 25/29 (86.2%); 三基因全零 0.28%\n  - 官方张泽民 2018 加权熵公式 STARTRAC-tran = 0.3109 (expa 0.039/0.024/0.081);\n    原误标值 0.3745 已更名为 Bhattacharyya 重叠系数并单列\n• GSE159677 配对颈动脉 (3/3 例): 斑块核心单基因 TCF7 检出率均高于邻近血管\n• 候选通讯 (适配 CellChatDB, 26,225 细胞, 1,000次全局+分层, P_min=0.000999): 38,955/40,632 为\n  全局导出边内交集；重点轴 IL7/CCL21/LAMA4->C2b 与 XCL1/FLT3L/LTa1b2->cDC1 具多动脉支持\n• 候选调控子 R1: ULM 266/266 (0 NaN), AUCell 241/266 (25 抑制型 TF 保留 NaN); 空间与功能待验证。"),
    (52, 4, 46, 26, "#FAF5FF", "#7E22CE",
     "【临床探索线索与待核实边界】对样本匹配敏感，无因果结论",
     "• 比例阴性: Donor / NICM / ICM 三组间 C2 与 C2b 比例未见明确差异。\n• OXPHOS 转录评分（横断面评分，非呼吸功能实测；校正 Age+Sex+log10UMI+MT%）:\n  - 全心衰 n=20 (MI=7): C2 P=0.0135, C2b P=0.0802；效应方向均为负；\n  - 仅保留临床唯一匹配心衰样本 (Unique-22, MI=4): C2 P=0.0561 (n=16)、\n    C2b P=0.1601 (n=15)，两项均未达 0.05，对 4 例非唯一 ICM 样本高度敏感。\n• 表面 CD127 蛋白: HF vs Donor 横断面组间差异 MW P=0.00090，心衰内 LVEF 斜率平坦 (r=+0.06)。\n• 【核实需求】待核实 4 例 ICM 临床对应表 (sample19/26/37/47)，对外联系由项目负责人决定。"),
]
for x0, y0, w, h, fc, ec, title_s, body_s in cards6:
    ax.add_patch(mpatches.FancyBboxPatch((x0, y0), w, h, boxstyle="round,pad=0.6", fc=fc, ec=ec, lw=1.9))
    ax.text(x0 + 1.1, y0 + h - 1.8, title_s, fontsize=9.6, fontweight="bold", color=ec, va="top", ha="left")
    ax.plot([x0 + 1.0, x0 + w - 1.0], [y0 + h - 3.6, y0 + h - 3.6], color=ec, lw=0.8, alpha=0.5)
    ax.text(x0 + 1.1, y0 + h - 4.4, body_s, fontsize=7.65, color="#1E293B", va="top", ha="left", linespacing=1.45)

ax.annotate("", xy=(34.8, 46.5), xytext=(32.2, 46.5), arrowprops=dict(arrowstyle="->", lw=2.0, color="#475569"))
ax.annotate("", xy=(67.8, 46.5), xytext=(65.2, 46.5), arrowprops=dict(arrowstyle="->", lw=2.0, color="#475569"))
ax.annotate("", xy=(51.5, 17.0), xytext=(48.5, 17.0), arrowprops=dict(arrowstyle="<->", lw=2.0, color="#475569"))

fig.suptitle("图6 (v3最终修订版) | 全项目独立复核通过的核心计数、各层细胞定义边界与严格待验证事项总览\nGSE314596 (150,339闭环) + 纯冠脉4队列 (3,029) + 颈动脉 CITE-seq (GSE253902) + 主动脉 TCR (修正737, 官方 STARTRAC=0.311) + 配对斑块 (GSE159677)",
             fontsize=11.5, fontweight="bold", y=0.985)
save_pair(fig, "Fig06_v3_PanVascular_Verified_Findings_and_Scope_Synthesis")

# ==============================================================================
# FIGURE 07 v3: FIXED PANEL C PER-AXIS DENOM (25/26) & PANEL D LTa1b2 -> LTBR!
# ==============================================================================
set_en_style()
print("Rendering Fig07_v3...")
umap_eco = pd.read_csv(T_V2 / "N1_whole_coronary_umap_plot_coords_v2.csv.gz")
eco26 = pd.read_csv(T_V2 / "N1_coronary_26sample_ecosystem_proportions_v2.csv")
cc_cd8 = pd.read_csv(T_V2 / "N2_GSE314596_AdaptedCellChat_CD8_states_focused_LR_v2.csv")
cc_wirka = pd.read_csv(T_V2 / "N3_GSE131778_WirkaPlaque_CD8_Stem_focused_LR_v2.csv")
pb_niche = pd.read_csv(T_V1_NICHE / "N2_GSE314596_donor26_niche_pseudobulk.csv.gz")

fig = plt.figure(figsize=(21.8, 12.2))
gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.38, wspace=0.64, width_ratios=[1.08, 1.0, 1.04])

axA = fig.add_subplot(gs[0, 0])
broad_map = {
    "CD8_C2b_TrStem": ("CD8 C2b: Tr-Stem (704)", "#DC2626", 14.0, 7),
    "CD8_ISG": ("CD8 ISG+ (188, Closed)", "#0EA5E9", 14.0, 6),
    "CD8_C2a_Naive": ("CD8 C2a: Naive (1,449)", "#38BDF8", 4.5, 4),
    "CD8_GZMK_Trans": ("CD8 GZMK+/Cyto/Prolif (13,632)", "#93C5FD", 1.8, 2),
    "CD8_PRF1_GZMB_Cyto": ("CD8 GZMK+/Cyto/Prolif (13,632)", "#93C5FD", 1.8, 2),
    "CD8_Prolif": ("CD8 GZMK+/Cyto/Prolif (13,632)", "#93C5FD", 1.8, 2),
    "CD4_Tconv": ("CD4+ T / Treg / NK (30,048)", "#CBD5E1", 1.2, 1),
    "CD4_Treg": ("CD4+ T / Treg / NK (30,048)", "#CBD5E1", 1.2, 1),
    "NK_Innate": ("CD4+ T / Treg / NK (30,048)", "#CBD5E1", 1.2, 1),
    "T_Other_Unassigned": ("CD4+ T / Treg / NK (30,048)", "#CBD5E1", 1.2, 1),
    "cDC1_XCR1_CLEC9A": ("cDC1: XCR1+CLEC9A+ (258)", "#7C3AED", 14.0, 5),
    "cDC2_CD1C": ("cDC2 / pDC (2,600)", "#C084FC", 3.0, 3),
    "pDC": ("cDC2 / pDC (2,600)", "#C084FC", 3.0, 3),
    "Macro_Foamy_TREM2": ("Macrophages / Mono (21,196)", "#F59E0B", 1.8, 2),
    "Macro_Inflam_IL1B": ("Macrophages / Mono (21,196)", "#F59E0B", 1.8, 2),
    "Macro_Resident_LYVE1": ("Macrophages / Mono (21,196)", "#F59E0B", 1.8, 2),
    "Mono_CD14_CD16": ("Macrophages / Mono (21,196)", "#F59E0B", 1.8, 2),
    "Endothelium": ("Vascular Endothelium (19,241)", "#10B981", 1.6, 2),
    "Lymphatic": ("Lymphatic IL7+CCL21+ (780)", "#059669", 9.0, 4),
    "SMCPericyte": ("SMC / Pericyte (20,302)", "#94A3B8", 1.4, 1),
    "ModSMC": ("FAP+ Modulated SMC (6,199)", "#EC4899", 2.5, 3),
    "Fibroblast1": ("Fibroblast 1/2 (21,162)", "#FDBA74", 1.5, 1),
    "Fibroblast2": ("Fibroblast 1/2 (21,162)", "#FDBA74", 1.5, 1),
    "BCells": ("B / Plasma / Mast / Glia (12,580)", "#E2E8F0", 1.2, 1),
    "PlasmaCells": ("B / Plasma / Mast / Glia (12,580)", "#E2E8F0", 1.2, 1),
    "Mast": ("B / Plasma / Mast / Glia (12,580)", "#E2E8F0", 1.2, 1),
    "Glia": ("B / Plasma / Mast / Glia (12,580)", "#E2E8F0", 1.2, 1),
    "Proliferating": ("B / Plasma / Mast / Glia (12,580)", "#E2E8F0", 1.2, 1),
}
umap_eco["plot_label"] = umap_eco["fine_compartment"].map(lambda k: broad_map.get(k, ("Other", "#E2E8F0", 1.0, 1))[0])
seen_leg = {}
for fc, (lbl, col, sz, z) in sorted(broad_map.items(), key=lambda x: x[1][3]):
    if lbl not in seen_leg:
        seen_leg[lbl] = (col, sz, z)
for lbl, (col, sz, z) in sorted(seen_leg.items(), key=lambda x: x[1][2]):
    sub = umap_eco[umap_eco["plot_label"] == lbl]
    if len(sub) > 0:
        axA.scatter(sub["wnnUMAP_1"], sub["wnnUMAP_2"], s=sz, c=col, alpha=0.88 if z >= 4 else 0.45,
                    edgecolors="black" if z >= 5 else "none", linewidths=0.25 if z >= 5 else 0.0,
                    label=lbl, zorder=z, rasterized=True)
axA.set_title("A  Closed 150,339/150,339 Whole-Coronary WNN Atlas\n(28 Compartments incl. CD8_ISG=188; 26/26 Exact Closure)", fontweight="bold", loc="left")
axA.set_xlabel("WNN UMAP 1 (RNA + 279 CITE-seq ADTs)"); axA.set_ylabel("WNN UMAP 2")
axA.legend(loc="lower left", fontsize=6.5, frameon=True, facecolor="white", framealpha=0.92, markerscale=1.3)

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
axB.set_title("B  26-Artery Ecosystem Composition (100.0% Closed)\n(All 26 Samples Sum Exactly to Author 150,339 Denominator)", fontweight="bold", loc="left")
axB.legend(loc="upper center", bbox_to_anchor=(0.5, 0.995), fontsize=6.5, frameon=True, ncol=3)

# Panel C (FIXED): Per-axis evaluable artery denominator (25 for Lymphatic, 26 for others)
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

# Panel D (FIXED): Accurate complex side for LTa1b2 (LTA+LTB) -> LTBR!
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
axD.set_yticks(range(len(ylabels_d))); axD.set_yticklabels(ylabels_d, fontsize=7.0)
axD.set_title("D  Candidate Outgoing Divergence: C2b->cDC1 Axes\n(Verified Complex: LTa1b2 [LTA+LTB] -> LTBR; P_min=0.000999)",
              fontweight="bold", loc="left", fontsize=9.1)
cbD = plt.colorbar(imD, ax=axD, fraction=0.045, pad=0.03); cbD.set_label("Rel. Candidate Prob.", fontsize=8)

# Panel E (FIXED): Explicit single orig.ident global-perm-only note!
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

fig.suptitle("Figure 7 (Errata v3) | Closed 150,339-Cell Ecosystem & Adapted CellChatDB Candidate Niche (38,955/40,632 Exported-Global Intersection; Spatial/Func = TBD)",
             fontsize=12.0, fontweight="bold", y=0.995)
save_pair(fig, "Fig07_v3_WholeCoronary_150339_Ecosystem_and_AdaptedCellChat_Niche")

# ==============================================================================
# FIGURE 08 v3: EXPLICIT ULM 266/266 vs AUCELL 241/266 COVERAGE IN PANEL A
# ==============================================================================
print("Rendering Fig08_v3...")
r1_sum = pd.read_csv(T_V2 / "R1_GSE314596_TF_regulon_6state_summary_v2.csv")
r1_pair = pd.read_csv(T_V1_NICHE / "R1_GSE314596_TF_regulon_paired_comparisons.csv")
r1_bins = pd.read_csv(T_V1_NICHE / "R1_GSE314596_TF_regulon_DPT30bins.csv")
r1_surf = pd.read_csv(T_V2 / "R1_GSE314596_Core6_predicts_TF_regulons_v2.csv")
r2_cor4 = pd.read_csv(T_V1_NICHE / "R2_Coronary4_3029_TF_regulon_summary.csv")
r3_car = pd.read_csv(T_V2 / "R3_GSE253902_Carotid_TF_regulon_paired_patients_v2.csv")

fig = plt.figure(figsize=(19.2, 11.8))
gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.38, wspace=0.36)

axA = fig.add_subplot(gs[0, 0])
panel_tfs = [t for t in ["FOXO1", "LEF1", "TCF7", "MYB", "ETS1", "STAT5A", "NR3C1", "JUN", "FOS", "NFKB1", "MYC", "TBX21", "EOMES", "PRDM1", "RUNX3", "STAT1", "IRF1"] if t in set(r1_sum["TF"])]
st_cols = ["ULM_mean_C2a_Naive", "ULM_mean_C2b_TrStem", "ULM_mean_GZMK_Trans", "ULM_mean_PRF1_GZMB_Cyto", "ULM_mean_Prolif", "ULM_mean_ISG"]
st_lbls = ["C2a\nNaive", "C2b\nTr-Stem", "GZMK+\nTrans", "PRF1+\nCyto", "Prolif\nCD8", "ISG+\n(188)"]
sub_r1 = r1_sum.set_index("TF").loc[panel_tfs, st_cols].to_numpy(dtype=float)
sub_r1z = (sub_r1 - np.nanmean(sub_r1, axis=1, keepdims=True)) / np.maximum(np.nanstd(sub_r1, axis=1, keepdims=True), 1e-6)
im8A = axA.imshow(sub_r1z, aspect="auto", cmap="RdBu_r", vmin=-1.8, vmax=1.8)
axA.set_xticks(range(len(st_lbls))); axA.set_xticklabels(st_lbls, fontweight="bold", fontsize=7.6)
axA.set_yticks(range(len(panel_tfs))); axA.set_yticklabels(panel_tfs, fontsize=8.0, fontweight="bold")
axA.set_title("A  6-State DoRothEA A-C Regulon ULM Activity (n=15,973)\n(ULM: 266/266 [0 NaN]; AUCell: 241/266 [25 Repressors NA])", fontweight="bold", loc="left", fontsize=9.2)
cb8A = plt.colorbar(im8A, ax=axA, fraction=0.045, pad=0.03); cb8A.set_label("Row Z-score (ULM t)", fontsize=8)

axB = fig.add_subplot(gs[0, 1])
p_c2b_eff = r1_pair[r1_pair["contrast"] == "C2b_TrStem_vs_Effector"].copy()
p_c2b_eff["neglog10_FDR"] = -np.log10(np.maximum(p_c2b_eff["paired_ttest_FDR"].to_numpy(), 1e-16))
axB.scatter(p_c2b_eff["mean_paired_diff_ULM"], p_c2b_eff["neglog10_FDR"],
            c=np.where((p_c2b_eff["paired_ttest_FDR"] < 0.05) & (p_c2b_eff["mean_paired_diff_ULM"] > 0), "#DC2626",
                       np.where((p_c2b_eff["paired_ttest_FDR"] < 0.05) & (p_c2b_eff["mean_paired_diff_ULM"] < 0), "#2563EB", "#94A3B8")),
            s=30, alpha=0.85, edgecolors="white", linewidths=0.4)
axB.axhline(-np.log10(0.05), ls="--", color="#64748B", lw=0.9); axB.axvline(0, ls=":", color="#64748B", lw=0.9)
p_indexed = p_c2b_eff.set_index("TF")
for tf_nm, (dx, dy) in {"MYC": (0.06, 0.35), "STAT3": (0.07, 0.25), "ZEB2": (0.07, 0.12), "E2F4": (0.08, -0.10),
                        "FOXO1": (0.08, -0.45), "JUN": (0.06, 0.12), "RFX5": (0.06, 0.32),
                        "IRF3": (-0.06, 0.35), "IRF1": (-0.08, -0.15), "RELA": (-0.08, -0.48)}.items():
    if tf_nm in p_indexed.index:
        xv, yv = float(p_indexed.loc[tf_nm, "mean_paired_diff_ULM"]), float(p_indexed.loc[tf_nm, "neglog10_FDR"])
        axB.annotate(tf_nm, xy=(xv, yv), xytext=(xv + dx, yv + dy), fontsize=7.6, fontweight="bold",
                     ha="left" if dx > 0 else "right", va="center", color="#0F172A",
                     arrowprops=dict(arrowstyle="-", color="#64748B", lw=0.6))
axB.set_xlim(-1.85, 1.62); axB.set_ylim(-0.4, 11.6)
axB.set_xlabel("Paired Donor Mean ULM Diff (C2b Tr-Stem - Effector)")
axB.set_ylabel("-log10(Paired Donor BH-FDR, n=23 Arteries)")
axB.set_title("B  23-Donor Paired Candidate Regulon Volcano\n(C2b Tr-Stem vs Effector; DoRothEA ULM BH-FDR)", fontweight="bold", loc="left")

axC = fig.add_subplot(gs[0, 2])
x_bins = r1_bins["bin"].to_numpy()
for tf_k, col_k, lbl_k in [("FOXO1", "#DC2626", "FOXO1 (Lvl A)"), ("LEF1", "#F97316", "LEF1 (Lvl A)"),
                           ("TCF7", "#EAB308", "TCF7 (Regulon)"), ("NR3C1", "#8B5CF6", "NR3C1 (Lvl A)"),
                           ("TBX21", "#2563EB", "TBX21 / T-bet"), ("PRDM1", "#0F766E", "PRDM1 / Blimp-1")]:
    if f"ULM_{tf_k}" in r1_bins.columns:
        v = r1_bins[f"ULM_{tf_k}"].to_numpy(dtype=float)
        vz = (v - v.mean()) / max(v.std(), 1e-6)
        axC.plot(x_bins, pd.Series(vz).rolling(3, center=True, min_periods=1).mean().to_numpy(), lw=2.0, color=col_k, label=lbl_k)
axC.axhline(0, ls=":", color="#94A3B8", lw=0.8)
axC.set_xlabel("Pseudotime (30 DPT Bins: C2a -> C2b -> GZMK+ -> PRF1+)")
axC.set_ylabel("Standardized Regulon Activity (Z-ULM)")
axC.set_title("C  Pseudotime Candidate Regulon Continuum\n(Observational DPT Trajectory; Causality = TBD)", fontweight="bold", loc="left")
axC.legend(loc="best", fontsize=7.2, frameon=True)

axD = fig.add_subplot(gs[1, 0])
s_core6 = r1_surf[(r1_surf["surface_predictor"] == "LODO_prob_Y1_Core6") &
                  (r1_surf["target_TF_regulon"].isin(["FOXO1", "LEF1", "MYB", "TCF7", "TBX21", "EOMES", "PRDM1"]))].sort_values("pooled_Spearman_rho", ascending=True)
y_d = np.arange(len(s_core6))
axD.barh(y_d, s_core6["pooled_Spearman_rho"], color=["#DC2626" if r > 0 else "#2563EB" for r in s_core6["pooled_Spearman_rho"]],
         alpha=0.86, edgecolor="#1E293B", height=0.62)
axD.axvline(0, color="#334155", lw=0.9)
for i, (_, rw) in enumerate(s_core6.iterrows()):
    rv, npos = float(rw["pooled_Spearman_rho"]), int(rw["active_regulon_n_pos_ULM_gt_1_96"])
    axD.text(rv + (0.012 if rv >= 0 else -0.012), i, f"r={rv:+.2f} (AUC={rw['pooled_AUC_predicting_active_regulon']:.2f}, n+={npos}{'*' if npos<100 else ''})",
             va="center", ha="left" if rv >= 0 else "right", fontsize=6.9, fontweight="bold")
axD.set_yticks(y_d); axD.set_yticklabels(s_core6["target_TF_regulon"], fontweight="bold"); axD.set_xlim(-0.84, 0.98)
axD.set_xlabel("LODO Core6 Surface Score Spearman r (*n+<100 low-prev. caveat)")
axD.set_title("D  Zero-Overlap Surface-to-Regulon Transparency\n(Reports Exact ULM>1.96 n+ incl. FOXO1=56, LEF1=6*, TCF7 AUC=0.49)", fontweight="bold", loc="left", fontsize=9.3)

axE = fig.add_subplot(gs[1, 1])
c4_sel = [t for t in ["LEF1", "FOXO1", "TCF7", "MYB", "ETS1", "NR3C1", "JUN", "NFKB1", "STAT1", "EOMES", "PRDM1", "TBX21"] if t in set(r2_cor4["TF"])]
c4_sub = r2_cor4.set_index("TF").loc[c4_sel].sort_values("diff_ULM_C6_vs_Effector", ascending=True)
y_e = np.arange(len(c4_sub))
axE.barh(y_e, c4_sub["diff_ULM_C6_vs_Effector"], color=["#DC2626" if v > 0 else "#2563EB" for v in c4_sub["diff_ULM_C6_vs_Effector"]],
         alpha=0.86, edgecolor="#1E293B", height=0.64)
axE.axvline(0, color="#334155", lw=0.9); axE.set_yticks(y_e); axE.set_yticklabels(c4_sub.index, fontweight="bold")
axE.set_xlabel("Mean ULM Diff: RPCA_C6 Pure Stem vs Plaque Effector (n=3,029)")
axE.set_title("E  Pure Coronary Plaque 4-Cohort Replication\n(CORONARY4 RPCA_C6 Candidate Regulon Profile)", fontweight="bold", loc="left")

axF = fig.add_subplot(gs[1, 2])
car_sig = pd.concat([
    r3_car[r3_car["mean_paired_diff_ULM"] > 0].sort_values("paired_ttest_p").head(6),
    r3_car[r3_car["mean_paired_diff_ULM"] < 0].sort_values("paired_ttest_p").head(6),
]).sort_values("mean_paired_diff_ULM", ascending=True)
y_f = np.arange(len(car_sig))
for i, (_, rw) in enumerate(car_sig.iterrows()):
    v, fdr_v = float(rw["mean_paired_diff_ULM"]), float(rw["paired_ttest_FDR"])
    is_fdr = fdr_v < 0.05
    col_b = ("#B91C1C" if is_fdr else "#FCA5A5") if v > 0 else ("#1D4ED8" if is_fdr else "#93C5FD")
    axF.barh(i, v, color=col_b, edgecolor="#0F172A" if is_fdr else "#475569", linewidth=1.1 if is_fdr else 0.7, height=0.64)
    conc = int(rw["concordant_pos_patients_of_6"] if v > 0 else rw["concordant_neg_patients_of_6"])
    axF.text(v + (0.04 if v >= 0 else -0.04), i, f"{conc}/6 FDR={fdr_v:.3f}{'*' if is_fdr else ' (ns)'}",
             va="center", ha="left" if v >= 0 else "right", fontsize=6.8, fontweight="bold" if is_fdr else "normal")
axF.axvline(0, color="#334155", lw=0.9); axF.set_yticks(y_f); axF.set_yticklabels(car_sig["TF"], fontweight="bold")
axF.set_xlim(float(car_sig["mean_paired_diff_ULM"].min()) - 1.35, float(car_sig["mean_paired_diff_ULM"].max()) + 1.35)
axF.set_xlabel("6-Patient Paired Mean ULM Diff (Carotid Stem vs Effector)")
axF.set_title("F  Carotid Plaque (GSE253902, n=6): BH-FDR vs 6/6 Direction\n(Dark=*FDR<0.05: ONLY RUNX3 [271 tests]; Light=Nominal Only)", fontweight="bold", loc="left", fontsize=9.0)

fig.suptitle("Figure 8 (Errata v3) | 6-State Coronary & Cross-Vascular Candidate TF Regulons (ULM 266/266 Complete; AUCell 241/266)",
             fontsize=12.4, fontweight="bold", y=0.995)
save_pair(fig, "Fig08_v3_MultiCohort_DoRothEA_Decoupler_TF_Regulon_Network")

# ==============================================================================
# FIGURE 09 v3: OFFICIAL STARTRAC (0.311), P=0.0561 / P=0.1601 BOTH > 0.05!
# ==============================================================================
print("Rendering Fig09_v3...")
s1 = pd.read_csv(T_V2 / "S1_Coronary_GSE184073_ACS_vs_SAP_Sensitivity_Audit_v2.csv")
s3 = pd.read_csv(T_V2 / "S3_CD127_and_OXPHOS_Subgroup_Deconfounding_Audit_v2.csv")
s4 = pd.read_csv(T_V2 / "S4_GSE314596_26Sample_Governance_and_Niche_Master_Ledger_v2.csv")
s5_v3 = pd.read_csv(T_V3 / "S5_GSE222318_TCR_SingleLesion_Errata_v3.csv")

fig = plt.figure(figsize=(19.4, 11.8))
gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.40, wspace=0.38)

axA = fig.add_subplot(gs[0, 0])
r_c2 = s3[s3["endpoint"].str.startswith("C2 (Purified")].iloc[0]
r_c2b = s3[s3["endpoint"].str.startswith("C2b (Resident")].iloc[0]
strata_names = ["3-Group KW\n(All n=25/23)", "3-Group KW\n(Unique-22)", "Prior MI OLS Adj\n(All, MI=7)",
                "Prior MI OLS Adj\n(Unique-22, MI=4)", "Within-HF MI OLS\n(All HF, MI=7)",
                "Within-HF MI OLS*\n(Unique-22, MI=4)", "Within-ICM MI\n(MW 8v4)"]
p_c2 = [r_c2["KW_3group_All_p"], r_c2["KW_3group_Unique22_p"], r_c2["OLS_PriorMI_All_Adj_p"],
        r_c2["OLS_PriorMI_Unique22_All_Adj_p"], r_c2["OLS_WithinHF_PriorMI_All_Adj_p"],
        r_c2["OLS_WithinHF_PriorMI_Unique22_Adj_p"], r_c2["MW_PriorMI_WithinICM_Only_p"]]
p_c2b = [r_c2b["KW_3group_All_p"], r_c2b["KW_3group_Unique22_p"], r_c2b["OLS_PriorMI_All_Adj_p"],
         r_c2b["OLS_PriorMI_Unique22_All_Adj_p"], r_c2b["OLS_WithinHF_PriorMI_All_Adj_p"],
         r_c2b["OLS_WithinHF_PriorMI_Unique22_Adj_p"], r_c2b["MW_PriorMI_WithinICM_Only_p"]]
y_a = np.arange(len(strata_names))
axA.barh(y_a + 0.18, -np.log10(np.maximum(p_c2, 1e-6)), height=0.34, color="#2563EB", label="C2 OXPHOS Score")
axA.barh(y_a - 0.18, -np.log10(np.maximum(p_c2b, 1e-6)), height=0.34, color="#DC2626", label="C2b OXPHOS Score")
axA.axvline(-np.log10(0.05), ls="--", color="#0F172A", lw=1.1, label="p = 0.05")
for i in range(len(strata_names)):
    axA.text(-np.log10(max(p_c2[i], 1e-6)) + 0.04, i + 0.18, f"p={p_c2[i]:.3f}", va="center", fontsize=6.6, color="#1E3A8A")
    axA.text(-np.log10(max(p_c2b[i], 1e-6)) + 0.04, i - 0.18, f"p={p_c2b[i]:.3f}", va="center", fontsize=6.6, color="#991B1B")
axA.set_yticks(y_a); axA.set_yticklabels(strata_names, fontsize=7.4); axA.set_xlim(0, 3.20); axA.set_ylim(-0.6, 7.55)
axA.set_xlabel("-log10(p) Across Subgroup & Unique-22 Models")
axA.set_title("A  Audit S3/S4: OXPHOS Transcriptional Score Sensitivity\n(*Unique-22 HF-Only [n=16/15, MI=4]: C2 p=0.056, C2b p=0.160 [Both >0.05])", fontweight="bold", loc="left", fontsize=8.8)
axA.legend(loc="upper center", ncol=3, fontsize=6.6, frameon=True, facecolor="white", framealpha=0.95)

axB = fig.add_subplot(gs[0, 1])
col_hf = {"Donor": "#10B981", "NICM": "#3B82F6", "ICM": "#DC2626"}
sub_cd127 = s4.dropna(subset=["C2b_ADT_IL7R.1", "EF_pct"])
for hfg in ["Donor", "NICM", "ICM"]:
    g = sub_cd127[sub_cd127["HF_group"] == hfg]
    axB.scatter(g["EF_pct"], g["C2b_ADT_IL7R.1"], s=56, c=col_hf[hfg], edgecolors="#0F172A", linewidths=0.7, label=f"{hfg} (n={len(g)})", zorder=4)
hf_only = sub_cd127[sub_cd127["HF_group"].isin(["NICM", "ICM"])]
m_sl, b_sl = np.polyfit(hf_only["EF_pct"], hf_only["C2b_ADT_IL7R.1"], 1)
xs = np.linspace(5, 42, 50)
axB.plot(xs, m_sl * xs + b_sl, ls="--", color="#475569", lw=1.4, label="Within-HF slope (r=+0.06, p=0.80)")
axB.axhline(float(sub_cd127[sub_cd127["HF_group"] == "Donor"]["C2b_ADT_IL7R.1"].median()), ls=":", color="#10B981", lw=1.4)
axB.text(32, 2.74, "Donor median = 2.25 CLR\nHF vs Donor MW p = 0.00090\n(Cross-sectional shift only)",
         fontsize=7.6, color="#065F46", fontweight="bold", bbox=dict(boxstyle="round,pad=0.25", fc="#ECFDF5", ec="#6EE7B7", alpha=0.92))
axB.set_xlabel("Left Ventricular Ejection Fraction (LVEF %)"); axB.set_ylabel("C2b Surface CD127 Protein (IL7R.1 CLR)")
axB.set_title("B  Audit S3: Cross-Sectional Surface CD127 Group Shift\n(Lower in HF vs Donor; Flat Within-HF Slope Avoids Fallacy)", fontweight="bold", loc="left", fontsize=9.3)
axB.legend(loc="lower right", fontsize=7.2)

axC = fig.add_subplot(gs[0, 2])
s2_pick = [
    ("Core6 -> C2 RNA\n(LODO, n+=2,153)", 0.9383, "#1D4ED8", "Zero-Overlap"),
    ("Core6 -> C2b\n(NO CD69/95, n+=704)", 0.8969, "#2563EB", "Zero-Overlap"),
    ("Core6 -> FOXO1\n(Regulon, n+=56*)", 0.7333, "#60A5FA", "Low-Prev*"),
    ("Core6 -> TCF7\n(Regulon, n+=10,281)", 0.4871, "#94A3B8", "Null Transp."),
    ("Y3_TrStem8 -> Carotid\n(Zero-Shot, n+=146)", 0.7600, "#0D9488", "External"),
    ("Y2_Core6 -> Carotid\n(Zero-Shot, n+=146)", 0.7501, "#14B8A6", "External"),
    ("Pan7 RawCLR -> Carotid\n(Zero-Shot, n+=146)", 0.7726, "#059669", "External"),
    ("[Step-2 Gate] +CD69/95\n(Residency, 12.3x)", 0.9298, "#F59E0B", "Bio-Gate"),
]
y_c = np.arange(len(s2_pick))
axC.barh(y_c, [x[1] for x in s2_pick], color=[x[2] for x in s2_pick], alpha=0.88, edgecolor="#1E293B", height=0.64)
axC.axvline(0.5, ls=":", color="#64748B")
for i, (_, v, _, tag) in enumerate(s2_pick):
    axC.text(v + 0.014, i, f"{v:.3f} ({tag})", va="center", fontsize=6.9, fontweight="bold")
axC.set_yticks(y_c); axC.set_yticklabels([x[0] for x in s2_pick], fontsize=7.1); axC.set_xlim(0, 1.38); axC.set_xlabel("AUROC")
axC.set_title("C  Audit S2: Zero-Leakage Models, External Attribution\n& Active-Regulon Positive Counts (*FOXO1 n+=56, TCF7=0.487)", fontweight="bold", loc="left", fontsize=9.2)

axD = fig.add_subplot(gs[1, 0])
g184 = s1[s1["dataset"] == "GSE184073"].set_index("condition_detail").loc[["Plaque_SAP", "Plaque_ACS"]]
metrics_d = [("M1_Luo_TCF7hi_pct", "M1 Harmony\n(Artifact)"), ("M3_RPCA_PureStem_C6_pct", "M3 RPCA_C6\nCluster %"),
             ("RNA_stem_rule_pct", "Cluster-Free\nStem RNA %"), ("RNA_TrStem_CD69_pct", "Cluster-Free\nCD69+ Stem %")]
x_d = np.arange(len(metrics_d))
sap_v = [float(g184.loc["Plaque_SAP", m[0]]) for m in metrics_d]
acs_v = [float(g184.loc["Plaque_ACS", m[0]]) for m in metrics_d]
axD.bar(x_d - 0.18, sap_v, width=0.34, color="#60A5FA", edgecolor="#1E293B", label="SAP Pool (1 lib, df=0)")
axD.bar(x_d + 0.18, acs_v, width=0.34, color="#EF4444", edgecolor="#1E293B", label="ACS Pool (1 lib, df=0)")
for i, (sv_i, av_i) in enumerate(zip(sap_v, acs_v)):
    axD.text(i - 0.18, sv_i + 1.8, f"{sv_i:.1f}%", ha="center", fontsize=7.2)
    axD.text(i + 0.18, av_i + 1.8, f"{av_i:.1f}%", ha="center", fontsize=7.2, fontweight="bold")
axD.set_xticks(x_d); axD.set_xticklabels([m[1] for m in metrics_d], fontsize=7.6); axD.set_ylim(0, 106)
axD.set_ylabel("% of Coronary Plaque CD8+ T Cells")
axD.set_title("D  Audit S1: GSE184073 ACS vs SAP Sensitivity\n(1 Pooled Library/Group, df=0 -> Cannot Infer Population Gain)", fontweight="bold", loc="left", fontsize=9.1)
axD.legend(loc="upper right", fontsize=7.2)

# Panel E (FIXED): Official Zhang 2018 STARTRAC-tran = 0.311 (NOT Bhattacharyya 0.374!)
axE = fig.add_subplot(gs[1, 1])
tier_order_s5 = ["Tier1_Luo_Pure_CD8AB_Paired_737", "Tier3_Strict_CD8_Paired_264", "Tier2_Broad_CD8_Paired_324", "Tier4_Original_CD8_Paired_849"]
tiers_lbl_s5 = ["Tier 1 Fixed\nPure CD8ab\n(n=737)", "Tier 3\nStrict CD8\n(n=264)", "Tier 2\nBroad CD8\n(n=324)", "Tier 4\nAuthor CD8\n(n=849)"]
s5_ord = s5_v3.set_index("lineage_tier").loc[tier_order_s5]
x_e = np.arange(4); vals_e = s5_ord["expanded_S1_to_S3_sharing_pct"].to_numpy(dtype=float)
axE.bar(x_e, vals_e, width=0.52, color=["#059669", "#7C3AED", "#7C3AED", "#7C3AED"], alpha=0.86, edgecolor="#1E293B")
for i, v in enumerate(vals_e):
    c_sh, c_tot = int(s5_ord["shared_S1_and_S3_Cytotoxic_clones"].iloc[i]), int(s5_ord["expanded_S1_StemMemory_clones"].iloc[i])
    st_auth = float(s5_ord["STARTRAC_pIndex_tran_author_formula"].iloc[i])
    axE.text(i, v + 1.8, f"{v:.1f}%\n({c_sh}/{c_tot}; S={st_auth:.3f})", ha="center", fontsize=7.0, fontweight="bold")
axE.text(1.5, 22.0,
         "ERRATA v3 FORMULA CALIBRATION:\n"
         "• Tier 1=737: S1->S3 47/56 (83.9%), TCF7-only 25/29 (86.2%)\n"
         "• Official Zhang 2018 STARTRAC-tran = 0.311 (expa 0.039/0.024/0.081)\n"
         "• Old mislabeled 0.374 = Bhattacharyya overlap (now separated)\n"
         "• True 3-gene zero = 0.28% (2/726); N=1 directionality = TBD",
         ha="center", va="center", fontsize=6.75, color="#064E3B",
         bbox=dict(boxstyle="round,pad=0.33", fc="#ECFDF5", ec="#10B981", alpha=0.96))
axE.set_xticks(x_e); axE.set_xticklabels(tiers_lbl_s5, fontsize=7.6); axE.set_ylim(0, 110)
axE.set_ylabel("% Expanded S1 Clones Shared with S3")
axE.set_title("E  Audit S5 (v3): Tier 1=737 & Official STARTRAC-tran (S)\n(Zhang 2018 Weighted Entropy = 0.311; Bhattacharyya = 0.374)", fontweight="bold", loc="left", fontsize=9.0)

axF = fig.add_subplot(gs[1, 2]); axF.axis("off"); axF.set_xlim(0, 1); axF.set_ylim(0, 1)
axF.add_patch(FancyBboxPatch((0.03, 0.03), 0.94, 0.94, boxstyle="round,pad=0.02", fc="#F8FAFC", ec="#1E3A8A", lw=1.4))
lines_f = [
    ("ERRATA v3 FINAL AUDIT & SCOPE SEAL", 8.6, "#1E3A8A", "bold"),
    ("1. TCR: Tier 1=737 (47/56, 25/29); Official STARTRAC=0.311", 6.9, "#065F46", "bold"),
    ("   Bhattacharyya=0.374 separated; expa=0.039/0.024/0.081", 6.8, "#0F172A", "normal"),
    ("2. Tissue/TF: 150,339 closed (28 groups, 26/26); R1 ULM", 6.9, "#065F46", "bold"),
    ("   266/266 (0 NaN), AUCell 241/266 (25 repressors NA)", 6.8, "#0F172A", "normal"),
    ("3. Niche: 38,955/40,632 global-export intersection; LTa1b2->LTBR", 6.9, "#065F46", "bold"),
    ("   Wirka GSE131778=1 orig.ident global-perm only", 6.8, "#0F172A", "normal"),
    ("4. Clinical: Unique-22 HF-only MI=4 -> C2 p=0.056, C2b p=0.160", 6.9, "#7C2D12", "bold"),
    ("   (both >0.05); sample19/26/37/47 crosswalk check by PI", 6.8, "#0F172A", "normal"),
    ("5. Boundary: 5 cell scopes non-interchangeable; UMAP tightness TBD", 6.8, "#64748B", "italic"),
]
yp = 0.90
for txt_s, fs, col_t, fw in lines_f:
    axF.text(0.05, yp, txt_s, fontsize=fs, color=col_t, fontweight="bold" if fw == "bold" else "normal",
             fontstyle="italic" if fw == "italic" else "normal", va="center")
    yp -= 0.088

fig.suptitle("Figure 9 (Errata v3) | Independent-Audit Targeted Remediation & Scope Defense Summary (S1-S5)",
             fontsize=12.4, fontweight="bold", y=0.995)
save_pair(fig, "Fig09_v3_Five_Reviewer_Defense_Statistical_Sensitivity_Audits")
print("ALL_7_V3_FIGURES_RENDERED")
