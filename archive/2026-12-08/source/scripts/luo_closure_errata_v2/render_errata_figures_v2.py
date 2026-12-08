"""Render All 5 Errata-Corrected Publication-Grade 300-DPI PNG + SVG Figures
into results/figures/LUO_CLOSURE_ERRATA_v2/:
  - Fig04_v2_SingleCell_TCR_Clonal_Sharing_737_and_Paired_Plaque_Niche
  - Fig06_v2_PanVascular_Verified_Findings_Master_Synthesis
  - Fig07_v2_WholeCoronary_150339_Ecosystem_and_AdaptedCellChat_Niche
  - Fig08_v2_MultiCohort_DoRothEA_Decoupler_TF_Regulon_Network
  - Fig09_v2_Five_Reviewer_Defense_Statistical_Sensitivity_Audits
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

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Microsoft YaHei", "SimHei", "Arial", "DejaVu Sans"],
    "axes.unicode_minus": False,
    "axes.edgecolor": "#334155",
    "axes.linewidth": 0.9,
    "xtick.labelsize": 8.3,
    "ytick.labelsize": 8.3,
    "axes.labelsize": 9.3,
    "axes.titlesize": 10.3,
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
})

R = ROOT / "results/LUO_CLOSURE_ERRATA_v2/run01"
T = ROOT / "results/tables/LUO_CLOSURE_ERRATA_v2"
T_V1_NICHE = ROOT / "results/tables/LUO_NICHE_REGULON_CLOSURE_v1"
T_V1_DISC = ROOT / "results/tables/LUO_DISCOVERY_REFINEMENT_v1"
F = ROOT / "results/figures/LUO_CLOSURE_ERRATA_v2"
F.mkdir(parents=True, exist_ok=True)

def save_pair(fig, stem: str):
    fig.savefig(F / f"{stem}.png", dpi=300, bbox_inches="tight", pad_inches=0.14)
    fig.savefig(F / f"{stem}.svg", bbox_inches="tight", pad_inches=0.14)
    plt.close(fig)
    print(f"Saved {stem}.png & .svg")

def style_ax(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

# Load shared v2 metadata
r_done = json.loads((R / "remote/r_compute_done.json").read_text(encoding="utf-8"))
tcr_done = json.loads((R / "local_tcr_errata_v2_done.json").read_text(encoding="utf-8"))

# ==============================================================================
# FIGURE 04 v2: FIXED GSE222318 TIER 1 (737 CELLS) TCR CLONAL SHARING & GSE159677
# ==============================================================================
print("Rendering Fig04_v2...")
tcr_cells = pd.read_csv(R / "L2_GSE222318_cells_annotated_with_TCR_v2.csv.gz", low_memory=False)
startrac_df = pd.read_csv(T / "L2_GSE222318_STARTRAC_expansion_and_transition_v2.csv")
clones_cdr3 = pd.read_csv(T / "L2_GSE222318_expanded_and_bridging_TCR_clones_CDR3_v2.csv")
s5_v2 = pd.read_csv(T / "S5_GSE222318_TCR_SingleLesion_Errata_v2.csv")
ac_pa_df = pd.read_csv(T_V1_DISC / "L3_GSE159677_paired_AC_plaque_core_vs_PA_adjacent_niche.csv")

fig = plt.figure(figsize=(19.8, 11.6))
gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.38, wspace=0.35)

# Panel A: GSE222318 Fixed Tier 1 (737) UMAP Highlighting Shared Clones
ax = fig.add_subplot(gs[0, 0])
style_ax(ax)
tcr_p = tcr_cells[tcr_cells["Luo_Pure_CD8AB_v2"].astype(bool) & tcr_cells["paired"].astype(bool) & tcr_cells["umap_1"].notna()].copy()
bridging_ids = set(clones_cdr3[(clones_cdr3["tier"] == "Tier1_Luo_Pure_CD8AB_737") & (clones_cdr3["bridges_S1_to_S3"])]["clone_id"])
m_bridge = tcr_p["clone_id"].isin(bridging_ids)
ax.scatter(tcr_p.loc[~m_bridge, "umap_1"], tcr_p.loc[~m_bridge, "umap_2"], s=11, c="#CBD5E1", alpha=0.55,
           label=f"其余 Tier 1 纯 CD8αβ+ (n={int((~m_bridge).sum())})")
st_tcr_cols = {
    "S1_TCF7_IL7R_StemMemory": ("#D62828", "跨态共享克隆内: S1 TCF7+/IL7R+"),
    "S2_Transitional_Activated": ("#F4A261", "跨态共享克隆内: S2 过渡活化态"),
    "S3_GZMB_PRF1_Cytotoxic": ("#1D3557", "跨态共享克隆内: S3 GZMB+/PRF1+"),
}
for st_k, (col_c, lbl) in st_tcr_cols.items():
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
ax.set_xlabel("人主动脉病变纯 CD8αβ+ UMAP_1 (修正 Tier 1, n=737)", fontsize=9.0)
ax.set_ylabel("UMAP_2", fontsize=9.0)
ax.set_title("A. 修正 Tier 1 (737细胞): 同一 TCRαβ 克隆横跨 S1 与 S3", fontsize=10.2, fontweight="bold", loc="left")
ax.legend(loc="lower left", fontsize=6.9, frameon=True, facecolor="white", framealpha=0.93)

# Panel B: 4-Tier Clonal Sharing & STARTRAC (Fixed Tier 1 = 737!)
ax = fig.add_subplot(gs[0, 1])
style_ax(ax)
st_s13 = startrac_df[startrac_df["pair"] == "S1_TCF7_IL7R_StemMemory <-> S3_GZMB_PRF1_Cytotoxic"].copy()
tier_order = [
    "Tier1_Luo_Pure_CD8AB_Paired_737", "Tier3_Strict_CD8_Paired_264",
    "Tier2_Broad_CD8_Paired_324", "Tier4_Original_CD8_Paired_849"
]
tier_lbls = [
    "Tier1 修正★\n罗纯净 (n=737)",
    "Tier3\nStrict (n=264)",
    "Tier2\nBroad (n=324)",
    "Tier4\n原始全集 (n=849)"
]
st_s13 = st_s13.set_index("lineage_tier").loc[tier_order]
xt = np.arange(4)
b_sh = ax.bar(xt - 0.19, st_s13["expanded_S1_to_S3_sharing_pct"], width=0.35, color="#D62828", alpha=0.90,
              label="扩增 S1 与 S3 共享率 (%)")
b_tr = ax.bar(xt + 0.19, st_s13["STARTRAC_pIndex_tran"] * 100.0, width=0.35, color="#264653", alpha=0.86,
              label="STARTRAC-tran 指数 (×100)")
for r1, (_, rw) in zip(b_sh, st_s13.iterrows()):
    h = r1.get_height()
    ax.text(r1.get_x() + r1.get_width()/2, h + 1.5,
            f"{h:.1f}%\n({int(rw['expanded_S1_clones_shared_with_S3'])}/{int(rw['expanded_S1_clones'])})",
            ha="center", fontsize=7.2, fontweight="bold", color="#9B2226")
for r2 in b_tr:
    h = r2.get_height()
    ax.text(r2.get_x() + r2.get_width()/2, h + 1.5, f"{h/100:.3f}",
            ha="center", fontsize=7.2, fontweight="bold", color="#264653")
ax.set_xticks(xt)
ax.set_xticklabels(tier_lbls, fontsize=7.8)
ax.set_ylim(0, 114)
ax.set_ylabel("扩增克隆跨态共享比例 (%) / STARTRAC×100", fontsize=8.9)
ax.set_title("B. 四套纯度口径一致: 82.6%–88.2% 扩增 S1 与 S3 共享", fontsize=10.2, fontweight="bold", loc="left")
ax.legend(loc="upper left", fontsize=7.3, frameon=True, facecolor="white")

# Panel C: Top 10 Bridging TCR Clones INSIDE Fixed Tier 1 (737)
ax = fig.add_subplot(gs[0, 2])
style_ax(ax)
top_cl = clones_cdr3[(clones_cdr3["tier"] == "Tier1_Luo_Pure_CD8AB_737") & (clones_cdr3["bridges_S1_to_S3"])].head(10).iloc[::-1]
yc = np.arange(len(top_cl))
s1_v = top_cl["S1_TCF7_IL7R_StemMemory_cells"].to_numpy()
s2_v = top_cl["S2_Transitional_Activated_cells"].to_numpy()
s3_v = top_cl["S3_GZMB_PRF1_Cytotoxic_cells"].to_numpy()
ax.barh(yc, s1_v, color="#D62828", height=0.65, label="S1: TCF7+/IL7R+ 干性记忆")
ax.barh(yc, s2_v, left=s1_v, color="#F4A261", height=0.65, label="S2: 过渡活化")
ax.barh(yc, s3_v, left=s1_v + s2_v, color="#1D3557", height=0.65, label="S3: GZMB+/PRF1+ 杀伤")
short_cdr3 = []
for _, r in top_cl.iterrows():
    trb = [p.replace("TRB:", "") for p in str(r["cdr3_aa"]).split(";") if p.startswith("TRB:")]
    trb_s = trb[0] if trb else str(r["native_clonotype"])
    c_id = str(r["native_clonotype"]).replace("clonotype", "C")
    star = "★" if bool(r["bridges_strict_TCF7_noncyto_to_S3"]) else ""
    short_cdr3.append(f"{c_id}{star}: {trb_s}")
ax.set_yticks(yc)
ax.set_yticklabels(short_cdr3, fontsize=7.3)
for i, tot in enumerate(s1_v + s2_v + s3_v):
    ax.text(tot + 0.5, i, f"n={int(tot)}", va="center", fontsize=7.4, fontweight="bold")
ax.set_xlim(0, 39)
ax.set_xlabel("修正 Tier 1 (737) 内同一配对 TRA+TRB 克隆单细胞数", fontsize=8.8)
ax.set_title("C. Tier 1 纯 CD8αβ+ 前 10 跨态克隆 (★含严格 TCF7+非杀伤)", fontsize=10.0, fontweight="bold", loc="left")
ax.legend(loc="lower right", fontsize=7.2, frameon=True, facecolor="white")

# Panel D: GSE159677 Paired Carotid Plaque Core (AC) vs Adjacent (PA)
ax = fig.add_subplot(gs[1, 0])
style_ax(ax)
for _, r in ac_pa_df.iterrows():
    ax.plot([0, 1], [r["PA_CD8_TEM_pct"], r["AC_CD8_TEM_pct"]], marker="o", ms=7, lw=2.0, color="#D62828")
    dy_pa = 2.0 if r["patient"] == "Patient_1" else (-2.0 if r["patient"] == "Patient_3" else 0.0)
    ax.text(-0.06, r["PA_CD8_TEM_pct"] + dy_pa, f"{r['patient']}: {r['PA_CD8_TEM_pct']:.1f}%", ha="right", va="center", fontsize=7.9)
    ax.text(1.06, r["AC_CD8_TEM_pct"], f"{r['AC_CD8_TEM_pct']:.1f}%", ha="left", va="center", fontsize=7.9, fontweight="bold", color="#9B2226")
ax.set_xlim(-0.54, 1.44)
ax.set_ylim(10, 106)
ax.set_xticks([0, 1])
ax.set_xticklabels(["PA 近端邻近动脉壁\n(效应杀伤 TEFF 占优)", "AC 粥样斑块核心\n(记忆样 TEM 富集)"], fontsize=8.4, fontweight="bold")
ax.set_ylabel("CD8_TEM 记忆样细胞占总 CD8 比例 (%)", fontsize=9.0)
ax.set_title("D. 配对颈动脉空间生态位 (GSE159677, 3/3 例同向富集)", fontsize=10.2, fontweight="bold", loc="left")
ax.text(0.45, 98.5, "3/3 配对患者 100% 同向: AC 斑块核心富集记忆态", ha="center", fontsize=7.7, fontweight="bold",
        color="#9B2226", bbox=dict(boxstyle="round,pad=0.2", fc="#FFF5F5", ec="#D62828"))

# Panel E: GSE159677 Paired TCF7+ Detection
ax = fig.add_subplot(gs[1, 1])
style_ax(ax)
xp = np.arange(3)
ax.bar(xp - 0.18, ac_pa_df["PA_TCF7_pct"], width=0.34, color="#457B9D", label="PA 近端邻近血管 TCF7+ (%)")
ax.bar(xp + 0.18, ac_pa_df["AC_TCF7_pct"], width=0.34, color="#D62828", label="AC 粥样斑块核心 TCF7+ (%)")
for i, (_, r) in enumerate(ac_pa_df.iterrows()):
    ax.text(i - 0.18, r["PA_TCF7_pct"] + 0.4, f"{r['PA_TCF7_pct']:.1f}%", ha="center", fontsize=7.7)
    ax.text(i + 0.18, r["AC_TCF7_pct"] + 0.4, f"{r['AC_TCF7_pct']:.1f}%", ha="center", fontsize=7.7, fontweight="bold", color="#9B2226")
ax.set_xticks(xp)
ax.set_xticklabels(["Patient_1\n(PA 122 / AC 1,312)", "Patient_2\n(PA 882 / AC 2,904)", "Patient_3\n(PA 188 / AC 1,042)"], fontsize=7.9)
ax.set_ylim(0, 19.8)
ax.set_ylabel("原始计数 TCF7+ CD8 检出率 (%)", fontsize=9.0)
ax.set_title("E. 配对斑块核心 TCF7+ 检出率 3/3 一致高于邻近血管", fontsize=10.0, fontweight="bold", loc="left")
ax.legend(loc="upper left", fontsize=7.7, frameon=True, facecolor="white")

# Panel F: Errata v2 Corrected Evidence & Strict Scientific Boundary Box
ax = fig.add_subplot(gs[1, 2])
ax.axis("off")
ax.set_xlim(0, 1)
ax.set_ylim(0, 1)
ax.set_title("F. 勘误后证据强度与严格科学边界 (v2 闭环版)", fontsize=10.2, fontweight="bold", loc="left")
boxes = [
    (0.02, 0.69, 0.96, 0.25, "#FFF5F5", "#D62828",
     "① 斑块原位富集与探索性提示 (GSE159677 / GSE131778)\n• 配对颈动脉 3/3 例证实斑块核心(AC)富集记忆态与 TCF7+ CD8\n• GSE184073 ACS vs SAP 为单混池(df=0)设计，仅作探索性观测"),
    (0.02, 0.36, 0.96, 0.27, "#F0FDF4", "#2A9D8F",
     "② 修正 Tier 1 (n=737) 单病变 TCR 跨态共享 (GSE222318, N=1)\n• 修复 T_marker_detected(0-3)解析: 扩增 S1 与 S3 共享 47/56 (83.9%)\n• 严格 TCF7+ 非杀伤克隆 25/29 (86.2%) 与 S3 共享; STARTRAC=0.375\n• 真实三基因全零率仅 0.28% (2/726)，已撤回误算 64.1% 脱靶与 <1e-20"),
    (0.02, 0.04, 0.96, 0.26, "#EFF6FF", "#1D3557",
     "③ 严格边界声明 (禁止过度外推)\n• 单病变 (N=1) 横断面 TCR 共享支持“同源克隆跨状态共存”，但单靠横断面\n  不能证明单向 S1→S3 分化；泛混置换 obs=47 vs exp=53.75 (p_ge=0.967)\n• 体内分化方向与多病变重复率列为【待验证】"),
]
for bx0, by0, bw, bh, fc, ec, txt in boxes:
    ax.add_patch(mpatches.FancyBboxPatch((bx0, by0), bw, bh, boxstyle="round,pad=0.015", fc=fc, ec=ec, lw=1.5))
    ax.text(bx0 + 0.022, by0 + bh/2, txt, va="center", ha="left", fontsize=7.1, color="#111111", linespacing=1.42)

fig.suptitle("图4 (v2勘误版) | 单细胞配对 TCRαβ 克隆跨状态共享 (修正 Tier 1 = 737 细胞) 与配对斑块核心空间富集\nGSE222318 人主动脉单病变 (N=1, 修复 T_marker_detected 0–3 计数门控) | GSE159677 配对颈动脉 AC vs PA (n=3对, 6,450 CD8)",
             fontsize=12.0, fontweight="bold", y=0.995)
save_pair(fig, "Fig04_v2_SingleCell_TCR_Clonal_Sharing_737_and_Paired_Plaque_Niche")

# ==============================================================================
# FIGURE 06 v2: AUDITED PAN-VASCULAR VERIFIED FINDINGS & BOUNDARIES SYNTHESIS
# ==============================================================================
print("Rendering Fig06_v2...")
fig = plt.figure(figsize=(18.8, 10.6))
ax = fig.add_axes([0.02, 0.03, 0.96, 0.89])
ax.axis("off")
ax.set_xlim(0, 100)
ax.set_ylim(0, 62)

cards = [
    (2, 34, 30, 25, "#FFF5F5", "#D62828",
     "【已验证一】精准双模态重定义与 150,339 完整生态闭环",
     "• GSE314596 26例冠脉全组织 150,339/150,339 完整闭环 (28 亚群,\n  含修复后的 CD8_ISG 188细胞，26/26 样本分母零缺口)。\n• 蛋白质控纯化 CD8αβ+ (15,973) 中 C2 (2,153) 细分为:\n  - C2a 静息 Naive 样 (1,449, 9.1%): CD45RAhi CD69lo CD95lo\n  - C2b 驻留干细胞样 (704, 4.4%, 26/26例): CD69hi CD95hi TCF7+\n• 正交验证: 未参与分组的 CD45RO 在 20/21 例可比样本中 C2b 更高。\n• 颈动脉斑块 (GSE253902): CD45RA≈0，几乎全为 CD95+ 记忆表型。"),
    (35, 34, 30, 25, "#F0FDF4", "#2A9D8F",
     "【已验证二】活细胞表面替代分选模型 (严格区分零泄漏与门控)",
     "• 279 抗体无偏筛选 + 26 折留一供者验证 (LODO, 零特征泄漏):\n  - Core6 (CD127+CD26+CD49f+CD62L-CCR5-PD1) → C2 AUC=0.938\n  - Core6 (不含 CD69/CD95) → C2b AUC=0.897\n  - 第2步驻留门控 (+CD69/+CD95): C2b 纯度 4.4%→54.1% (12.3×)\n• 跨血管零重训迁移至颈动脉斑块 (GSE253902, 6例 n=1,326):\n  - Y3训练 TrStem8=0.760 | C2b训练 Core6=0.750 | 7标无参公式=0.773\n• 【待验证】流式活细胞实际分选纯度与体外扩增功能需湿实验确认。"),
    (68, 34, 30, 25, "#EFF6FF", "#1D3557",
     "【已验证三】纯冠脉斑块 3,029 细胞 RPCA 基准与多队列存在性",
     "• Seurat v5 RPCA 整合 4 大纯冠脉壁/斑块队列 (n=3,029 纯CD8αβ+):\n  - 跨队列混合熵由 Harmony 0.073 提升 7.0 倍至 0.510\n  - 四队列共聚纯净干细胞样簇 RPCA_C6 (n=197: TCF7 35.5%,\n    LEF1 33.0%, IL7R 88.3%, GZMB 仅 5.1%)\n• 独立病变冠脉斑块 (Wirka GSE131778) 稳定检出 (26.0%)。\n• 【边界说明】GSE184073 ACS vs SAP 为各 1 混池文库 (df=0)，\n  集群差异(14.7% vs 3.2%)与规则一致(10.6% vs 10.1%)仅作探索线索。"),
    (2, 4, 46, 26, "#FFFBEB", "#D97706",
     "【已验证四】修正 TCR 克隆跨态共享 (n=737) 与候选微环境/调控网络",
     "• GSE222318 单病变 (N=1) 修正 Tier 1=737 配对细胞 (修复 T_marker_detected 0-3):\n  - 扩增 S1 与 S3 克隆共享 47/56 (83.9%); 严格 TCF7+ 非杀伤 25/29 (86.2%); STARTRAC=0.375\n  - 真实三基因全零率仅 0.28% (2/726)，已撤回 v1 误算 64.1% 与 <1e-20\n• GSE159677 配对颈动脉 (3/3 例): 斑块核心 AC 较邻近血管 PA 一致富集记忆态与 TCF7+\n• 候选配受体网络 (适配 CellChatDB 引擎, 26,225 采样细胞, 1,000 次全局+供体分层置换,\n  Phipson-Smyth 最小 P=0.000999 + BH-FDR): 识别 Lymphatic IL7/CCL21/LAMA4->C2b 及\n  C2b XCL1/FLT3L->cDC1 候选通讯轴；DoRothEA+decoupler 识别 FOXO1/LEF1/RUNX3 等候选调控子\n• 【待验证】单病变 TCR 方向性、配受体物理互作及空间邻近需多例队列与空间/功能实验验证。"),
    (52, 4, 46, 26, "#FAF5FF", "#7E22CE",
     "【临床线索与待核实边界】OXPHOS 转录评分、表面 CD127 与临床桥接治理",
     "• 比例检验阴性: Donor / NICM / ICM 三组间 C2 与 C2b 比例未见明确差异 (保持诚实阴性结果)。\n• 细胞状态线索 (GSE314596 26例冠脉, 校正 Age+Sex+log10UMI+MT%):\n  - 既往心梗史样本 C2 OXPHOS_Core 转录评分较低: 全集 n=25 (MI=7) OLS P=0.0038,\n    心衰内 n=20 (MI=7) OLS P=0.0135；严格限缩 Unique-22 心衰内 (n=16, MI=4) 减弱为\n    边际 C2 P=0.0561 / C2b P=0.1601 (因 4 例非唯一桥接样本均在 ICM 且含 3 例 MI=1)。\n  - 表面 CD127 蛋白呈横断面组间差异 (HF vs Donor MW P=0.00090, 心衰内 LVEF 斜率平坦 r=+0.06)。\n  - 合并糖尿病 (DM) 关联 Th1/Th17 促炎转录程序。\n• 【下一步优先事项】联系作者核实 4 例 ICM 临床对应表，再结合外部队列检验 OXPHOS 代谢线索。"),
]

for x0, y0, w, h, fc, ec, title_s, body_s in cards:
    ax.add_patch(mpatches.FancyBboxPatch((x0, y0), w, h, boxstyle="round,pad=0.6", fc=fc, ec=ec, lw=1.9))
    ax.text(x0 + 1.1, y0 + h - 1.9, title_s, fontsize=9.8, fontweight="bold", color=ec, va="top", ha="left")
    ax.plot([x0 + 1.0, x0 + w - 1.0], [y0 + h - 3.7, y0 + h - 3.7], color=ec, lw=0.8, alpha=0.5)
    ax.text(x0 + 1.1, y0 + h - 4.6, body_s, fontsize=7.95, color="#1E293B", va="top", ha="left", linespacing=1.48)

ax.annotate("", xy=(34.8, 46.5), xytext=(32.2, 46.5), arrowprops=dict(arrowstyle="->", lw=2.0, color="#475569"))
ax.annotate("", xy=(67.8, 46.5), xytext=(65.2, 46.5), arrowprops=dict(arrowstyle="->", lw=2.0, color="#475569"))
ax.annotate("", xy=(51.5, 17.0), xytext=(48.5, 17.0), arrowprops=dict(arrowstyle="<->", lw=2.0, color="#475569"))

fig.suptitle("图6 (v2勘误版) | 全项目经独立核验的核心发现与严格证据边界总览 (区分【已验证】与【待验证/探索线索】)\nGSE314596 (150,339 完整闭环) + 纯冠脉 4 队列 (3,029) + 颈动脉 CITE-seq (GSE253902) + 主动脉 TCR (修正 Tier 1=737) + 配对斑块 (GSE159677)",
             fontsize=11.8, fontweight="bold", y=0.985)
save_pair(fig, "Fig06_v2_PanVascular_Verified_Findings_Master_Synthesis")

# Switch back to crisp English/Helvetica for Fig07-Fig09 publication panels
plt.rcParams.update({"font.sans-serif": ["Arial", "DejaVu Sans", "Liberation Sans"]})

# ==============================================================================
# FIGURE 07 v2: 150,339 CLOSED ECOSYSTEM (28 COMPARTMENTS) & 1000-PERM NICHE
# ==============================================================================
print("Rendering Fig07_v2...")
umap_eco = pd.read_csv(T / "N1_whole_coronary_umap_plot_coords_v2.csv.gz")
eco_sum = pd.read_csv(T / "N1_whole_coronary_150339_celltype_summary_v2.csv")
eco26 = pd.read_csv(T / "N1_coronary_26sample_ecosystem_proportions_v2.csv")
cc_cd8 = pd.read_csv(T / "N2_GSE314596_AdaptedCellChat_CD8_states_focused_LR_v2.csv")
cc_wirka = pd.read_csv(T / "N3_GSE131778_WirkaPlaque_CD8_Stem_focused_LR_v2.csv")
pb_niche = pd.read_csv(T_V1_NICHE / "N2_GSE314596_donor26_niche_pseudobulk.csv.gz")

fig = plt.figure(figsize=(21.5, 12.2))
gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.38, wspace=0.62, width_ratios=[1.08, 1.0, 1.04])

# Panel A: Whole-Coronary 150,339/150,339 WNN UMAP (including CD8_ISG = 188!)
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
    if len(sub) == 0:
        continue
    axA.scatter(
        sub["wnnUMAP_1"], sub["wnnUMAP_2"],
        s=sz, c=col, alpha=0.88 if z >= 4 else 0.45,
        edgecolors="black" if z >= 5 else "none", linewidths=0.25 if z >= 5 else 0.0,
        label=lbl, zorder=z, rasterized=True
    )
axA.set_title("A  Closed 150,339/150,339 Whole-Coronary WNN Atlas\n(28 Compartments incl. CD8_ISG=188; 26/26 Exact Closure)", fontweight="bold", loc="left")
axA.set_xlabel("WNN UMAP 1 (RNA + 279 CITE-seq ADTs)")
axA.set_ylabel("WNN UMAP 2")
axA.legend(loc="lower left", fontsize=6.5, frameon=True, facecolor="white", framealpha=0.92, markerscale=1.3, ncol=1)

# Panel B: 26-Artery Ecosystem Composition (150,339 Closed!)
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
x_pos = np.arange(len(hf_order))
bottoms = np.zeros(len(hf_order))
for lbl_c, cols_c, col_hex in comp_groups:
    present_cols = [c for c in cols_c if c in eco26.columns]
    vals = np.array([float(eco26[eco26["HF_group"] == hfg][present_cols].sum(axis=1).mean()) for hfg in hf_order])
    axB.bar(x_pos, vals, bottom=bottoms, width=0.56, color=col_hex, edgecolor="white", linewidth=0.6, label=lbl_c)
    bottoms += vals
axB.set_xticks(x_pos)
axB.set_xticklabels(["Non-Failing\nDonor (n=5)", "NICM Coronary\n(n=9)", "ICM Coronary\n(n=12)"])
axB.set_ylabel("Mean % of Total Coronary Cells (Exact 150,339)")
axB.set_ylim(0, 118)
axB.set_title("B  26-Artery Ecosystem Composition (100.0% Closed)\n(All 26 Samples Sum Exactly to Author 150,339 Denominator)", fontweight="bold", loc="left")
axB.legend(loc="upper center", bbox_to_anchor=(0.5, 0.995), fontsize=6.5, frameon=True, ncol=3)

# Panel C: Incoming Candidate Stromal Signaling Axes (Adapted CellChatDB, nboot=1,000 + donor-strat!)
axC = fig.add_subplot(gs[0, 2])
cd8_cols = ["CD8_C2a_Naive", "CD8_C2b_TrStem", "CD8_GZMK_Trans", "CD8_PRF1_GZMB_Cyto", "CD8_ISG"]
cd8_short = ["C2a\nNaive", "C2b\nTr-Stem", "GZMK+\nTrans", "PRF1+\nCyto", "ISG+\nCD8"]
in_cd8 = cc_cd8[cc_cd8["target"].isin(cd8_cols)].copy()
in_cd8["pair_lbl"] = in_cd8["source"].str.replace("_XCR1_CLEC9A", "") + ": " + in_cd8["interaction_name_2"].fillna(in_cd8["interaction_name"])
curated_in = [
    ("Lymphatic: IL7 - (IL7R+IL2RG)", "Lymph: IL7 -> IL7R+IL2RG"),
    ("Lymphatic: CCL21 - CCR7", "Lymph: CCL21 -> CCR7"),
    ("Fibroblast1: CXCL12 - CXCR4", "Fibro1: CXCL12 -> CXCR4"),
    ("ModSMC: CXCL12 - CXCR4", "ModSMC: CXCL12 -> CXCR4"),
    ("Endothelium: CXCL12 - CXCR4", "Endo: CXCL12 -> CXCR4"),
    ("Fibroblast1: LAMA2 - (ITGA6+ITGB1)", "Fibro1: LAMA2 -> CD49f/B1"),
    ("Lymphatic: LAMA4 - (ITGA6+ITGB1)", "Lymph: LAMA4 -> CD49f/B1"),
    ("Fibroblast1: LAMC1 - (ITGA6+ITGB1)", "Fibro1: LAMC1 -> CD49f/B1"),
    ("Endothelium: LAMB2 - (ITGA6+ITGB1)", "Endo: LAMB2 -> CD49f/B1"),
    ("ModSMC: FN1 - CD44", "ModSMC: FN1 -> CD44"),
]
top_in = [(raw_p, disp_p) for raw_p, disp_p in curated_in if raw_p in set(in_cd8["pair_lbl"])]
mat_in = np.zeros((len(top_in), len(cd8_cols)))
ylabels_c = []
for i, (pl, disp_p) in enumerate(top_in):
    c2b_hit = in_cd8[(in_cd8["pair_lbl"] == pl) & (in_cd8["target"] == "CD8_C2b_TrStem")]
    art_tag = ""
    if len(c2b_hit) > 0:
        rh = c2b_hit.iloc[0]
        ds_ok = "*" if float(rh["fdr_donor_strat"]) <= 0.05 else ""
        art_tag = f" [{int(rh['n_donors_both_expressed'])}/{int(rh['n_donors_both_present'])}{ds_ok}]"
    ylabels_c.append(disp_p + art_tag)
    for j, ct in enumerate(cd8_cols):
        m = in_cd8[(in_cd8["pair_lbl"] == pl) & (in_cd8["target"] == ct)]
        if len(m) > 0:
            mat_in[i, j] = float(m["prob"].max())
mat_in_rel = mat_in / np.maximum(mat_in.max(axis=1, keepdims=True), 1e-9)
imC = axC.imshow(mat_in_rel, aspect="auto", cmap="YlOrRd", vmin=0, vmax=1.0)
axC.set_xticks(range(len(cd8_short)))
axC.set_xticklabels(cd8_short, fontweight="bold", fontsize=7.8)
axC.set_yticks(range(len(ylabels_c)))
axC.set_yticklabels(ylabels_c, fontsize=7.4)
axC.set_title(f"C  Candidate Incoming Niche Axes -> CD8 (Adapted CellChatDB)\n(n={r_done['g314_cellchat_cells_used_sketched']:,} sketched; 1,000 global+donor perms; [n/26 art, *FDR_strat<=0.05])",
              fontweight="bold", loc="left", fontsize=9.2)
cbC = plt.colorbar(imC, ax=axC, fraction=0.045, pad=0.03)
cbC.set_label("Rel. Candidate Prob.", fontsize=8)

# Panel D: Outgoing Candidate Signaling Axes FROM CD8 Substates
axD = fig.add_subplot(gs[1, 0])
out_cd8 = cc_cd8[cc_cd8["source"].isin(cd8_cols)].copy()
out_cd8["out_lbl"] = out_cd8["interaction_name_2"].fillna(out_cd8["interaction_name"]) + " -> " + out_cd8["target"].str.replace("_XCR1_CLEC9A", "").str.replace("Macro_", "Mac_")
curated_out = [
    "FLT3L - FLT3 -> cDC1",
    "CD40LG - CD40 -> cDC1",
    "LTA - (LTB+LTBR) -> cDC1",
    "XCL1 - XCR1 -> cDC1",
    "XCL2 - XCR1 -> cDC1",
    "IFNG - (IFNGR1+IFNGR2) -> cDC1",
    "IFNG - (IFNGR1+IFNGR2) -> Mac_Foamy_TREM2",
    "IFNG - (IFNGR1+IFNGR2) -> Mac_Inflam_IL1B",
    "IFNG - (IFNGR1+IFNGR2) -> ModSMC",
    "CCL5 - CCR1 -> Mac_Foamy_TREM2",
    "CCL5 - CCR5 -> Mac_Inflam_IL1B",
]
sel_out = [p for p in curated_out if p in set(out_cd8["out_lbl"])]
mat_out = np.zeros((len(sel_out), len(cd8_cols)))
ylabels_d = []
for i, ol in enumerate(sel_out):
    sub_ol = out_cd8[out_cd8["out_lbl"] == ol]
    pref_src = "CD8_C2b_TrStem" if ol.endswith("-> cDC1") and not ol.startswith("IFNG") else "CD8_PRF1_GZMB_Cyto"
    pref_rows = sub_ol[sub_ol["source"] == pref_src]
    best_r = pref_rows.iloc[0] if len(pref_rows) > 0 else sub_ol.sort_values("prob", ascending=False).iloc[0]
    ds_ok = "*" if float(best_r["fdr_donor_strat"]) <= 0.05 else ""
    ylabels_d.append(f"{ol} [{int(best_r['n_donors_both_expressed'])}/{int(best_r['n_donors_both_present'])}{ds_ok}]")
    for j, cs in enumerate(cd8_cols):
        m = sub_ol[sub_ol["source"] == cs]
        if len(m) > 0:
            mat_out[i, j] = float(m["prob"].max())
mat_out_rel = mat_out / np.maximum(mat_out.max(axis=1, keepdims=True), 1e-9)
imD = axD.imshow(mat_out_rel, aspect="auto", cmap="PuBuGn", vmin=0, vmax=1.0)
axD.set_xticks(range(len(cd8_short)))
axD.set_xticklabels(cd8_short, fontweight="bold", fontsize=7.8)
axD.set_yticks(range(len(ylabels_d)))
axD.set_yticklabels(ylabels_d, fontsize=7.2)
axD.set_title("D  Candidate Outgoing Divergence: C2b->cDC1 Axes\n(FLT3L/CD40LG/XCL1) vs Effector IFNG/CCL5 (P_min=0.000999)",
              fontweight="bold", loc="left", fontsize=9.4)
cbD = plt.colorbar(imD, ax=axD, fraction=0.045, pad=0.03)
cbD.set_label("Rel. Candidate Prob.", fontsize=8)

# Panel E: Wirka GSE131778 Plaque Replication (1,000-perm Phipson-Smyth + BH-FDR!)
axE = fig.add_subplot(gs[1, 1])
w_sub = cc_wirka[
    (~cc_wirka["pathway_name"].isin(["MHC-I", "CD99"])) &
    ((cc_wirka["target"] == "Plaque_CD8_RPCA_C6_Stem") | (cc_wirka["source"] == "Plaque_CD8_RPCA_C6_Stem"))
].copy()
w_sub["src_short"] = (
    w_sub["source"]
    .str.replace("ModSMC_Fibromyocyte", "ModSMC", regex=False)
    .str.replace("SMC_Contractile", "SMC", regex=False)
    .str.replace("Fibroblast", "Fibro", regex=False)
    .str.replace("Endothelium", "Endo", regex=False)
)
w_sub["tgt_short"] = (
    w_sub["target"]
    .str.replace("cDC1_XCR1_CLEC9A", "cDC1", regex=False)
    .str.replace("cDC2_CD1C", "cDC2", regex=False)
    .str.replace("Macro_Foamy_TREM2", "FoamyMac", regex=False)
    .str.replace("Macro_Inflam_IL1B", "InflamMac", regex=False)
    .str.replace("BCells_Plasma", "BCell", regex=False)
    .str.replace("Endothelium", "Endo", regex=False)
)
w_sub["inter_short"] = w_sub["interaction_name_2"].fillna(w_sub["interaction_name"]).str.replace(" - ", "->", regex=False)
w_sub["dir_lbl"] = np.where(
    w_sub["target"] == "Plaque_CD8_RPCA_C6_Stem",
    "[In] " + w_sub["src_short"] + ": " + w_sub["inter_short"],
    "[Out] " + w_sub["inter_short"] + " (" + w_sub["tgt_short"] + ")"
)
w_top = w_sub.sort_values("prob", ascending=False).drop_duplicates("dir_lbl").head(11).iloc[::-1]
axE.barh(
    range(len(w_top)), w_top["prob"],
    color=["#DC2626" if s.startswith("[Out]") else "#2563EB" for s in w_top["dir_lbl"]],
    alpha=0.86, edgecolor="#1E293B", linewidth=0.6
)
for idx_w, (_, rw) in enumerate(w_top.iterrows()):
    fdr_tag = f"FDR={rw['fdr_global']:.3f}" if pd.notna(rw["fdr_global"]) else f"p={rw['pval_global']:.3f}"
    axE.text(float(rw["prob"]) + 0.002, idx_w, fdr_tag, va="center", fontsize=6.9, color="#1E293B")
axE.set_yticks(range(len(w_top)))
axE.set_yticklabels(w_top["dir_lbl"].tolist(), fontsize=7.2)
axE.set_xlabel("Candidate Communication Prob. (1,000-perm Phipson-Smyth, p<=0.05)")
axE.set_title("E  Cross-Plaque Candidate Niche Replication (Wirka RCA)\n(GSE131778, 1,000 Perms, Min p=0.000999; 0 Raw Zero P-values)", fontweight="bold", loc="left", fontsize=9.4)
axE.set_xlim(0, max(float(w_top["prob"].max()) * 1.38, 0.06) if len(w_top) else 0.1)

# Panel F: 26-Artery Donor Pseudobulk Niche Transcriptional Localization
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
axF.set_xticks(range(len(niche_genes_f)))
axF.set_xticklabels(niche_genes_f, rotation=35, ha="right", fontweight="bold")
axF.set_yticks(range(len(niche_order)))
axF.set_yticklabels([n.replace("_XCR1_CLEC9A", " (cDC1)").replace("Macro_Foamy_TREM2", "Foamy Mac").replace("CD8_", "") for n in niche_order], fontsize=7.9)
axF.set_title("F  26-Artery Donor Pseudobulk mRNA Localization\n(Transcriptional Support for Candidate Niche Axes; Functional = TBD)", fontweight="bold", loc="left", fontsize=9.4)
cbF = plt.colorbar(imF, ax=axF, fraction=0.045, pad=0.03)
cbF.set_label("Z-score (26 Arteries)", fontsize=8)

fig.suptitle("Figure 7 (Errata v2) | Closed 150,339-Cell Coronary Ecosystem (28 Compartments) & 1,000-Perm Adapted CellChatDB Candidate Niche",
             fontsize=12.6, fontweight="bold", y=0.995)
save_pair(fig, "Fig07_v2_WholeCoronary_150339_Ecosystem_and_AdaptedCellChat_Niche")

# ==============================================================================
# FIGURE 08 v2: 6-STATE TF REGULON NETWORK (ISG POPULATED + CAROTID FDR TIERS)
# ==============================================================================
print("Rendering Fig08_v2...")
r1_sum = pd.read_csv(T / "R1_GSE314596_TF_regulon_6state_summary_v2.csv")
r1_pair = pd.read_csv(T_V1_NICHE / "R1_GSE314596_TF_regulon_paired_comparisons.csv")
r1_bins = pd.read_csv(T_V1_NICHE / "R1_GSE314596_TF_regulon_DPT30bins.csv")
r1_surf = pd.read_csv(T / "R1_GSE314596_Core6_predicts_TF_regulons_v2.csv")
r2_cor4 = pd.read_csv(T_V1_NICHE / "R2_Coronary4_3029_TF_regulon_summary.csv")
r3_car = pd.read_csv(T / "R3_GSE253902_Carotid_TF_regulon_paired_patients_v2.csv")

fig = plt.figure(figsize=(19.2, 11.8))
gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.38, wspace=0.36)

# Panel A: ALL 6 Purified Coronary CD8 Substates INCLUDING ISG+ (188)!
axA = fig.add_subplot(gs[0, 0])
panel_tfs = [t for t in [
    "FOXO1", "LEF1", "TCF7", "MYB", "ETS1", "STAT5A", "NR3C1",
    "JUN", "FOS", "NFKB1", "MYC", "TBX21", "EOMES", "PRDM1", "RUNX3", "STAT1", "IRF1"
] if t in set(r1_sum["TF"])]
st_cols = ["ULM_mean_C2a_Naive", "ULM_mean_C2b_TrStem", "ULM_mean_GZMK_Trans", "ULM_mean_PRF1_GZMB_Cyto", "ULM_mean_Prolif", "ULM_mean_ISG"]
st_lbls = ["C2a\nNaive", "C2b\nTr-Stem", "GZMK+\nTrans", "PRF1+\nCyto", "Prolif\nCD8", "ISG+\n(188)"]
sub_r1 = r1_sum.set_index("TF").loc[panel_tfs, st_cols].to_numpy(dtype=float)
sub_r1z = (sub_r1 - np.nanmean(sub_r1, axis=1, keepdims=True)) / np.maximum(np.nanstd(sub_r1, axis=1, keepdims=True), 1e-6)
im8A = axA.imshow(sub_r1z, aspect="auto", cmap="RdBu_r", vmin=-1.8, vmax=1.8)
axA.set_xticks(range(len(st_lbls)))
axA.set_xticklabels(st_lbls, fontweight="bold", fontsize=7.6)
axA.set_yticks(range(len(panel_tfs)))
axA.set_yticklabels(panel_tfs, fontsize=8.0, fontweight="bold")
axA.set_title("A  Complete 6-State DoRothEA A-C Regulon Activity\n(n=15,973 incl. ISG+ 188: STAT1/IRF1 Peak in ISG+)", fontweight="bold", loc="left")
cb8A = plt.colorbar(im8A, ax=axA, fraction=0.045, pad=0.03)
cb8A.set_label("Row Z-score (ULM t)", fontsize=8)

# Panel B: 23-Donor Paired Volcano C2b vs Effector
axB = fig.add_subplot(gs[0, 1])
p_c2b_eff = r1_pair[r1_pair["contrast"] == "C2b_TrStem_vs_Effector"].copy()
p_c2b_eff["neglog10_FDR"] = -np.log10(np.maximum(p_c2b_eff["paired_ttest_FDR"].to_numpy(), 1e-16))
axB.scatter(p_c2b_eff["mean_paired_diff_ULM"], p_c2b_eff["neglog10_FDR"],
            c=np.where((p_c2b_eff["paired_ttest_FDR"] < 0.05) & (p_c2b_eff["mean_paired_diff_ULM"] > 0), "#DC2626",
                       np.where((p_c2b_eff["paired_ttest_FDR"] < 0.05) & (p_c2b_eff["mean_paired_diff_ULM"] < 0), "#2563EB", "#94A3B8")),
            s=30, alpha=0.85, edgecolors="white", linewidths=0.4)
axB.axhline(-np.log10(0.05), ls="--", color="#64748B", lw=0.9)
axB.axvline(0, ls=":", color="#64748B", lw=0.9)
vol_offsets = {
    "MYC": (0.06, 0.35), "STAT3": (0.07, 0.25), "ZEB2": (0.07, 0.12), "E2F4": (0.08, -0.10),
    "FOXO1": (0.08, -0.45), "JUN": (0.06, 0.12), "RFX5": (0.06, 0.32),
    "IRF3": (-0.06, 0.35), "IRF1": (-0.08, -0.15), "RELA": (-0.08, -0.48),
}
p_indexed = p_c2b_eff.set_index("TF")
for tf_nm, (dx, dy) in vol_offsets.items():
    if tf_nm in p_indexed.index:
        xv = float(p_indexed.loc[tf_nm, "mean_paired_diff_ULM"])
        yv = float(p_indexed.loc[tf_nm, "neglog10_FDR"])
        axB.annotate(tf_nm, xy=(xv, yv), xytext=(xv + dx, yv + dy), fontsize=7.6, fontweight="bold",
                     ha="left" if dx > 0 else "right", va="center", color="#0F172A",
                     arrowprops=dict(arrowstyle="-", color="#64748B", lw=0.6))
axB.set_xlim(-1.85, 1.62)
axB.set_ylim(-0.4, 11.6)
axB.set_xlabel("Paired Donor Mean ULM Diff (C2b Tr-Stem - Effector)")
axB.set_ylabel("-log10(Paired Donor BH-FDR, n=23 Arteries)")
axB.set_title("B  23-Donor Paired Candidate Regulon Volcano\n(C2b Tr-Stem vs Effector; DoRothEA ULM BH-FDR)", fontweight="bold", loc="left")

# Panel C: 30-Bin DPT Trajectory
axC = fig.add_subplot(gs[0, 2])
x_bins = r1_bins["bin"].to_numpy()
traj_curves = [
    ("FOXO1", "#DC2626", "FOXO1 (Lvl A)"),
    ("LEF1", "#F97316", "LEF1 (Lvl A)"),
    ("TCF7", "#EAB308", "TCF7 (Regulon)"),
    ("NR3C1", "#8B5CF6", "NR3C1 (Lvl A)"),
    ("TBX21", "#2563EB", "TBX21 / T-bet"),
    ("PRDM1", "#0F766E", "PRDM1 / Blimp-1"),
]
for tf_k, col_k, lbl_k in traj_curves:
    c_nm = f"ULM_{tf_k}"
    if c_nm in r1_bins.columns:
        v = r1_bins[c_nm].to_numpy(dtype=float)
        vz = (v - v.mean()) / max(v.std(), 1e-6)
        vs = pd.Series(vz).rolling(3, center=True, min_periods=1).mean().to_numpy()
        axC.plot(x_bins, vs, lw=2.0, color=col_k, label=lbl_k)
axC.axhline(0, ls=":", color="#94A3B8", lw=0.8)
axC.set_xlabel("Pseudotime (30 DPT Bins: C2a -> C2b -> GZMK+ -> PRF1+)")
axC.set_ylabel("Standardized Regulon Activity (Z-ULM)")
axC.set_title("C  Pseudotime Candidate Regulon Continuum\n(Observational DPT Trajectory; Causality = TBD)", fontweight="bold", loc="left")
axC.legend(loc="best", fontsize=7.2, frameon=True)

# Panel D: Core6 vs TF Regulons WITH EXPLICIT ACTIVE CELL COUNTS (n_pos)!
axD = fig.add_subplot(gs[1, 0])
s_core6 = r1_surf[(r1_surf["surface_predictor"] == "LODO_prob_Y1_Core6") &
                  (r1_surf["target_TF_regulon"].isin(["FOXO1", "LEF1", "MYB", "TCF7", "TBX21", "EOMES", "PRDM1"]))].copy()
s_core6 = s_core6.sort_values("pooled_Spearman_rho", ascending=True)
y_d = np.arange(len(s_core6))
cols_d = ["#DC2626" if r > 0 else "#2563EB" for r in s_core6["pooled_Spearman_rho"]]
axD.barh(y_d, s_core6["pooled_Spearman_rho"], color=cols_d, alpha=0.86, edgecolor="#1E293B", height=0.62)
axD.axvline(0, color="#334155", lw=0.9)
for i, (_, rw) in enumerate(s_core6.iterrows()):
    rv = float(rw["pooled_Spearman_rho"])
    npos = int(rw["active_regulon_n_pos_ULM_gt_1_96"])
    low_flag = "*" if npos < 100 else ""
    off = 0.012 if rv >= 0 else -0.012
    axD.text(rv + off, i, f"r={rv:+.2f} (AUC={rw['pooled_AUC_predicting_active_regulon']:.2f}, n+={npos}{low_flag})",
             va="center", ha="left" if rv >= 0 else "right", fontsize=6.9, fontweight="bold")
axD.set_yticks(y_d)
axD.set_yticklabels(s_core6["target_TF_regulon"], fontweight="bold")
axD.set_xlim(-0.84, 0.98)
axD.set_xlabel("LODO Core6 Surface Score Spearman r (*n+<100 low-prev. caveat)")
axD.set_title("D  Zero-Overlap Surface-to-Regulon Transparency\n(Reports Exact ULM>1.96 n+ incl. FOXO1=56, LEF1=6*, TCF7 AUC=0.49)", fontweight="bold", loc="left", fontsize=9.4)

# Panel E: CORONARY4 3,029 Plaque Replication
axE = fig.add_subplot(gs[1, 1])
c4_sel = [t for t in ["LEF1", "FOXO1", "TCF7", "MYB", "ETS1", "NR3C1", "JUN", "NFKB1", "STAT1", "EOMES", "PRDM1", "TBX21"] if t in set(r2_cor4["TF"])]
c4_sub = r2_cor4.set_index("TF").loc[c4_sel].sort_values("diff_ULM_C6_vs_Effector", ascending=True)
y_e = np.arange(len(c4_sub))
axE.barh(y_e, c4_sub["diff_ULM_C6_vs_Effector"],
         color=["#DC2626" if v > 0 else "#2563EB" for v in c4_sub["diff_ULM_C6_vs_Effector"]],
         alpha=0.86, edgecolor="#1E293B", height=0.64)
axE.axvline(0, color="#334155", lw=0.9)
axE.set_yticks(y_e)
axE.set_yticklabels(c4_sub.index, fontweight="bold")
axE.set_xlabel("Mean ULM Diff: RPCA_C6 Pure Stem vs Plaque Effector (n=3,029)")
axE.set_title("E  Pure Coronary Plaque 4-Cohort Replication\n(CORONARY4 RPCA_C6 Candidate Regulon Profile)", fontweight="bold", loc="left")

# Panel F: Carotid 6-Patient Paired Regulons EXPLICITLY SEPARATING BH-FDR < 0.05 vs NOMINAL 6/6!
axF = fig.add_subplot(gs[1, 2])
car_sig = pd.concat([
    r3_car[r3_car["mean_paired_diff_ULM"] > 0].sort_values("paired_ttest_p").head(6),
    r3_car[r3_car["mean_paired_diff_ULM"] < 0].sort_values("paired_ttest_p").head(6),
]).sort_values("mean_paired_diff_ULM", ascending=True)
y_f = np.arange(len(car_sig))
for i, (_, rw) in enumerate(car_sig.iterrows()):
    v = float(rw["mean_paired_diff_ULM"])
    fdr_v = float(rw["paired_ttest_FDR"])
    is_fdr = fdr_v < 0.05
    col_b = ("#B91C1C" if is_fdr else "#FCA5A5") if v > 0 else ("#1D4ED8" if is_fdr else "#93C5FD")
    axF.barh(i, v, color=col_b, edgecolor="#0F172A" if is_fdr else "#475569",
             linewidth=1.1 if is_fdr else 0.7, height=0.64)
    conc = int(rw["concordant_pos_patients_of_6"] if v > 0 else rw["concordant_neg_patients_of_6"])
    tag = f"{conc}/6 FDR={fdr_v:.3f}" + ("*" if is_fdr else " (ns)")
    axF.text(v + (0.04 if v >= 0 else -0.04), i, tag, va="center",
             ha="left" if v >= 0 else "right", fontsize=6.8, fontweight="bold" if is_fdr else "normal")
axF.axvline(0, color="#334155", lw=0.9)
axF.set_yticks(y_f)
axF.set_yticklabels(car_sig["TF"], fontweight="bold")
axF.set_xlim(float(car_sig["mean_paired_diff_ULM"].min()) - 1.35, float(car_sig["mean_paired_diff_ULM"].max()) + 1.35)
axF.set_xlabel("6-Patient Paired Mean ULM Diff (Carotid Stem vs Effector)")
axF.set_title("F  Carotid Plaque (GSE253902, n=6): BH-FDR vs 6/6 Direction\n(Dark=*FDR<0.05: ONLY RUNX3; Light=Nominal p<0.05 Only, FDR ns)", fontweight="bold", loc="left", fontsize=9.1)

fig.suptitle("Figure 8 (Errata v2) | Complete 6-State Coronary & Cross-Vascular Candidate TF Regulon Network (DoRothEA A-C + decoupler)",
             fontsize=12.6, fontweight="bold", y=0.995)
save_pair(fig, "Fig08_v2_MultiCohort_DoRothEA_Decoupler_TF_Regulon_Network")

# ==============================================================================
# FIGURE 09 v2: FIVE REVIEWER-DEFENSE AUDITS (WITH UNIQUE-22 HF OLS & FIXED TCR 737!)
# ==============================================================================
print("Rendering Fig09_v2...")
s1 = pd.read_csv(T / "S1_Coronary_GSE184073_ACS_vs_SAP_Sensitivity_Audit_v2.csv")
s2 = pd.read_csv(T / "S2_Surface_Surrogate_NonCircular_vs_SequentialGating_Audit_v2.csv")
s3 = pd.read_csv(T / "S3_CD127_and_OXPHOS_Subgroup_Deconfounding_Audit_v2.csv")
s4 = pd.read_csv(T / "S4_GSE314596_26Sample_Governance_and_Niche_Master_Ledger_v2.csv")

fig = plt.figure(figsize=(19.4, 11.8))
gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.40, wspace=0.38)

# Panel A: Audit S3/S4 — OXPHOS Transcriptional Score Across 7 Sensitivity Models INCL. Unique-22 Within-HF OLS!
axA = fig.add_subplot(gs[0, 0])
r_c2 = s3[s3["endpoint"].str.startswith("C2 (Purified")].iloc[0]
r_c2b = s3[s3["endpoint"].str.startswith("C2b (Resident")].iloc[0]
strata_names = [
    "3-Group KW\n(All n=25/23)",
    "3-Group KW\n(Unique-22)",
    "Prior MI OLS Adj\n(All, MI=7)",
    "Prior MI OLS Adj\n(Unique-22, MI=4)",
    "Within-HF MI OLS\n(All HF, MI=7)",
    "Within-HF MI OLS*\n(Unique-22, MI=4)",
    "Within-ICM MI\n(MW 8v4)",
]
p_c2 = [
    r_c2["KW_3group_All_p"], r_c2["KW_3group_Unique22_p"],
    r_c2["OLS_PriorMI_All_Adj_p"], r_c2["OLS_PriorMI_Unique22_All_Adj_p"],
    r_c2["OLS_WithinHF_PriorMI_All_Adj_p"], r_c2["OLS_WithinHF_PriorMI_Unique22_Adj_p"],
    r_c2["MW_PriorMI_WithinICM_Only_p"]
]
p_c2b = [
    r_c2b["KW_3group_All_p"], r_c2b["KW_3group_Unique22_p"],
    r_c2b["OLS_PriorMI_All_Adj_p"], r_c2b["OLS_PriorMI_Unique22_All_Adj_p"],
    r_c2b["OLS_WithinHF_PriorMI_All_Adj_p"], r_c2b["OLS_WithinHF_PriorMI_Unique22_Adj_p"],
    r_c2b["MW_PriorMI_WithinICM_Only_p"]
]
y_a = np.arange(len(strata_names))
b1 = axA.barh(y_a + 0.18, -np.log10(np.maximum(p_c2, 1e-6)), height=0.34, color="#2563EB", label="C2 OXPHOS Score")
b2 = axA.barh(y_a - 0.18, -np.log10(np.maximum(p_c2b, 1e-6)), height=0.34, color="#DC2626", label="C2b OXPHOS Score")
axA.axvline(-np.log10(0.05), ls="--", color="#0F172A", lw=1.1, label="p = 0.05")
for i in range(len(strata_names)):
    axA.text(-np.log10(max(p_c2[i], 1e-6)) + 0.04, i + 0.18, f"p={p_c2[i]:.3f}", va="center", fontsize=6.6, color="#1E3A8A")
    axA.text(-np.log10(max(p_c2b[i], 1e-6)) + 0.04, i - 0.18, f"p={p_c2b[i]:.3f}", va="center", fontsize=6.6, color="#991B1B")
axA.set_yticks(y_a)
axA.set_yticklabels(strata_names, fontsize=7.4)
axA.set_xlim(0, 3.20)
axA.set_ylim(-0.6, 7.55)
axA.set_xlabel("-log10(p) Across Subgroup & Unique-22 Crosswalk Models")
axA.set_title("A  Audit S3/S4: OXPHOS Transcriptional Score Sensitivity\n(*Unique-22 HF-Only Drops 3/7 MI -> Borderline C2 p=0.056)", fontweight="bold", loc="left", fontsize=9.4)
axA.legend(loc="upper center", ncol=3, fontsize=6.6, frameon=True, facecolor="white", framealpha=0.95)

# Panel B: Audit S3 — Cross-Sectional Surface CD127 Difference (HF vs Donor, Flat Within-HF)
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
         fontsize=7.6, color="#065F46", fontweight="bold",
         bbox=dict(boxstyle="round,pad=0.25", fc="#ECFDF5", ec="#6EE7B7", alpha=0.92))
axB.set_xlabel("Left Ventricular Ejection Fraction (LVEF %)")
axB.set_ylabel("C2b Surface CD127 Protein (IL7R.1 CLR)")
axB.set_title("B  Audit S3: Cross-Sectional Surface CD127 Group Shift\n(Lower in HF vs Donor; Flat Within-HF Slope Avoids Fallacy)", fontweight="bold", loc="left", fontsize=9.4)
axB.legend(loc="lower right", fontsize=7.2)

# Panel C: Audit S2 — Surface Surrogate Transparency (Exact External Model Attribution & Positive Counts!)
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
axC.set_yticks(y_c)
axC.set_yticklabels([x[0] for x in s2_pick], fontsize=7.1)
axC.set_xlim(0, 1.38)
axC.set_xlabel("AUROC")
axC.set_title("C  Audit S2: Zero-Leakage Models, External Attribution\n& Active-Regulon Positive Counts (*FOXO1 n+=56, TCF7=0.487)", fontweight="bold", loc="left", fontsize=9.3)

# Panel D: Audit S1 — GSE184073 ACS vs SAP (df=0 Exploratory Sensitivity)
axD = fig.add_subplot(gs[1, 0])
g184 = s1[s1["dataset"] == "GSE184073"].set_index("condition_detail").loc[["Plaque_SAP", "Plaque_ACS"]]
metrics_d = [
    ("M1_Luo_TCF7hi_pct", "M1 Harmony\n(Artifact)"),
    ("M3_RPCA_PureStem_C6_pct", "M3 RPCA_C6\nCluster %"),
    ("RNA_stem_rule_pct", "Cluster-Free\nStem RNA %"),
    ("RNA_TrStem_CD69_pct", "Cluster-Free\nCD69+ Stem %"),
]
x_d = np.arange(len(metrics_d))
sap_v = [float(g184.loc["Plaque_SAP", m[0]]) for m in metrics_d]
acs_v = [float(g184.loc["Plaque_ACS", m[0]]) for m in metrics_d]
axD.bar(x_d - 0.18, sap_v, width=0.34, color="#60A5FA", edgecolor="#1E293B", label="SAP Pool (1 lib, 4 pts; AP-1=1.59)")
axD.bar(x_d + 0.18, acs_v, width=0.34, color="#EF4444", edgecolor="#1E293B", label="ACS Pool (1 lib, 3 pts; AP-1=1.21)")
for i, (sv_i, av_i) in enumerate(zip(sap_v, acs_v)):
    axD.text(i - 0.18, sv_i + 1.8, f"{sv_i:.1f}%", ha="center", fontsize=7.2)
    axD.text(i + 0.18, av_i + 1.8, f"{av_i:.1f}%", ha="center", fontsize=7.2, fontweight="bold")
axD.set_xticks(x_d)
axD.set_xticklabels([m[1] for m in metrics_d], fontsize=7.6)
axD.set_ylim(0, 106)
axD.set_ylabel("% of Coronary Plaque CD8+ T Cells")
axD.set_title("D  Audit S1: GSE184073 ACS vs SAP Sensitivity\n(df=0 Single-Pool Libraries -> Strictly Exploratory Only)", fontweight="bold", loc="left", fontsize=9.4)
axD.legend(loc="upper right", fontsize=7.2)

# Panel E: Audit S5 — FIXED GSE222318 TCR (Tier 1 = 737, True 3-Gene Zero Rate = 0.28%!)
axE = fig.add_subplot(gs[1, 1])
tier_order_s5 = ["Tier1_Luo_Pure_CD8AB_Paired_737", "Tier3_Strict_CD8_Paired_264", "Tier2_Broad_CD8_Paired_324", "Tier4_Original_CD8_Paired_849"]
tiers_lbl_s5 = ["Tier 1 Fixed\nPure CD8ab\n(n=737!)", "Tier 3\nStrict CD8\n(n=264)", "Tier 2\nBroad CD8\n(n=324)", "Tier 4\nAuthor CD8\n(n=849)"]
s5_ord = s5_v2.set_index("lineage_tier").loc[tier_order_s5]
x_e = np.arange(len(tiers_lbl_s5))
vals_e = s5_ord["expanded_S1_to_S3_sharing_pct"].to_numpy(dtype=float)
axE.bar(x_e, vals_e, width=0.52, color=["#059669", "#7C3AED", "#7C3AED", "#7C3AED"], alpha=0.86, edgecolor="#1E293B")
for i, v in enumerate(vals_e):
    c_sh = int(s5_ord["shared_S1_and_S3_Cytotoxic_clones"].iloc[i])
    c_tot = int(s5_ord["expanded_S1_StemMemory_clones"].iloc[i])
    st_t = float(s5_ord["STARTRAC_tran_S1_S3"].iloc[i])
    axE.text(i, v + 1.8, f"{v:.1f}%\n({c_sh}/{c_tot}; T={st_t:.2f})", ha="center", fontsize=7.1, fontweight="bold")
axE.text(1.5, 22.0,
         "ERRATA v2 RETRACTION & TRUE QC:\n"
         "• Fixed T_marker_detected (0-3) -> Tier 1: 103 -> 737 cells!\n"
         "• True CD3D/CD3E/TRAC all-zero = 0.28% (2/726)\n"
         "• True CD8A/CD8B all-zero = 2.48% (18/726)\n"
         "• Retracted buggy 64.1% dropout & hardcoded <1e-20\n"
         "• N=1 cross-sectional sharing (directionality = TBD)",
         ha="center", va="center", fontsize=6.95, color="#064E3B",
         bbox=dict(boxstyle="round,pad=0.35", fc="#ECFDF5", ec="#10B981", alpha=0.96))
axE.set_xticks(x_e)
axE.set_xticklabels(tiers_lbl_s5, fontsize=7.6)
axE.set_ylim(0, 110)
axE.set_ylabel("% Expanded S1 Clones Shared with Cytotoxic S3")
axE.set_title("E  Audit S5 (FIXED): GSE222318 Tier 1 Restored to 737\n(True 3-Gene Zero = 0.28%; Retracted 64.1% & <1e-20)", fontweight="bold", loc="left", fontsize=9.4)

# Panel F: Errata v2 Governance & Boundary Verification Seal
axF = fig.add_subplot(gs[1, 2])
axF.axis("off")
axF.set_xlim(0, 1)
axF.set_ylim(0, 1)
box = FancyBboxPatch((0.03, 0.03), 0.94, 0.94, boxstyle="round,pad=0.02", fc="#F8FAFC", ec="#1E3A8A", lw=1.4)
axF.add_patch(box)
summary_lines = [
    ("ERRATA v2 AUDIT & GOVERNANCE SEAL", 8.8, "#1E3A8A", "bold"),
    ("1. TCR Bug Fixed: Tier 1 = 737 (47/56=83.9%; 3-gene 0=0.28%)", 7.1, "#065F46", "bold"),
    ("2. ISG Closure: 150,339/150,339 exact (28 groups, 26/26 art)", 7.1, "#065F46", "bold"),
    ("3. Regulon R1: All 6 states populated incl. ISG (0 NaN)", 7.1, "#065F46", "bold"),
    ("4. Niche Engine: Adapted CellChatDB, nboot=1,000 global +", 7.1, "#065F46", "bold"),
    ("   1,000 donor-strat, Phipson-Smyth min p=0.000999 (0 zeros)", 7.0, "#0F172A", "normal"),
    ("5. Clinical Scope: Unique-22 HF-only MI=4 OLS p=0.056 (C2);", 7.1, "#7C2D12", "bold"),
    ("   author crosswalk needed for 4 ICM samples (19/26/37/47)", 7.0, "#0F172A", "normal"),
    ("6. Surface/Carotid: Exact n+ & Y3 vs Core6 vs FDR disclosed", 7.1, "#0F172A", "normal"),
    ("7. Wet-Lab / Causal: FACS sort, TCR direction, niche = TBD", 7.0, "#64748B", "italic"),
]
y_pos_txt = 0.90
for txt_s, fs, col_t, fw in summary_lines:
    fstyle = "italic" if fw == "italic" else "normal"
    fweight = "bold" if fw == "bold" else "normal"
    axF.text(0.04, y_pos_txt, txt_s, fontsize=fs, color=col_t, fontweight=fweight, fontstyle=fstyle, va="center")
    y_pos_txt -= 0.088

fig.suptitle("Figure 9 (Errata v2) | Five Independent-Audit Remediation & Statistical Sensitivity Defenses (S1-S5)",
             fontsize=12.6, fontweight="bold", y=0.995)
save_pair(fig, "Fig09_v2_Five_Reviewer_Defense_Statistical_Sensitivity_Audits")
print("ALL_5_ERRATA_FIGURES_RENDERED")
