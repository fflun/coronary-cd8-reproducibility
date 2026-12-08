# -*- coding: utf-8 -*-
"""Generate a clean 3-panel audit-proof Chinese figure summarizing the decisive
deconfounding test (PAIRED_BLOOD_PLAQUE_DECONFOUNDED_20261129_v2):
  Panel A: Per-patient decomposition (C2b_up_30 vs -C2a_up_30) with exact cell counts (nB/nP)
  Panel B: Sensitivity ladder of UNGATED C2b_up_30 across deconfounding layers (split by Coronary vs Carotid!)
  Panel C: Neighboring CD8 state controls + Coronary 1,500-UMI exact downsampling check
"""

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

ROOT = Path(r"C:\Users\CYZ20\Documents\单细胞测序")
OUT = ROOT / "results" / "PAIRED_BLOOD_PLAQUE_DECONFOUNDED_20261129_v2"
TAB = OUT / "tables"
FIG = OUT / "figures"
FIG.mkdir(parents=True, exist_ok=True)

d1b = pd.read_csv(TAB / "D1b_PerPatient_Depth_And_Counts.csv")
d2 = pd.read_csv(TAB / "D2_Deconfounded_Stratified_And_Matched_Tests.csv")
d2b = pd.read_csv(TAB / "D2b_PerPatient_Deconfounded_Details.csv")
d3 = pd.read_csv(TAB / "D3_WithinPatient_OLS_Adjusted_PlaqueEffect.csv")
d4 = pd.read_csv(TAB / "D4_Coronary_Downsampled1500UMI_Tests.csv")

C_COR = "#C0392B"
C_CAR = "#2471A3"
C_COMB = "#1F2937"
C_POS = "#D35400"
C_NEG = "#2E86C1"
C_DARK = "#1F2937"

fig = plt.figure(figsize=(15.8, 6.8), dpi=300)
fig.patch.set_facecolor("white")
gs = fig.add_gridspec(1, 3, width_ratios=[1.15, 1.32, 1.08], left=0.06, right=0.975, top=0.80, bottom=0.22, wspace=0.33)

fig.suptitle(
    "独立复核去混杂检验（v2）：控测序深度与初始/记忆状态后，C2b 侧基因是否仍升高？",
    fontsize=14.5, fontweight="bold", color=C_DARK, y=0.955,
)
fig.text(
    0.5, 0.895,
    "拆分未参与门控的 C2b_30 与 C2a 侧 · 标明每人血/斑块细胞数 · 分冠脉 (GSE196943) 与颈动脉 (GSE330825) 独立报告",
    ha="center", fontsize=10.0, color="#4B5563",
)

# -------------------------------------------------------------------------
# Panel A: Per-patient decomposition (C2b_up_30 vs -C2a_up_30) + exact nB/nP
# -------------------------------------------------------------------------
ax = fig.add_subplot(gs[0, 0])
sub_pp = d2b[(d2b["cohort"] == "Combined_Carotid_Coronary") & (d2b["stratum"] == "L1_AdaptedRule_TCF7")]
piv_b = sub_pp.pivot(index="PID", columns="PB", values="C2b_up_30")
piv_a = sub_pp.pivot(index="PID", columns="PB", values="C2a_up_30")
piv_n = sub_pp.pivot(index="PID", columns="PB", values="n_cells")

order = ["Cor_F", "Cor_J", "Cor_K", "Car_A", "Car_B", "Car_C", "Car_E", "Car_F"]
labels_a = []
c2b_d, c2a_contrib = [], []
for pid in order:
    nb, np_ = int(piv_n.loc[pid, "Blood"]), int(piv_n.loc[pid, "Plaque"])
    tag = "冠脉" + pid.split("_")[1] if pid.startswith("Cor_") else "颈动脉" + pid.split("_")[1]
    labels_a.append(f"{tag}\n({nb}/{np_})")
    c2b_d.append(float(piv_b.loc[pid, "Plaque"] - piv_b.loc[pid, "Blood"]))
    c2a_contrib.append(float(-(piv_a.loc[pid, "Plaque"] - piv_a.loc[pid, "Blood"])))

y = np.arange(len(order))
h = 0.36
ax.barh(y - h / 2, c2b_d, height=h, color=C_POS, alpha=0.9, label="C2b 侧 30 基因升高 (未参与门控)")
ax.barh(y + h / 2, c2a_contrib, height=h, color=C_NEG, alpha=0.85, label="C2a 侧 30 基因降低 (−ΔC2a)")
ax.axvline(0, color="#6B7280", lw=1.0)
ax.set_yticks(y)
ax.set_yticklabels(labels_a, fontsize=8.4)
ax.invert_yaxis()
ax.set_xlim(-0.14, 0.54)
ax.set_xlabel("同人配对差值（斑块 − 外周血）", fontsize=9.2, fontweight="bold", color=C_DARK)
ax.set_title("A. 逐人评分拆分与细胞数 (血/斑块)\n(TCF7 适配规则, n=8)", fontsize=10.5, fontweight="bold", color=C_DARK, pad=8)
ax.legend(loc="upper center", bbox_to_anchor=(0.48, -0.17), ncol=1, frameon=True, facecolor="white", edgecolor="#E5E7EB", fontsize=8.0)
ax.text(0.98, 0.72, "均值拆分 (+0.344):\nC2a 减弱 ~63%\nC2b 升高 ~37%",
        transform=ax.transAxes, ha="right", va="center", fontsize=7.8, color=C_DARK,
        bbox=dict(boxstyle="round,pad=0.25", fc="#F8F9FA", ec="#D1D5DB", lw=0.8))
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.grid(axis="x", ls="--", alpha=0.3)

# -------------------------------------------------------------------------
# Panel B: Deconfounding Ladder for UNGATED C2b_up_30 (Coronary vs Carotid vs Combined)
# -------------------------------------------------------------------------
ax = fig.add_subplot(gs[0, 1])

def get_d2(coh, strat, m="C2b_up_30"):
    r = d2[(d2["cohort"] == coh) & (d2["stratum"] == strat) & (d2["metric"] == m)]
    return (float(r["mean_diff"].iloc[0]), r["direction_str"].iloc[0], float(r["p_paired_t"].iloc[0])) if len(r) else (np.nan, "", np.nan)

def get_d3(coh, strat, m="C2b_up_30"):
    r = d3[(d3["cohort"] == coh) & (d3["stratum"] == strat) & (d3["metric"] == m)]
    return (float(r["mean_diff"].iloc[0]), r["direction_str"].iloc[0], float(r["p_paired_t"].iloc[0])) if len(r) else (np.nan, "", np.nan)

rows_b = [
    ("1. 未校正 (适配规则)", get_d2("GSE196943_Coronary", "L1_AdaptedRule_TCF7"), get_d2("GSE330825_Carotid", "L1_AdaptedRule_TCF7"), get_d2("Combined_Carotid_Coronary", "L1_AdaptedRule_TCF7")),
    ("2. 冻结 41 基因模型", get_d2("GSE196943_Coronary", "L1_R7frozen_41g"), get_d2("GSE330825_Carotid", "L1_R7frozen_41g"), get_d2("Combined_Carotid_Coronary", "L1_R7frozen_41g")),
    ("3. 仅匹配深度 (1:1)", get_d2("GSE196943_Coronary", "L3a_MatchedDepth_AdaptedRule"), get_d2("GSE330825_Carotid", "L3a_MatchedDepth_AdaptedRule"), get_d2("Combined_Carotid_Coronary", "L3a_MatchedDepth_AdaptedRule")),
    ("4. 仅调深度 (OLS)", get_d3("GSE196943_Coronary", "L4_OLS_AdaptedRule_AdjDepth"), get_d3("GSE330825_Carotid", "L4_OLS_AdaptedRule_AdjDepth"), get_d3("Combined_Carotid_Coronary", "L4_OLS_AdaptedRule_AdjDepth")),
    ("5. 状态+深度 (1:1)", get_d2("GSE196943_Coronary", "L3b_MatchedStateAndDepth_AdaptedRule"), get_d2("GSE330825_Carotid", "L3b_MatchedStateAndDepth_AdaptedRule"), get_d2("Combined_Carotid_Coronary", "L3b_MatchedStateAndDepth_AdaptedRule")),
    ("6. 状态+深度 (OLS)", get_d3("GSE196943_Coronary", "L4_OLS_AdaptedRule_AdjDepthAndState"), get_d3("GSE330825_Carotid", "L4_OLS_AdaptedRule_AdjDepthAndState"), get_d3("Combined_Carotid_Coronary", "L4_OLS_AdaptedRule_AdjDepthAndState")),
]

yb = np.arange(len(rows_b))
ax.axvline(0, color="#6B7280", lw=1.1, ls="--")
for i, (lbl, cor_t, car_t, comb_t) in enumerate(rows_b):
    ax.scatter(cor_t[0], i - 0.16, color=C_COR, marker="o", s=62, zorder=5, label="冠脉 (n=3)" if i == 0 else None)
    ax.scatter(car_t[0], i + 0.16, color=C_CAR, marker="s", s=58, zorder=5, label="颈动脉 (n=4~5)" if i == 0 else None)
    ax.scatter(comb_t[0], i, color=C_COMB, marker="D", s=52, zorder=6, label="两队列合并" if i == 0 else None)
    ax.plot([car_t[0], cor_t[0]], [i, i], color="#D1D5DB", lw=1.2, zorder=2)
    ax.text(0.31, i, f"合:{comb_t[1]} (P={comb_t[2]:.2f})", va="center", ha="left", fontsize=7.9,
            color="#991B1B" if comb_t[2] < 0.05 else "#4B5563", fontweight="bold" if comb_t[2] < 0.05 else "normal")

ax.set_yticks(yb)
ax.set_yticklabels([r[0] for r in rows_b], fontsize=8.6)
ax.invert_yaxis()
ax.set_xlim(-0.18, 0.56)
ax.set_xlabel("未参与门控 C2b_30 斑块效应（Δ / β）", fontsize=9.2, fontweight="bold", color=C_DARK)
ax.set_title("B. 去混杂阶梯：控深度强化，控状态后两队列分叉\n(冠脉 3/3 仍升，颈动脉归零)", fontsize=10.5, fontweight="bold", color=C_DARK, pad=8)
ax.legend(loc="upper center", bbox_to_anchor=(0.48, -0.17), ncol=3, frameon=True, facecolor="white", edgecolor="#E5E7EB", fontsize=8.0)
ax.axhspan(3.55, 5.45, color="#FEF9E7", alpha=0.55, zorder=0)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.grid(axis="x", ls="--", alpha=0.3)

# -------------------------------------------------------------------------
# Panel C: Neighboring CD8 State Controls (Specificity Check!)
# -------------------------------------------------------------------------
ax = fig.add_subplot(gs[0, 2])
rows_c = [
    ("纯初始 (无GZMK)", get_d2("GSE196943_Coronary", "L3a_MatchedDepth_PureNaive"), get_d2("GSE330825_Carotid", "L2_Carotid_Author_CD8_TN_Naive")),
    ("早期记忆 (适配+控状态)", get_d3("GSE196943_Coronary", "L4_OLS_AdaptedRule_AdjDepthAndState"), get_d3("GSE330825_Carotid", "L4_OLS_AdaptedRule_AdjDepthAndState")),
    ("对照: 非C2 GZMK记忆", get_d2("GSE196943_Coronary", "L2_Neighbor_NonC2_GZMK_Mem_Ctrl"), get_d2("GSE330825_Carotid", "L2_Neighbor_NonC2_GZMK_Mem_Ctrl")),
    ("对照: 细胞毒效应CD8", get_d2("GSE196943_Coronary", "L2_Neighbor_CytoEff_Ctrl"), get_d2("GSE330825_Carotid", "L2_Neighbor_CytoEff_Ctrl")),
    ("全CD8控状态+深度", get_d3("GSE196943_Coronary", "L4_OLS_AllCD8_AdjDepthAndState"), get_d3("GSE330825_Carotid", "L4_OLS_AllCD8_AdjDepthAndState")),
]
yc = np.arange(len(rows_c))
h2 = 0.34
cor_vals = [r[1][0] for r in rows_c]
car_vals = [r[2][0] for r in rows_c]
ax.barh(yc - h2 / 2, cor_vals, height=h2, color=C_COR, alpha=0.88, label="冠脉 GSE196943 (n=3)")
ax.barh(yc + h2 / 2, car_vals, height=h2, color=C_CAR, alpha=0.85, label="颈动脉 GSE330825 (n=4~6)")
ax.axvline(0, color="#6B7280", lw=1.0)
ax.set_yticks(yc)
ax.set_yticklabels([r[0] for r in rows_c], fontsize=8.4)
ax.invert_yaxis()
ax.set_xlim(-0.12, 0.27)
ax.set_xlabel("未参与门控 C2b_30 斑块差值", fontsize=9.2, fontweight="bold", color=C_DARK)
ax.set_title("C. 邻近 CD8 亚群对照（特异性核查）\n(冠脉升高泛及各 CD8，非 C2 独有)", fontsize=10.5, fontweight="bold", color=C_DARK, pad=8)
ax.legend(loc="upper center", bbox_to_anchor=(0.48, -0.17), ncol=1, frameon=True, facecolor="white", edgecolor="#E5E7EB", fontsize=8.0)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.grid(axis="x", ls="--", alpha=0.3)

fig.text(
    0.5, 0.018,
    "附：冠脉均等 1,500-UMI 抽样复核中，冻结 41 基因模型内 CD69+ 仍由 9.3%→70.1% (3/3↑, P=0.014)，C2b_30 3/3↑；全 CD8 控深度+状态后跨队列 XCL1 9/9↑ (P=0.006, flip=0.0039)。",
    ha="center", fontsize=8.4, color="#4B5563",
)

out_png = FIG / "Fig_Deconfounded_C2b_Audit_v2.png"
fig.savefig(out_png, dpi=300)
plt.close(fig)
print("Saved:", out_png)
