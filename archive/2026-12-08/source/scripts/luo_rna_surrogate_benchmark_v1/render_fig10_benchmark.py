# -*- coding: utf-8 -*-
"""绘制新版基准主图 Fig10：单靠 RNA 认回 C2/C2b 的冠脉逐供者基准 + 去掉 IL7R 后的 6 例颈动脉独立蛋白验证。"""

from pathlib import Path
import sys
import numpy as np
import pandas as pd

ROOT = Path(r"C:\Users\CYZ20\Documents\单细胞测序")
sys.path.insert(0, str(ROOT / "results/LUO_SINGLE_COHORT_v1/run01/local_site"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

T_IN = ROOT / "results/tables/LUO_RNA_SURROGATE_BENCHMARK_v1"
F_OUT_FORMAL = ROOT / "results/figures/LUO_RNA_SURROGATE_BENCHMARK_v1"
F_OUT_PPT = ROOT / "reports/给老师检查的阶段汇报_20261124/figures_ppt_clean"
F_OUT_FORMAL.mkdir(parents=True, exist_ok=True)
F_OUT_PPT.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Microsoft YaHei", "SimHei", "Arial", "DejaVu Sans"],
    "axes.unicode_minus": False,
    "axes.edgecolor": "#334155",
    "axes.linewidth": 0.9,
    "xtick.labelsize": 8.6,
    "ytick.labelsize": 8.6,
    "axes.labelsize": 9.6,
    "axes.titlesize": 10.6,
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
})

b1 = pd.read_csv(T_IN / "B1_Coronary_RNA_Surrogate_Recovery_Summary.csv")
b3 = pd.read_csv(T_IN / "B3_Coronary_PredictedPositive_FalsePositive_Breakdown.csv")
b5 = pd.read_csv(T_IN / "B5_GSE253902_vs_Coronary_ADT_Scale_Audit.csv")
b6 = pd.read_csv(T_IN / "B6_Carotid_GSE253902_PerPatient_Independent_Protein_Shifts.csv")
b7 = pd.read_csv(T_IN / "B7_Carotid_GSE253902_Summary_Independent_Protein_Validation.csv")

def style_ax(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

fig = plt.figure(figsize=(20.2, 11.6))
gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.42, wspace=0.40)

# ==============================================================================
# Panel A: Coronary Recovery (Recall vs Precision for C2b and C2)
# ==============================================================================
axA = fig.add_subplot(gs[0, 0]); style_ax(axA)
rules_show = [
    ("R1_Single_TCF7", "单基因\nTCF7>0"),
    ("R4_Aortic_S1_Rule", "主动脉\nS1 规则"),
    ("R2_CarotidRule_WithIL7R", "原颈动脉\n(含IL7R)"),
    ("R3_CarotidRule_NoIL7R", "颈动脉规则\n(去IL7R)"),
    ("R6_LODO_RNA_NoCognate_F1opt", "冠脉LODO\n41基因纯正交\n(预测C2b)"),
    ("R7_LODO_RNA_C2_NoCognate_F1opt", "冠脉LODO\n41基因纯正交\n(预测C2)"),
]
c2b_map = b1[b1["target"] == "C2b_704"].set_index("rule_id")
c2_map = b1[b1["target"] == "C2_2153"].set_index("rule_id")

x = np.arange(len(rules_show))
w = 0.24
c2b_rec = [100 * float(c2b_map.loc[k, "pooled_recall"]) for k, _ in rules_show]
c2b_pre = [100 * float(c2b_map.loc[k, "pooled_precision"]) for k, _ in rules_show]
c2_pre = [100 * float(c2_map.loc[k, "pooled_precision"]) for k, _ in rules_show]

bars1 = axA.bar(x - w, c2b_rec, width=w, color="#0D7377", alpha=0.92, label="找回 C2b 比例（Recall %）")
bars2 = axA.bar(x, c2b_pre, width=w, color="#DC2626", alpha=0.90, label="挑出细胞中真 C2b 纯度（Precision %）")
bars3 = axA.bar(x + w, c2_pre, width=w, color="#3B82F6", alpha=0.85, label="挑出细胞中属 C2 大簇纯度（Precision %）")

for bars, col in [(bars1, "#0D7377"), (bars2, "#991B1B"), (bars3, "#1D4ED8")]:
    for b in bars:
        h = b.get_height()
        axA.text(b.get_x() + b.get_width()/2, h + 1.5, f"{h:.0f}%", ha="center", va="bottom",
                 fontsize=7.6, fontweight="bold", color=col)

axA.axhline(24.4, color="#DC2626", ls="--", lw=1.0, alpha=0.55)
axA.annotate("单靠 RNA 认 C2b 纯度上限约 24%\n（C2 内区分 C2b/C2a LODO AUC = 0.701）",
             xy=(4.0, 29.0), xytext=(3.85, 103.5), ha="center", va="center",
             fontsize=7.7, color="#991B1B", fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.25", fc="#FEF2F2", ec="#FCA5A5", alpha=0.97),
             arrowprops=dict(arrowstyle="->", color="#DC2626", lw=1.1, connectionstyle="arc3,rad=0.14"))

axA.set_xticks(x); axA.set_xticklabels([lbl for _, lbl in rules_show], fontsize=8.0)
axA.set_ylim(0, 118)
axA.set_ylabel("冠脉 15,973 纯 CD8 百分比 (%)")
axA.set_title("A. 冠脉 26 供者基准：单靠 RNA 找大簇 C2 很准，但认蛋白 C2b 纯度上限仅 ~24%", fontweight="bold", loc="left")
axA.legend(loc="upper left", fontsize=7.8, frameon=True, facecolor="white", framealpha=0.96)

# ==============================================================================
# Panel B: False-Positive Breakdown (Where do misclassified cells go?)
# ==============================================================================
axB = fig.add_subplot(gs[0, 1]); style_ax(axB)
b3_map = b3.set_index("rule_id")
y_pos = np.arange(len(rules_show))[::-1]
stack_spec = [
    ("pct_C2b_CD69hi_CD95hi", "真阳性：C2b (CD69+CD95+)", "#DC2626"),
    ("pct_C2a_SinglePos", "同簇误认：C2a 单阳 (699)", "#F59E0B"),
    ("pct_C2a_DoubleLow_Naive", "同簇误认：C2a 双低静息 (750)", "#FDE047"),
    ("pct_GZMK_Trans", "跨簇误认：GZMK+ 过渡效应", "#64748B"),
    ("other", "其余 (PRF1+/Prolif/ISG)", "#CBD5E1"),
]

lefts = np.zeros(len(rules_show))
for col_nm, leg_lbl, hex_c in stack_spec:
    vals = []
    for k, _ in rules_show:
        if col_nm == "other":
            v = (float(b3_map.loc[k, "pct_PRF1_GZMB_Cyto"]) +
                 float(b3_map.loc[k, "pct_Proliferating"]) +
                 float(b3_map.loc[k, "pct_ISG_CD8"]))
        else:
            v = float(b3_map.loc[k, col_nm])
        vals.append(v)
    vals = np.array(vals)
    bars = axB.barh(y_pos, vals, left=lefts, height=0.60, color=hex_c, edgecolor="white", linewidth=0.8, label=leg_lbl)
    for idx_b, (b, v, lf) in enumerate(zip(bars, vals, lefts)):
        if v >= 7.5:
            txt_c = "white" if hex_c in ("#DC2626", "#64748B") else "#1E293B"
            axB.text(lf + v / 2, b.get_y() + b.get_height()/2, f"{v:.0f}%",
                     ha="center", va="center", fontsize=7.8, fontweight="bold", color=txt_c)
    lefts += vals

ylabels_b = [f"{lbl.replace(chr(10), ' ')}\n(n={int(b3_map.loc[k, 'n_pred_pos']):,})" for k, lbl in rules_show]
axB.set_yticks(y_pos); axB.set_yticklabels(ylabels_b, fontsize=8.0)
axB.set_xlim(0, 100); axB.set_ylim(-0.6, len(rules_show) + 0.65)
axB.set_xlabel("各 RNA 规则选出细胞的真实蛋白/簇组成 (%)")
axB.set_title("B. 误认拆解：简单规则约 50%–69% 混进 GZMK+；纯正交模型主要混在同簇 C2a", fontweight="bold", loc="left")
axB.legend(loc="upper center", bbox_to_anchor=(0.5, 1.00), ncol=3, fontsize=7.4, frameon=True, facecolor="white")

# ==============================================================================
# Panel C: Carotid vs Coronary Antibody Audit (Why CD69/CD95 don't port blindly)
# ==============================================================================
axC = fig.add_subplot(gs[1, 0]); style_ax(axC)
ab_order = ["CD69", "CD95", "CD45RO", "CD45RA", "CD127", "CD26", "CD49f", "CD62L", "CCR5", "PD1"]
b5_map = b5.set_index("antibody").loc[ab_order]
xc = np.arange(len(ab_order))
wc = 0.36
cor_med = b5_map["coronary_CLR_median"].to_numpy()
car_med = b5_map["carotid_CLR_median"].to_numpy()
car_pct = b5_map["carotid_raw_pct_gt0"].to_numpy()

axC.bar(xc - wc/2, cor_med, width=wc, color="#1E3A8A", alpha=0.85, label="冠脉 GSE314596 中位 CLR (n=15,973)")
axC.bar(xc + wc/2, car_med, width=wc, color="#0D9488", alpha=0.88, label="颈动脉 GSE253902 中位 CLR (n=1,326)")
for i in range(len(ab_order)):
    top_y = max(cor_med[i], car_med[i])
    tag_c = "#B91C1C" if ab_order[i] in ("CD69", "CD45RA", "CD62L") else "#334155"
    axC.text(i, top_y + 0.12, f"颈检出\n{car_pct[i]:.0f}%", ha="center", va="bottom", fontsize=7.1,
             fontweight="bold" if ab_order[i] in ("CD69", "CD95", "CD45RO") else "normal", color=tag_c)

axC.annotate("CD69 在颈动脉 76.7% 为 0（中位 0.00 vs 冠脉 3.12）\n平台量程差大，不能直接照搬冠脉绝对 CLR 阈值",
             xy=(0.20, 0.22), xytext=(3.15, 4.18), ha="center", va="center", fontsize=7.8, fontweight="bold", color="#991B1B",
             bbox=dict(boxstyle="round,pad=0.25", fc="#FEF2F2", ec="#F87171", alpha=0.97),
             arrowprops=dict(arrowstyle="->", color="#DC2626", lw=1.15, connectionstyle="arc3,rad=0.22"))

axC.set_xticks(xc); axC.set_xticklabels(ab_order, fontsize=8.4, fontweight="bold")
axC.set_ylim(0, 4.75)
axC.set_ylabel("表面蛋白中位 CLR 水平")
axC.set_title("C. 颈动脉 6 例抗体量程审计：CD69 低覆盖 (23%)，CD95/CD45RO 斑块内近饱和", fontweight="bold", loc="left")
axC.legend(loc="upper right", fontsize=7.7, frameon=True, facecolor="white")

# ==============================================================================
# Panel D: Zero-Leakage Carotid Independent Protein Shifts (NO IL7R / CD69 / FAS!)
# ==============================================================================
axD = fig.add_subplot(gs[1, 1]); style_ax(axD)
ab_d = ["CD127", "CD26", "CCR5", "CD69", "CD95", "CD45RO"]
rules_d = [
    ("R3_CarotidRule_NoIL7R", "去IL7R硬规则 (n=44, 5/6可评)", "#2563EB", -0.24),
    ("R3b_TCF7_NonCyto_NoIL7R", "TCF7+非杀伤去IL7R (n=117, 6/6)", "#0D9488", 0.0),
    ("R6_FrozenCor_C2b_NoCognate_Top10pct", "冻结冠脉41基因纯正交 Top10% (n=136, 6/6)", "#DC2626", +0.24),
]

xd = np.arange(len(ab_d))
axD.axhline(0, color="#334155", lw=1.0, ls="-")
axD.axvline(2.5, color="#94A3B8", lw=1.1, ls="--")

for r_id, r_lbl, hex_c, dx in rules_d:
    sub_s = b7[b7["rule_id"] == r_id].set_index("antibody")
    means = [float(sub_s.loc[a, "mean_paired_diff_CLR_ge1"]) for a in ab_d]
    axD.bar(xd + dx, means, width=0.22, color=hex_c, alpha=0.82, edgecolor="#1E293B", linewidth=0.5, label=r_lbl)
    # Overlay individual patient points
    for i, a in enumerate(ab_d):
        pts = b6[(b6["rule_id"] == r_id) & (b6["antibody"] == a)]["diff_mean_CLR"].dropna().to_numpy()
        jit = np.linspace(-0.05, 0.05, len(pts))
        axD.scatter(np.full(len(pts), i + dx) + jit, pts, s=16, c="white", edgecolors=hex_c, linewidths=0.9, zorder=5)

# Annotate R6 clean zero-cognate stats cleanly clear of all individual patient dots
ann_d = [
    (0, 1.82, "R6: 6/6↑\nP=0.0002", "#991B1B"),
    (1, 1.52, "R6: 6/6↑\nP=0.0027", "#991B1B"),
    (2, -1.86, "R6: 6/6↓\nP=0.0052", "#991B1B"),
    (3, 0.72, "R6: 4/6 (ns)\nP=0.48", "#475569"),
    (4, 0.72, "R6: 2/6 (ns)\nP=0.90", "#475569"),
    (5, 0.86, "R6: 4/6 (ns)\nP=0.11", "#475569"),
]
for i, yy, txt, col in ann_d:
    axD.text(i, yy, txt, ha="center", va="center", fontsize=7.6, fontweight="bold", color=col)

axD.text(1.0, 2.25, "早期记忆核心蛋白（跨血管稳定重复）", ha="center", va="center",
         fontsize=8.2, fontweight="bold", color="#0F766E",
         bbox=dict(boxstyle="round,pad=0.22", fc="#F0FDFA", ec="#5EEAD4"))
axD.text(4.0, 2.25, "冠脉 C2b 驻留门蛋白（颈动脉未完整复现）", ha="center", va="center",
         fontsize=8.2, fontweight="bold", color="#9A3412",
         bbox=dict(boxstyle="round,pad=0.22", fc="#FFF7ED", ec="#FDBA74"))

axD.set_xticks(xd); axD.set_xticklabels(ab_d, fontsize=8.8, fontweight="bold")
axD.set_ylim(-2.15, 2.52)
axD.set_ylabel("颈动脉患者内蛋白差值 ΔCLR (阳性组 - 其余 CD8)")
axD.set_title("D. 去掉 IL7R/CD69/FAS 后的 6 例颈动脉独立蛋白验证（白点=单个患者）", fontweight="bold", loc="left")
axD.legend(loc="lower right", fontsize=7.3, frameon=True, facecolor="white", framealpha=0.96)

fig.suptitle("图10（无泄漏跨队列基准）| 冠脉单靠 RNA 认回 C2/C2b 的上限与去 IL7R 后的 6 例颈动脉独立蛋白检验\n"
             "冠脉主队列：GSE314596（26 供者，15,973 纯 CD8，C2=2,153，C2b=704） | 外部颈动脉：GSE253902（6 患者，1,326 纯 CD8，零调参外推）",
             fontsize=12.0, fontweight="bold", y=0.995)

for out_d in (F_OUT_FORMAL, F_OUT_PPT):
    fig.savefig(out_d / "Fig10_RNA_Surrogate_Recovery_and_Carotid_Independent_Protein_Validation.png", dpi=300, bbox_inches="tight", pad_inches=0.14)
fig.savefig(F_OUT_FORMAL / "Fig10_RNA_Surrogate_Recovery_and_Carotid_Independent_Protein_Validation.svg", bbox_inches="tight", pad_inches=0.14)
plt.close(fig)
print("Saved Fig10 PNG & SVG cleanly.")
