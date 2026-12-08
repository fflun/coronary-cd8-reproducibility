# -*- coding: utf-8 -*-
"""Generate a clean 4-panel Chinese publication-grade summary figure for
PAIRED_BLOOD_PLAQUE_TCR_VALIDATION_20261129_v1."""

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

ROOT = Path(r"C:\Users\CYZ20\Documents\单细胞测序")
OUT = ROOT / "results" / "PAIRED_BLOOD_PLAQUE_TCR_VALIDATION_20261129_v1"
TAB = OUT / "tables"
FIG = OUT / "figures"
FIG.mkdir(parents=True, exist_ok=True)

p2b = pd.read_csv(TAB / "P2b_PerPatient_Plaque_vs_Blood_Values.csv")
p4a = pd.read_csv(TAB / "P4a_GSE330825_6Patients_TCR_C2_Effector_Sharing.csv")

# Palette
C_COR = "#C0392B"   # Coronary crimson
C_CAR = "#2471A3"   # Carotid steel blue
C_NAIVE = "#2E86C1"
C_MEM = "#D35400"
C_GRAY = "#7F8C8D"
C_DARK = "#1F2937"

fig, axes = plt.subplots(2, 2, figsize=(14.5, 9.8), dpi=300)
fig.patch.set_facecolor("white")
plt.subplots_adjust(left=0.065, right=0.97, top=0.875, bottom=0.085, wspace=0.26, hspace=0.36)

fig.suptitle(
    "外部同人配对验证：动脉斑块 vs 外周血（跨冠脉 + 颈动脉 9 例配对患者 & 6 例斑块 TCR）",
    fontsize=15.5, fontweight="bold", color=C_DARK, y=0.965,
)
fig.text(
    0.5, 0.922,
    "严格零重训（直接冻结冠脉 41 基因 C2 模型与冠脉 C2b-vs-C2a 特征）· 全部检验均为患者级同人配对统计",
    ha="center", fontsize=10.5, color="#4B5563",
)

# -------------------------------------------------------------------------
# Panel A: Human Coronary Artery GSE196943 (n=3 paired) inside C2_R7frozen
# -------------------------------------------------------------------------
ax = axes[0, 0]
cor_c2 = p2b[(p2b["cohort"] == "GSE196943_Coronary_3pt") & (p2b["subset"] == "Within_C2_R7frozen")]
cor_b = cor_c2[cor_c2["PB"] == "Blood"].set_index("PID")
cor_p = cor_c2[cor_c2["PB"] == "Plaque"].set_index("PID")
pids_cor = ["F", "J", "K"]

# Left pair: CD69+ %; Right pair: CD69-FAS- DN (C2a core) %
x_pos = [0.0, 0.72, 1.58, 2.30]
y_off_l = {"F": 0.0, "K": 2.4, "J": -2.6}
z_off_l = {"J": 0.0, "K": 2.4, "F": -2.4}
z_off_r = {"K": 1.6, "F": -1.2, "J": 0.5}
for pid in pids_cor:
    # CD69+
    y0, y1 = cor_b.loc[pid, "pct_CD69_pos"], cor_p.loc[pid, "pct_CD69_pos"]
    ax.plot([x_pos[0], x_pos[1]], [y0, y1], "-o", color=C_COR, lw=2.3, ms=7.5, alpha=0.88)
    ax.text(x_pos[0] - 0.08, y0 + y_off_l[pid], f"冠脉{pid}", ha="right", va="center", fontsize=8.8, color=C_COR, fontweight="bold")
    ax.text(x_pos[1] + 0.07, y1, f"{y1:.0f}%", ha="left", va="center", fontsize=8.5, color=C_COR)

    # CD69-FAS- DN
    z0, z1 = cor_b.loc[pid, "pct_CD69_FAS_DN"], cor_p.loc[pid, "pct_CD69_FAS_DN"]
    ax.plot([x_pos[2], x_pos[3]], [z0, z1], "-s", color=C_NAIVE, lw=2.3, ms=7.0, alpha=0.88)
    ax.text(x_pos[2] - 0.08, z0 + z_off_l[pid], f"{z0:.0f}%", ha="right", va="center", fontsize=8.5, color=C_NAIVE)
    ax.text(x_pos[3] + 0.07, z1 + z_off_r[pid], f"冠脉{pid}", ha="left", va="center", fontsize=8.8, color=C_NAIVE, fontweight="bold")

# Mean diamonds
ax.plot([x_pos[0], x_pos[1]], [cor_b["pct_CD69_pos"].mean(), cor_p["pct_CD69_pos"].mean()],
        "--D", color="#7B241C", lw=1.6, ms=6, alpha=0.95, zorder=5)
ax.plot([x_pos[2], x_pos[3]], [cor_b["pct_CD69_FAS_DN"].mean(), cor_p["pct_CD69_FAS_DN"].mean()],
        "--D", color="#154360", lw=1.6, ms=6, alpha=0.95, zorder=5)

ax.axvline(1.15, color="#D1D5DB", ls=":", lw=1.2)
ax.set_xticks(x_pos)
ax.set_xticklabels(["外周血\nCD69+", "冠脉斑块\nCD69+", "外周血\nCD69-FAS-", "冠脉斑块\nCD69-FAS-"], fontsize=9.2)
ax.set_xlim(-0.42, 2.76)
ax.set_ylim(-14, 118)
ax.set_yticks([0, 20, 40, 60, 80, 100])
ax.set_ylabel("冻结 C2 细胞内部占比 (%)", fontsize=10, fontweight="bold", color=C_DARK)
ax.set_title("A. 人冠脉斑块 vs 同人外周血（冻结 41 基因 C2 内部，n=3）", fontsize=11.2, fontweight="bold", color=C_DARK, pad=10)
ax.text(0.36, 108, "33.9% → 89.6%\n3/3↑  P = 0.034", ha="center", va="center", fontsize=8.8,
        color="#7B241C", fontweight="bold", bbox=dict(boxstyle="round,pad=0.25", fc="#FDEDEC", ec="#E6B0AA", lw=0.8))
ax.text(1.94, 108, "59.1% → 10.4%\n3/3↓  P = 0.054", ha="center", va="center", fontsize=8.8,
        color="#154360", fontweight="bold", bbox=dict(boxstyle="round,pad=0.25", fc="#EBF5FB", ec="#A9CCE3", lw=0.8))
ax.text(0.02, 0.025, "注：C2_LuoRule 内部亦一致（CD69+: 35.4%→84.8%, P=0.027；XCL1: 3/3↑, FDR=0.040）",
        transform=ax.transAxes, fontsize=7.9, color="#4B5563")
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.grid(axis="y", ls="--", alpha=0.3)

# -------------------------------------------------------------------------
# Panel B: Combined n=8 paired patients inside C2_LuoRule: Frozen C2b-vs-C2a
# -------------------------------------------------------------------------
ax = axes[0, 1]
luo = p2b[p2b["subset"] == "Within_C2_LuoRule"]
pairs_b = []
for cohort, tag, col, mk in [
    ("GSE196943_Coronary_3pt", "冠脉", C_COR, "o"),
    ("GSE330825_Carotid_6pt", "颈动脉", C_CAR, "s"),
]:
    sub = luo[luo["cohort"] == cohort]
    sb = sub[sub["PB"] == "Blood"].set_index("PID")
    sp = sub[sub["PB"] == "Plaque"].set_index("PID")
    for pid in sorted(set(sb.index) & set(sp.index)):
        v0 = sb.loc[pid, "mean_C2b_minus_C2a_NoCD69FAS"]
        v1 = sp.loc[pid, "mean_C2b_minus_C2a_NoCD69FAS"]
        pairs_b.append((f"{tag}{pid}", v0, v1, col, mk, tag))

# Sort by blood value and apply gentle minimum vertical spacing for left labels
pairs_b_sorted = sorted(pairs_b, key=lambda t: t[1])
label_y = {}
prev_y = -999.0
for item in pairs_b_sorted:
    yy = max(item[1], prev_y + 0.056)
    label_y[item[0]] = yy
    prev_y = yy

plotted_labels = set()
for label, v0, v1, col, mk, tag in pairs_b:
    leg = f"{tag}配对患者" if tag not in plotted_labels else None
    plotted_labels.add(tag)
    ls = "-" if v1 > v0 else "--"
    ax.plot([0, 1], [v0, v1], ls=ls, marker=mk, color=col, lw=2.1, ms=7, alpha=0.85, label=leg)
    ax.text(-0.055, label_y[label], label, ha="right", va="center", fontsize=8.2, color=col)

m0 = np.mean([x[1] for x in pairs_b])
m1 = np.mean([x[2] for x in pairs_b])
ax.plot([0, 1], [m0, m1], "-D", color=C_DARK, lw=3.0, ms=8, zorder=6, label="8 例均值")
ax.axhline(0, color="#9CA3AF", ls=":", lw=1.0)
ax.set_xticks([0, 1])
ax.set_xticklabels(["同人外周血\n(C2-like 内部)", "同人动脉斑块\n(C2-like 内部)"], fontsize=9.8)
ax.set_xlim(-0.34, 1.24)
ax.set_ylim(-0.68, 0.62)
ax.set_ylabel("冻结冠脉 C2b-vs-C2a 得分\n（去核糖体 / 去 CD69·FAS / 无 FOS·NR4A1）", fontsize=9.5, fontweight="bold", color=C_DARK)
ax.set_title("B. 跨血管 8 例配对：斑块 C2-like 整体转向冻结冠脉 C2b 程序", fontsize=11.2, fontweight="bold", color=C_DARK, pad=10)
ax.text(0.50, 0.50, "均值: -0.188 → +0.157\n7/8 例上升  配对 P = 0.0083\nBH-FDR = 0.027  (dz = +1.29)",
        ha="center", va="center", fontsize=8.8, color=C_DARK, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.3", fc="#FEF9E7", ec="#F7DC6F", lw=0.9))
ax.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#E5E7EB", fontsize=8.4)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.grid(axis="y", ls="--", alpha=0.3)

# -------------------------------------------------------------------------
# Panel C: SELL (CD62L) 8/8 down + GSE330825 Author Naive->Memory 5/5 flip
# -------------------------------------------------------------------------
ax = axes[1, 0]
# Left side (x=0..0.8): SELL (CD62L) normalized 0-100? Better: use twin axis or 2 sub-panels!
# Actually, let's plot SELL on left y-axis and Author CD8 TN->TM% cleanly using inset/split via twin or clean bar+slope!
# Even cleaner: keep Panel C purely for SELL (8/8 down) + Author Naive% (5/5 down) on clean dual y-axes?
# No, dual y-axes confuse readers! Let's show GSE330825 Author Naive vs Memory inside C2_LuoRule (5/5 flip, % scale)
# AND add a clean callout box for SELL 8/8 down (P=0.0035, FDR=0.022) & LEF1 7/8 down!
# Wait: better yet, plot SELL (8/8 down) directly on the left HALF of Panel C and put exact values cleanly?
# Let's make Panel C a super crisp paired slope plot of SELL (CD62L) across all 8 patients (8/8 DOWN, P=0.0035, FDR=0.022)
# AND put the 5/5 Author Naive->Memory stacked bar right next to it? No — let's split Panel C's gridspec slot cleanly!
ax.set_visible(False)
gs_c = axes[1, 0].get_subplotspec().subgridspec(1, 2, wspace=0.36)
ax_c1 = fig.add_subplot(gs_c[0, 0])
ax_c2 = fig.add_subplot(gs_c[0, 1])

# C1: SELL (CD62L) in n=8 paired C2_LuoRule
sell_pairs = []
for cohort, tag, col, mk in [
    ("GSE196943_Coronary_3pt", "冠脉", C_COR, "o"),
    ("GSE330825_Carotid_6pt", "颈动脉", C_CAR, "s"),
]:
    sub = luo[luo["cohort"] == cohort]
    sb = sub[sub["PB"] == "Blood"].set_index("PID")
    sp = sub[sub["PB"] == "Plaque"].set_index("PID")
    for pid in sorted(set(sb.index) & set(sp.index)):
        v0 = sb.loc[pid, "mean_g_SELL"]
        v1 = sp.loc[pid, "mean_g_SELL"]
        sell_pairs.append((pid, v0, v1, col, mk))
        ax_c1.plot([0, 1], [v0, v1], "-", marker=mk, color=col, lw=1.9, ms=6.2, alpha=0.85)
m0_s = np.mean([x[1] for x in sell_pairs])
m1_s = np.mean([x[2] for x in sell_pairs])
ax_c1.plot([0, 1], [m0_s, m1_s], "-D", color=C_DARK, lw=2.8, ms=7, zorder=6)
ax_c1.set_xticks([0, 1])
ax_c1.set_xticklabels(["外周血", "动脉斑块"], fontsize=9.2)
ax_c1.set_xlim(-0.22, 1.22)
ax_c1.set_ylim(-0.08, 1.92)
ax_c1.set_ylabel("SELL (CD62L) log1p(CP10K)", fontsize=9.2, fontweight="bold", color=C_DARK)
ax_c1.set_title("C1. 初始归巢开关 SELL\n(跨血管 8 例 C2-like)", fontsize=10.2, fontweight="bold", color=C_DARK, pad=8)
ax_c1.text(0.5, 1.72, "8/8 全部下降\nP = 0.0035, FDR = 0.022", ha="center", va="center", fontsize=8.3,
           color="#154360", fontweight="bold", bbox=dict(boxstyle="round,pad=0.22", fc="#EBF5FB", ec="#A9CCE3", lw=0.8))
ax_c1.spines["top"].set_visible(False)
ax_c1.spines["right"].set_visible(False)
ax_c1.grid(axis="y", ls="--", alpha=0.3)

# C2: GSE330825 n=5 Author Naive vs Memory inside C2_LuoRule
car_luo = luo[luo["cohort"] == "GSE330825_Carotid_6pt"]
cb = car_luo[car_luo["PB"] == "Blood"].set_index("PID")
cp = car_luo[car_luo["PB"] == "Plaque"].set_index("PID")
pids_c = ["A", "B", "C", "E", "F"]
for pid in pids_c:
    # Author CD8 TM + Tc1DM (%)
    y0 = cb.loc[pid, "pct_author_CD8_TM"] + cb.loc[pid, "pct_author_CD8_Tc1DM"]
    y1 = cp.loc[pid, "pct_author_CD8_TM"] + cp.loc[pid, "pct_author_CD8_Tc1DM"]
    ax_c2.plot([0, 1], [y0, y1], "-s", color=C_MEM, lw=2.0, ms=6.2, alpha=0.86)
    if pid == "E":
        ax_c2.text(-0.06, y0, "E,F", ha="right", va="center", fontsize=8.2, color=C_MEM)
    elif pid != "F":
        ax_c2.text(-0.06, y0, pid, ha="right", va="center", fontsize=8.2, color=C_MEM)
m0_m = np.mean([cb.loc[p, "pct_author_CD8_TM"] + cb.loc[p, "pct_author_CD8_Tc1DM"] for p in pids_c])
m1_m = np.mean([cp.loc[p, "pct_author_CD8_TM"] + cp.loc[p, "pct_author_CD8_Tc1DM"] for p in pids_c])
ax_c2.plot([0, 1], [m0_m, m1_m], "-D", color=C_DARK, lw=2.8, ms=7, zorder=6)
ax_c2.set_xticks([0, 1])
ax_c2.set_xticklabels(["外周血", "颈动脉斑块"], fontsize=9.2)
ax_c2.set_xlim(-0.26, 1.22)
ax_c2.set_ylim(-5, 124)
ax_c2.set_ylabel("原作者注释 记忆/活化占比 (%)", fontsize=9.2, fontweight="bold", color=C_DARK)
ax_c2.set_title("C2. 独立注释 初始→记忆反转\n(GSE330825 5 例 C2-like)", fontsize=10.2, fontweight="bold", color=C_DARK, pad=8)
ax_c2.text(0.5, 112, "24.1% → 89.7% (5/5↑)\nP = 0.011 (纯初始 76%→10%)", ha="center", va="center", fontsize=8.1,
           color="#7E5109", fontweight="bold", bbox=dict(boxstyle="round,pad=0.22", fc="#FEF5E7", ec="#F5CBA7", lw=0.8))
ax_c2.spines["top"].set_visible(False)
ax_c2.spines["right"].set_visible(False)
ax_c2.grid(axis="y", ls="--", alpha=0.3)

# -------------------------------------------------------------------------
# Panel D: GSE330825 6-Patient Human Plaque Paired TRA+TRB scTCR Sharing
# -------------------------------------------------------------------------
ax = axes[1, 1]
tcr = p4a[(p4a["scope"] == "All_BloodPlusPlaque") & (p4a["c2_definition"] == "is_C2_LuoRule")].copy()
tcr_plq = p4a[(p4a["scope"] == "Plaque_Only") & (p4a["c2_definition"] == "is_C2_LuoRule")].set_index("PID")
tcr = tcr.set_index("PID").loc[["A", "B", "C", "D", "E", "F"]]

x = np.arange(6)
w = 0.27
obs_all = tcr["n_shared_c2_and_eff_clones"].to_numpy(dtype=float)
exp_all = tcr["perm2000_expected_shared"].to_numpy(dtype=float)
obs_plq = tcr_plq.loc[["A", "B", "C", "D", "E", "F"], "n_shared_c2_and_eff_clones"].to_numpy(dtype=float)

b1 = ax.bar(x - w, obs_plq, width=w, color=C_COR, alpha=0.90, label="纯斑块内共享克隆数 (4/6 例检出)")
b2 = ax.bar(x, obs_all, width=w, color=C_CAR, alpha=0.90, label="血+斑块联合共享克隆数 (6/6 例检出)")
b3 = ax.bar(x + w, exp_all, width=w, color="#BDC3C7", edgecolor="#7F8C8D", hatch="//", label="克隆大小保序置换随机期望 (2000次)")

for i, pid in enumerate(["A", "B", "C", "D", "E", "F"]):
    tot_c2 = int(tcr.loc[pid, "n_expanded_c2_clones"])
    sh = int(obs_all[i])
    pv = tcr.loc[pid, "perm2000_p_ge"]
    top_y = max(obs_plq[i], obs_all[i], exp_all[i])
    ax.text(x[i], top_y + 0.7, f"{sh}/{tot_c2}\n(P={pv:.2f})", ha="center", va="bottom", fontsize=7.9, color=C_DARK)

ax.set_xticks(x)
ax.set_xticklabels([f"患者 {p}" for p in ["A", "B", "C", "D", "E", "F"]], fontsize=9.5)
ax.set_ylim(0, 31.5)
ax.set_ylabel("C2-like 与效应杀伤共享 TCR 克隆数", fontsize=9.8, fontweight="bold", color=C_DARK)
ax.set_title("D. 6 例人颈动脉斑块多患者单细胞 TCR 克隆共享与诚实边界", fontsize=11.2, fontweight="bold", color=C_DARK, pad=10)
ax.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#E5E7EB", fontsize=8.0)
ax.text(0.50, 0.72,
        "多患者复现：补足原 N=1 主动脉夹层局限\n诚实边界：6/6 例置换 P = 0.37~0.99\n（支持谱系相连，但非选择性超额富集）",
        transform=ax.transAxes, fontsize=8.0, color="#4B5563",
        bbox=dict(boxstyle="round,pad=0.3", fc="#F8F9FA", ec="#D1D5DB", lw=0.8))
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.grid(axis="y", ls="--", alpha=0.3)

out_png = FIG / "Fig_Paired_Blood_vs_Plaque_and_6Pt_TCR_v1.png"
fig.savefig(out_png, dpi=300)
plt.close(fig)
print("Saved:", out_png)
