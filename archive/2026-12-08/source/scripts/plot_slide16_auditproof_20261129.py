# -*- coding: utf-8 -*-
"""Generate a clean, 100% audit-proof 4-panel Chinese figure for Slide 16:
  Panel A: TCF7 project-adapted rule SELL (CD62L) 8/8 DOWN (with exact nB/nP cell counts)
  Panel B: Coronary GSE196943 (n=3) R7frozen CD69 RNA % (raw & 1500-UMI downsampled) + honest Carotid contrast note
  Panel C: All CD8 R7frozen % (8 down, 1 tie) + Carotid author Memory/Activated % (5/5 up, baseline B=80% shown)
  Panel D: GSE330825 6-patient strict CD8 scTCR sharing (4/6 plaque, 6/6 combined, perm P=0.36-0.99) + 77 shared clones & 5 unstable/stable boundaries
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
TAB_V1 = ROOT / "results" / "PAIRED_BLOOD_PLAQUE_TCR_VALIDATION_20261129_v1" / "tables"
TAB_V2 = ROOT / "results" / "PAIRED_BLOOD_PLAQUE_DECONFOUNDED_20261129_v2" / "tables"
FIG_OUT = ROOT / "results" / "PAIRED_BLOOD_PLAQUE_DECONFOUNDED_20261129_v2" / "figures"
FIG_OUT.mkdir(parents=True, exist_ok=True)

p2b = pd.read_csv(TAB_V1 / "P2b_PerPatient_Plaque_vs_Blood_Values.csv")
p4a = pd.read_csv(TAB_V1 / "P4a_GSE330825_6Patients_TCR_C2_Effector_Sharing.csv")
d1b = pd.read_csv(TAB_V2 / "D1b_PerPatient_Depth_And_Counts.csv")
d4b = pd.read_csv(TAB_V2 / "D4b_Coronary_Downsampled1500UMI_PerPatient.csv")

C_COR = "#C0392B"
C_CAR = "#2471A3"
C_MEM = "#D35400"
C_DARK = "#1F2937"

fig = plt.figure(figsize=(14.8, 9.2), dpi=300)
fig.patch.set_facecolor("white")
gs = fig.add_gridspec(2, 2, left=0.065, right=0.975, top=0.935, bottom=0.075, wspace=0.27, hspace=0.36)

# -------------------------------------------------------------------------
# Panel A: SELL (CD62L) in TCF7 project-adapted rule (8/8 DOWN, with nB/nP)
# -------------------------------------------------------------------------
ax = fig.add_subplot(gs[0, 0])
luo = p2b[p2b["subset"] == "Within_C2_LuoRule"]
pairs_a = []
for coh, tag, col, mk in [
    ("GSE196943_Coronary_3pt", "冠脉", C_COR, "o"),
    ("GSE330825_Carotid_6pt", "颈动脉", C_CAR, "s"),
]:
    sub = luo[luo["cohort"] == coh]
    sb = sub[sub["PB"] == "Blood"].set_index("PID")
    sp = sub[sub["PB"] == "Plaque"].set_index("PID")
    for pid in sorted(set(sb.index) & set(sp.index)):
        nb, np_ = int(sb.loc[pid, "n_cells"]), int(sp.loc[pid, "n_cells"])
        pairs_a.append((f"{tag}{pid} ({nb}/{np_})", sb.loc[pid, "mean_g_SELL"], sp.loc[pid, "mean_g_SELL"], col, mk, tag))

# Stagger left labels gently so zero overlap
pairs_sorted = sorted(pairs_a, key=lambda t: t[1])
ly = {}
prev = -99.0
for item in pairs_sorted:
    yy = max(item[1], prev + 0.115)
    ly[item[0]] = yy
    prev = yy

plotted = set()
for lbl, v0, v1, col, mk, tag in pairs_a:
    leg = f"{tag}配对" if tag not in plotted else None
    plotted.add(tag)
    ax.plot([0, 1], [v0, v1], "-", marker=mk, color=col, lw=2.0, ms=6.8, alpha=0.88, label=leg)
    ax.text(-0.055, ly[lbl], lbl, ha="right", va="center", fontsize=7.9, color=col)

m0 = np.mean([x[1] for x in pairs_a])
m1 = np.mean([x[2] for x in pairs_a])
ax.plot([0, 1], [m0, m1], "-D", color=C_DARK, lw=2.8, ms=7.2, zorder=6, label="8 例均值")
ax.set_xticks([0, 1])
ax.set_xticklabels(["同人外周血\n(TCF7 适配规则)", "同人动脉斑块\n(TCF7 适配规则)"], fontsize=9.4)
ax.set_xlim(-0.56, 1.24)
ax.set_ylim(-0.08, 1.98)
ax.set_ylabel("SELL (CD62L) 表达 log1p(CP10K)", fontsize=9.6, fontweight="bold", color=C_DARK)
ax.set_title("A. 跨血管 8 例最一致变化：循环归巢基因 SELL 全部降低", fontsize=11.0, fontweight="bold", color=C_DARK, pad=9)
ax.text(0.62, 1.72, "均值: 1.094 → 0.361\n8/8 全部下降 (P=0.0035, q=0.022)\n精确符号翻转 P=0.0078",
        ha="center", va="center", fontsize=8.3, color="#154360", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.26", fc="#EBF5FB", ec="#A9CCE3", lw=0.85))
ax.legend(loc="lower left", frameon=True, facecolor="white", edgecolor="#E5E7EB", fontsize=8.0)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.grid(axis="y", ls="--", alpha=0.3)

# -------------------------------------------------------------------------
# Panel B: Coronary GSE196943 (n=3) CD69 RNA % (Raw + 1500-UMI Downsampled)
# -------------------------------------------------------------------------
ax = fig.add_subplot(gs[0, 1])
cor_r7 = p2b[(p2b["cohort"] == "GSE196943_Coronary_3pt") & (p2b["subset"] == "Within_C2_R7frozen")]
cb_r7 = cor_r7[cor_r7["PB"] == "Blood"].set_index("PID")
cp_r7 = cor_r7[cor_r7["PB"] == "Plaque"].set_index("PID")
ds_r7 = d4b[d4b["stratum"] == "Downsampled1500_R7frozen"]
ds_b = ds_r7[ds_r7["PB"] == "Blood"].set_index("PID")
ds_p = ds_r7[ds_r7["PB"] == "Plaque"].set_index("PID")

x_b = [0.0, 0.72, 1.62, 2.34]
yoff_raw = {"F": 0.0, "K": 2.6, "J": -2.8}
ds_vals = sorted([(ds_b.loc[p, "is_CD69_pos"], p) for p in ["F", "J", "K"]])
yoff_ds = {}
prev_ds = -99.0
for val, p in ds_vals:
    yy = max(val, prev_ds + 6.5)
    yoff_ds[p] = yy - val
    prev_ds = yy
for pid in ["F", "J", "K"]:
    nb, np_ = int(cb_r7.loc[pid, "n_cells"]), int(cp_r7.loc[pid, "n_cells"])
    y0, y1 = cb_r7.loc[pid, "pct_CD69_pos"], cp_r7.loc[pid, "pct_CD69_pos"]
    ax.plot([x_b[0], x_b[1]], [y0, y1], "-o", color=C_COR, lw=2.3, ms=7.2, alpha=0.88)
    ax.text(x_b[0] - 0.07, y0 + yoff_raw[pid], f"冠脉{pid}({nb}/{np_})", ha="right", va="center", fontsize=8.0, color=C_COR, fontweight="bold")
    ax.text(x_b[1] + 0.06, y1, f"{y1:.0f}%", ha="left", va="center", fontsize=8.2, color=C_COR)

    z0, z1 = ds_b.loc[pid, "is_CD69_pos"], ds_p.loc[pid, "is_CD69_pos"]
    ax.plot([x_b[2], x_b[3]], [z0, z1], "-s", color="#8E44AD", lw=2.2, ms=6.8, alpha=0.88)
    ax.text(x_b[2] - 0.07, z0 + yoff_ds[pid], f"{z0:.0f}%", ha="right", va="center", fontsize=8.0, color="#6C3483")
    ax.text(x_b[3] + 0.06, z1, f"冠脉{pid}({z1:.0f}%)", ha="left", va="center", fontsize=8.0, color="#6C3483", fontweight="bold")

ax.axvline(1.17, color="#D1D5DB", ls=":", lw=1.2)
ax.set_xticks(x_b)
ax.set_xticklabels(["外周血\n(原始矩阵)", "冠脉斑块\n(原始矩阵)", "外周血\n(1500-UMI均等)", "冠脉斑块\n(1500-UMI均等)"], fontsize=8.8)
ax.set_xlim(-0.62, 2.98)
ax.set_ylim(-14, 120)
ax.set_yticks([0, 20, 40, 60, 80, 100])
ax.set_ylabel("冻结 41 基因 C2 内 CD69 RNA 检出率 (%)", fontsize=9.4, fontweight="bold", color=C_DARK)
ax.set_title("B. 人冠脉 3 例配对 CD69 RNA 跃迁（附均等抽样与颈动脉对照）", fontsize=10.8, fontweight="bold", color=C_DARK, pad=9)
ax.text(0.36, 109, "33.9% → 89.6%\n3/3↑ (P=0.034, q=0.163)", ha="center", va="center", fontsize=8.2,
        color="#7B241C", fontweight="bold", bbox=dict(boxstyle="round,pad=0.22", fc="#FDEDEC", ec="#E6B0AA", lw=0.8))
ax.text(1.98, 109, "9.3% → 70.1%\n3/3↑ (P=0.014, 除深度差)", ha="center", va="center", fontsize=8.2,
        color="#5B2C6F", fontweight="bold", bbox=dict(boxstyle="round,pad=0.22", fc="#F5EEF8", ec="#D2B4DE", lw=0.8))
ax.text(0.02, 0.025, "边界说明：颈动脉 GSE330825 同规则 CD69 为 80.9%→78.6% (P=0.87) 无同趋势；外部分析为 RNA 而非蛋白门控",
        transform=ax.transAxes, fontsize=7.6, color="#4B5563")
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.grid(axis="y", ls="--", alpha=0.3)

# -------------------------------------------------------------------------
# Panel C: Split subgrid — C1 All CD8 R7frozen % (8 down, 1 tie) & C2 Carotid Author Memory %
# -------------------------------------------------------------------------
gs_c = gs[1, 0].subgridspec(1, 2, wspace=0.36)
ax_c1 = fig.add_subplot(gs_c[0, 0])
ax_c2 = fig.add_subplot(gs_c[0, 1])

# C1: All Strict CD8 R7frozen % (n=9: 8 down, 1 tie [Car_D: 0% -> 0%])
all9 = p2b[p2b["subset"] == "All_Strict_CD8"]
vals_c1 = []
for coh, col, mk in [("GSE196943_Coronary_3pt", C_COR, "o"), ("GSE330825_Carotid_6pt", C_CAR, "s")]:
    sub = all9[all9["cohort"] == coh]
    sb = sub[sub["PB"] == "Blood"].set_index("PID")
    sp = sub[sub["PB"] == "Plaque"].set_index("PID")
    for pid in sorted(set(sb.index) & set(sp.index)):
        v0, v1 = sb.loc[pid, "pct_C2_R7frozen"], sp.loc[pid, "pct_C2_R7frozen"]
        vals_c1.append((v0, v1))
        ls = ":" if (v0 == 0 and v1 == 0) else "-"
        ax_c1.plot([0, 1], [v0, v1], ls=ls, marker=mk, color=col, lw=1.8, ms=5.8, alpha=0.85)
ax_c1.plot([0, 1], [np.mean([x[0] for x in vals_c1]), np.mean([x[1] for x in vals_c1])], "-D", color=C_DARK, lw=2.6, ms=6.5, zorder=6)
ax_c1.set_xticks([0, 1])
ax_c1.set_xticklabels(["外周血", "动脉斑块"], fontsize=9.0)
ax_c1.set_xlim(-0.22, 1.22)
ax_c1.set_ylim(-4, 78)
ax_c1.set_ylabel("全 CD8 中 41 基因模型判阳 (%)", fontsize=9.0, fontweight="bold", color=C_DARK)
ax_c1.set_title("C1. 全 CD8 早期占比\n(跨血管 9 例：8 降 1 平)", fontsize=9.9, fontweight="bold", color=C_DARK, pad=8)
ax_c1.text(0.5, 67, "21.7% → 3.3% (8↓/1=)\n配对 P=0.034, q=0.074\n去平局符号 P=0.0078",
           ha="center", va="center", fontsize=7.6, color="#154360", fontweight="bold",
           bbox=dict(boxstyle="round,pad=0.22", fc="#EBF5FB", ec="#A9CCE3", lw=0.8))
ax_c1.spines["top"].set_visible(False)
ax_c1.spines["right"].set_visible(False)
ax_c1.grid(axis="y", ls="--", alpha=0.3)

# C2: Carotid Author Memory/Activated % inside TCF7 adapted rule (n=5)
car_luo = luo[luo["cohort"] == "GSE330825_Carotid_6pt"]
cb = car_luo[car_luo["PB"] == "Blood"].set_index("PID")
cp = car_luo[car_luo["PB"] == "Plaque"].set_index("PID")
pids_c = ["A", "B", "C", "E", "F"]
for pid in pids_c:
    y0 = cb.loc[pid, "pct_author_CD8_TM"] + cb.loc[pid, "pct_author_CD8_Tc1DM"]
    y1 = cp.loc[pid, "pct_author_CD8_TM"] + cp.loc[pid, "pct_author_CD8_Tc1DM"]
    ax_c2.plot([0, 1], [y0, y1], "-s", color=C_MEM, lw=2.0, ms=6.0, alpha=0.86)
    if pid == "E":
        ax_c2.text(-0.07, y0, "E,F", ha="right", va="center", fontsize=8.0, color=C_MEM)
    elif pid != "F":
        ax_c2.text(-0.07, y0, pid, ha="right", va="center", fontsize=8.0, color=C_MEM)
m0_m = np.mean([cb.loc[p, "pct_author_CD8_TM"] + cb.loc[p, "pct_author_CD8_Tc1DM"] for p in pids_c])
m1_m = np.mean([cp.loc[p, "pct_author_CD8_TM"] + cp.loc[p, "pct_author_CD8_Tc1DM"] for p in pids_c])
ax_c2.plot([0, 1], [m0_m, m1_m], "-D", color=C_DARK, lw=2.6, ms=6.5, zorder=6)
ax_c2.set_xticks([0, 1])
ax_c2.set_xticklabels(["外周血", "颈动脉斑块"], fontsize=9.0)
ax_c2.set_xlim(-0.28, 1.22)
ax_c2.set_ylim(-5, 126)
ax_c2.set_ylabel("作者注释 记忆/活化占比 (%)", fontsize=9.0, fontweight="bold", color=C_DARK)
ax_c2.set_title("C2. 颈动脉部位组成差\n(适配规则内, n=5)", fontsize=9.9, fontweight="bold", color=C_DARK, pad=8)
ax_c2.text(0.5, 113, "24.1% → 89.7% (5/5↑, P=0.011)\n注: 患者B血液基线已80%\n反映部位细胞构成差",
           ha="center", va="center", fontsize=7.4, color="#7E5109", fontweight="bold",
           bbox=dict(boxstyle="round,pad=0.20", fc="#FEF5E7", ec="#F5CBA7", lw=0.8))
ax_c2.spines["top"].set_visible(False)
ax_c2.spines["right"].set_visible(False)
ax_c2.grid(axis="y", ls="--", alpha=0.3)

# -------------------------------------------------------------------------
# Panel D: GSE330825 6-Patient Strict CD8 scTCR + Explicit Boundaries
# -------------------------------------------------------------------------
ax = fig.add_subplot(gs[1, 1])
tcr = p4a[(p4a["scope"] == "All_BloodPlusPlaque") & (p4a["c2_definition"] == "is_C2_LuoRule")].set_index("PID").loc[["A", "B", "C", "D", "E", "F"]]
tcr_plq = p4a[(p4a["scope"] == "Plaque_Only") & (p4a["c2_definition"] == "is_C2_LuoRule")].set_index("PID").loc[["A", "B", "C", "D", "E", "F"]]

x = np.arange(6)
w = 0.27
obs_plq = tcr_plq["n_shared_c2_and_eff_clones"].to_numpy(dtype=float)
obs_all = tcr["n_shared_c2_and_eff_clones"].to_numpy(dtype=float)
exp_all = tcr["perm2000_expected_shared"].to_numpy(dtype=float)

ax.bar(x - w, obs_plq, width=w, color=C_COR, alpha=0.90, label="纯斑块内共享 (适配 4/6; 41g模型 2/6)")
ax.bar(x, obs_all, width=w, color=C_CAR, alpha=0.90, label="血+斑块联合共享 (6/6 例检出)")
ax.bar(x + w, exp_all, width=w, color="#BDC3C7", edgecolor="#7F8C8D", hatch="//", label="保序置换随机期望 (2000次)")

for i, pid in enumerate(["A", "B", "C", "D", "E", "F"]):
    tot_c2 = int(tcr.loc[pid, "n_expanded_c2_clones"])
    sh = int(obs_all[i])
    pv = tcr.loc[pid, "perm2000_p_ge"]
    top_y = max(obs_plq[i], obs_all[i], exp_all[i])
    ax.text(x[i], top_y + 0.7, f"{sh}/{tot_c2}\n(P={pv:.2f})", ha="center", va="bottom", fontsize=7.8, color=C_DARK)

ax.set_xticks(x)
ax.set_xticklabels([f"患者 {p}" for p in ["A", "B", "C", "D", "E", "F"]], fontsize=9.3)
ax.set_ylim(0, 33.5)
ax.set_ylabel("C2-like 与效应 CD8 共享 TCR 克隆数", fontsize=9.5, fontweight="bold", color=C_DARK)
ax.set_title("D. 6 例人颈动脉斑块多患者单细胞 TCR 与证据边界", fontsize=11.0, fontweight="bold", color=C_DARK, pad=9)
ax.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#E5E7EB", fontsize=7.8)
ax.text(0.49, 0.71,
        "严格 CD8 带配对 TCR: 2,337 (斑块 1,768)\n"
        "• 置换 P=0.37~0.99: 共存非超额富集\n"
        "• 77 共有克隆 C2b 评分: 3升3降 (Δ=+0.002)\n"
        "• 5 对稳/不稳区 C2b 评分: P=0.59, q=0.78",
        transform=ax.transAxes, fontsize=7.7, color="#374151",
        bbox=dict(boxstyle="round,pad=0.28", fc="#F8F9FA", ec="#D1D5DB", lw=0.8))
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.grid(axis="y", ls="--", alpha=0.3)

out_png = FIG_OUT / "Fig_Slide16_Paired_AuditProof_v2.png"
fig.savefig(out_png, dpi=300)
plt.close(fig)
print("Saved:", out_png)
