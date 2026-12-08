# -*- coding: utf-8 -*-
"""Generate three audit-compliant Chinese figures for v3 revision:
  1. Fig1_Bulk6Cohorts_Revised_v3.png/.pdf (fixed B1 15,973 CD8 denominator + honest Bulk wording)
  2. Fig2_Coronary_GeoMx_Revised_v3.png/.pdf
  3. Fig3_Visium_Spatial_Revised_v3.png/.pdf (intact 4x5 block-mean Spearman + B=9,999 permutation)
"""

import gzip
from pathlib import Path

import matplotlib as mpl
import matplotlib.font_manager as fm
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
import pandas as pd
from PIL import Image

ROOT = Path(r"C:\Users\CYZ20\Documents\单细胞测序")
BASE = ROOT / "results" / "PLAQUE_BULK_AND_SPATIAL_REVISED_20261128_v3"
TAB = BASE / "tables"
FIG = BASE / "figures"
FIG.mkdir(parents=True, exist_ok=True)
V1_SPAT_DL = ROOT / "results" / "PLAQUE_SPATIAL_VALIDATION_20261128_v1" / "downloads"

INK = "#111827"
MUTED = "#4B5563"
RULE = "#CBD5E1"
RED = "#C2410C"
CRIMSON = "#B91C1C"
TEAL = "#0F766E"
BLUE = "#1D4E89"
AMBER = "#D97706"
SLATE = "#94A3B8"


def setup_fonts():
    for fp in (r"C:\Windows\Fonts\msyh.ttc", r"C:\Windows\Fonts\msyhbd.ttc"):
        if Path(fp).exists():
            fm.fontManager.addfont(fp)
    mpl.rcParams["font.family"] = "sans-serif"
    mpl.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
    mpl.rcParams["axes.unicode_minus"] = False
    mpl.rcParams["pdf.fonttype"] = 42
    mpl.rcParams["ps.fonttype"] = 42


def style_ax(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color("#64748B")
    ax.spines["bottom"].set_color("#64748B")
    ax.tick_params(colors=INK, labelsize=8.8)


def fmt_p(p):
    if not np.isfinite(p):
        return "NA"
    if p < 1e-4:
        return f"{p:.1e}"
    if p < 0.001:
        return f"{p:.4f}"
    return f"{p:.3f}"


# ===================== FIG 1: BULK + NICHE REVISED v3 =====================

def make_fig1(b1, b2, b3, b4):
    fig = plt.figure(figsize=(16.4, 11.2), facecolor="white")
    fig.text(0.04, 0.962, "公开斑块 Bulk 队列（6 队列）与冠脉 26 例全组织生态位修订总览 (v3)",
             fontsize=16.2, fontweight="bold", color=INK)
    fig.text(0.04, 0.933,
             "修订：B1 补齐 188 个 CD8_ISG（总分母 15,973）；GSE163154 仅示方向不引 P；GSE43292 对照为远段完整血管 (Stary I–II)；并列展示 T25 与两版 E2",
             fontsize=9.6, color=MUTED)
    fig.add_artist(plt.Line2D([0.04, 0.96], [0.918, 0.918], color=RULE, lw=0.9, transform=fig.transFigure))

    # Panel A: Score sensitivity
    axA = fig.add_axes([0.185, 0.545, 0.34, 0.315])
    style_ax(axA)
    cohort_order = [
        ("GSE43292", "GSE43292 (32对)\n斑块 vs 远段完整(Stary I–II)"),
        ("GSE100927_All", "GSE100927 (69 vs 35)\n粥样 vs 对照 (T25用24基因)"),
        ("GSE28829", "GSE28829 (16 vs 13)\n晚期 vs 早期斑块"),
        ("GSE163154", "GSE163154 (43段/24例)\nIPH vs non-IPH [仅示方向]"),
        ("GSE120521", "GSE120521 (4对)\n破裂/不稳定 vs 稳定区"),
        ("GSE21545_Plaque", "GSE21545 斑块 (25 vs 101)\n术后随访缺血事件"),
    ]
    y_pos = np.arange(len(cohort_order))[::-1]
    axA.axvline(0, color="#94A3B8", ls="--", lw=1.0, zorder=1)
    offsets = [0.27, 0.09, -0.09, -0.27]
    series = [
        ("E1_Frozen41g_Raw", CRIMSON, "o", "原始 41 基因 E1（权重偏负）"),
        ("T25_Balance", BLUE, "s", "T 相关平衡评分 T25 (9正16负)"),
        ("E2_A_Balance", TEAL, "^", "E2_A（含 LTB/CCL5/GZMA）"),
        ("E2_B_Balance", AMBER, "D", "E2_B（含 CD27/GZMH/CX3CR1）"),
    ]
    for off, (ep, col, mk, lab) in zip(offsets, series):
        for yi, (cid, _) in zip(y_pos, cohort_order):
            sub = b2[(b2["cohort"] == cid) & (b2["endpoint"] == ep)]
            if len(sub) == 0:
                continue
            row = sub.iloc[0]
            xv = float(row["effect_d"])
            pv = row["p_ttest"]
            is_desc = row["inference_status"] != "Inferential_PatientLevel"
            sig = (not is_desc) and np.isfinite(pv) and (pv < 0.05)
            fc = "#CBD5E1" if is_desc else (col if sig else "white")
            ec = "#64748B" if is_desc else col
            axA.plot([0, xv], [yi + off, yi + off], color=ec, lw=1.1, alpha=0.45, zorder=2)
            axA.scatter([xv], [yi + off], s=48, marker=mk, facecolors=fc, edgecolors=ec, linewidths=1.4, zorder=4)
        axA.scatter([], [], s=46, marker=mk, facecolors=col, edgecolors=col, label=lab)
    axA.set_yticks(y_pos)
    axA.set_yticklabels([lbl for _, lbl in cohort_order], fontsize=8.1)
    axA.set_xlim(-3.75, 0.95)
    axA.set_ylim(-0.6, 5.75)
    axA.set_xlabel("标准化效应量（Cohen d / 配对 dz）", fontsize=9.0)
    axA.set_title("A. Bulk 评分对基因选法与权重高度敏感", fontsize=10.8, fontweight="bold", loc="left", pad=8)
    axA.legend(loc="lower left", fontsize=7.5, frameon=True, facecolor="white", edgecolor=RULE)
    axA.text(-3.65, 5.42, "实心=P<0.05；空心=ns；灰标=GSE163154未引P", fontsize=7.8, color=MUTED)

    # Panel B
    axB = fig.add_axes([0.585, 0.545, 0.375, 0.315])
    style_ax(axB)
    lesion5 = ["GSE43292", "GSE100927_All", "GSE28829", "GSE163154", "GSE120521"]
    lesion5_lbl = ["GSE43292\n(32对)", "GSE100927\n(104例)", "GSE28829\n(29例)", "GSE163154\n(43段/24例\n仅示方向)", "GSE120521\n(4对)"]
    eps_B = [
        ("EarlyMem7_A", "早期记忆 RNA (A)", BLUE),
        ("EffCyto7_A", "效应杀伤 RNA (A)", CRIMSON),
        ("Stromal_IL7_CCL21_CXCL12", "基质 IL7/CCL21/CXCL12", TEAL),
        ("Ctrl_CD8_AB", "CD8A/CD8B", AMBER),
    ]
    x_idx = np.arange(len(lesion5))
    bw = 0.19
    axB.axhline(0, color="#94A3B8", ls="--", lw=0.9)
    for k, (ep, lab, col) in enumerate(eps_B):
        vals, ps, is_descs = [], [], []
        for cid in lesion5:
            r = b2[(b2["cohort"] == cid) & (b2["endpoint"] == ep)].iloc[0]
            vals.append(float(r["diff_case_minus_ctrl"]))
            ps.append(r["p_ttest"])
            is_descs.append(r["inference_status"] != "Inferential_PatientLevel")
        xpos = x_idx + (k - 1.5) * bw
        bars = axB.bar(xpos, vals, width=bw * 0.9, color=col, alpha=0.86, label=lab, edgecolor="none")
        for bar, bx, bv, bp, desc in zip(bars, xpos, vals, ps, is_descs):
            if desc:
                bar.set_alpha(0.45)
                bar.set_hatch("//")
                bar.set_edgecolor(col)
            elif np.isfinite(bp):
                star = "***" if bp < 0.001 else ("**" if bp < 0.01 else ("*" if bp < 0.05 else ""))
                if star:
                    axB.text(bx, bv + 0.03, star, ha="center", va="bottom", fontsize=8.0, color=col, fontweight="bold")
    axB.set_xticks(x_idx)
    axB.set_xticklabels(lesion5_lbl, fontsize=8.2)
    axB.set_ylim(-0.05, 1.58)
    axB.set_ylabel("病变组 − 对照组 (Δz)", fontsize=9.0)
    axB.set_title("B. 病变组织两类 RNA 信号同向升高（斜线=仅描述）", fontsize=10.8, fontweight="bold", loc="left", pad=8)
    axB.legend(loc="upper left", ncol=2, fontsize=7.6, frameon=True, facecolor="white", edgecolor=RULE)

    # Panel C1
    axC1 = fig.add_axes([0.065, 0.115, 0.195, 0.305])
    style_ax(axC1)
    piv43 = b4.pivot_table(index="pair_id", columns="group", values="Stromal_IL7_CCL21_CXCL12", aggfunc="mean").dropna()
    for _, row in piv43.iterrows():
        col_l = TEAL if row["Plaque"] > row["Intact_StaryI_II"] else SLATE
        axC1.plot([0, 1], [row["Intact_StaryI_II"], row["Plaque"]], color=col_l, lw=1.0, alpha=0.55)
    axC1.scatter(np.zeros(len(piv43)), piv43["Intact_StaryI_II"], s=22, color=SLATE, zorder=3)
    axC1.scatter(np.ones(len(piv43)), piv43["Plaque"], s=22, color=TEAL, zorder=3)
    axC1.set_xticks([0, 1])
    axC1.set_xticklabels(["远段完整血管\n(Stary I–II, n=32)", "斑块\n(n=32)"], fontsize=8.4)
    axC1.set_xlim(-0.30, 1.30)
    axC1.set_ylabel("IL7 / CCL21 / CXCL12 评分 (z)", fontsize=8.8)
    axC1.set_title("C1. GSE43292 同人配对\n29/32 斑块更高 (P=2.9e-6)", fontsize=9.8, fontweight="bold", pad=8)

    # Panel C2
    axC2 = fig.add_axes([0.325, 0.115, 0.215, 0.305])
    style_ax(axC2)
    s21 = b3[b3["cohort"] == "GSE21545_Plaque"].set_index("endpoint")
    keep_s21 = [
        ("E1_Frozen41g_Raw", "41基因E1"),
        ("T25_Balance", "T25平衡"),
        ("E2_A_Balance", "E2_A平衡"),
        ("E2_B_Balance", "E2_B平衡"),
        ("EarlyMem7_A", "早期记忆7"),
        ("EffCyto7_A", "效应杀伤7"),
    ]
    sub21 = s21.loc[[k for k, _ in keep_s21]]
    yp21 = np.arange(len(keep_s21))[::-1]
    h = 0.36
    axC2.barh(yp21 + h / 2, sub21["event_rate_high"] * 100, height=h, color=BLUE, alpha=0.85, label="高分组")
    axC2.barh(yp21 - h / 2, sub21["event_rate_low"] * 100, height=h, color=SLATE, alpha=0.85, label="低分组")
    for yy, hi_v, lo_v, pv in zip(yp21, sub21["event_rate_high"] * 100, sub21["event_rate_low"] * 100, sub21["logrank_p"]):
        axC2.text(max(hi_v, lo_v) + 1.0, yy, f"P={pv:.2f}", va="center", ha="left", fontsize=7.8, color=MUTED)
    axC2.set_yticks(yp21)
    axC2.set_yticklabels([lbl for _, lbl in keep_s21], fontsize=8.2)
    axC2.set_xlim(0, 44)
    axC2.set_xlabel("术后缺血事件率 (%)", fontsize=8.8)
    axC2.set_title("C2. GSE21545 随访队列 (126例/25事件)\n按中位数分组均未检出关联", fontsize=9.6, fontweight="bold", pad=8)
    axC2.legend(loc="upper right", fontsize=7.5, frameon=True, facecolor="white", edgecolor=RULE)

    # Panel D: Coronary 26-artery niche (FIXED 15,973 CD8 denominator)
    axD = fig.add_axes([0.675, 0.115, 0.285, 0.305])
    style_ax(axD)
    sub_c2 = b1[b1["target"] == "C2_of_CD8"].copy().sort_values("perm_p").head(10).iloc[::-1]
    min_fdr_all = float(b1["BH_FDR"].min())
    nmap = {
        "Mono_CD14_CD16": "单核细胞 (CD14/16)", "Fibroblast2": "成纤维细胞 2",
        "Macro_Foamy_TREM2": "泡沫巨噬细胞 (TREM2)", "Glia": "胶质细胞",
        "BCells": "B 细胞", "CD4_Tconv": "常规 CD4 T", "CD4_Treg": "调节性 T (Treg)",
        "Mast": "肥大细胞", "Endothelium": "血管内皮", "Lymphatic": "淋巴管内皮",
        "PlasmaCells": "浆细胞", "pDC": "浆细胞样 DC", "Fibroblast1": "成纤维细胞 1",
        "NK_Innate": "NK / 固有淋巴细胞",
    }
    yp_d = np.arange(len(sub_c2))
    rhos = sub_c2["spearman_rho"].to_numpy()
    fdrs = sub_c2["BH_FDR"].to_numpy()
    axD.axvline(0, color="#94A3B8", ls="--", lw=0.9)
    axD.barh(yp_d, rhos, height=0.62, color=[TEAL if r > 0 else CRIMSON for r in rhos], alpha=0.80)
    for yy, rr, ff in zip(yp_d, rhos, fdrs):
        axD.text(rr + (0.03 if rr >= 0 else -0.03), yy, f"ρ={rr:+.2f} (q={ff:.2f})",
                 va="center", ha="left" if rr >= 0 else "right", fontsize=7.6, color=INK)
    axD.set_yticks(yp_d)
    axD.set_yticklabels([nmap.get(n, n) for n in sub_c2["niche_compartment"]], fontsize=8.0)
    axD.set_xlim(-1.05, 1.12)
    axD.set_xlabel("与冠脉 C2 占比 Spearman ρ（n=26, CD8=15,973）", fontsize=8.5)
    axD.set_title(f"D. 冠脉生态位（20组分和为分母，最小 q={min_fdr_all:.3f}）", fontsize=9.6, fontweight="bold", loc="left", pad=8)

    fig.add_artist(plt.Line2D([0.04, 0.96], [0.044, 0.044], color=RULE, lw=0.8, transform=fig.transFigure))
    fig.text(0.04, 0.017,
             "注：6 个队列回答不同临床/病变问题（GSE21545 为术后随访，GSE163154 缺同人配对号仅示方向）；组织匀浆无法区分细胞增减、迁入或单细胞表达变化，亦不足以归因于单一混杂因素。",
             fontsize=8.6, color=MUTED)
    for ext in ("png", "pdf"):
        fig.savefig(FIG / f"Fig1_Bulk6Cohorts_Revised_v3.{ext}", dpi=300 if ext == "png" else None)
    plt.close(fig)


# ===================== FIG 2: CORONARY GEOMX + CROSS-SPECIMEN SENSITIVITY v3 =====================

def make_fig2(s1, s2, s3):
    fig, axes = plt.subplots(2, 3, figsize=(17.8, 10.9))
    plt.subplots_adjust(left=0.095, right=0.982, top=0.872, bottom=0.072, wspace=0.29, hspace=0.36)

    fig.suptitle("人冠脉空间转录组（GeoMx WTA, GSE277170）与跨标本基因集敏感性修订图 (v3)",
                 fontsize=15.2, fontweight="bold", y=0.962, color=INK)
    fig.text(0.5, 0.922,
             "仅 2 例冠脉供体同时取材外膜与斑块（S461591 + S461588: Adv n=20 vs Plq n=13）；所选微区统计仅作区域探索线索，不能当作独立多患者重复",
             ha="center", fontsize=10.0, color=MUTED)

    df_imm = s1[s1["localisation"].isin(["Adventitia", "Plaque"])].copy()
    df_same = df_imm[df_imm["donor"].isin(["S461591", "S461588"])].copy()
    s2_same = s2[s2["stratum"] == "1_SameDonor_2PairedHearts_Q3"].set_index("feature")
    dpal = {"S461591": "#1B6CA8", "S461588": "#D95F02"}
    smk = {"CD45pos_CD4neg": "D", "CD45pos_CD4pos": "o"}

    # Panel A
    ax = axes[0, 0]
    style_ax(ax)
    adv_d = df_same[df_same["localisation"] == "Adventitia"]
    plq_d = df_same[df_same["localisation"] == "Plaque"]
    rng = np.random.default_rng(11)
    for xp, vals, fc in [
        (0.85, adv_d["Adventitia_Struct"].to_numpy(float), TEAL),
        (1.55, plq_d["Adventitia_Struct"].to_numpy(float), RED),
        (2.75, adv_d["MacroCore_7g"].to_numpy(float), TEAL),
        (3.45, plq_d["MacroCore_7g"].to_numpy(float), RED),
    ]:
        bp = ax.boxplot(vals, positions=[xp], widths=0.45, patch_artist=True, showfliers=False,
                        medianprops={"color": INK, "lw": 1.6}, boxprops={"lw": 1.0, "edgecolor": "#444"})
        bp["boxes"][0].set_facecolor(fc); bp["boxes"][0].set_alpha(0.30)
        ax.scatter(xp + rng.uniform(-0.12, 0.12, len(vals)), vals, s=24, color=fc, edgecolor="#fff", lw=0.4, zorder=4)
    r_a, r_m = s2_same.loc["Adventitia_Struct"], s2_same.loc["MacroCore_7g"]
    ax.text(1.2, 8.28, f"d=+{r_a['cohens_d']:.2f}\nFDR_FE={fmt_p(r_a['fdr_donor_FE'])}", ha="center", va="top", fontsize=8.2, color=TEAL, fontweight="bold")
    ax.text(3.1, 8.28, f"d={r_m['cohens_d']:.2f}\nFDR_FE={fmt_p(r_m['fdr_donor_FE'])}", ha="center", va="top", fontsize=8.2, color=RED, fontweight="bold")
    ax.set_xticks([1.2, 3.1])
    ax.set_xticklabels(["外膜结构 6 基因\n(DCN/LUM 等)", "斑块巨噬核心 7 基因\n(SPP1/TREM2 等)"], fontsize=8.8)
    ax.set_ylabel("log2(Q3 标准化表达 + 1)", fontsize=9.2)
    ax.set_ylim(2.4, 8.5)
    ax.set_title("A. 解剖正对照（2 例配对供体, 33 微区）", fontsize=10.6, fontweight="bold", pad=8)
    ax.legend(handles=[Patch(facecolor=TEAL, alpha=0.5, label="外膜 (n=20)"), Patch(facecolor=RED, alpha=0.5, label="斑块 (n=13)")],
              loc="lower left", fontsize=8.0, frameon=True, facecolor="white")
    ax.grid(axis="y", ls="--", alpha=0.25)

    # Panel B
    ax = axes[0, 1]
    style_ax(ax)
    rng = np.random.default_rng(7)
    for xp, sub_d, fc in [(1.0, adv_d, TEAL), (2.0, plq_d, RED)]:
        vals = sub_d["T25_Balance"].to_numpy(float)
        bp = ax.boxplot(vals, positions=[xp], widths=0.42, patch_artist=True, showfliers=False,
                        medianprops={"color": INK, "lw": 1.8}, boxprops={"lw": 1.0, "edgecolor": "#444"})
        bp["boxes"][0].set_facecolor(fc); bp["boxes"][0].set_alpha(0.24)
        for xj, (_, row) in zip(xp + rng.uniform(-0.13, 0.13, len(vals)), sub_d.iterrows()):
            ax.scatter(xj, row["T25_Balance"], s=44, color=dpal[row["donor"]], marker=smk[row["subset_clean"]],
                       edgecolor="#fff", lw=0.5, zorder=4)
    rt = s2_same.loc["T25_Balance"]
    ax.axhline(0, color="#94A3B8", ls=":", lw=1.0)
    ax.set_xticks([1.0, 2.0])
    ax.set_xticklabels(["外膜 Adventitia\n(n=20)", "斑块 Plaque\n(n=13)"], fontsize=9.0)
    ax.set_ylabel("T 相关早期记忆-效应平衡评分 (T25)", fontsize=9.0)
    ax.set_ylim(-0.78, 1.65)
    ax.set_title("B. T25 评分在 2 例配对供体内同向偏高", fontsize=10.6, fontweight="bold", pad=8)
    ax.text(1.5, 1.56,
            f"2 例均外膜高: S461588 (+0.30), S461591 (+0.39)\n供体 FE 名义 P={fmt_p(rt['p_donor_FE'])}, 签名组 FDR={fmt_p(rt['fdr_donor_FE'])}",
            ha="center", va="top", fontsize=8.0, color="#1E3A5F",
            bbox={"boxstyle": "round,pad=0.28", "facecolor": "#F4F8FC", "edgecolor": "#B8CFE5"})
    ax.legend(handles=[
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#1B6CA8", ms=6.5, label="S461591 (Adv 11 / Plq 10)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#D95F02", ms=6.5, label="S461588 (Adv 9 / Plq 3)"),
        Line2D([0], [0], marker="D", color="w", markerfacecolor="#555", ms=6.0, label="CD45+CD4- (含NK/髓系)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#555", ms=6.0, label="CD45+CD4+"),
    ], loc="lower left", fontsize=7.2, frameon=True, facecolor="white")
    ax.grid(axis="y", ls="--", alpha=0.25)

    # Panel C
    ax = axes[0, 2]
    style_ax(ax)
    sp_labels = [
        "冠脉 GeoMx\nS461588", "冠脉 GeoMx\nS461591",
        "冠脉 Visium\n切片 1 (PanT)", "冠脉 Visium\n切片 2 (PanT)",
        "颈动脉 Visium\n切片 1 (PanT)", "颈动脉 Visium\n切片 2 (PanT)",
    ]
    yp_c = np.arange(len(s3))[::-1]
    ax.axvline(0, color=INK, lw=0.9)
    h = 0.25
    ax.barh(yp_c + h, s3["diff_E2_A"], height=h, color=TEAL, alpha=0.85, label="E2_A (Bulk 版 7 基因)")
    ax.barh(yp_c, s3["diff_E2_B"], height=h, color=AMBER, alpha=0.85, label="E2_B (空间版 7 基因)")
    ax.barh(yp_c - h, s3["diff_T25_Balance"], height=h, color=BLUE, alpha=0.90, label="T25 平衡 (6/6 均>0)")
    for yi, (_, r) in zip(yp_c, s3.iterrows()):
        for off, col_k in [(h, "diff_E2_A"), (0, "diff_E2_B"), (-h, "diff_T25_Balance")]:
            v = float(r[col_k])
            ax.text(v + (0.012 if v >= 0 else -0.012), yi + off, f"{v:+.2f}",
                    va="center", ha="left" if v >= 0 else "right", fontsize=6.9, color=INK)
    ax.set_yticks(yp_c)
    ax.set_yticklabels(sp_labels, fontsize=8.0)
    ax.set_xlim(-0.18, 0.68)
    ax.set_xlabel("同标本内 外膜(样) 减 斑块(巨噬区) 均值差", fontsize=8.5)
    ax.set_title("C. 基因集敏感性：E2 换版变号 vs T25 6/6 同向", fontsize=10.2, fontweight="bold", pad=8)
    ax.legend(loc="lower right", fontsize=7.4, frameon=True, facecolor="white")
    ax.grid(axis="x", ls="--", alpha=0.25)

    # Panel D
    ax = axes[1, 0]
    style_ax(ax)
    feats_d = [
        ("DCN", "DCN (外膜成纤维)"), ("Adventitia_Struct", "外膜结构 6 基因"),
        ("CCL21", "CCL21 (FDR_FE=0.035)"), ("SELL", "SELL / CD62L"),
        ("TCF7", "TCF7 (早期记忆)"), ("T25_Balance", "T25 平衡 (FDR_FE=0.075)"),
        ("E2_B_Balance", "E2_B (空间版 7 基因)"), ("E2_A_Balance", "E2_A (Bulk 版 7 基因)"),
        ("EffCyto7_B", "EffCyto7_B"), ("cDC1_3g", "cDC1 (3 基因)"),
        ("CLEC9A", "CLEC9A"), ("FAS", "FAS / CD95"),
        ("MacroCore_7g", "斑块巨噬核心 7 基因"), ("TREM2", "TREM2"), ("SPP1", "SPP1 (FDR_FE=6.7e-6)"),
    ]
    sub_d = s2_same.loc[[f[0] for f in feats_d]].copy()
    sub_d["disp"] = [f[1] for f in feats_d]
    sub_d = sub_d.iloc[::-1]
    yp_d = np.arange(len(sub_d))
    ax.barh(yp_d, sub_d["cohens_d"], color=[TEAL if v > 0 else RED for v in sub_d["cohens_d"]], alpha=0.82, height=0.66)
    ax.axvline(0, color=INK, lw=1.0)
    for yi, (_, r) in enumerate(sub_d.iterrows()):
        dv = r["cohens_d"]
        p_fe = r["p_donor_FE"]
        st = "**" if p_fe < 0.01 else ("*" if p_fe < 0.05 else "")
        ax.text(dv + (0.06 if dv >= 0 else -0.06), yi, f"{dv:+.2f}{st}",
                va="center", ha="left" if dv >= 0 else "right", fontsize=7.6)
    ax.set_yticks(yp_d)
    ax.set_yticklabels(sub_d["disp"], fontsize=8.0)
    ax.set_xlim(-3.05, 2.05)
    ax.set_xlabel("同供体 Cohen d（* 供体 FE 名义 P<0.05, ** <0.01）", fontsize=8.6)
    ax.set_title("D. 冠脉同供体通路与单基因效应全景", fontsize=10.5, fontweight="bold", pad=8)
    ax.grid(axis="x", ls="--", alpha=0.25)

    # Panel E
    ax = axes[1, 1]
    style_ax(ax)
    adv_all = df_imm[df_imm["localisation"] == "Adventitia"]
    plq_all = df_imm[df_imm["localisation"] == "Plaque"]
    ax.scatter(adv_all["geneQ3_SPP1"], adv_all["geneQ3_CCL21"], s=52, color=TEAL, edgecolor="#fff", lw=0.5, label=f"外膜 (n={len(adv_all)})", zorder=4)
    ax.scatter(plq_all["geneQ3_SPP1"], plq_all["geneQ3_CCL21"], s=58, color=RED, marker="^", edgecolor="#fff", lw=0.5, label=f"斑块 (n={len(plq_all)})", zorder=5)
    rc, rs = s2_same.loc["CCL21"], s2_same.loc["SPP1"]
    ax.set_xlabel("斑块巨噬标记 SPP1 (log2 Q3)", fontsize=9.2)
    ax.set_ylabel("T 区归巢趋化因子 CCL21 (log2 Q3)", fontsize=9.2)
    ax.set_title("E. 区域信号分化：外膜 CCL21+ vs 斑块 SPP1+", fontsize=10.5, fontweight="bold", pad=8)
    ax.text(0.97, 0.96, f"2 例配对供体 FE 检验:\nCCL21: d=+{rc['cohens_d']:.2f}, FDR={fmt_p(rc['fdr_donor_FE'])}\nSPP1: d={rs['cohens_d']:.2f}, FDR={fmt_p(rs['fdr_donor_FE'])}",
            transform=ax.transAxes, ha="right", va="top", fontsize=8.0,
            bbox={"boxstyle": "round,pad=0.28", "facecolor": "#FFFDF7", "edgecolor": "#CCC"})
    ax.legend(loc="lower right", fontsize=8.2, frameon=True, facecolor="white")
    ax.grid(ls="--", alpha=0.25)

    # Panel F
    ax = axes[1, 2]
    style_ax(ax)
    cd4neg = df_imm[df_imm["subset_clean"] == "CD45pos_CD4neg"]
    s591_a = cd4neg[(cd4neg["donor"] == "S461591") & (cd4neg["localisation"] == "Adventitia")]["T25_Balance"].to_numpy(float)
    s591_p = cd4neg[(cd4neg["donor"] == "S461591") & (cd4neg["localisation"] == "Plaque")]["T25_Balance"].to_numpy(float)
    s588_a = cd4neg[(cd4neg["donor"] == "S461588") & (cd4neg["localisation"] == "Adventitia")]["T25_Balance"].to_numpy(float)
    ax.scatter([0.92, 1.08], s591_a, s=75, marker="D", color="#1B6CA8", edgecolor="#fff", lw=0.7, label="S461591 外膜 (n=2)", zorder=5)
    ax.scatter([1.0], s588_a, s=75, marker="D", color="#D95F02", edgecolor="#fff", lw=0.7, label="S461588 外膜 (n=1, 斑块=0)", zorder=5)
    ax.scatter(np.linspace(1.85, 2.15, len(s591_p)), s591_p, s=75, marker="^", color="#1B6CA8", edgecolor="#fff", lw=0.7, label="S461591 斑块 (n=5)", zorder=5)
    ax.hlines([s591_a.mean(), s591_p.mean()], [0.75, 1.75], [1.25, 2.25], colors="#1B6CA8", lw=2.0, linestyles="-")
    ax.axhline(0, color="#94A3B8", ls=":", lw=1.0)
    ax.set_xticks([1.0, 2.0])
    ax.set_xticklabels(["CD45+CD4-\n外膜 (n=3)", "CD45+CD4-\n斑块 (n=5)"], fontsize=9.0)
    ax.set_xlim(0.5, 2.5)
    ax.set_ylim(-0.35, 1.38)
    ax.set_ylabel("T25 平衡评分", fontsize=9.0)
    ax.set_title("F. CD45+CD4- 分割区核查（仅单供体描述）", fontsize=10.3, fontweight="bold", pad=8)
    ax.text(0.5, 0.96,
            "仅 S461591 一位供体同时有外膜(2)与斑块(5)\nS461588 仅 1 个外膜、无斑块；且 CD45+CD4- 含 NK/髓系\n故不作独立统计推断，仅作单供体方向描述",
            transform=ax.transAxes, ha="center", va="top", fontsize=7.6, color="#7C2D12",
            bbox={"boxstyle": "round,pad=0.28", "facecolor": "#FFF7ED", "edgecolor": "#FDBA74"})
    ax.legend(loc="lower left", fontsize=7.5, frameon=True, facecolor="white")
    ax.grid(axis="y", ls="--", alpha=0.25)

    for ext in ("png", "pdf"):
        fig.savefig(FIG / f"Fig2_Coronary_GeoMx_Revised_v3.{ext}", dpi=300 if ext == "png" else None)
    plt.close(fig)


# ===================== FIG 3: VISIUM PER-SECTION + INTACT BLOCK-MEAN SENSITIVITY v3 =====================

def make_fig3(spots, s5):
    fig = plt.figure(figsize=(18.4, 11.8), facecolor="white")
    fig.suptitle("10x Visium 空间转录组修订验证：人冠脉（GSE243179）与人颈动脉（GSE241346）(v3)",
                 fontsize=15.2, fontweight="bold", y=0.965, color=INK)
    fig.text(0.5, 0.930,
             "区域为结构/巨噬基因打分界定的分子区（需病理复核）；邻域敏感性改用完整非空空间区块均值逐块置换（4x5 网格，B=9,999）",
             ha="center", fontsize=10.0, color=MUTED)

    leg_a = [
        Patch(facecolor=TEAL, alpha=0.78, label="外膜样区域 (Adventitia-like)"),
        Patch(facecolor="#E6AB02", alpha=0.78, label="中膜样区域 (Media-like)"),
        Patch(facecolor=RED, alpha=0.78, label="巨噬细胞标志富集区 (Macro-enriched)"),
        Line2D([0], [0], marker="*", color="w", markerfacecolor="#00E5FF", markeredgecolor="#001F3F", ms=11, label="检出 CD8A/CD8B 斑点"),
    ]
    fig.legend(handles=leg_a, loc="upper center", bbox_to_anchor=(0.5, 0.908), ncol=4, fontsize=9.2, frameon=False)

    sec_specs = [
        ("GSE243179_Coronary_S1", "A1. 冠脉切片 1 (n=2,606; CD8+=9)", V1_SPAT_DL / "gse243179" / "GSM7780296_Sample_1_tissue_hires_image.png.gz"),
        ("GSE243179_Coronary_S2", "A2. 冠脉切片 2 (n=1,282; CD8+=7)", V1_SPAT_DL / "gse243179" / "GSM7780297_Sample_2_tissue_hires_image.png.gz"),
        ("GSE241346_Carotid_S1", "A3. 颈动脉切片 1 (n=1,808; CD8+=46)", V1_SPAT_DL / "gse241346" / "GSM7727539_sample1_tissue_hires_image.png.gz"),
        ("GSE241346_Carotid_S2", "A4. 颈动脉切片 2 (n=1,145; CD8+=44)", V1_SPAT_DL / "gse241346" / "GSM7727540_sample2_tissue_hires_image.png.gz"),
    ]
    zcols = {"Adventitia_Like": TEAL, "Media_Like": "#E6AB02", "Macrophage_Enriched": RED}
    top_xs = [0.035, 0.270, 0.505, 0.740]
    for idx, (sec_id, stitle, img_gz) in enumerate(sec_specs):
        ax = fig.add_axes([top_xs[idx], 0.495, 0.215, 0.355])
        with gzip.open(img_gz, "rb") as gf:
            img = np.array(Image.open(gf).convert("RGB"))
        ax.imshow(img)
        sub = spots[spots["section"] == sec_id]
        for zn, zc in zcols.items():
            zs = sub[sub["zone_molecular"] == zn]
            ax.scatter(zs["x_hires"], zs["y_hires"], s=8.0, color=zc, alpha=0.58, linewidths=0)
        cd8 = sub[sub["is_CD8pos"] == 1]
        ax.scatter(cd8["x_hires"], cd8["y_hires"], s=42, facecolor="#00E5FF", edgecolor="#001F3F", lw=0.75, marker="*", zorder=6)
        xmin, xmax = np.percentile(sub["x_hires"], [1.2, 98.8])
        ymin, ymax = np.percentile(sub["y_hires"], [1.2, 98.8])
        dx, dy = (xmax - xmin) * 0.08, (ymax - ymin) * 0.08
        ax.set_xlim(max(0, xmin - dx), min(img.shape[1], xmax + dx))
        ax.set_ylim(min(img.shape[0], ymax + dy), max(0, ymin - dy))
        ax.set_xticks([]); ax.set_yticks([])
        ax.set_title(stitle, fontsize=10.0, fontweight="bold", pad=7)

    # Bottom Row
    ax_b = fig.add_axes([0.055, 0.075, 0.265, 0.345])
    ax_c = fig.add_axes([0.425, 0.075, 0.240, 0.345])
    ax_d = fig.add_axes([0.695, 0.075, 0.285, 0.345])

    # Panel B: Per-section Pan-T zone contrasts
    style_ax(ax_b)
    zc = s5[s5["analysis_type"] == "Zone_Contrast_AdvLike_vs_MacroEnriched"]
    secs_b = [
        ("GSE243179_Coronary_S1_PanT", "冠脉 S1\n(20 vs 17)"),
        ("GSE243179_Coronary_S2_PanT", "冠脉 S2\n(20 vs 36)"),
        ("GSE241346_Carotid_S1_PanT", "颈动脉 S1\n(34 vs 64)"),
        ("GSE241346_Carotid_S2_PanT", "颈动脉 S2\n(61 vs 79)"),
    ]
    feats_b = [
        ("EffCyto7_A", "EffCyto7_A", CRIMSON),
        ("EffCyto7_B", "EffCyto7_B", RED),
        ("T25_Balance", "T25 平衡", BLUE),
    ]
    xb = np.arange(len(secs_b))
    bw = 0.24
    ax_b.axhline(0, color=INK, lw=0.9)
    for fi, (fcol, flab, fc) in enumerate(feats_b):
        ds, ps = [], []
        for sn, _ in secs_b:
            r = zc[(zc["cohort_slice"] == sn) & (zc["feature"] == fcol)].iloc[0]
            dv = r["cohens_d"] if np.isfinite(r["cohens_d"]) else 0.0
            ds.append(dv)
            ps.append(r["p_mann_whitney"])
        xp = xb + (fi - 1) * bw
        ax_b.bar(xp, ds, width=bw * 0.92, color=fc, alpha=0.85, label=flab, edgecolor="#222", lw=0.4)
        for xi, dv, pv in zip(xp, ds, ps):
            st = "**" if (np.isfinite(pv) and pv < 0.01) else ("*" if (np.isfinite(pv) and pv < 0.05) else "")
            va = "bottom" if dv >= 0 else "top"
            off = 0.025 if dv >= 0 else -0.025
            lbl_v = "0" if dv == 0 else f"{dv:+.2f}{st}"
            ax_b.text(xi, dv + off, lbl_v, ha="center", va=va, fontsize=6.8, fontweight="bold" if st else "normal")
    ax_b.set_xticks(xb)
    ax_b.set_xticklabels([s[1] for s in secs_b], fontsize=8.2)
    ax_b.set_ylim(-0.78, 0.72)
    ax_b.set_ylabel("外膜样 减 巨噬富集区 (Cohen d)", fontsize=8.8)
    ax_b.set_title("B. 逐片泛 T 斑点分区差（颈动脉 S2 最清晰）", fontsize=10.1, fontweight="bold", pad=8)
    ax_b.legend(loc="lower left", fontsize=7.5, frameon=True, facecolor="white")
    ax_b.grid(axis="y", ls="--", alpha=0.25)

    # Panel C: INTACT 4x5 Block-Mean Spearman r + equal-weight permutation (B=9,999)
    style_ax(ax_c)
    bp_df = s5[s5["analysis_type"] == "PerSection_IntactBlockMean_Sensitivity_PanT"]
    pairs_c = [
        ("T25_Balance__vs__nbr6_Adventitia_Struct", "T25 vs 邻域外膜样"),
        ("T25_Balance__vs__nbr6_MacroCore_7g", "T25 vs 邻域巨噬核心"),
        ("EffCyto7_B__vs__nbr6_MacroCore_7g", "EffCyto7_B vs 邻域巨噬"),
        ("EffCyto7_A__vs__nbr6_MacroCore_7g", "EffCyto7_A vs 邻域巨噬"),
    ]
    sec_series = [
        ("GSE243179_Coronary_S1_PanT", "冠脉 S1", "#93C5FD"),
        ("GSE243179_Coronary_S2_PanT", "冠脉 S2", BLUE),
        ("GSE241346_Carotid_S1_PanT", "颈动脉 S1", "#FDBA74"),
        ("GSE241346_Carotid_S2_PanT", "颈动脉 S2", RED),
    ]
    yp = np.arange(len(pairs_c))[::-1]
    h = 0.18
    offs = [1.5 * h, 0.5 * h, -0.5 * h, -1.5 * h]
    ax_c.axvline(0, color=INK, lw=0.9)
    for (sn, slab, scol), off in zip(sec_series, offs):
        rs, pbs = [], []
        for pk, _ in pairs_c:
            r = bp_df[(bp_df["cohort_slice"] == sn) & (bp_df["feature"] == pk)].iloc[0]
            rs.append(r["block4x5_mean_spearman_r"] if np.isfinite(r["block4x5_mean_spearman_r"]) else 0.0)
            pbs.append(r["block4x5_perm9999_p"])
        ax_c.barh(yp + off, rs, height=h * 0.9, color=scol, alpha=0.90, label=slab, edgecolor="#333", lw=0.35)
        for yi, rv, pb in zip(yp + off, rs, pbs):
            if np.isfinite(pb) and pb < 0.05:
                st = "##" if pb < 0.01 else "#"
                ax_c.text(rv + (0.015 if rv >= 0 else -0.015), yi, f"{rv:+.2f}{st}",
                          va="center", ha="left" if rv >= 0 else "right", fontsize=6.8, fontweight="bold")
            elif abs(rv) >= 0.42:
                ax_c.text(rv + (0.015 if rv >= 0 else -0.015), yi, f"{rv:+.2f}",
                          va="center", ha="left" if rv >= 0 else "right", fontsize=6.5, color=MUTED)
    ax_c.set_yticks(yp)
    ax_c.set_yticklabels([p[1] for p in pairs_c], fontsize=8.0)
    ax_c.set_xlim(-0.78, 0.85)
    ax_c.set_xlabel("完整非空区块均值 Spearman r (# 名义P<0.05, ## <0.01)", fontsize=7.8)
    ax_c.set_title("C. 完整区块均值敏感性核查（4x5 格, 9,999 次置换）", fontsize=9.8, fontweight="bold", pad=8)
    ax_c.legend(loc="lower left", fontsize=7.0, frameon=True, facecolor="white")
    ax_c.grid(axis="x", ls="--", alpha=0.25)

    # Panel D: Tightened honest synthesis card (incorporating v2 audit!)
    ax_d.axis("off")
    ax_d.set_title("D. 经二次复核收紧后的空间证据边界 (v3)", fontsize=10.1, fontweight="bold", pad=8)
    r_car2_effb = bp_df[(bp_df["cohort_slice"] == "GSE241346_Carotid_S2_PanT") & (bp_df["feature"] == "EffCyto7_B__vs__nbr6_MacroCore_7g")].iloc[0]
    r_car2_t25 = bp_df[(bp_df["cohort_slice"] == "GSE241346_Carotid_S2_PanT") & (bp_df["feature"] == "T25_Balance__vs__nbr6_MacroCore_7g")].iloc[0]
    r_cor2_adv = bp_df[(bp_df["cohort_slice"] == "GSE243179_Coronary_S2_PanT") & (bp_df["feature"] == "T25_Balance__vs__nbr6_Adventitia_Struct")].iloc[0]
    card = (
        "1. 站得住的区域探索线索:\n"
        "   • 冠脉 GeoMx (2 例双层供体, 33 微区): 两例外膜 T25\n"
        "     均高于斑块（+0.30 / +0.39; 供体 FE P=0.021,\n"
        "     FDR=0.075）；外膜 CCL21 更高（单基因组 FDR=0.035）。\n"
        "   • Visium 完整区块均值核查（不拆散区块, B=9,999）:\n"
        f"     颈动脉 S2 巨噬邻域杀伤信号仍保持正相关（EffCyto7_B\n"
        f"     区块均值 r={r_car2_effb['block4x5_mean_spearman_r']:+.2f}, 名义 P={r_car2_effb['block4x5_perm9999_p']:.4f}；\n"
        f"     T25 区块均值 r={r_car2_t25['block4x5_mean_spearman_r']:+.2f}, 名义 P={r_car2_t25['block4x5_perm9999_p']:.3f}）。\n\n"
        "2. 对统计单位敏感与不可越界之处:\n"
        f"   • 冠脉 S2 的 T25-外膜邻域关联在区块均值层面明显衰减\n"
        f"     （斑点 r={r_cor2_adv['spot_spearman_r_desc']:+.2f} → 区块 r={r_cor2_adv['block4x5_mean_spearman_r']:+.2f}, P={r_cor2_adv['block4x5_perm9999_p']:.2f}），\n"
        "     不作为稳健邻域显著性引用；区块间亦可有空间依赖。\n"
        "   • 均非单细胞+蛋白同测，不能宣称“C2b 聚集在外膜”。\n\n"
        "3. 下一步切片核验设计（问导师的核心问题）:\n"
        "   • 优先盘点同患者保留外膜+斑块、边界清晰的人冠脉切片；\n"
        "     同患者比较单位面积目标细胞数与占总 CD8 比例。"
    )
    ax_d.text(0.02, 0.96, card, transform=ax_d.transAxes, va="top", ha="left", fontsize=7.9,
              linespacing=1.36, color="#1F2937",
              bbox={"boxstyle": "round,pad=0.48", "facecolor": "#F8FAFC", "edgecolor": "#CBD5E1", "lw": 1.1})

    for ext in ("png", "pdf"):
        fig.savefig(FIG / f"Fig3_Visium_Spatial_Revised_v3.{ext}", dpi=300 if ext == "png" else None)
    plt.close(fig)


def main():
    setup_fonts()
    b1 = pd.read_csv(TAB / "B1_Coronary26_Niche_v3.csv")
    b2 = pd.read_csv(TAB / "B2_Bulk6Cohorts_Revised_v3.csv")
    b3 = pd.read_csv(TAB / "B3_GSE21545_LogRank_v3.csv")
    b4 = pd.read_csv(TAB / "B4_GSE43292_PairedScores_v3.csv")
    s1 = pd.read_csv(TAB / "S1_GSE277170_ROI_Scores_v3.csv")
    s2 = pd.read_csv(TAB / "S2_GSE277170_Layer_Tests_v3.csv")
    s3 = pd.read_csv(TAB / "S3_PerSpecimen_E2A_E2B_T25_Sensitivity_v3.csv")
    s5 = pd.read_csv(TAB / "S5_Visium4Sections_Tests_and_IntactBlockMean_v3.csv")
    spots = pd.read_csv(TAB / "S6_Visium4Sections_PlotCoords_v3.csv.gz")

    make_fig1(b1, b2, b3, b4)
    make_fig2(s1, s2, s3)
    make_fig3(spots, s5)
    print("[DONE v3] Rendered Fig1, Fig2, Fig3 PNG/PDF to", FIG)


if __name__ == "__main__":
    main()
