# -*- coding: utf-8 -*-
"""Generate a clean, publication-grade, 100% honest 4-panel summary figure for Option A:
  - Panel A: Cross-cohort effect sizes comparing Raw 41g E1 vs Balanced T-only 25g vs Symmetric E2
             (explicitly exposing the bulk myeloid/weight-asymmetry trap!)
  - Panel B: Co-infiltration of EarlyMem7, EffCyto7, and Stromal IL7/CCL21/CXCL12 niche across 5 lesion cohorts
  - Panel C1/C2: Paired GSE43292 stromal niche enrichment (29/32 up) + GSE21545 prospective event check (null)
  - Panel D: Local 26-artery coronary microenvironment co-variation (T1, all BH-FDR > 0.05)
"""

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.font_manager import fontManager

ROOT = Path(r"C:\Users\CYZ20\Documents\单细胞测序")
BASE = ROOT / "results" / "PLAQUE_BULK_VALIDATION_20261128_v1"
TAB = BASE / "tables"
FIG = BASE / "figures"
FIG.mkdir(parents=True, exist_ok=True)

for f in ["msyh.ttc", "msyhbd.ttc"]:
    fp = Path("C:/Windows/Fonts") / f
    if fp.exists():
        fontManager.addfont(str(fp))

mpl.rcParams.update({
    "font.family": "Microsoft YaHei",
    "pdf.fonttype": 42,
    "axes.unicode_minus": False,
})

INK = "#111827"
MUTED = "#64748B"
RULE = "#CBD5E1"
RED = "#B91C1C"
TEAL = "#0F766E"
BLUE = "#1D4E89"
AMBER = "#B45309"
SLATE = "#94A3B8"


def style_ax(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(RULE)
    ax.spines["bottom"].set_color(RULE)
    ax.tick_params(colors=INK, labelsize=9.2)


def main():
    t1 = pd.read_csv(TAB / "T1_Coronary26_Niche_Covariation.csv")
    t2 = pd.read_csv(TAB / "T2_Bulk6Cohorts_CrossValidation_Results.csv")
    t3 = pd.read_csv(TAB / "T3_GSE21545_Prospective_IschemicEvent_LogRank.csv")
    t4 = pd.read_csv(TAB / "T4_AllSample_Scores.csv.gz")
    t7 = pd.read_csv(TAB / "T7_WeightBalance_Confounder_Audit.csv")

    fig = plt.figure(figsize=(15.5, 10.6), facecolor="white")
    fig.text(0.04, 0.962, "公开大样本斑块队列（6 队列）与冠脉 26 例生态位验证总览",
             fontsize=18.5, fontweight="bold", color=INK)
    fig.text(0.04, 0.934,
             "预先锁定指标 + 权重对称与髓系/CD4/CD8 混杂核查  ·  区分真实病变共浸润信号与 Bulk 伪象",
             fontsize=11.0, color=MUTED)
    fig.add_artist(plt.Line2D([0.04, 0.96], [0.918, 0.918], color=RULE, lw=0.9, transform=fig.transFigure))

    # =========================================================================
    # Panel A: Confounder Audit (Raw E1 vs Zero-Sum T25 vs Symmetric E2)
    # =========================================================================
    axA = fig.add_axes([0.16, 0.54, 0.34, 0.32])
    style_ax(axA)

    cohort_order = [
        ("GSE43292", "GSE43292\n斑块 vs 正常壁 (32对)"),
        ("GSE100927_All", "GSE100927\n粥样 vs 对照 (69 vs 35)"),
        ("GSE28829", "GSE28829\n晚期 vs 早期 (16 vs 13)"),
        ("GSE163154", "GSE163154\n出血易损 vs 稳定 (27 vs 16)"),
        ("GSE120521", "GSE120521\n破裂 vs 稳定区 (4对)"),
        ("GSE21545_Plaque", "GSE21545\n未来缺血事件 (25 vs 101)"),
    ]
    y_pos = np.arange(len(cohort_order))[::-1]

    def get_val(df, col_c, cname, col_ep, ep, val_col, p_col):
        r = df[(df[col_c] == cname) & (df[col_ep] == ep)]
        if len(r) == 0:
            return np.nan, np.nan
        return float(r.iloc[0][val_col]), float(r.iloc[0][p_col])

    e1_d, e1_p = [], []
    e2_d, e2_p = [], []
    t25_d, t25_p = [], []
    for cid, _ in cohort_order:
        d1, p1 = get_val(t2, "cohort", cid, "endpoint", "E1_Frozen41g_C2", "effect_d", "p_ttest")
        d2, p2 = get_val(t2, "cohort", cid, "endpoint", "E2_Balance_EarlyMem_minus_EffCyto", "effect_d", "p_ttest")
        d3, p3 = get_val(t7, "cohort", cid, "score_variant", "ZeroSum_T25_NoMyeloid", "effect_d", "p_ttest")
        e1_d.append(d1); e1_p.append(p1)
        e2_d.append(d2); e2_p.append(p2)
        t25_d.append(d3); t25_p.append(p3)

    axA.axvline(0, color="#94A3B8", ls="--", lw=1.0, zorder=1)
    offsets = [0.22, 0.0, -0.22]
    series = [
        (e1_d, e1_p, RED, "o", "原始 41 基因 E1（含髓系/负权偏重）"),
        (t25_d, t25_p, BLUE, "s", "去髓系+零和校正 T25（混杂消除）"),
        (e2_d, e2_p, TEAL, "^", "对称平衡 E2（早期记忆7 − 杀伤7）"),
    ]
    for off, (vals, pvals, col, mk, lab) in zip(offsets, series):
        xs = np.array(vals, dtype=float)
        ys = y_pos + off
        ok = np.isfinite(xs)
        for x, y, pv in zip(xs[ok], ys[ok], np.array(pvals)[ok]):
            sig = np.isfinite(pv) and pv < 0.05
            axA.scatter([x], [y], s=58, marker=mk,
                        facecolors=col if sig else "white", edgecolors=col, linewidths=1.6, zorder=4)
            axA.plot([0, x], [y, y], color=col, lw=1.2, alpha=0.45, zorder=2)
        axA.scatter([], [], s=52, marker=mk, facecolors=col, edgecolors=col, label=lab)

    axA.set_yticks(y_pos)
    axA.set_yticklabels([lbl for _, lbl in cohort_order], fontsize=8.8)
    axA.set_xlim(-3.8, 0.85)
    axA.set_ylim(-0.6, 5.75)
    axA.set_xlabel("标准化效应量（Cohen d / 配对 dz，负值 = 病变组偏低）", fontsize=9.3, color=INK)
    axA.set_title("A. Bulk 混杂核查：原始 E1 下降实为权重偏置与髓系伪象",
                  fontsize=11.3, fontweight="bold", color=INK, loc="left", pad=10)
    axA.legend(loc="lower left", frameon=True, facecolor="white", edgecolor=RULE, fontsize=8.0)
    axA.text(-3.7, 5.42, "实心 = P < 0.05；空心 = 不显著 (ns)", fontsize=8.2, color=MUTED)

    # =========================================================================
    # Panel B: What ACTUALLY Changes Across 5 Lesion/Progression Cohorts
    # =========================================================================
    axB = fig.add_axes([0.58, 0.54, 0.37, 0.32])
    style_ax(axB)

    lesion5 = ["GSE43292", "GSE100927_All", "GSE28829", "GSE163154", "GSE120521"]
    lesion5_lbl = ["GSE43292\n(32对)", "GSE100927\n(104例)", "GSE28829\n(29例)", "GSE163154\n(43例)", "GSE120521\n(4对)"]
    eps_B = [
        ("Comp_EarlyMem7", "早期记忆 7 基因", BLUE),
        ("Comp_EffCyto7", "杀伤效应 7 基因", RED),
        ("Comp_Stromal_IL7_CCL21_CXCL12", "基质 IL7/CCL21/CXCL12", TEAL),
        ("Ctrl_CD8_AB", "CD8A/CD8B 谱系", AMBER),
    ]
    x_idx = np.arange(len(lesion5))
    bw = 0.19
    axB.axhline(0, color="#94A3B8", ls="--", lw=0.9)
    for k, (ep, lab, col) in enumerate(eps_B):
        vals, ps = [], []
        for cid in lesion5:
            r = t2[(t2["cohort"] == cid) & (t2["endpoint"] == ep)].iloc[0]
            vals.append(float(r["diff_case_minus_ctrl"]))
            ps.append(float(r["p_ttest"]))
        xpos = x_idx + (k - 1.5) * bw
        axB.bar(xpos, vals, width=bw * 0.9, color=col, alpha=0.86, label=lab, edgecolor="none")
        for bx, bv, bp in zip(xpos, vals, ps):
            star = "***" if bp < 0.001 else ("**" if bp < 0.01 else ("*" if bp < 0.05 else ""))
            if star:
                axB.text(bx, bv + 0.03, star, ha="center", va="bottom", fontsize=8.0, color=col, fontweight="bold")

    axB.set_xticks(x_idx)
    axB.set_xticklabels(lesion5_lbl, fontsize=8.8)
    axB.set_ylim(-0.05, 1.56)
    axB.set_ylabel("病变组 − 对照组（标准化均值差 Δz）", fontsize=9.3, color=INK)
    axB.set_title("B. 真实跨队列一致信号：记忆、杀伤与基质 IL7/CCL21 同步上升",
                  fontsize=11.3, fontweight="bold", color=INK, loc="left", pad=10)
    axB.legend(loc="upper left", ncol=2, frameon=True, facecolor="white", edgecolor=RULE, fontsize=8.0)

    # =========================================================================
    # Panel C: Paired Stromal IL7/CCL21 Niche + GSE21545 Prospective Null
    # =========================================================================
    axC1 = fig.add_axes([0.07, 0.11, 0.20, 0.31])
    style_ax(axC1)
    s43 = t4[t4["cohort"] == "GSE43292"].copy()
    piv43 = s43.pivot_table(index="pair_id", columns="group", values="Comp_Stromal_IL7_CCL21_CXCL12", aggfunc="mean").dropna()
    for _, row in piv43.iterrows():
        col_l = TEAL if row["Plaque"] > row["Intact"] else SLATE
        axC1.plot([0, 1], [row["Intact"], row["Plaque"]], color=col_l, lw=1.0, alpha=0.55)
    axC1.scatter(np.zeros(len(piv43)), piv43["Intact"], s=24, color=SLATE, zorder=3)
    axC1.scatter(np.ones(len(piv43)), piv43["Plaque"], s=24, color=TEAL, zorder=3)
    axC1.set_xticks([0, 1])
    axC1.set_xticklabels(["正常壁\n(n=32)", "斑块\n(n=32)"], fontsize=9.0)
    axC1.set_xlim(-0.28, 1.28)
    axC1.set_ylabel("IL7 / CCL21 / CXCL12 评分 (z)", fontsize=9.0)
    axC1.set_title("C1. GSE43292 同人配对\n29/32 斑块更高 (P=2.9e-6)", fontsize=10.2, fontweight="bold", color=INK, pad=8)

    axC2 = fig.add_axes([0.32, 0.11, 0.21, 0.31])
    style_ax(axC2)
    s21 = t3[t3["cohort"] == "GSE21545_Plaque"].copy()
    keep_s21 = [
        ("E1_Frozen41g_C2", "41基因E1"),
        ("E2_Balance_EarlyMem_minus_EffCyto", "记忆-杀伤E2"),
        ("Comp_EarlyMem7", "早期记忆7"),
        ("Comp_EffCyto7", "杀伤效应7"),
        ("Ctrl_CD8_AB", "CD8A/B"),
    ]
    sub21 = s21.set_index("endpoint").loc[[k for k, _ in keep_s21]]
    yp21 = np.arange(len(keep_s21))[::-1]
    h = 0.34
    axC2.barh(yp21 + h / 2, sub21["event_rate_high"] * 100, height=h, color=BLUE, alpha=0.85, label="高分组")
    axC2.barh(yp21 - h / 2, sub21["event_rate_low"] * 100, height=h, color=SLATE, alpha=0.85, label="低分组")
    for yy, hi_v, lo_v, pv in zip(yp21, sub21["event_rate_high"] * 100, sub21["event_rate_low"] * 100, sub21["logrank_p"]):
        axC2.text(max(hi_v, lo_v) + 1.0, yy, f"P={pv:.2f}", va="center", ha="left", fontsize=8.1, color=MUTED)
    axC2.set_yticks(yp21)
    axC2.set_yticklabels([lbl for _, lbl in keep_s21], fontsize=8.5)
    axC2.set_xlim(0, 44)
    axC2.set_xlabel("术后缺血事件率 (%)", fontsize=9.0)
    axC2.set_title("C2. GSE21545 斑块前瞻随访\n126例/25事件：均不显著", fontsize=10.2, fontweight="bold", color=INK, pad=8)
    axC2.legend(loc="upper right", frameon=True, facecolor="white", edgecolor=RULE, fontsize=7.8)

    # =========================================================================
    # Panel D: Local 26-Artery Coronary Microenvironment Co-variation (T1)
    # =========================================================================
    axD = fig.add_axes([0.66, 0.11, 0.30, 0.31])
    style_ax(axD)
    sub_c2 = t1[t1["target"] == "C2_of_CD8"].copy().sort_values("perm_p").head(10).iloc[::-1]
    name_map = {
        "Mono_CD14_CD16": "单核细胞 (CD14/16)",
        "Fibroblast2": "成纤维细胞 2",
        "Macro_Foamy_TREM2": "泡沫巨噬细胞 (TREM2)",
        "Glia": "胶质细胞",
        "BCells": "B 细胞",
        "CD4_Tconv": "常规 CD4 T",
        "CD4_Treg": "调节性 T (Treg)",
        "Mast": "肥大细胞",
        "Endothelium": "血管内皮",
        "Lymphatic": "淋巴管内皮",
        "cDC1_XCR1_CLEC9A": "树突状细胞 cDC1",
        "Fibroblast1": "成纤维细胞 1",
        "Macro_Resident_LYVE1": "驻留巨噬细胞",
        "PlasmaCells": "浆细胞",
        "NK_Innate": "NK 样细胞",
        "ModSMC": "转化平滑肌",
    }
    labels_d = [name_map.get(n, n) for n in sub_c2["niche_compartment"]]
    rhos = sub_c2["spearman_rho"].to_numpy()
    fdrs = sub_c2["BH_FDR"].to_numpy()
    yp_d = np.arange(len(labels_d))
    cols_d = [TEAL if r > 0 else RED for r in rhos]
    axD.axvline(0, color="#94A3B8", ls="--", lw=0.9)
    axD.barh(yp_d, rhos, height=0.62, color=cols_d, alpha=0.80)
    for yy, rr, ff in zip(yp_d, rhos, fdrs):
        offset_x = 0.03 if rr >= 0 else -0.03
        ha = "left" if rr >= 0 else "right"
        axD.text(rr + offset_x, yy, f"ρ={rr:+.2f} (q={ff:.2f})", va="center", ha=ha, fontsize=7.8, color=INK)
    axD.set_yticks(yp_d)
    axD.set_yticklabels(labels_d, fontsize=8.4)
    axD.set_xlim(-0.96, 1.04)
    axD.set_xlabel("与冠脉 C2 占比的 Spearman ρ（n=26 例，非 T 分母）", fontsize=9.0)
    axD.set_title("D. 冠脉 26 例全组织生态位相关（全部 BH-FDR > 0.05）",
                  fontsize=10.6, fontweight="bold", color=INK, loc="left", pad=8)

    fig.add_artist(plt.Line2D([0.04, 0.96], [0.042, 0.042], color=RULE, lw=0.8, transform=fig.transFigure))
    fig.text(0.04, 0.018,
             "注：Bulk 全层血管无法区分 CD4 与 CD8 各自贡献，也不能单独隔离 CD69/CD95 蛋白定义的 C2b；结果用于判定 Bulk 临床验证边界与下一步空间/流式决策。",
             fontsize=9.2, color=MUTED)

    png_path = FIG / "Fig_PlaqueBulk6Cohorts_C2_Effector_Validation.png"
    pdf_path = FIG / "Fig_PlaqueBulk6Cohorts_C2_Effector_Validation.pdf"
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    plt.close(fig)
    print(f"SAVED: {png_path} ({png_path.stat().st_size:,} bytes)")
    print(f"SAVED: {pdf_path} ({pdf_path.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
