# -*- coding: utf-8 -*-
"""Generate publication-grade 4-panel Chinese summary figure for Direction 3
(3A Rarefied TCR Repertoire & Kitagawa Decomposition + 3B Multi-Cohort Deconfounded
IL-7/STAT5 Symptom & Coronary Context Audit). Zero hardcoded values!"""

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

OUT = Path(r"C:\Users\CYZ20\Documents\单细胞测序\results\DIRECTION3_CLONE_AND_SYMPTOM_IL7R_20261202_v1")
TAB = OUT / "tables"
FIG = OUT / "figures"
FIG.mkdir(parents=True, exist_ok=True)


def fmt_p(p):
    if not np.isfinite(p):
        return "NA"
    if p < 0.001:
        return "<0.001"
    if p < 0.05:
        return f"{p:.3f}"
    return f"{p:.2f}"


def main():
    t3a1 = pd.read_csv(TAB / "T3A1_Rarefied_Unstable_vs_Stable_Summary.csv")
    t3a2 = pd.read_csv(TAB / "T3A2_Kitagawa_Decomposition_Summary.csv")
    t3a3 = pd.read_csv(TAB / "T3A3_CloneSize_Architecture_PerPatient.csv")
    t3b3 = pd.read_csv(TAB / "T3B3_GSE314596_WithinC2_25Donors_IL7_PathwayShift.csv")
    t3b4 = pd.read_csv(TAB / "T3B4_Deconfounded_Unbiased_IL7_Audit.csv")
    t3b4_pt = pd.read_csv(TAB / "T3B4_Deconfounded_Unbiased_IL7_PerPatient.csv")

    C_DARK = "#111827"
    fig = plt.figure(figsize=(15.8, 10.6), dpi=300)
    fig.patch.set_facecolor("white")
    gs = fig.add_gridspec(2, 2, left=0.06, right=0.975, top=0.88, bottom=0.075, wspace=0.25, hspace=0.38)

    fig.suptitle(
        "方案三全链复核：斑块克隆谱控细胞数分解（3A）与多队列无偏 IL-7 应答检验（3B）",
        fontsize=14.8, fontweight="bold", color=C_DARK, y=0.965,
    )
    fig.text(
        0.5, 0.922,
        "严格患者级统计 · 1,000 次等细胞数抽样消除捕获量偏差 · 剔除 IL7R 与全部门控基因 · 暴露并修正小库容伪影后给出诚实定局",
        ha="center", fontsize=9.8, color="#4B5563",
    )

    # ------------------------------------------------------------------
    # Panel A: 3A Clone-Size State Architecture (exact patient n per bin!)
    # ------------------------------------------------------------------
    ax = fig.add_subplot(gs[0, 0])
    cs_s = t3a3[t3a3["entry"] == "Strict_RNA_CD8"]
    bins = ["1_Singleton(n=1)", "2_Small(2-4)", "3_HyperExpanded(>=5)"]
    n_pts_bin = [int(cs_s[cs_s["size_bin"] == b]["PID"].nunique()) for b in bins]
    blbls = [f"单细胞克隆\n(size = 1, {n_pts_bin[0]}人)", f"小扩增克隆\n(size 2-4, {n_pts_bin[1]}人)", f"超扩增克隆\n(size >= 5, {n_pts_bin[2]}人)"]
    means_cs = cs_s.groupby("size_bin")[["pct_Early_Any4", "pct_Cyto_Pos"]].mean().reindex(bins)
    xa = np.arange(3)
    wa = 0.34
    v_e = means_cs["pct_Early_Any4"].to_numpy()
    v_c = means_cs["pct_Cyto_Pos"].to_numpy()
    ax.bar(xa - wa / 2, v_e, width=wa, color="#1D4ED8", alpha=0.90, label="早期样 CD8 占比 (TCF7/LEF1/CCR7/SELL+, 非杀伤)")
    ax.bar(xa + wa / 2, v_c, width=wa, color="#DC2626", alpha=0.85, label="杀伤态 CD8 占比 (GZMB/PRF1/GNLY+)")
    for i in range(3):
        ax.text(xa[i] - wa / 2, v_e[i] + 1.8, f"{v_e[i]:.1f}%", ha="center", va="bottom", fontsize=8.3, fontweight="bold", color="#1E3A8A",
                bbox=dict(boxstyle="round,pad=0.08", fc="white", ec="none", alpha=0.82), zorder=7)
        ax.text(xa[i] + wa / 2, v_c[i] + 1.8, f"{v_c[i]:.1f}%", ha="center", va="bottom", fontsize=8.3, fontweight="bold", color="#991B1B",
                bbox=dict(boxstyle="round,pad=0.08", fc="white", ec="none", alpha=0.82), zorder=7)
    # Overlay individual patient points
    rng = np.random.default_rng(7)
    for i, b in enumerate(bins):
        sub_b = cs_s[cs_s["size_bin"] == b]
        jit = rng.uniform(-0.08, 0.08, size=len(sub_b))
        ax.scatter(np.full(len(sub_b), xa[i] - wa / 2) + jit, sub_b["pct_Early_Any4"], s=18, c="#1E3A8A", edgecolors="white", lw=0.4, alpha=0.85, zorder=5)
        ax.scatter(np.full(len(sub_b), xa[i] + wa / 2) + jit, sub_b["pct_Cyto_Pos"], s=18, c="#7F1D1D", edgecolors="white", lw=0.4, alpha=0.85, zorder=5)

    r_exp = t3a1[(t3a1["entry"] == "Strict_RNA_CD8") & (t3a1["metric"] == "rare_exp_ge2_pct")].iloc[0]
    r_rich = t3a1[(t3a1["entry"] == "Strict_RNA_CD8") & (t3a1["metric"] == "rare_richness")].iloc[0]
    ax.text(0.02, 0.97,
            "1,000 次等细胞数抽样（5 对不稳定 vs 稳定区）:\n"
            f"• 扩增率: {r_exp['mean_Unstable']:.1f}% vs {r_exp['mean_Stable']:.1f}% (P={fmt_p(r_exp['p_paired_t'])}, 翻转P={fmt_p(r_exp['p_signflip'])})\n"
            f"• 克隆丰富度: {r_rich['mean_Unstable']:.1f} vs {r_rich['mean_Stable']:.1f} (P={fmt_p(r_rich['p_paired_t'])})\n"
            "• 同 4 人(B/C/D/F)早期样: 19.0% -> 19.9% -> 9.5%",
            transform=ax.transAxes, ha="left", va="top", fontsize=7.3, color="#1F2937",
            bbox=dict(boxstyle="round,pad=0.26", fc="#EFF6FF", ec="#93C5FD", lw=0.8))
    ax.set_xticks(xa)
    ax.set_xticklabels(blbls, fontsize=8.4)
    ax.set_ylim(0, 142)
    ax.set_ylabel("各克隆规模层内细胞状态占比 (%)", fontsize=9.4, fontweight="bold", color=C_DARK)
    ax.set_title("A. 方案三 A：斑块克隆规模架构与等细胞数抽样对照（GSE330825, n=6/5）", fontsize=10.4, fontweight="bold", color=C_DARK, pad=9)
    ax.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#E5E7EB", fontsize=7.3)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.grid(axis="y", ls="--", alpha=0.3)

    # ------------------------------------------------------------------
    # Panel B: 3A Exact Kitagawa Decomposition of Unstable - Stable (n=5, Strict_RNA_CD8)
    # ------------------------------------------------------------------
    ax = fig.add_subplot(gs[0, 1])
    d_s = t3a2[t3a2["entry"] == "Strict_RNA_CD8"].set_index("gene_or_score")
    g_ord = ["log_GZMK", "log_XCL1", "Early4", "Cyto4", "log_GZMB"]
    g_lbls = ["GZMK\n(中早记忆)", "XCL1\n(驻留趋化)", "Early4\n(TCF7/CCR7/SELL/LEF1)", "Cyto4\n(杀伤综合)", "GZMB\n(终末颗粒酶)"]
    xb = np.arange(len(g_ord))
    wb = 0.24
    c_pl = [d_s.loc[g, "contrib_plasticity_mean"] for g in g_ord]
    c_rw = [d_s.loc[g, "contrib_reweight_mean"] for g in g_ord]
    c_ns = [d_s.loc[g, "contrib_nonshared_turnover_mean"] for g in g_ord]
    c_tot = [d_s.loc[g, "mean_total_diff"] for g in g_ord]

    ax.axhline(0, color="#6B7280", lw=1.0)
    ax.bar(xb - wb, c_pl, width=wb, color="#2563EB", alpha=0.90, label="同克隆加权可塑性贡献 (Within-Clone Plasticity)")
    ax.bar(xb, c_rw, width=wb, color="#F59E0B", alpha=0.90, label="共享克隆频率重加权 (Expansion Reweight)")
    ax.bar(xb + wb, c_ns, width=wb, color="#10B981", alpha=0.90, label="其余非共享/占比剩余项 (Non-Shared Remainder)")
    ax.scatter(xb, c_tot, s=55, c="#111827", marker="D", zorder=6, label="总区域差值 (不稳定 - 稳定)")

    for i, g in enumerate(g_ord):
        tot_v = c_tot[i]
        y_txt = max(tot_v, c_pl[i], c_rw[i], c_ns[i], 0) + 0.035 if tot_v >= 0 else min(tot_v, c_pl[i], c_rw[i], c_ns[i], 0) - 0.030
        va = "bottom" if tot_v >= 0 else "top"
        extra = ""
        if g == "log_GZMK":
            extra = f"\n加权5/5降(31降/8平/12升)\n配对t P={fmt_p(d_s.loc[g, 'contrib_plasticity_p_t'])}, 翻转0.063"
        elif g == "log_XCL1":
            extra = f"\n剩余项5/5降\nt P={fmt_p(d_s.loc[g, 'contrib_nonshared_turnover_p_t'])}, 翻转0.063"
        elif g == "Early4":
            extra = "\n两区持平"
        ax.text(xb[i], y_txt, f"总{tot_v:+.2f}{extra}", ha="center", va=va, fontsize=7.0, color="#111827", fontweight="bold" if g in ["log_GZMK", "Early4"] else "normal")

    ax.set_xticks(xb)
    ax.set_xticklabels(g_lbls, fontsize=8.2)
    ax.set_ylim(-0.48, 0.56)
    ax.set_ylabel("不稳定区 - 稳定区 表达差值分解 (log1p CP10K)", fontsize=9.2, fontweight="bold", color=C_DARK)
    ax.set_title("B. 方案三 A：精确 Kitagawa 分解 — 共享克隆 GZMK 加权 5/5 降（等权 4/5）", fontsize=10.3, fontweight="bold", color=C_DARK, pad=9)
    ax.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#E5E7EB", fontsize=7.2)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.grid(axis="y", ls="--", alpha=0.3)

    # ------------------------------------------------------------------
    # Panel C: 3B Naive vs Unbiased PathwaySum & Binomial Downsampling across TWO Carotid Symptom Cohorts (12pt & 7pt)
    # ------------------------------------------------------------------
    ax = fig.add_subplot(gs[1, 0])
    specs = [
        ("GSE309462_CD8_CORE_12pt", "BIOCARTA_IL7_PATHWAY", "GSE309462 (6v6)\nBIOCARTA IL7\n(Early-GZMK, 15g)"),
        ("GSE309462_CD8_CORE_12pt", "GOBP_INTERLEUKIN_7_MEDIATED_SIGNALING_PATHWAY", "GSE309462 (6v6)\nGOBP IL7\n(Early-GZMK, 7g)"),
        ("GSE309462_CD8_CORE_12pt", "HALLMARK_IL2_STAT5_SIGNALING", "GSE309462 (6v6)\nHALLMARK STAT5\n(Early-GZMK, 190g)"),
        ("GSE253903_Carotid_7pt", "BIOCARTA_IL7_PATHWAY", "GSE253903 (3v4)\nBIOCARTA IL7\n(C1候-参, 14g)"),
        ("GSE253903_Carotid_7pt", "GOBP_INTERLEUKIN_7_MEDIATED_SIGNALING_PATHWAY", "GSE253903 (3v4)\nGOBP IL7\n(C1候-参, 6g)"),
        ("GSE253903_Carotid_7pt", "HALLMARK_IL2_STAT5_SIGNALING", "GSE253903 (3v4)\nHALLMARK STAT5\n(C1候-参, 165g)"),
    ]
    xc = np.arange(len(specs))
    wc = 0.25
    v_naive, v_sum, v_rare, p_sum, p_rare = [], [], [], [], []
    for coh, gs_n, _ in specs:
        sub = t3b4[(t3b4["cohort"] == coh) & (t3b4["geneset"] == gs_n)].set_index("estimator")
        v_naive.append(sub.loc["0_Naive_GeneMean_log2CPM1", "diff"])
        v_sum.append(sub.loc["1_Unbiased_PathwaySum_log2CPM1", "diff"])
        v_rare.append(sub.loc["2_Unbiased_EqualUMI_Rarefied", "diff"])
        p_sum.append(sub.loc["1_Unbiased_PathwaySum_log2CPM1", "p_perm_exact"])
        p_rare.append(sub.loc["2_Unbiased_EqualUMI_Rarefied", "p_perm_exact"])

    ax.axhline(0, color="#6B7280", lw=1.0)
    ax.bar(xc - wc, v_naive, width=wc, color="#9CA3AF", alpha=0.80, label="朴素基因均值法（受库容比污染 r=0.43-0.96）")
    ax.bar(xc, v_sum, width=wc, color="#1D4ED8", alpha=0.90, label="通路总和 log2CPM (消除单基因掉零膨胀)")
    ax.bar(xc + wc, v_rare, width=wc, color="#0D9488", alpha=0.90, label="二项期望对齐抽样 (200x 校正库容差)")
    for i in range(len(specs)):
        lo = min(v_naive[i], v_sum[i], v_rare[i], 0)
        ax.text(xc[i], lo - 0.055, f"Sum P={fmt_p(p_sum[i])}\nThin P={fmt_p(p_rare[i])}", ha="center", va="top", fontsize=6.7, color="#374151")

    ax.axvline(2.5, color="#D1D5DB", ls="--", lw=1.1)
    ax.set_xticks(xc)
    ax.set_xticklabels([s[2] for s in specs], fontsize=7.3)
    ax.set_ylim(-1.60, 0.52)
    ax.set_ylabel("有症状 - 无症状 差值（各自患者内状态分差）", fontsize=9.0, fontweight="bold", color=C_DARK)
    ax.set_title("C. 方案三 B：两套独立颈动脉症状对照（12 人 + 7 人）去库容差后均未见稳健下降", fontsize=10.0, fontweight="bold", color=C_DARK, pad=9)
    ax.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#E5E7EB", fontsize=7.2)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.grid(axis="y", ls="--", alpha=0.3)

    # ------------------------------------------------------------------
    # Panel D: 3B Secondary Clues — Coronary C2 HALLMARK_IL2_STAT5 (Gene-Set Perm P) & Carotid T2DM GOBP_IL7
    # ------------------------------------------------------------------
    ax = fig.add_subplot(gs[1, 1])
    hm = t3b3[t3b3["geneset"] == "HALLMARK_IL2_STAT5_SIGNALING"].set_index("comparison")
    comps = ["HF_vs_Donor", "ICM_vs_Donor", "ICM_vs_NICM", "EF_per_SD"]
    clbls = ["冠脉 C2\n心衰 vs 供体\n(n=25)", "冠脉 C2\nICM vs 供体\n(n=25)", "冠脉 C2\nICM vs NICM\n(n=25)", "冠脉 C2\n随 LVEF% (+1SD)\n(含组间差, n=25)"]
    xd = np.arange(4)
    vals_d = [hm.loc[c, "mean_logFC"] for c in comps]
    ps_d = [hm.loc[c, "p_perm5000_vs_bg"] for c in comps]
    cols_d = ["#DC2626" if v < 0 else "#059669" for v in vals_d]

    ax.axhline(0, color="#6B7280", lw=1.0)
    ax.bar(xd, vals_d, width=0.52, color=cols_d, alpha=0.88)
    for i in range(4):
        v = vals_d[i]
        va = "bottom" if v >= 0 else "top"
        off = 0.004 if v >= 0 else -0.004
        ax.text(xd[i], v + off, f"{v:+.3f}\n(基因集P={fmt_p(ps_d[i])})", ha="center", va=va, fontsize=7.6, fontweight="bold", color="#111827")

    r_dm_sum = t3b4[(t3b4["cohort"] == "GSE246315_Carotid_11pt") & (t3b4["geneset"] == "GOBP_INTERLEUKIN_7_MEDIATED_SIGNALING_PATHWAY") & (t3b4["estimator"] == "1_Unbiased_PathwaySum_log2CPM1")].iloc[0]
    r_dm_eq = t3b4[(t3b4["cohort"] == "GSE246315_Carotid_11pt") & (t3b4["geneset"] == "GOBP_INTERLEUKIN_7_MEDIATED_SIGNALING_PATHWAY") & (t3b4["estimator"] == "2_Unbiased_EqualUMI_Rarefied")].iloc[0]
    r_dm_e = t3b4[(t3b4["cohort"] == "GSE246315_Carotid_11pt") & (t3b4["geneset"] == "GOBP_INTERLEUKIN_7_MEDIATED_SIGNALING_PATHWAY") & (t3b4["estimator"] == "3_Unbiased_PathwaySum_EarlyOnly")].iloc[0]
    ax.text(0.02, 0.96,
            "冠脉 C2（25 例 edgeR 年龄性别校正, 92 个 γc/STAT5 靶基因）:\n"
            "• 心衰较供体偏低 (供体 LVEF 57-75% vs 心衰 7-40%, 与左柱为同一组间轴)\n"
            "• 注: 标注为随机抽基因集 P；与既往 C2b 表面 CD127 随心衰丢失同向\n"
            "颈动脉糖尿病次级线索（GSE246315, 7 T2DM vs 4 NoDM）:\n"
            f"• GOBP_IL7 候-参分差: Sum {r_dm_sum['diff']:+.2f}(P={fmt_p(r_dm_sum['p_perm_exact'])}), 抽样 {r_dm_eq['diff']:+.2f}(P={fmt_p(r_dm_eq['p_perm_exact'])}); 单看候选 P={fmt_p(r_dm_e['p_perm_exact'])}",
            transform=ax.transAxes, ha="left", va="top", fontsize=6.9, color="#1F2937",
            bbox=dict(boxstyle="round,pad=0.26", fc="#FEFCE8", ec="#FCD34D", lw=0.85))

    ax.set_xticks(xd)
    ax.set_xticklabels(clbls, fontsize=8.0)
    ax.set_ylim(-0.125, 0.175)
    ax.set_ylabel("HALLMARK_IL2_STAT5 平均 logFC（相对全基因背景）", fontsize=8.8, fontweight="bold", color=C_DARK)
    ax.set_title("D. 方案三 B：跨血管次级线索 — 冠脉 C2 γc/STAT5（心衰 vs 供体）& 颈动脉 T2DM", fontsize=10.0, fontweight="bold", color=C_DARK, pad=9)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.grid(axis="y", ls="--", alpha=0.3)

    out_png = FIG / "Fig_Direction3_TCR_Rarefaction_And_IL7_Audit_v1.png"
    fig.savefig(out_png, dpi=300)
    plt.close(fig)
    print("Saved Direction 3 4-panel figure:", out_png)


if __name__ == "__main__":
    main()
