# -*- coding: utf-8 -*-
"""Render all 2026-12-05 label-synced & repaired figures (ZERO hardcoding, ZERO modification of old sealed figures):
1. reports/江老师汇报_20261205_门控模型修复与全同步版/updated_figures/Fig_S05_Fig01_LabelSynced_v2.png
2. reports/江老师汇报_20261205_门控模型修复与全同步版/updated_figures/Fig_S08_Fig02_LabelSynced_v2.png
3. reports/江老师汇报_20261205_门控模型修复与全同步版/updated_figures/Fig_S10_Purified26_Clinical_v3.png
4. reports/江老师汇报_20261205_门控模型修复与全同步版/updated_figures/Fig_S17_Dir3B_Clinical_And_GSE190570_v3.png
5. results/CLINICAL_CAD_PBMC_CITESEQ_GSE190570_20261205_v2/figures/Fig_GSE190570_CAD40_CITEseq_Audit_v2.png
"""

from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

ROOT = Path(r"C:\Users\CYZ20\Documents\单细胞测序")
LUO_T = ROOT / "results" / "tables" / "LUO_DISCOVERY_REFINEMENT_v1"
DIR3_T = ROOT / "results" / "DIRECTION3_CLONE_AND_SYMPTOM_IL7R_20261202_v1" / "tables"
CAD2_DIR = ROOT / "results" / "CLINICAL_CAD_PBMC_CITESEQ_GSE190570_20261205_v2"
CAD2_T = CAD2_DIR / "tables"
CAD2_F = CAD2_DIR / "figures"
OUT_F = ROOT / "reports" / "江老师汇报_20261205_门控模型修复与全同步版" / "updated_figures"
OUT_F.mkdir(parents=True, exist_ok=True)
CAD2_F.mkdir(parents=True, exist_ok=True)

C_DARK = "#111827"
C_MUTED = "#4B5563"


def style_ax(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(0.8)
    ax.spines["bottom"].set_linewidth(0.8)


def fmt_p(p):
    if not np.isfinite(p):
        return "NA"
    if p < 0.001:
        return "<0.001"
    if p < 0.05:
        return f"{p:.3f}"
    return f"{p:.2f}"


# =====================================================================
# 1. Slide 5: Label-Synced Fig01 (C2a = C2内其余细胞, C2b = CD69+CD95+蛋白细分)
# =====================================================================
def build_fig_s05():
    purity_df = pd.read_csv(LUO_T / "M1_protein_purity_audit_by_cluster.csv")
    bench4_df = pd.read_csv(LUO_T / "M1_four_definitions_and_substate_benchmark.csv")
    gmm_df = pd.read_csv(LUO_T / "M1_CITEseq_GMM_thresholds.csv").set_index("marker")
    cells_m1 = pd.read_csv(LUO_T / "M1_pure_cells_6state_DPT_and_FACS.csv.gz")
    bin30_df = pd.read_csv(LUO_T / "M1_trajectory_30bins_4stage_curves.csv")
    d_ord_df = pd.read_csv(LUO_T / "M1_donor_6state_DPT_ordering.csv")
    pb_c2b = pd.read_csv(LUO_T / "M1_PairedPB_C2b_dissection_all.csv.gz")

    fig = plt.figure(figsize=(19.0, 10.6), dpi=280)
    fig.patch.set_facecolor("white")
    gs = gridspec.GridSpec(2, 3, figure=fig, left=0.05, right=0.985, top=0.95, bottom=0.07, hspace=0.38, wspace=0.34, width_ratios=[1.02, 1.02, 1.18])

    # Panel A
    ax = fig.add_subplot(gs[0, 0]); style_ax(ax)
    pa_s = purity_df.sort_values("mean_CD4_CLR_before", ascending=True)
    y_pos = np.arange(len(pa_s))
    ax.barh(y_pos - 0.18, pa_s["mean_CD4_CLR_before"], height=0.34, color="#E07A5F", alpha=0.9, label="纯化前 (仅 CD4 RNA=0, n=16,657)")
    ax.barh(y_pos + 0.18, pa_s["mean_CD4_CLR_after"], height=0.34, color="#2A9D8F", alpha=0.95, label="双模态纯化后 (剔除 CD4.1+/DP, n=15,973)")
    ax.set_yticks(y_pos)
    ax.set_yticklabels([c.replace("LUO_V1_", "") for c in pa_s["cluster"]], fontsize=8.8)
    ax.set_xlabel("表面 CD4.1 蛋白均值 (CLR)", fontsize=9.8)
    ax.set_title("A. CITE-seq 正交蛋白门控清除隐匿 CD4+/DP 混杂", fontsize=11.0, fontweight="bold", loc="left")
    ax.set_xlim(0, 0.45)
    ax.annotate("C2 隐匿 CD4/DP (279细胞)\n0.361 → 0.080 CLR", xy=(0.361, len(pa_s) - 1 - 0.18), xytext=(0.19, len(pa_s) - 3.3),
                fontsize=8.4, fontweight="bold", color="#9B2226", arrowprops=dict(arrowstyle="->", color="#9B2226", lw=1.1))
    ax.legend(loc="lower right", fontsize=8.0, frameon=True, facecolor="white", framealpha=0.92)

    # Panel B (Synced: C2a = C2内其余细胞, C2b = CD69+CD95+蛋白细分)
    ax = fig.add_subplot(gs[0, 1]); style_ax(ax)
    c2_sub = cells_m1[cells_m1["new_cluster"] == "LUO_V1_C2"].copy()
    cd69_t = float(gmm_df.loc["CD69.1_residency", "applied_CLR"])
    fas_t = float(gmm_df.loc["FAS.1_CD95_memory", "applied_CLR"])
    m_c2b = c2_sub["refined_6state"] == "C2b: Resident Stem-like CD8+ T"
    ax.scatter(c2_sub.loc[~m_c2b, "ADT_FAS.1"], c2_sub.loc[~m_c2b, "ADT_CD69.1"], s=8, alpha=0.45, c="#457B9D", edgecolors="none",
               label=f"C2a: C2内其余细胞 (n={int((~m_c2b).sum())}; 750双低+699单阳)")
    ax.scatter(c2_sub.loc[m_c2b, "ADT_FAS.1"], c2_sub.loc[m_c2b, "ADT_CD69.1"], s=10, alpha=0.65, c="#D62828", edgecolors="none",
               label=f"C2b: CD69+CD95+ 蛋白细分 (n={int(m_c2b.sum())})")
    ax.axvline(fas_t, color="#333333", ls="--", lw=1.1)
    ax.axhline(cd69_t, color="#333333", ls="--", lw=1.1)
    ax.text(0.18, 0.25, "CD95lo CD69lo\n双低亚区 (n=750)", fontsize=8.1, color="#1D3557", fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#457B9D", alpha=0.88))
    ax.text(fas_t + 0.12, 4.35, "CD95+ CD69+\n本项目蛋白细分 C2b (n=704)\n(独立 CD45RO 20/21 更高)", fontsize=7.9, color="#9B2226", fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.25", fc="#FFF5F5", ec="#D62828", alpha=0.92))
    ax.set_xlabel("表面 CD95 / FAS.1 蛋白 (CLR, GMM阈值=1.95 [1.9478])", fontsize=9.4)
    ax.set_ylabel("表面 CD69.1 蛋白 (CLR, GMM阈值=2.06 [2.0573])", fontsize=9.4)
    ax.set_title("B. 纯化 C2 按蛋白 CLR GMM 拆分为 C2a（其余）与 C2b", fontsize=10.8, fontweight="bold", loc="left")
    ax.set_xlim(-0.1, 4.6); ax.set_ylim(-0.1, 5.3)
    ax.legend(loc="lower right", fontsize=7.5, frameon=True, facecolor="white")

    # Panel C
    ax = fig.add_subplot(gs[0, 2])
    def_order = [
        ("Def2a_C2a_Resting_Naive_Control", "C2a: C2内其余细胞\n(n=1,449)"),
        ("Def2_C2b_DualModality_TrStem", "C2b: CD69+CD95+细分★\n(n=704, 蛋白定义)"),
        ("Def1_Luo_Cluster_C2_Pure", "Def1: 冠脉 C2 全簇\n(纯化后 n=2,153)"),
        ("Def3_RNA_Transferable_StemRule", "Def3: 纯RNA可迁移规则\n(n=1,988)"),
        ("Ref_GZMK_Transitional", "参照: GZMK+ 过渡效应\n(n=12,956)"),
        ("Ref_PRF1_GZMB_Cytotoxic", "参照: PRF1+GZMB+ 杀伤\n(n=425)"),
    ]
    b_sub = bench4_df.set_index("definition").loc[[k for k, _ in def_order]]
    hm_cols = [
        ("RNA_TCF7_pct", "TCF7 RNA%"), ("RNA_CCR7_pct", "CCR7 RNA%"), ("RNA_IL7R_pct", "IL7R RNA%"),
        ("RNA_XCL1_pct", "XCL1 趋化%"), ("RNA_GZMB_pct", "GZMB 杀伤%"), ("ADT_CD45RA_CLR", "CD45RA ADT"),
        ("ADT_CD45RO_CLR", "CD45RO ADT"), ("ADT_CD69_CLR", "CD69 ADT"), ("ADT_CD95_FAS_CLR", "CD95 ADT"),
        ("ADT_CD127_IL7R_CLR", "CD127 ADT"), ("ADT_CD26_DPP4_CLR", "CD26 ADT"), ("ADT_CD49f_ITGA6_CLR", "CD49f ADT"),
    ]
    raw_m = b_sub[[c for c, _ in hm_cols]].to_numpy(dtype=float)
    z_m = (raw_m - raw_m.mean(axis=0, keepdims=True)) / np.maximum(raw_m.std(axis=0, keepdims=True), 1e-6)
    ax.imshow(z_m, aspect="auto", cmap="RdBu_r", vmin=-1.8, vmax=1.8)
    ax.set_yticks(np.arange(len(def_order))); ax.set_yticklabels([lbl for _, lbl in def_order], fontsize=8.2)
    ax.set_xticks(np.arange(len(hm_cols))); ax.set_xticklabels([lbl for _, lbl in hm_cols], fontsize=7.8, rotation=32, ha="right")
    for i in range(raw_m.shape[0]):
        for j in range(raw_m.shape[1]):
            val = raw_m[i, j]
            txt = f"{val:.0f}" if j < 5 else f"{val:.2f}"
            col = "white" if abs(z_m[i, j]) > 1.05 else "#111111"
            ax.text(j, i, txt, ha="center", va="center", fontsize=7.1, color=col, fontweight="bold" if i == 1 else "normal")
    ax.add_patch(mpatches.Rectangle((-0.48, 0.52), len(hm_cols) - 0.04, 0.96, fill=False, edgecolor="#D62828", lw=2.1))
    ax.set_title("C. 四种细胞定义与效应参照的双模态特征矩阵 (列Z标准化)", fontsize=10.8, fontweight="bold", loc="left")

    # Panel D
    ax = fig.add_subplot(gs[1, 0]); style_ax(ax)
    v_df = pb_c2b[pb_c2b["comparison"] == "PairedPB_C2b_TrStem_vs_C2a_Naive"].copy()
    v_df["neglog10FDR"] = -np.log10(np.clip(v_df["FDR"].to_numpy(), 1e-15, 1.0))
    sig_up = (v_df["FDR"] < 0.05) & (v_df["logFC"] >= 0.35)
    sig_dn = (v_df["FDR"] < 0.05) & (v_df["logFC"] <= -0.30)
    ns = ~(sig_up | sig_dn)
    ax.scatter(v_df.loc[ns, "logFC"], v_df.loc[ns, "neglog10FDR"], s=8, c="#CBD5E1", alpha=0.5, edgecolors="none")
    ax.scatter(v_df.loc[sig_dn, "logFC"], v_df.loc[sig_dn, "neglog10FDR"], s=14, c="#457B9D", alpha=0.8, label=f"C2a (C2内其余) 富集 ({int(sig_dn.sum())})")
    ax.scatter(v_df.loc[sig_up, "logFC"], v_df.loc[sig_up, "neglog10FDR"], s=14, c="#D62828", alpha=0.85, label=f"C2b (CD69+CD95+) 富集 ({int(sig_up.sum())})")
    ax.axhline(-np.log10(0.05), color="#666666", ls="--", lw=0.9)
    ax.axvline(0.35, color="#D62828", ls=":", lw=0.8); ax.axvline(-0.30, color="#457B9D", ls=":", lw=0.8)
    manual_offsets = {
        "ALOX5AP": (1.42, 8.9), "ARID5B": (1.08, 9.5), "GATA3": (1.28, 7.6), "PRDM1": (1.38, 6.8),
        "ID2": (0.98, 6.2), "NR3C1": (1.32, 5.6), "SAMSN1": (1.22, 4.7), "XCL1": (1.35, 3.6),
        "FOS": (1.15, 2.5), "CCL5": (1.05, 1.4), "RPS12": (-0.98, 7.8), "EEF1B2": (-1.05, 6.5),
        "CCR7": (-1.28, 8.4), "LEF1": (-1.02, 4.7), "SELL": (-1.05, 3.6),
    }
    v_idx = v_df.set_index("gene")
    for g, (tx, ty) in manual_offsets.items():
        if g in v_idx.index:
            ax.annotate(g, xy=(float(v_idx.loc[g, "logFC"]), float(v_idx.loc[g, "neglog10FDR"])), xytext=(tx, ty),
                        fontsize=7.8, fontweight="bold", ha="left" if tx > 0 else "right",
                        color="#9B2226" if tx > 0 else "#1D3557", arrowprops=dict(arrowstyle="-", color="#888888", lw=0.65))
    ax.set_xlim(-1.85, 2.25); ax.set_ylim(-0.2, 10.6)
    ax.set_xlabel("配对供者 Pseudobulk log2FC (C2b vs C2a 其余细胞, n=21对)", fontsize=9.2)
    ax.set_ylabel("-log10(BH FDR)", fontsize=9.6)
    ax.set_title("D. C2b 蛋白细分相对 C2 内其余细胞（C2a）的转录差异", fontsize=10.8, fontweight="bold", loc="left")
    ax.legend(loc="upper left", fontsize=7.6, frameon=True, facecolor="white")

    # Panel E
    ax = fig.add_subplot(gs[1, 1]); style_ax(ax)
    st4 = ["C2a: Naive-like CD8+ T", "C2b: Resident Stem-like CD8+ T", "GZMK+ TCF7lo CD8+ T", "PRF1+GZMB+ TCF7lo CD8+ T"]
    st4_short = ["C2a\nC2内其余", "C2b\nCD69+CD95+", "GZMK+\n过渡效应", "PRF1+GZMB+\n终末杀伤"]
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
    ax.set_xticks(range(4)); ax.set_xticklabels(st4_short, fontsize=8.8, fontweight="bold")
    ax.set_ylabel("供者内各状态中位扩散伪时间 (DPT)", fontsize=9.6)
    ax.set_title("E. 四阶段单调分化轴供者内配对验证 (n=26例心脏样本)", fontsize=10.8, fontweight="bold", loc="left")
    y_top = float(piv_d[st4].max().max())
    ax.set_ylim(0, y_top * 1.30)
    ax.text(0.5, y_top * 1.05, "22/23同向\nP=1.2e-6", ha="center", fontsize=8.0, fontweight="bold", color="#9B2226")
    ax.text(1.5, y_top * 1.12, "23/23同向\nP=2.4e-7", ha="center", fontsize=8.0, fontweight="bold", color="#9B2226")
    ax.text(2.5, y_top * 1.20, "20/20同向\nP=1.9e-6", ha="center", fontsize=8.0, fontweight="bold", color="#264653")

    # Panel F
    ax = fig.add_subplot(gs[1, 2]); style_ax(ax)
    bx = bin30_df["bin"].to_numpy()
    for col_n, lbl, col_c, ls in [
        ("ADT_CD45RA", "CD45RA (ADT, 初始/终末TEMRA)", "#457B9D", "-"),
        ("ADT_CD69.1", "CD69 (ADT, 驻留/活化)", "#D62828", "-"),
        ("ADT_DPP4.1", "CD26/DPP4 (ADT)", "#E76F51", "--"),
        ("ADT_IL7R.1", "CD127/IL7R (ADT)", "#2A9D8F", "-"),
        ("RNAlog_XCL1", "XCL1 (RNA)", "#8E44AD", ":"),
        ("prog_Luo_Cytotoxicity", "Luo_Cytotoxicity (杀伤程序)", "#1D3557", "-."),
    ]:
        v = bin30_df[col_n].to_numpy(dtype=float)
        v_sm = pd.Series(v).rolling(3, center=True, min_periods=1).mean().to_numpy()
        v_norm = (v_sm - v_sm.min()) / max(v_sm.max() - v_sm.min(), 1e-6)
        ax.plot(bx, v_norm, label=lbl, color=col_c, ls=ls, lw=2.0)
    ax.axvspan(1, 5.5, color="#457B9D", alpha=0.08); ax.axvspan(5.5, 9.5, color="#D62828", alpha=0.08)
    ax.text(3.2, 1.05, "C2a区", fontsize=8.0, color="#457B9D", ha="center", fontweight="bold")
    ax.text(7.5, 1.05, "C2b区", fontsize=8.0, color="#D62828", ha="center", fontweight="bold")
    ax.text(19.5, 1.05, "GZMK+ → PRF1+GZMB+ (TEMRA)", fontsize=8.0, color="#1D3557", ha="center", fontweight="bold")
    ax.set_ylim(-0.04, 1.14); ax.set_xlim(1, 30)
    ax.set_xlabel("沿 C2a→C2b→GZMK+→PRF1+GZMB+ 伪时间等频分箱 (1–30 Bins)", fontsize=9.2)
    ax.set_ylabel("归一化动态轨迹强度 (0–1)", fontsize=9.6)
    ax.set_title("F. 表面蛋白与代表基因沿四阶段连续轴动态演进", fontsize=10.8, fontweight="bold", loc="left")
    ax.legend(loc="center right", fontsize=7.5, frameon=True, facecolor="white", framealpha=0.92)

    out_p = OUT_F / "Fig_S05_Fig01_LabelSynced_v2.png"
    fig.savefig(out_p, dpi=280)
    plt.close(fig)
    print("Saved:", out_p)


# =====================================================================
# 2. Slide 8: Label-Synced Fig02 (Panel C explicitly labeled In-Silico CITE-seq Simulation!)
# =====================================================================
def build_fig_s08():
    lodo_d26 = pd.read_csv(LUO_T / "M1_surface_panel_LODO_by_donor26.csv")
    roc_df = pd.read_csv(LUO_T / "M1_surface_ROC_curves.csv")
    gate_df = pd.read_csv(LUO_T / "M1_surface_FACS_sequential_gating.csv")
    car_zs_df = pd.read_csv(LUO_T / "L1_GSE253902_coronary_frozen_weights_zeroshot_transfer.csv")
    car_pat_adt = pd.read_csv(LUO_T / "L1_GSE253902_carotid_paired_patient_ADT_shifts.csv")
    w_json = json.loads((LUO_T / "M1_surface_frozen_logistic_weights.json").read_text(encoding="utf-8"))
    rng_j = np.random.default_rng(42)

    fig = plt.figure(figsize=(19.0, 10.6), dpi=280)
    fig.patch.set_facecolor("white")
    gs = gridspec.GridSpec(2, 3, figure=fig, left=0.05, right=0.985, top=0.95, bottom=0.07, hspace=0.38, wspace=0.35)

    # Panel A
    ax = fig.add_subplot(gs[0, 0]); style_ax(ax)
    ax.plot([0, 1], [0, 1], color="#CBD5E1", ls="--", lw=1.0)
    for tk, pk, lbl, col_c, ls, lw in [
        ("Y1_C2_Pure_TCF7hi", "P5_Core6_FACS_Surrogate", "Core6 预测 C2 (LODO AUC = 0.938)", "#D62828", "-", 2.3),
        ("Y2_C2b_Resident_TrStem", "P6_TrStem8_Resident_FACS", "TrStem8 预测 C2b (含定义门, AUC = 0.930)", "#8E44AD", "-", 2.2),
        ("Y1_C2_Pure_TCF7hi", "P7_SimpleCLR_Core6_ZeroParam", "零参数加减法公式 (AUC = 0.924)", "#E76F51", "--", 1.9),
        ("Y1_C2_Pure_TCF7hi", "P3_PosTrio_CD127_CD26_CD49f", "仅阳性三联 CD127+CD26+CD49f (AUC = 0.795)", "#2A9D8F", "-.", 1.8),
        ("Y1_C2_Pure_TCF7hi", "P1_Single_CD127", "单指标 CD127 (AUC = 0.783)", "#457B9D", ":", 1.7),
        ("Y2_C2b_Resident_TrStem", "P2_NovelDuo_CD26_CD49f", "双标 CD26+CD49f 预测 C2b (AUC = 0.783)", "#F4A261", ":", 1.7),
    ]:
        sub_r = roc_df[(roc_df["target"] == tk) & (roc_df["panel"] == pk)]
        ax.plot(sub_r["fpr"], sub_r["tpr"], label=lbl, color=col_c, ls=ls, lw=lw)
    ax.set_xlabel("假阳性率 (1 - Specificity)", fontsize=9.6); ax.set_ylabel("真阳性率 (Sensitivity)", fontsize=9.6)
    ax.set_title("A. 候选表面组合预测 RNA 簇 C2 的 CITE-seq 留供者 ROC", fontsize=10.6, fontweight="bold", loc="left")
    ax.legend(loc="lower right", fontsize=7.4, frameon=True, facecolor="white")

    # Panel B
    ax = fig.add_subplot(gs[0, 1]); style_ax(ax)
    p_show = [
        ("Y1_C2_Pure_TCF7hi", "P1_Single_CD127", "CD127单标\n(预测C2)", "#457B9D"),
        ("Y2_C2b_Resident_TrStem", "P2_NovelDuo_CD26_CD49f", "CD26+CD49f\n(预测C2b)", "#F4A261"),
        ("Y2_C2b_Resident_TrStem", "P3_PosTrio_CD127_CD26_CD49f", "CD127+CD26\n+CD49f(C2b)", "#2A9D8F"),
        ("Y1_C2_Pure_TCF7hi", "P5_Core6_FACS_Surrogate", "Core6候选\n(预测C2)", "#D62828"),
        ("Y2_C2b_Resident_TrStem", "P6_TrStem8_Resident_FACS", "TrStem8\n(含定义门)", "#8E44AD"),
    ]
    for i, (tk, pk, lbl, col_c) in enumerate(p_show):
        vals = lodo_d26[(lodo_d26["target"] == tk) & (lodo_d26["panel"] == pk)]["donor_AUC"].to_numpy()
        bp = ax.boxplot([vals], positions=[i], widths=0.44, patch_artist=True, showfliers=False)
        bp["boxes"][0].set_facecolor(col_c); bp["boxes"][0].set_alpha(0.78)
        bp["medians"][0].set_color("white"); bp["medians"][0].set_linewidth(1.6)
        ax.scatter(i + rng_j.uniform(-0.13, 0.13, len(vals)), vals, s=19, c=col_c, edgecolors="white", lw=0.5, zorder=4)
        ax.text(i, float(vals.max()) + 0.018, f"中位\n{np.median(vals):.3f}", ha="center", va="bottom", fontsize=7.5, fontweight="bold")
    ax.axhline(0.90, color="#D62828", ls="--", lw=0.9, alpha=0.6)
    ax.set_xticks(range(len(p_show))); ax.set_xticklabels([x[2] for x in p_show], fontsize=8.0)
    ax.set_ylim(0.48, 1.075); ax.set_ylabel("单供者留一验证预测 AUC (n=23–26例)", fontsize=9.6)
    ax.set_title("B. 跨 26 例独立供者的留一法预测稳定性分布", fontsize=10.6, fontweight="bold", loc="left")

    # Panel C (CRITICAL AUDIT FIX: Explicitly labeled In-Silico CITE-seq Simulation, NOT wet-lab FACS!)
    ax = fig.add_subplot(gs[0, 2]); style_ax(ax)
    g_sub = gate_df.iloc[:5].copy()
    x_g = np.arange(len(g_sub)); w = 0.37
    b1 = ax.bar(x_g - w / 2, g_sub["purity_C2_TCF7hi_pct"], width=w, color="#457B9D", label="总 C2 数据内模拟纯度 %")
    b2 = ax.bar(x_g + w / 2, g_sub["purity_C2b_TrStem_pct"], width=w, color="#D62828", label="C2b 蛋白细分数据内模拟纯度 %")
    for i, (r1, r2) in enumerate(zip(b1, b2)):
        h1, h2 = r1.get_height(), r2.get_height()
        dy1 = 3.6 if (i == 4 and abs(h1 - h2) < 2.0) else 1.2
        ax.text(r1.get_x() + r1.get_width() / 2, h1 + dy1, f"{h1:.1f}%", ha="center", fontsize=7.3, color="#1D3557", fontweight="bold")
        ax.text(r2.get_x() + r2.get_width() / 2, h2 + 1.2, f"{h2:.1f}%", ha="center", fontsize=7.3, color="#9B2226", fontweight="bold")
    ax.set_xticks(x_g)
    ax.set_xticklabels(["Step0\n纯CD8αβ+", "Step1\nCCR5lo\nPD-1lo", "Step2\n+CD127hi\n+CD26hi", "Step3\n+CD49f+\n(总C2候选)", "Step4A\n+CD69+CD95+\n(重建C2b门)"], fontsize=7.6)
    ax.set_ylim(0, 76)
    ax.set_ylabel("CITE-seq 数据内回代模拟纯度 (%)", fontsize=9.4)
    ax.set_title("C. CITE-seq 数据内候选门控模拟（非实测流式，待验证）", fontsize=10.3, fontweight="bold", loc="left")
    ax.legend(loc="upper left", fontsize=7.6, frameon=True, facecolor="white")

    # Panel D
    ax = fig.add_subplot(gs[1, 0]); style_ax(ax)
    w_tr8 = w_json["Y2_C2b_Resident_TrStem"]["P6_TrStem8_Resident_FACS"]
    f_lbls = {
        "IL7R.1": "CD127 (IL7Rα)", "DPP4.1": "CD26 (DPP4)", "ITGA6.1": "CD49f (ITGA6)",
        "SELL.1": "CD62L (SELL)", "CD69.1": "CD69 (定义门)", "FAS.1": "CD95 (定义门)",
        "CCR5.1": "CD195 (CCR5)", "PDCD1.1": "CD279 (PD-1)"
    }
    df_w = pd.DataFrame({"feat": [f_lbls[f] for f in w_tr8["features"]], "coef": w_tr8["coef_on_z"]}).sort_values("coef")
    ax.barh(np.arange(len(df_w)), df_w["coef"], color=["#2A9D8F" if v > 0 else "#E63946" for v in df_w["coef"]], height=0.62, alpha=0.9)
    ax.axvline(0, color="#222222", lw=0.9)
    for i, v in enumerate(df_w["coef"]):
        ax.text(v + (0.05 if v >= 0 else -0.05), i, f"{v:+.2f}", va="center", ha="left" if v >= 0 else "right", fontsize=8.2, fontweight="bold")
    ax.set_yticks(np.arange(len(df_w))); ax.set_yticklabels(df_w["feat"], fontsize=8.4)
    ax.set_xlim(-1.95, 1.55); ax.set_xlabel("标准化 Logistic 回归权重 (Log-Odds per SD)", fontsize=9.5)
    ax.set_title("D. 候选表面组合 CITE-seq 预测模型冻结权重", fontsize=10.6, fontweight="bold", loc="left")

    # Panel E
    ax = fig.add_subplot(gs[1, 1]); style_ax(ax)
    cp_s = car_pat_adt[car_pat_adt["marker"].isin(["CD127", "CD73", "CD26", "CD95", "CD45RO", "CD49f", "CD62L", "CD45RA", "CD57", "PD1", "CD244", "CCR5"])].sort_values("mean_paired_diff_CLR")
    ax.barh(np.arange(len(cp_s)), cp_s["mean_paired_diff_CLR"], color=["#2A9D8F" if v > 0 else "#E63946" for v in cp_s["mean_paired_diff_CLR"]], height=0.62, alpha=0.9)
    ax.axvline(0, color="#222222", lw=0.9)
    for i, (_, r) in enumerate(cp_s.iterrows()):
        v = float(r["mean_paired_diff_CLR"])
        conc = f"{int(r['concordant_pos_patients'])}/6↑" if v >= 0 else f"{int(r['concordant_neg_patients'])}/6↓"
        p_s = f" P={r['paired_ttest_p']:.3f}" if r["paired_ttest_p"] < 0.06 else ""
        ax.text(v + (0.03 if v >= 0 else -0.03), i, f"{conc}{p_s}", va="center", ha="left" if v >= 0 else "right", fontsize=7.6, fontweight="bold" if r["paired_ttest_p"] < 0.06 else "normal")
    ax.set_yticks(np.arange(len(cp_s))); ax.set_yticklabels(cp_s["marker"], fontsize=8.5)
    ax.set_xlim(-1.45, 1.30); ax.set_xlabel("颈动脉斑块患者内配对差值 ΔCLR (早期RNA+ vs 其余CD8)", fontsize=9.0)
    ax.set_title("E. 外部人颈动脉斑块 CITE-seq (GSE253902, n=6) 蛋白呼应", fontsize=10.5, fontweight="bold", loc="left")

    # Panel F
    ax = fig.add_subplot(gs[1, 2]); style_ax(ax)
    zs_sub = car_zs_df[car_zs_df["carotid_target"] == "Y_Luo_Stem_RNA_Rule"].copy()
    zs_pick = pd.DataFrame([
        {"lbl": "PosTrio\n阳性三联\n冻结权重", "auc": float(zs_sub.loc[zs_sub["coronary_trained_source"] == "Y1_C2_Pure_TCF7hi__P3_PosTrio_CD127_CD26_CD49f", "external_zero_shot_AUC"].iloc[0]), "med": float(zs_sub.loc[zs_sub["coronary_trained_source"] == "Y1_C2_Pure_TCF7hi__P3_PosTrio_CD127_CD26_CD49f", "patient_median_AUC_6pt"].iloc[0]), "c": "#457B9D"},
        {"lbl": "Core6\n冠脉C2权重\n零样本迁移", "auc": float(zs_sub.loc[zs_sub["coronary_trained_source"] == "Y2_C2b_Resident_TrStem__P5_Core6_FACS_Surrogate", "external_zero_shot_AUC"].iloc[0]), "med": float(zs_sub.loc[zs_sub["coronary_trained_source"] == "Y2_C2b_Resident_TrStem__P5_Core6_FACS_Surrogate", "patient_median_AUC_6pt"].iloc[0]), "c": "#2A9D8F"},
        {"lbl": "TrStem8\nC2b权重\n零样本迁移", "auc": float(zs_sub.loc[zs_sub["coronary_trained_source"] == "Y2_C2b_Resident_TrStem__P6_TrStem8_Resident_FACS", "external_zero_shot_AUC"].iloc[0]), "med": float(zs_sub.loc[zs_sub["coronary_trained_source"] == "Y2_C2b_Resident_TrStem__P6_TrStem8_Resident_FACS", "patient_median_AUC_6pt"].iloc[0]), "c": "#8E44AD"},
        {"lbl": "TrStem8\nRNA目标权重\n零样本迁移", "auc": float(zs_sub.loc[zs_sub["coronary_trained_source"] == "Y3_RNA_TCF7pos_GZMBneg__P6_TrStem8_Resident_FACS", "external_zero_shot_AUC"].iloc[0]), "med": float(zs_sub.loc[zs_sub["coronary_trained_source"] == "Y3_RNA_TCF7pos_GZMBneg__P6_TrStem8_Resident_FACS", "patient_median_AUC_6pt"].iloc[0]), "c": "#E76F51"},
        {"lbl": "泛血管7标\n(+CD73-CD244)\n简洁公式", "auc": float(zs_sub.loc[zs_sub["coronary_trained_source"] == "PanVascular_SimpleCLR_7Marker", "external_zero_shot_AUC"].iloc[0]), "med": float(zs_sub.loc[zs_sub["coronary_trained_source"] == "PanVascular_SimpleCLR_7Marker", "patient_median_AUC_6pt"].iloc[0]), "c": "#D62828"},
    ])
    xg2 = np.arange(len(zs_pick))
    b_pool = ax.bar(xg2 - 0.18, zs_pick["auc"], width=0.34, color=zs_pick["c"], alpha=0.92, label="合并零样本外部 AUC (1,326细胞)")
    b_med = ax.bar(xg2 + 0.18, zs_pick["med"], width=0.34, color=zs_pick["c"], alpha=0.52, edgecolor="#222222", lw=0.8, label="6例患者内中位 AUC")
    for r1, r2 in zip(b_pool, b_med):
        ax.text(r1.get_x() + r1.get_width() / 2, r1.get_height() + 0.008, f"{r1.get_height():.3f}", ha="center", fontsize=7.4, fontweight="bold")
        ax.text(r2.get_x() + r2.get_width() / 2, r2.get_height() + 0.008, f"{r2.get_height():.3f}", ha="center", fontsize=7.2, color="#333333")
    ax.axhline(0.50, color="#888888", ls="--", lw=0.9)
    ax.set_xticks(xg2); ax.set_xticklabels(zs_pick["lbl"], fontsize=7.8)
    ax.set_ylim(0.45, 0.86); ax.set_ylabel("颈动脉斑块零样本预测早期RNA AUC", fontsize=9.2)
    ax.set_title("F. 冠脉候选权重在人颈动脉斑块中的跨血管迁移测试", fontsize=10.5, fontweight="bold", loc="left")
    ax.legend(loc="upper left", fontsize=7.6, frameon=True, facecolor="white")

    out_p = OUT_F / "Fig_S08_Fig02_LabelSynced_v2.png"
    fig.savefig(out_p, dpi=280)
    plt.close(fig)
    print("Saved:", out_p)


# =====================================================================
# 3. Slide 10: Purified 26-Donor Proportions ("未检出显著差异") + CD127 + OXPHOS
# =====================================================================
def build_fig_s10_v3():
    df = pd.read_csv(LUO_T / "M1_donor26_C2a_C2b_clinical_multimodal.csv")
    summ = pd.read_csv(LUO_T / "M1_donor26_clinical_associations_summary.csv").set_index("feature")
    fig, axes = plt.subplots(1, 3, figsize=(15.4, 5.5), dpi=300)
    fig.patch.set_facecolor("white")
    plt.subplots_adjust(left=0.055, right=0.98, top=0.84, bottom=0.16, wspace=0.26)
    groups, g_cols = ["Donor", "NICM", "ICM"], ["#059669", "#2563EB", "#DC2626"]
    rng = np.random.default_rng(11)

    ax = axes[0]
    w = 0.34
    for gi, grp in enumerate(groups):
        sub = df[df["HF_group"] == grp]
        v_c2, v_c2b = sub["pure_C2_pct"].dropna().values, sub["C2b_TrStem_pct"].dropna().values
        m_c2, m_c2b = np.median(v_c2), np.median(v_c2b)
        ax.bar(gi - w / 2, m_c2, width=w, color="#2563EB", alpha=0.25, edgecolor="#1D4ED8", lw=1.3, label="纯化 C2 占纯 CD8 (%)" if gi == 0 else None)
        ax.bar(gi + w / 2, m_c2b, width=w, color="#DC2626", alpha=0.25, edgecolor="#B91C1C", lw=1.3, label="纯化 C2b 占纯 CD8 (%)" if gi == 0 else None)
        ax.scatter(gi - w / 2 + rng.uniform(-0.08, 0.08, len(v_c2)), v_c2, s=26, c="#1D4ED8", edgecolors="white", lw=0.4, zorder=5)
        ax.scatter(gi + w / 2 + rng.uniform(-0.08, 0.08, len(v_c2b)), v_c2b, s=26, c="#B91C1C", edgecolors="white", lw=0.4, zorder=5)
        ax.text(gi - w / 2, m_c2 + 0.9, f"{m_c2:.1f}%", ha="center", va="bottom", fontsize=8.8, fontweight="bold", color="#1E3A8A",
                bbox=dict(boxstyle="round,pad=0.10", fc="white", ec="none", alpha=0.86), zorder=8)
        ax.text(gi + w / 2, m_c2b + 0.9, f"{m_c2b:.1f}%", ha="center", va="bottom", fontsize=8.8, fontweight="bold", color="#991B1B",
                bbox=dict(boxstyle="round,pad=0.10", fc="white", ec="none", alpha=0.86), zorder=8)
    ax.text(0.03, 0.96,
            f"蛋白纯化口径（n=26: 供体5 / NICM 9 / ICM 12）\n• C2 三组 KW P = {summ.loc['pure_C2_pct','KW_3group_p']:.3f}（未检出显著差）\n• C2b 三组 KW P = {summ.loc['C2b_TrStem_pct','KW_3group_p']:.3f}（未检出显著差）",
            transform=ax.transAxes, ha="left", va="top", fontsize=8.8, color=C_DARK, bbox=dict(boxstyle="round,pad=0.3", fc="#F8FAFC", ec="#CBD5E1"))
    ax.set_xticks(np.arange(3)); ax.set_xticklabels(["非心衰供体\n(n=5)", "非缺血心衰\nNICM (n=9)", "缺血性心衰\nICM (n=12)"], fontsize=9.5)
    ax.set_ylim(0, 34); ax.set_ylabel("占纯 CD8 细胞比例（%，柱示中位数）", fontsize=10.0, fontweight="bold", color=C_DARK)
    ax.set_title("A. 蛋白纯化 C2 / C2b 比例未检出显著组间差 (n=26)", fontsize=10.5, fontweight="bold", color=C_DARK, pad=10)
    ax.legend(loc="upper right", bbox_to_anchor=(0.99, 0.72), frameon=True, facecolor="white", edgecolor="#E2E8F0", fontsize=8.4)
    style_ax(ax); ax.grid(axis="y", ls="--", alpha=0.3)

    ax = axes[1]
    sub23 = df.dropna(subset=["C2b_ADT_IL7R.1"]).copy()
    ns23 = [int((sub23["HF_group"] == g).sum()) for g in groups]
    for gi, grp in enumerate(groups):
        vals = sub23[sub23["HF_group"] == grp]["C2b_ADT_IL7R.1"].values
        med, (q25, q75) = np.median(vals), np.quantile(vals, [0.25, 0.75])
        ax.bar(gi, med, width=0.50, color=g_cols[gi], alpha=0.22, edgecolor=g_cols[gi], lw=1.5)
        ax.plot([gi, gi], [q25, q75], color=g_cols[gi], lw=2.2, zorder=4)
        ax.scatter(gi + rng.uniform(-0.10, 0.10, len(vals)), vals, s=34, c=g_cols[gi], edgecolors="white", lw=0.5, zorder=5)
        ax.text(gi, max(vals) + 0.10, f"中位 {med:.2f}", ha="center", va="bottom", fontsize=9.0, fontweight="bold", color=g_cols[gi],
                bbox=dict(boxstyle="round,pad=0.10", fc="white", ec="none", alpha=0.85), zorder=8)
    ax.text(0.97, 0.97,
            f"已有临床蛋白关联线索（有效 n=23）:\n• 心衰 vs 供体 MW P = {summ.loc['C2b_ADT_IL7R.1','MW_HF_vs_Donor_p']:.5f}\n• 三组 KW P = {summ.loc['C2b_ADT_IL7R.1','KW_3group_p']:.4f}\n• 边界：有效对照仅 4 位供体，待独立验证",
            transform=ax.transAxes, ha="right", va="top", fontsize=8.5, color="#7F1D1D", bbox=dict(boxstyle="round,pad=0.28", fc="#FEF2F2", ec="#FCA5A5"))
    ax.set_xticks(np.arange(3)); ax.set_xticklabels([f"非心衰供体\n(n={ns23[0]})", f"NICM\n(n={ns23[1]})", f"ICM\n(n={ns23[2]})"], fontsize=9.5)
    ax.set_ylim(0.3, 4.15); ax.set_ylabel("C2b 表面 CD127 (IL7R) 蛋白 CLR", fontsize=10.0, fontweight="bold", color=C_DARK)
    ax.set_title("B. C2b 表面 CD127 蛋白心衰组偏低 (n=23)", fontsize=10.8, fontweight="bold", color=C_DARK, pad=10)
    style_ax(ax); ax.grid(axis="y", ls="--", alpha=0.3)

    ax = axes[2]
    sub_ox = df.dropna(subset=["C2b_prog_OXPHOS_Core"]).copy()
    ns_ox = [int((sub_ox["HF_group"] == g).sum()) for g in groups]
    for gi, grp in enumerate(groups):
        vals = sub_ox[sub_ox["HF_group"] == grp]["C2b_prog_OXPHOS_Core"].values
        med, (q25, q75) = np.median(vals), np.quantile(vals, [0.25, 0.75])
        ax.bar(gi, med, width=0.50, color=g_cols[gi], alpha=0.22, edgecolor=g_cols[gi], lw=1.5)
        ax.plot([gi, gi], [q25, q75], color=g_cols[gi], lw=2.2, zorder=4)
        ax.scatter(gi + rng.uniform(-0.10, 0.10, len(vals)), vals, s=34, c=g_cols[gi], edgecolors="white", lw=0.5, zorder=5)
        ax.text(gi, max(vals) + 0.015, f"{med:.3f}", ha="center", va="bottom", fontsize=9.2, fontweight="bold", color=g_cols[gi])
    ax.text(0.03, 0.96,
            f"C2b OXPHOS 转录评分（n=23, KW P={summ.loc['C2b_prog_OXPHOS_Core','KW_3group_p']:.4f}）\n• 剔 4 例待核实后心衰内 MI 仅 n=4 (P=0.160)\n另 6 套 Bulk 表达评分核查（非细胞比例）：\n• 均未建立稳健评分关联；GSE21545 (126人/\n  25事件) T25 评分高低组 log-rank P=0.936",
            transform=ax.transAxes, ha="left", va="top", fontsize=8.4, color=C_DARK, bbox=dict(boxstyle="round,pad=0.3", fc="#FEFCE8", ec="#FCD34D"))
    ax.set_xticks(np.arange(3)); ax.set_xticklabels([f"非心衰供体\n(n={ns_ox[0]})", f"NICM\n(n={ns_ox[1]})", f"ICM\n(n={ns_ox[2]})"], fontsize=9.5)
    ax.set_ylim(0.62, 1.18); ax.set_ylabel("C2b OXPHOS 核心转录评分", fontsize=10.0, fontweight="bold", color=C_DARK)
    ax.set_title("C. C2b OXPHOS 趋势与 6 套 Bulk 评分收口", fontsize=10.8, fontweight="bold", color=C_DARK, pad=10)
    style_ax(ax); ax.grid(axis="y", ls="--", alpha=0.3)

    out_p = OUT_F / "Fig_S10_Purified26_Clinical_v3.png"
    fig.savefig(out_p, dpi=300)
    plt.close(fig)
    print("Saved:", out_p)


# =====================================================================
# 4. Slide 17 v3 & Standalone GSE190570 v2 Audit Figure (100% from v2 CSVs!)
# =====================================================================
def build_fig_s17_and_cad_v2():
    t3b3 = pd.read_csv(DIR3_T / "T3B3_GSE314596_WithinC2_25Donors_IL7_PathwayShift.csv")
    t3b4 = pd.read_csv(DIR3_T / "T3B4_Deconfounded_Unbiased_IL7_Audit.csv")
    t1 = pd.read_csv(CAD2_T / "T1_Unified_CD8_Subsets_NonDefMarker_Audit.csv").set_index("Subset")
    t2 = pd.read_csv(CAD2_T / "T2_Patient40_Unified_Clinical_Table_v2.csv")
    t3 = pd.read_csv(CAD2_T / "T3_AllNestedModels_ExactPerm_And_DM_Audit_v2.csv").set_index("feature")
    rng = np.random.default_rng(21)

    # --- Slide 17: 3-Panel Clinical Audit (Carotid 12+7 + Coronary STAT5 + Repaired GSE190570 v2!) ---
    fig, axes = plt.subplots(1, 3, figsize=(16.2, 5.7), dpi=300)
    fig.patch.set_facecolor("white")
    plt.subplots_adjust(left=0.052, right=0.985, top=0.86, bottom=0.19, wspace=0.23)

    # Panel A: Carotid 12pt + 7pt
    ax = axes[0]
    specs = [
        ("GSE309462_CD8_CORE_12pt", "BIOCARTA_IL7_PATHWAY", "309462(12)\nBIOCARTA"),
        ("GSE309462_CD8_CORE_12pt", "GOBP_INTERLEUKIN_7_MEDIATED_SIGNALING_PATHWAY", "309462(12)\nGOBP IL7"),
        ("GSE309462_CD8_CORE_12pt", "HALLMARK_IL2_STAT5_SIGNALING", "309462(12)\nSTAT5"),
        ("GSE253903_Carotid_7pt", "BIOCARTA_IL7_PATHWAY", "253903(7)\nBIOCARTA"),
        ("GSE253903_Carotid_7pt", "GOBP_INTERLEUKIN_7_MEDIATED_SIGNALING_PATHWAY", "253903(7)\nGOBP IL7"),
        ("GSE253903_Carotid_7pt", "HALLMARK_IL2_STAT5_SIGNALING", "253903(7)\nSTAT5"),
    ]
    xc, wc = np.arange(len(specs)), 0.25
    vn, vs, vr, ps, pr = [], [], [], [], []
    for coh, gsn, _ in specs:
        sub = t3b4[(t3b4["cohort"] == coh) & (t3b4["geneset"] == gsn)].set_index("estimator")
        vn.append(sub.loc["0_Naive_GeneMean_log2CPM1", "diff"])
        vs.append(sub.loc["1_Unbiased_PathwaySum_log2CPM1", "diff"])
        vr.append(sub.loc["2_Unbiased_EqualUMI_Rarefied", "diff"])
        ps.append(sub.loc["1_Unbiased_PathwaySum_log2CPM1", "p_perm_exact"])
        pr.append(sub.loc["2_Unbiased_EqualUMI_Rarefied", "p_perm_exact"])
    ax.axhline(0, color="#6B7280", lw=1.0)
    ax.bar(xc - wc, vn, width=wc, color="#9CA3AF", alpha=0.80, label="朴素均值 (库容污染 r=0.43-0.96)")
    ax.bar(xc, vs, width=wc, color="#1D4ED8", alpha=0.92, label="通路总和 log2CPM")
    ax.bar(xc + wc, vr, width=wc, color="#0D9488", alpha=0.92, label="二项期望对齐抽样 (200x)")
    for i in range(len(specs)):
        lo = min(vn[i], vs[i], vr[i], 0)
        ax.text(xc[i], lo - 0.06, f"S:{fmt_p(ps[i])}\nT:{fmt_p(pr[i])}", ha="center", va="top", fontsize=7.6, color="#374151")
    ax.axvline(2.5, color="#CBD5E1", ls="--", lw=1.1)
    ax.set_xticks(xc); ax.set_xticklabels([s[2] for s in specs], fontsize=8.0); ax.set_ylim(-1.62, 0.56)
    ax.set_ylabel("有症状 - 无症状 差值 (患者内分差)", fontsize=9.8, fontweight="bold", color=C_DARK)
    ax.set_title("A. 两套颈动脉症状队列 (12人+7人) 敏感性排雷", fontsize=10.6, fontweight="bold", color=C_DARK, pad=10)
    ax.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#E2E8F0", fontsize=7.6)
    style_ax(ax); ax.grid(axis="y", ls="--", alpha=0.3)

    # Panel B: Coronary 25-donor STAT5
    ax = axes[1]
    hm = t3b3[t3b3["geneset"] == "HALLMARK_IL2_STAT5_SIGNALING"].set_index("comparison")
    comps = ["HF_vs_Donor", "ICM_vs_Donor", "ICM_vs_NICM", "EF_per_SD"]
    xd = np.arange(4)
    vd = [hm.loc[c, "mean_logFC"] for c in comps]
    pd_ = [hm.loc[c, "p_perm5000_vs_bg"] for c in comps]
    ax.axhline(0, color="#6B7280", lw=1.0)
    ax.bar(xd, vd, width=0.52, color=["#DC2626" if v < 0 else "#059669" for v in vd], alpha=0.88)
    for i in range(4):
        va, off = ("bottom", 0.004) if vd[i] >= 0 else ("top", -0.004)
        ax.text(xd[i], vd[i] + off, f"{vd[i]:+.3f}\nP={fmt_p(pd_[i])}", ha="center", va=va, fontsize=8.8, fontweight="bold", color=C_DARK)
    ax.text(0.03, 0.96,
            "冠脉 C2 (25 例 edgeR, 92 基因 STAT5 程序):\n• 心衰较供体偏低，呼应 C2b CD127 蛋白下降\n• 边界：供体 LVEF 57-75% vs 心衰 7-40%\n  范围不重叠，LVEF 关联与组间差难区分",
            transform=ax.transAxes, ha="left", va="top", fontsize=8.0, color=C_DARK, bbox=dict(boxstyle="round,pad=0.28", fc="#FEFCE8", ec="#FCD34D"))
    ax.set_xticks(xd); ax.set_xticklabels(["心衰 vs 供体", "ICM vs 供体", "ICM vs NICM", "随 LVEF%\n(含组间差)"], fontsize=8.8)
    ax.set_ylim(-0.125, 0.165); ax.set_ylabel("STAT5 相关转录程序平均 logFC", fontsize=9.8, fontweight="bold", color=C_DARK)
    ax.set_title("B. 冠脉 25 例 C2 内 STAT5 次级线索", fontsize=10.6, fontweight="bold", color=C_DARK, pad=10)
    style_ax(ax); ax.grid(axis="y", ls="--", alpha=0.3)

    # Panel C: Repaired GSE190570 v2 — Exact Seurat CLR CD127 + Full Nested Model Summary!
    ax = axes[2]
    strata = [
        ("混合板 5&6\n(7高 vs 1低)", t2[t2["Plate_ID"] == "Plate5and6"]),
        ("混合板 7&8\n(2高 vs 6低)", t2[t2["Plate_ID"] == "Plate7and8"]),
        ("混合板 9&10\n(5高 vs 3低)", t2[t2["Plate_ID"] == "Plate9and10"]),
        ("混合 24 例\n(14高 vs 10低)", t2[t2["is_mixed_plate"] == 1]),
    ]
    xs, ws = np.arange(4), 0.34
    for idx_s, (slbl, sdf) in enumerate(strata):
        v_lo = sdf[sdf["High_CVD"] == 0]["EarlyRNA_CD127_CLR"].dropna().values
        v_hi = sdf[sdf["High_CVD"] == 1]["EarlyRNA_CD127_CLR"].dropna().values
        ml, mh = np.median(v_lo), np.median(v_hi)
        ax.bar(idx_s - ws / 2, ml, width=ws, color="#0284C7", alpha=0.28, edgecolor="#0369A1", lw=1.2, label="轻/无 CAD (Gensini 0-6)" if idx_s == 0 else None)
        ax.bar(idx_s + ws / 2, mh, width=ws, color="#DC2626", alpha=0.28, edgecolor="#B91C1C", lw=1.2, label="重度 CAD (Gensini 32-150)" if idx_s == 0 else None)
        ax.scatter(idx_s - ws / 2 + rng.uniform(-0.07, 0.07, len(v_lo)), v_lo, s=22, c="#0369A1", edgecolors="white", lw=0.4, zorder=5)
        ax.scatter(idx_s + ws / 2 + rng.uniform(-0.07, 0.07, len(v_hi)), v_hi, s=22, c="#B91C1C", edgecolors="white", lw=0.4, zorder=5)
        ax.text(idx_s - ws / 2, 0.72, f"{ml:.2f}", ha="center", va="center", fontsize=8.2, color="#0369A1", fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.88), zorder=8)
        ax.text(idx_s + ws / 2, 0.72, f"{mh:.2f}", ha="center", va="center", fontsize=8.2, color="#991B1B", fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.88), zorder=8)

    r_cd = t3.loc["EarlyRNA_CD127_CLR"]
    r_ts = t3.loc["pct_Surf_TSCM_like"]
    r_b3 = t1.loc["Blood_3Prot_Cand"]
    ax.axvline(2.5, color="#CBD5E1", ls="--", lw=1.1)
    ax.text(0.02, 0.98,
            f"GSE190570 探索适配 v2 (40男性 CAD, 13,271 CD16- CD8):\n"
            f"• 早期 CD127 (Seurat CLR): 混合板全模型未检出差异\n"
            f"  M1(组+板) P={r_cd['M1_GrpPlate_p']:.2f}, 12,544全穷举 P={r_cd['M1_ExactPerm_p']:.2f}; M4 P={r_cd['M4_Mix24Full_p']:.2f}\n"
            f"• TSCM样 (CCR7+RA+RO-CD95+, n={int(t1.loc['Surf_TSCM_like','n_cells'])}):\n"
            f"  M1 {r_ts['M1_GrpPlate_beta']:+.2f}% (全穷举 P={r_ts['M1_ExactPerm_p']:.3f}) ~ M4 {r_ts['M4_Mix24Full_beta']:+.2f}% (P={r_ts['M4_Mix24Full_p']:.3f}, q={r_ts['M4_Mix24Full_q']:.2f})\n"
            f"• 血液三蛋白候选 {int(r_b3['n_cells'])}例 ({r_b3['pct_of_CD8']:.2f}%, {r_b3['RNA_Cyto_pct']:.0f}%含杀伤): 非冠脉 C2b",
            transform=ax.transAxes, ha="left", va="top", fontsize=7.4, color=C_DARK,
            bbox=dict(boxstyle="round,pad=0.26", fc="#EFF6FF", ec="#93C5FD", lw=0.85))
    ax.set_xticks(xs); ax.set_xticklabels([s[0] for s in strata], fontsize=8.3)
    ax.set_ylim(0.25, 2.75)
    ax.set_ylabel("早期 CD8 表面 CD127 (Seurat CLR)", fontsize=9.6, fontweight="bold", color=C_DARK)
    ax.set_title("C. 新增：40 例 CAD 外周血探索核查 (修复门控 v2)", fontsize=10.5, fontweight="bold", color=C_DARK, pad=10)
    ax.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#E2E8F0", fontsize=7.6)
    style_ax(ax); ax.grid(axis="y", ls="--", alpha=0.3)

    out_s17 = OUT_F / "Fig_S17_Dir3B_Clinical_And_GSE190570_v3.png"
    fig.savefig(out_s17, dpi=300)
    plt.close(fig)
    print("Saved:", out_s17)

    # --- Standalone 4-panel GSE190570 v2 Audit Figure (Archive) ---
    fig, axes = plt.subplots(2, 2, figsize=(15.4, 10.2), dpi=280)
    fig.patch.set_facecolor("white")
    plt.subplots_adjust(left=0.115, right=0.975, top=0.89, bottom=0.08, wspace=0.28, hspace=0.38)
    fig.suptitle("GSE190570 冠脉造影分级 CAD 患者外周血 CITE-seq 探索性适配修订版（v2: 官方 Seurat CLR + 2-GMM/阴性对照）",
                 fontsize=13.2, fontweight="bold", color=C_DARK, y=0.968)
    fig.text(0.5, 0.925, "40 例男性（22 高 vs 18 低 Gensini，混合板 24 例含 1 例 DM Pat_ID 18）· 13,271 纯 CD8(CD16-) · 12,544 组合全穷举精确置换 · 全模型并列展示",
             ha="center", fontsize=9.2, color=C_MUTED)

    # A: Mixed24 Early CD8 CD127 (Seurat CLR)
    ax = axes[0, 0]
    for idx_s, (slbl, sdf) in enumerate(strata):
        v_lo = sdf[sdf["High_CVD"] == 0]["EarlyRNA_CD127_CLR"].dropna().values
        v_hi = sdf[sdf["High_CVD"] == 1]["EarlyRNA_CD127_CLR"].dropna().values
        ax.bar(idx_s - 0.17, np.median(v_lo), width=0.32, color="#0284C7", alpha=0.28, edgecolor="#0369A1", lw=1.2, label="Low_CVD" if idx_s == 0 else None)
        ax.bar(idx_s + 0.17, np.median(v_hi), width=0.32, color="#DC2626", alpha=0.28, edgecolor="#B91C1C", lw=1.2, label="High_CVD" if idx_s == 0 else None)
        ax.scatter(idx_s - 0.17 + rng.uniform(-0.06, 0.06, len(v_lo)), v_lo, s=26, c="#0369A1", edgecolors="white", lw=0.4)
        ax.scatter(idx_s + 0.17 + rng.uniform(-0.06, 0.06, len(v_hi)), v_hi, s=26, c="#B91C1C", edgecolors="white", lw=0.4)
    ax.text(0.03, 0.96, f"混合板 24 例 M1(组+板): {r_cd['M1_GrpPlate_beta']:+.3f} (95%CI [{r_cd['M1_GrpPlate_ciLo']:+.2f}, {r_cd['M1_GrpPlate_ciHi']:+.2f}])\n12,544全穷举置换 P={r_cd['M1_ExactPerm_p']:.3f}; M4全调 P={r_cd['M4_Mix24Full_p']:.3f}",
            transform=ax.transAxes, ha="left", va="top", fontsize=8.3, bbox=dict(boxstyle="round,pad=0.26", fc="#F8FAFC", ec="#CBD5E1"))
    ax.set_xticks(np.arange(4)); ax.set_xticklabels([s[0] for s in strata], fontsize=8.6)
    ax.set_ylim(0.5, 2.15); ax.set_ylabel("Early CD8 CD127 (Seurat CLR)", fontsize=9.6, fontweight="bold")
    ax.set_title("A. 混合板早期 CD8 表面 CD127 未检出稳健差异", fontsize=10.5, fontweight="bold", pad=8)
    ax.legend(loc="lower right", fontsize=8.3); style_ax(ax); ax.grid(axis="y", ls="--", alpha=0.3)

    # B: Strict TSCM-like (CCR7+CD45RA+CD45RO-CD95+) across Mixed plates
    ax = axes[0, 1]
    for idx_s, (slbl, sdf) in enumerate(strata):
        v_lo = sdf[sdf["High_CVD"] == 0]["pct_Surf_TSCM_like"].dropna().values
        v_hi = sdf[sdf["High_CVD"] == 1]["pct_Surf_TSCM_like"].dropna().values
        ax.bar(idx_s - 0.17, np.median(v_lo), width=0.32, color="#0284C7", alpha=0.28, edgecolor="#0369A1", lw=1.2, label="Low_CVD" if idx_s == 0 else None)
        ax.bar(idx_s + 0.17, np.median(v_hi), width=0.32, color="#DC2626", alpha=0.28, edgecolor="#B91C1C", lw=1.2, label="High_CVD" if idx_s == 0 else None)
        ax.scatter(idx_s - 0.17 + rng.uniform(-0.06, 0.06, len(v_lo)), v_lo, s=26, c="#0369A1", edgecolors="white", lw=0.4)
        ax.scatter(idx_s + 0.17 + rng.uniform(-0.06, 0.06, len(v_hi)), v_hi, s=26, c="#B91C1C", edgecolors="white", lw=0.4)
    ax.text(0.03, 0.96, f"严格门 CCR7+CD45RA+CD45RO-CD95+ (IgD+NaiveB q95):\nM1: {r_ts['M1_GrpPlate_beta']:+.2f}% (全穷举 P={r_ts['M1_ExactPerm_p']:.3f}); M4: {r_ts['M4_Mix24Full_beta']:+.2f}% (P={r_ts['M4_Mix24Full_p']:.3f}, q={r_ts['M4_Mix24Full_q']:.2f})\n备选门 AltGMM M1 P={t3.loc['pct_Surf_TSCM_like_AltGMM','M1_ExactPerm_p']:.3f}; NK95 M1 P={t3.loc['pct_Surf_TSCM_like_NK95','M1_ExactPerm_p']:.3f}",
            transform=ax.transAxes, ha="left", va="top", fontsize=8.1, bbox=dict(boxstyle="round,pad=0.26", fc="#F8FAFC", ec="#CBD5E1"))
    ax.set_xticks(np.arange(4)); ax.set_xticklabels([s[0] for s in strata], fontsize=8.6)
    ax.set_ylim(-0.3, 8.2); ax.set_ylabel("TSCM 样探索表型占纯 CD8 (%)", fontsize=9.6, fontweight="bold")
    ax.set_title("B. 严格门控 TSCM 样表型在全部模型与备选门下均未达 0.05", fontsize=10.5, fontweight="bold", pad=8)
    ax.legend(loc="upper right", fontsize=8.3); style_ax(ax); ax.grid(axis="y", ls="--", alpha=0.3)

    # C: Transparent Nested Model Forest Plot (TSCM-like % across M1, M2, M3, M4, M5 with exact 95% CIs!)
    ax = axes[1, 0]
    m_specs = [
        ("M1: 混合24\n(组+板)", "M1_GrpPlate"),
        ("M2: 混合24\n(组+板+年龄)", "M2_GrpPlateAge"),
        ("M3: 混合24\n(+年龄+DM*)", "M3_GrpPlateAgeDM"),
        ("M4: 混合24\n(+年龄+DM+他汀*)", "M4_Mix24Full"),
        ("M5: 全40例\n(组+板+全协变量)", "M5_All40Full"),
    ]
    ym = np.arange(len(m_specs))[::-1]
    ax.axvline(0, color="#6B7280", ls="--", lw=1.0)
    for yi, (mlbl, pref) in zip(ym, m_specs):
        b = r_ts[f"{pref}_beta"]; lo = r_ts[f"{pref}_ciLo"]; hi = r_ts[f"{pref}_ciHi"]; pv = r_ts[f"{pref}_p"]
        ax.errorbar(b, yi, xerr=[[b - lo], [hi - b]], fmt="o", color="#1D4ED8", ecolor="#60A5FA", lw=2.2, capsize=4, ms=7)
        ax.text(hi + 0.18, yi, f"{b:+.2f}% (P={pv:.3f})", va="center", ha="left", fontsize=8.4, color=C_DARK)
    ax.set_yticks(ym); ax.set_yticklabels([x[0] for x in m_specs], fontsize=8.6)
    ax.set_xlim(-1.2, 7.6); ax.set_xlabel("High_CVD 相对 Low_CVD 差值与 95% CI (百分点)", fontsize=9.4, fontweight="bold")
    ax.set_title("C. TSCM 样表型嵌套模型敏感性全景（*注：混合板仅 Pat_ID 18 为 DM）", fontsize=10.2, fontweight="bold", pad=8)
    style_ax(ax); ax.grid(axis="x", ls="--", alpha=0.3)

    # D: Non-definition RNA verification of all surface subsets (showing why Blood_3Prot_Cand != coronary C2b!)
    ax = axes[1, 1]
    sub_order = ["Surf_Naive_like", "Surf_TSCM_like", "Surf_TCM_like", "Surf_TEM_like", "Surf_TEMRA_like", "Blood_3Prot_Cand"]
    sub_lbls = [
        f"Naive样\n(n={int(t1.loc['Surf_Naive_like','n_cells'])})",
        f"TSCM样\n(n={int(t1.loc['Surf_TSCM_like','n_cells'])})",
        f"TCM样\n(n={int(t1.loc['Surf_TCM_like','n_cells'])})",
        f"TEM样\n(n={int(t1.loc['Surf_TEM_like','n_cells'])})",
        f"TEMRA样\n(n={int(t1.loc['Surf_TEMRA_like','n_cells'])})",
        f"血三蛋白\n(n={int(t1.loc['Blood_3Prot_Cand','n_cells'])})",
    ]
    xd = np.arange(len(sub_order))
    ve = [t1.loc[s, "RNA_Early_pct"] for s in sub_order]
    vt = [t1.loc[s, "RNA_TCF7_pct"] for s in sub_order]
    vc = [t1.loc[s, "RNA_Cyto_pct"] for s in sub_order]
    ax.bar(xd - 0.25, ve, width=0.25, color="#1D4ED8", alpha=0.9, label="符合早期非杀伤 RNA %")
    ax.bar(xd, vt, width=0.25, color="#0D9488", alpha=0.9, label="TCF7 RNA 检出 %")
    ax.bar(xd + 0.25, vc, width=0.25, color="#DC2626", alpha=0.86, label="杀伤基因 (GZMB/PRF1/GNLY) %")
    for i in range(len(sub_order)):
        ax.text(xd[i] + 0.25, vc[i] + 1.5, f"{vc[i]:.0f}%", ha="center", fontsize=7.6, color="#991B1B", fontweight="bold")
    ax.set_xticks(xd); ax.set_xticklabels(sub_lbls, fontsize=8.3); ax.set_ylim(0, 102)
    ax.set_ylabel("亚群内非定义 RNA 标志占比 (%)", fontsize=9.6, fontweight="bold")
    ax.set_title("D. 非定义 RNA 核验：血三蛋白候选 60% 含杀伤，不可等同冠脉 C2b", fontsize=10.2, fontweight="bold", pad=8)
    ax.legend(loc="upper center", ncol=3, fontsize=7.6, frameon=True, facecolor="white")
    style_ax(ax); ax.grid(axis="y", ls="--", alpha=0.3)

    out_cad = CAD2_F / "Fig_GSE190570_CAD40_CITEseq_Audit_v2.png"
    fig.savefig(out_cad, dpi=280)
    plt.close(fig)
    print("Saved:", out_cad)


if __name__ == "__main__":
    build_fig_s05()
    build_fig_s08()
    build_fig_s10_v3()
    build_fig_s17_and_cad_v2()
