# -*- coding: utf-8 -*-
"""Generate Chinese publication-grade figures for Pathway B Spatial Validation:
  1. Fig1_Coronary_GeoMx_GSE277170_Adventitia_vs_Plaque.png/.pdf
  2. Fig2_Visium_Coronary_and_Carotid_Spatial_Maps.png/.pdf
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
BASE = ROOT / "results" / "PLAQUE_SPATIAL_VALIDATION_20261128_v1"
DL = BASE / "downloads"
TAB = BASE / "tables"
FIG = BASE / "figures"
FIG.mkdir(parents=True, exist_ok=True)


def setup_fonts():
    for fp in (r"C:\Windows\Fonts\msyh.ttc", r"C:\Windows\Fonts\msyhbd.ttc"):
        if Path(fp).exists():
            fm.fontManager.addfont(fp)
    mpl.rcParams["font.family"] = "sans-serif"
    mpl.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
    mpl.rcParams["axes.unicode_minus"] = False
    mpl.rcParams["pdf.fonttype"] = 42
    mpl.rcParams["ps.fonttype"] = 42
    mpl.rcParams["axes.edgecolor"] = "#444444"
    mpl.rcParams["axes.linewidth"] = 0.9


def fmt_p(p):
    if not np.isfinite(p):
        return "NA"
    if p < 1e-4:
        return f"{p:.1e}"
    if p < 0.001:
        return f"{p:.4f}"
    return f"{p:.3f}"


def make_fig1(s1, s2, s3):
    fig, axes = plt.subplots(2, 3, figsize=(17.6, 10.8))
    plt.subplots_adjust(left=0.095, right=0.982, top=0.875, bottom=0.072, wspace=0.28, hspace=0.35)

    fig.suptitle(
        "人冠脉空间转录组（GeoMx WTA, GSE277170）：外膜免疫层富集早期记忆 T 与归巢微环境",
        fontsize=15.5,
        fontweight="bold",
        y=0.962,
        color="#111111",
    )
    fig.text(
        0.5,
        0.922,
        "42 个冠脉免疫微区（外膜 Adv n=29 vs 斑块 Plq n=13，来自 3 例供体）；同供体配对心主检验（S461591 + S461588: Adv n=20 vs Plq n=13）",
        ha="center",
        fontsize=10.5,
        color="#444444",
    )

    df_imm = s1[s1["localisation"].isin(["Adventitia", "Plaque"])].copy()
    df_same = df_imm[df_imm["donor"].isin(["S461591", "S461588"])].copy()
    s2_same = s2[s2["stratum"] == "2_SameDonor_S461591_S461588"].set_index("feature")
    s2_cd8 = s2[s2["stratum"] == "3_CD45pos_CD4neg_Segment"].set_index("feature")

    donor_pal = {"S461591": "#1B6CA8", "S461588": "#D95F02", "S461585": "#7570B3"}
    seg_mk = {"CD45pos_CD4neg": "D", "CD45pos_CD4pos": "o"}

    def plot_same_pair(ax, col, title, ylabel):
        adv_df = df_same[df_same["localisation"] == "Adventitia"]
        plq_df = df_same[df_same["localisation"] == "Plaque"]
        rng = np.random.default_rng(7)
        for xp, sub_d, fill_c in [(1.0, adv_df, "#1B9E77"), (2.0, plq_df, "#D95F02")]:
            vals = sub_d[col].to_numpy(dtype=float, copy=True)
            bp = ax.boxplot(
                vals, positions=[xp], widths=0.42, patch_artist=True, showfliers=False,
                medianprops={"color": "#111111", "linewidth": 1.8},
                boxprops={"linewidth": 1.0, "edgecolor": "#444444"},
                whiskerprops={"color": "#666666"}, capprops={"color": "#666666"},
            )
            bp["boxes"][0].set_facecolor(fill_c)
            bp["boxes"][0].set_alpha(0.24)
            jx = xp + rng.uniform(-0.13, 0.13, size=len(vals))
            for xj, (_, row) in zip(jx, sub_d.iterrows()):
                ax.scatter(
                    xj, row[col], s=46,
                    color=donor_pal[row["donor"]],
                    marker=seg_mk[row["subset_clean"]],
                    edgecolor="#FFFFFF", linewidth=0.6, zorder=4, alpha=0.92,
                )
        ax.set_xticks([1.0, 2.0])
        ax.set_xticklabels(["外膜 Adventitia\n(n=20)", "斑块 Plaque\n(n=13)"], fontsize=9.5)
        ax.set_ylabel(ylabel, fontsize=9.5)
        ax.set_title(title, fontsize=11.0, fontweight="bold", pad=8)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.grid(axis="y", linestyle="--", alpha=0.28)

    # Panel A: Positive controls
    ax = axes[0, 0]
    adv_df = df_same[df_same["localisation"] == "Adventitia"]
    plq_df = df_same[df_same["localisation"] == "Plaque"]
    rng = np.random.default_rng(11)
    pairs_a = [
        (0.85, adv_df["Adventitia_Struct"].to_numpy(float), "#1B9E77"),
        (1.55, plq_df["Adventitia_Struct"].to_numpy(float), "#D95F02"),
        (2.75, adv_df["MacroCore_7g"].to_numpy(float), "#1B9E77"),
        (3.45, plq_df["MacroCore_7g"].to_numpy(float), "#D95F02"),
    ]
    for xp, vals, fc in pairs_a:
        bp = ax.boxplot(
            vals, positions=[xp], widths=0.45, patch_artist=True, showfliers=False,
            medianprops={"color": "#111111", "linewidth": 1.6},
            boxprops={"linewidth": 1.0, "edgecolor": "#444444"},
        )
        bp["boxes"][0].set_facecolor(fc)
        bp["boxes"][0].set_alpha(0.32)
        jx = xp + rng.uniform(-0.12, 0.12, size=len(vals))
        ax.scatter(jx, vals, s=26, color=fc, edgecolor="#FFFFFF", linewidth=0.4, zorder=4, alpha=0.88)
    ax.set_xticks([1.2, 3.1])
    ax.set_xticklabels(["外膜结构特征\n(DCN/LUM 等 6 基因)", "斑块巨噬核心\n(SPP1/TREM2 等 7 基因)"], fontsize=9.3)
    ax.set_ylabel("log2(Q3 标准化表达 + 1)", fontsize=9.5)
    ax.set_title("A. 正对照验证：解剖分层清晰成立（同供体 n=33）", fontsize=11.0, fontweight="bold", pad=8)
    r_adv = s2_same.loc["Adventitia_Struct"]
    r_mac = s2_same.loc["MacroCore_7g"]
    ax.text(1.2, 8.22, f"d=+{r_adv['cohens_d']:.2f}\np_FE={fmt_p(r_adv['p_donor_FE'])}", ha="center", va="top", fontsize=8.5, color="#146B4F", fontweight="bold")
    ax.text(3.1, 8.22, f"d={r_mac['cohens_d']:.2f}\np_FE={fmt_p(r_mac['p_donor_FE'])}", ha="center", va="top", fontsize=8.5, color="#A84300", fontweight="bold")
    ax.set_ylim(2.4, 8.45)
    ax.legend(
        handles=[Patch(facecolor="#1B9E77", alpha=0.5, label="外膜 Adv (n=20)"), Patch(facecolor="#D95F02", alpha=0.5, label="斑块 Plq (n=13)")],
        loc="lower left", fontsize=8.2, frameon=True, facecolor="white", framealpha=0.88,
    )
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", linestyle="--", alpha=0.28)

    # Panel B: Same-donor ZeroSum_T25_NoMyeloid
    ax = axes[0, 1]
    plot_same_pair(ax, "ZeroSum_T25_NoMyeloid", "B. 纯 T 细胞零和平衡指数（同供体 n=33）", "ZeroSum_T25_NoMyeloid 得分")
    rz = s2_same.loc["ZeroSum_T25_NoMyeloid"]
    re2 = s2_same.loc["E2_Balance"]
    ax.set_ylim(-0.78, 1.62)
    ax.axhline(0, color="#999999", linestyle=":", linewidth=1.0)
    ax.text(
        1.5, 1.54,
        f"外膜 > 斑块: d = +{rz['cohens_d']:.2f}\np_MW = {fmt_p(rz['p_mann_whitney'])}, p_FE = {fmt_p(rz['p_donor_FE'])}\n(E2 平衡同向: d=+{re2['cohens_d']:.2f}, p_FE={fmt_p(re2['p_donor_FE'])})",
        ha="center", va="top", fontsize=8.3, color="#1B3B6F",
        bbox={"boxstyle": "round,pad=0.28", "facecolor": "#F4F8FC", "edgecolor": "#B8CFE5"},
    )
    leg_b = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#1B6CA8", markersize=6.8, label="供体 S461591 (Severe)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#D95F02", markersize=6.8, label="供体 S461588 (Norm/Mild/Mod)"),
        Line2D([0], [0], marker="D", color="w", markerfacecolor="#555555", markersize=6.2, label="CD45+CD4- 分割区"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#555555", markersize=6.2, label="CD45+CD4+ 分割区"),
    ]
    ax.legend(handles=leg_b, loc="lower left", fontsize=7.5, frameon=True, facecolor="white", framealpha=0.9)

    # Panel C: CD45+,CD4- segment (n=8: Adv=3 vs Plq=5)
    ax = axes[0, 2]
    df_cd8 = df_imm[df_imm["subset_clean"] == "CD45pos_CD4neg"]
    adv_c = df_cd8[df_cd8["localisation"] == "Adventitia"]
    plq_c = df_cd8[df_cd8["localisation"] == "Plaque"]
    rng_c = np.random.default_rng(21)
    pairs_c = [
        (0.9, adv_c["E2_Balance"].to_numpy(float), "#1B9E77"),
        (1.5, plq_c["E2_Balance"].to_numpy(float), "#D95F02"),
        (2.6, adv_c["ZeroSum_T25_NoMyeloid"].to_numpy(float), "#1B9E77"),
        (3.2, plq_c["ZeroSum_T25_NoMyeloid"].to_numpy(float), "#D95F02"),
    ]
    for xp, vals, fc in pairs_c:
        bp = ax.boxplot(
            vals, positions=[xp], widths=0.38, patch_artist=True, showfliers=False,
            medianprops={"color": "#111111", "linewidth": 1.6},
            boxprops={"linewidth": 1.0, "edgecolor": "#444444"},
        )
        bp["boxes"][0].set_facecolor(fc)
        bp["boxes"][0].set_alpha(0.30)
        jx = xp + rng_c.uniform(-0.07, 0.07, size=len(vals))
        ax.scatter(jx, vals, s=54, marker="D", color=fc, edgecolor="#FFFFFF", linewidth=0.6, zorder=4)
    rc_e2 = s2_cd8.loc["E2_Balance"]
    rc_z = s2_cd8.loc["ZeroSum_T25_NoMyeloid"]
    ax.axhline(0, color="#999999", linestyle=":", linewidth=1.0)
    ax.set_xticks([1.2, 2.9])
    ax.set_xticklabels(["E2 平衡\n(EarlyMem7 - EffCyto7)", "纯 T 零和指数\n(ZeroSum_T25)"], fontsize=9.3)
    ax.set_ylabel("分层平衡得分", fontsize=9.5)
    ax.set_ylim(-0.35, 1.56)
    ax.set_title("C. CD45+CD4- 富集 CD8 分割区（n=3 vs 5）", fontsize=11.0, fontweight="bold", pad=8)
    ax.text(1.2, 1.49, f"d=+{rc_e2['cohens_d']:.2f}\np_W={fmt_p(rc_e2['p_welch'])}\np_MW={fmt_p(rc_e2['p_mann_whitney'])}", ha="center", va="top", fontsize=8.2, color="#146B4F", fontweight="bold")
    ax.text(2.9, 1.49, f"d=+{rc_z['cohens_d']:.2f}\np_W={fmt_p(rc_z['p_welch'])}\np_MW={fmt_p(rc_z['p_mann_whitney'])}", ha="center", va="top", fontsize=8.2, color="#146B4F", fontweight="bold")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", linestyle="--", alpha=0.28)

    # Panel D: Diverging effect size plot across signatures & key single genes in SameDonor
    ax = axes[1, 0]
    feats_d = [
        ("DCN", "DCN (外膜成纤维)"),
        ("Adventitia_Struct", "外膜结构 6 基因"),
        ("CCL21", "CCL21 (归巢)"),
        ("SELL", "SELL / CD62L"),
        ("TCF7", "TCF7 (干性记忆)"),
        ("ZeroSum_T25_NoMyeloid", "ZeroSum_T25"),
        ("E2_Balance", "E2 平衡指数"),
        ("EarlyMem7", "EarlyMem7"),
        ("Niche_IL7_CCL21_CXCL12", "归巢 Niche 3 基因"),
        ("EffCyto7", "EffCyto7 (杀伤)"),
        ("cDC1_3g", "cDC1 (3 基因)"),
        ("DPP4", "DPP4 / CD26"),
        ("CLEC9A", "CLEC9A"),
        ("FAS", "FAS / CD95"),
        ("MacroCore_7g", "斑块巨噬核心 7 基因"),
        ("TREM2", "TREM2 (泡沫巨噬)"),
        ("SPP1", "SPP1 (斑块核心)"),
    ]
    sub_d = s2_same.loc[[f[0] for f in feats_d]].copy()
    sub_d["disp"] = [f[1] for f in feats_d]
    sub_d = sub_d.iloc[::-1]
    y_pos = np.arange(len(sub_d))
    bar_cols = ["#1B9E77" if v > 0 else "#D95F02" for v in sub_d["cohens_d"]]
    ax.barh(y_pos, sub_d["cohens_d"], color=bar_cols, alpha=0.82, height=0.68, edgecolor="#333333", linewidth=0.5)
    ax.axvline(0, color="#222222", linewidth=1.0)
    for yi, (_, row) in enumerate(sub_d.iterrows()):
        dval = row["cohens_d"]
        p_ref = min(row["p_mann_whitney"], row["p_donor_FE"]) if np.isfinite(row["p_donor_FE"]) else row["p_mann_whitney"]
        star = "**" if p_ref < 0.01 else ("*" if p_ref < 0.05 else "")
        ha = "left" if dval >= 0 else "right"
        off = 0.06 if dval >= 0 else -0.06
        ax.text(dval + off, yi, f"{dval:+.2f}{star}", va="center", ha=ha, fontsize=7.8, color="#222222")
    ax.set_yticks(y_pos)
    ax.set_yticklabels(sub_d["disp"], fontsize=8.3)
    ax.set_xlim(-3.05, 2.05)
    ax.set_xlabel("同供体 Cohen's d（正=外膜富集 ←→ 负=斑块富集）", fontsize=9.0)
    ax.set_title("D. 通路与单基因空间效应全景 (* p<0.05, ** p<0.01)", fontsize=10.5, fontweight="bold", pad=8)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="x", linestyle="--", alpha=0.28)

    # Panel E: 2D separation SPP1 vs CCL21 across all 42 immune ROIs
    ax = axes[1, 1]
    adv_all = df_imm[df_imm["localisation"] == "Adventitia"]
    plq_all = df_imm[df_imm["localisation"] == "Plaque"]
    ax.scatter(
        adv_all["geneQ3_SPP1"], adv_all["geneQ3_CCL21"],
        s=55, color="#1B9E77", marker="o", edgecolor="#FFFFFF", linewidth=0.6, alpha=0.90,
        label=f"外膜 Adventitia (n={len(adv_all)})", zorder=4,
    )
    ax.scatter(
        plq_all["geneQ3_SPP1"], plq_all["geneQ3_CCL21"],
        s=62, color="#D95F02", marker="^", edgecolor="#FFFFFF", linewidth=0.6, alpha=0.92,
        label=f"斑块 Plaque (n={len(plq_all)})", zorder=5,
    )
    rccl = s2_same.loc["CCL21"]
    rspp1 = s2_same.loc["SPP1"]
    ax.set_xlabel("斑块巨噬标记 SPP1（log2 Q3）", fontsize=9.5)
    ax.set_ylabel("T 区归巢趋化因子 CCL21（log2 Q3）", fontsize=9.5)
    ax.set_title("E. 二维生态位分化：外膜 CCL21+ vs 斑块 SPP1+", fontsize=10.8, fontweight="bold", pad=8)
    ax.text(
        0.97, 0.96,
        f"同供体组间检验:\nCCL21: d=+{rccl['cohens_d']:.2f}, FDR_FE={fmt_p(rccl['fdr_donor_FE'])}\nSPP1: d={rspp1['cohens_d']:.2f}, FDR_FE={fmt_p(rspp1['fdr_donor_FE'])}",
        transform=ax.transAxes, ha="right", va="top", fontsize=8.3,
        bbox={"boxstyle": "round,pad=0.3", "facecolor": "#FFFDF7", "edgecolor": "#CCCCCC"},
    )
    ax.legend(loc="lower right", fontsize=8.5, frameon=True, facecolor="white")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(linestyle="--", alpha=0.26)

    # Panel F: Adventitia grade progression
    ax = axes[1, 2]
    gorder = ["Normal", "Mild", "Moderate", "Severe"]
    glabels = ["Normal\n(n=5)", "Mild\n(n=9)", "Moderate\n(n=4)", "Severe\n(n=11)"]
    df_adv = s1[(s1["localisation"] == "Adventitia") & (s1["grade"].isin(gorder))].copy()
    rng_f = np.random.default_rng(33)
    for gi, gname in enumerate(gorder):
        sub_g = df_adv[df_adv["grade"] == gname]
        vals = sub_g["ZeroSum_T25_NoMyeloid"].to_numpy(float)
        bp = ax.boxplot(
            vals, positions=[gi], widths=0.45, patch_artist=True, showfliers=False,
            medianprops={"color": "#111111", "linewidth": 1.6},
            boxprops={"linewidth": 1.0, "edgecolor": "#444444"},
        )
        bp["boxes"][0].set_facecolor("#8DA0CB")
        bp["boxes"][0].set_alpha(0.25)
        jx = gi + rng_f.uniform(-0.13, 0.13, size=len(vals))
        for xj, (_, row) in zip(jx, sub_g.iterrows()):
            ax.scatter(xj, row["ZeroSum_T25_NoMyeloid"], s=44, color=donor_pal[row["donor"]], edgecolor="#FFFFFF", linewidth=0.5, zorder=4)
    r_z3 = s3[s3["feature"] == "ZeroSum_T25_NoMyeloid"].iloc[0]
    ax.axhline(0, color="#999999", linestyle=":", linewidth=1.0)
    ax.set_xticks(range(4))
    ax.set_xticklabels(glabels, fontsize=9.2)
    ax.set_ylabel("外膜 ZeroSum_T25_NoMyeloid", fontsize=9.5)
    ax.set_ylim(-0.95, 1.52)
    ax.set_title("F. 外膜病变分级趋势：受供体来源与深度混杂", fontsize=10.5, fontweight="bold", pad=8)
    ax.text(
        0.04, 0.96,
        f"全 29 区 Spearman r={r_z3['spearman_r_all29']:.2f} (p={fmt_p(r_z3['p_spearman_all29'])})\n剔除低深度供体 S461585 后 (n=20):\nr={r_z3['spearman_r_2donors20']:.2f}, p={fmt_p(r_z3['p_spearman_2donors20'])} (未独立成立)",
        transform=ax.transAxes, ha="left", va="top", fontsize=8.1, color="#7F2704",
        bbox={"boxstyle": "round,pad=0.3", "facecolor": "#FFF7EC", "edgecolor": "#E6A23C"},
    )
    leg_f = [Line2D([0], [0], marker="o", color="w", markerfacecolor=c, markersize=7, label=d) for d, c in donor_pal.items()]
    ax.legend(handles=leg_f, loc="lower right", fontsize=8.0, frameon=True, title="供体ID", title_fontsize=8.0)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", linestyle="--", alpha=0.28)

    for ext in ("png", "pdf"):
        out_p = FIG / f"Fig1_Coronary_GeoMx_GSE277170_Adventitia_vs_Plaque.{ext}"
        fig.savefig(out_p, dpi=300 if ext == "png" else None)
    plt.close(fig)


def make_fig2(spots, s5):
    fig = plt.figure(figsize=(18.4, 11.8))

    fig.suptitle(
        "10x Visium 空间转录组验证：人冠脉侵蚀斑块（GSE243179）与人颈动脉斑块（GSE241346）",
        fontsize=15.5,
        fontweight="bold",
        y=0.965,
        color="#111111",
    )
    fig.text(
        0.5,
        0.930,
        "非循环分子分区（外膜 DCN/LUM/C7/CFD/FBLN1/COL14A1 · 中膜 ACTA2/TAGLN/CNN1/TPM2 · 斑块巨噬核心 SPP1/TREM2 等）与 k=6 空间邻域验证",
        ha="center",
        fontsize=10.3,
        color="#444444",
    )

    leg_a = [
        Patch(facecolor="#1B9E77", alpha=0.78, label="外膜结构区 (Adventitia_Struct)"),
        Patch(facecolor="#E6AB02", alpha=0.78, label="平滑肌中膜区 (Media_SMC)"),
        Patch(facecolor="#D95F02", alpha=0.78, label="斑块巨噬核心 (Plaque_MacroCore)"),
        Line2D([0], [0], marker="*", color="w", markerfacecolor="#00E5FF", markeredgecolor="#001F3F", markersize=11, label="CD8A/CD8B+ 斑点"),
    ]
    fig.legend(handles=leg_a, loc="upper center", bbox_to_anchor=(0.5, 0.908), ncol=4, fontsize=9.4, frameon=False)

    sec_specs = [
        ("GSE243179_Coronary_S1", "A1. 人冠脉切片 1 (n=2,606; CD8+=9)", DL / "gse243179" / "GSM7780296_Sample_1_tissue_hires_image.png.gz"),
        ("GSE243179_Coronary_S2", "A2. 人冠脉切片 2 (n=1,282; CD8+=7)", DL / "gse243179" / "GSM7780297_Sample_2_tissue_hires_image.png.gz"),
        ("GSE241346_Carotid_S1", "A3. 人颈动脉切片 1 (n=1,808; CD8+=46)", DL / "gse241346" / "GSM7727539_sample1_tissue_hires_image.png.gz"),
        ("GSE241346_Carotid_S2", "A4. 人颈动脉切片 2 (n=1,145; CD8+=44)", DL / "gse241346" / "GSM7727540_sample2_tissue_hires_image.png.gz"),
    ]
    zcols = {"Adventitia_Struct": "#1B9E77", "Media_SMC": "#E6AB02", "Plaque_MacroCore": "#D95F02"}

    # Explicit cleanly spaced top row axes [left, bottom, width, height]
    top_w = 0.215
    top_h = 0.355
    top_y = 0.495
    top_xs = [0.035, 0.270, 0.505, 0.740]

    for idx, (sec_id, stitle, img_gz) in enumerate(sec_specs):
        ax = fig.add_axes([top_xs[idx], top_y, top_w, top_h])
        with gzip.open(img_gz, "rb") as gf:
            img = np.array(Image.open(gf).convert("RGB"))
        ax.imshow(img)
        sub = spots[spots["section"] == sec_id]
        for zname, zc in zcols.items():
            zs = sub[sub["zone"] == zname]
            ax.scatter(zs["x_hires"], zs["y_hires"], s=8.0, color=zc, alpha=0.58, linewidths=0)
        cd8 = sub[sub["is_CD8pos"] == 1]
        ax.scatter(
            cd8["x_hires"], cd8["y_hires"],
            s=42, facecolor="#00E5FF", edgecolor="#001F3F", linewidth=0.75, marker="*", zorder=6,
        )
        # Use 1.5-98.5 percentile display crop so isolated border fiducial points don't stretch the tissue FOV
        xmin, xmax = np.percentile(sub["x_hires"], [1.2, 98.8])
        ymin, ymax = np.percentile(sub["y_hires"], [1.2, 98.8])
        dx = (xmax - xmin) * 0.08
        dy = (ymax - ymin) * 0.08
        ax.set_xlim(max(0, xmin - dx), min(img.shape[1], xmax + dx))
        ax.set_ylim(min(img.shape[0], ymax + dy), max(0, ymin - dy))
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_title(stitle, fontsize=10.3, fontweight="bold", pad=7)

    # Bottom row with explicit axes positions so y-tick labels NEVER touch adjacent panels
    ax_b = fig.add_axes([0.055, 0.075, 0.255, 0.345])
    ax_c = fig.add_axes([0.440, 0.075, 0.220, 0.345])
    ax_d = fig.add_axes([0.690, 0.075, 0.295, 0.345])

    # Panel B: Zone contrast in T-cell spots
    zc_df = s5[s5["analysis_type"] == "Zone_Contrast_Adv_vs_Plaque"].copy()
    slices_b = [
        ("Carotid_CD8posSpots_Pooled", "颈动脉 CD8+ 斑点\n(Adv 32 vs Plq 38)"),
        ("Carotid_PanTposSpots_Pooled", "颈动脉 Pan-T 斑点\n(Adv 95 vs Plq 143)"),
        ("Coronary_PanTposSpots_Pooled", "冠脉 Pan-T 斑点\n(Adv 40 vs Plq 53)"),
    ]
    feats_b = [
        ("EffCyto7", "EffCyto7 (效应杀伤)", "#D95F02"),
        ("E2_Balance", "E2 平衡 (早记 - 效应)", "#1B9E77"),
        ("ZeroSum_T25_NoMyeloid", "ZeroSum_T25 (纯T平衡)", "#2B6CB0"),
    ]
    x_base = np.arange(len(slices_b))
    w = 0.24
    for fi, (fcol, flab, fc) in enumerate(feats_b):
        vals_d = []
        p_refs = []
        for sname, _ in slices_b:
            row = zc_df[(zc_df["cohort_slice"] == sname) & (zc_df["feature"] == fcol)].iloc[0]
            vals_d.append(row["cohens_d"])
            pr = min(row["p_mann_whitney"], row["p_section_adj"]) if np.isfinite(row["p_section_adj"]) else row["p_mann_whitney"]
            p_refs.append(pr)
        xpos = x_base + (fi - 1) * w
        ax_b.bar(xpos, vals_d, width=w, color=fc, alpha=0.86, label=flab, edgecolor="#222222", linewidth=0.5)
        for xp, dv, pr in zip(xpos, vals_d, p_refs):
            st = "**" if pr < 0.01 else ("*" if pr < 0.05 else f"\n({pr:.2f})" if pr < 0.12 else "")
            va = "bottom" if dv >= 0 else "top"
            off = 0.025 if dv >= 0 else -0.025
            ax_b.text(xp, dv + off, f"{dv:+.2f}{st}", ha="center", va=va, fontsize=7.2, fontweight="bold" if "*" in st else "normal")
    ax_b.axhline(0, color="#222222", linewidth=1.0)
    ax_b.set_xticks(x_base)
    ax_b.set_xticklabels([s[1] for s in slices_b], fontsize=8.6)
    ax_b.set_ylim(-0.82, 0.72)
    ax_b.set_ylabel("外膜 minus 斑块效应量 (Cohen's d)", fontsize=9.2)
    ax_b.set_title("B. T 细胞斑点分区差：斑块强杀伤 vs 外膜高平衡", fontsize=10.5, fontweight="bold", pad=8)
    ax_b.legend(loc="lower right", fontsize=7.6, frameon=True, facecolor="white", framealpha=0.92)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    ax_b.grid(axis="y", linestyle="--", alpha=0.28)

    # Panel C: k=6 Spatial Neighbor Spearman Correlations in Pan-T spots
    sp_df = s5[s5["analysis_type"] == "Spatial_Neighbor_Spearman"].copy()
    pairs_c = [
        ("EarlyMem7__vs__nbr6_Niche_IL7_CCL21_CXCL12", "EarlyMem7 vs 邻域 Niche"),
        ("E2_Balance__vs__nbr6_Adventitia_Struct", "E2 平衡 vs 邻域外膜结构"),
        ("ZeroSum_T25_NoMyeloid__vs__nbr6_MacroCore_7g", "ZeroSum_T25 vs 邻域巨噬核心"),
        ("E2_Balance__vs__nbr6_MacroCore_7g", "E2 平衡 vs 邻域巨噬核心"),
        ("EffCyto7__vs__nbr6_MacroCore_7g", "EffCyto7 vs 邻域巨噬核心"),
    ]
    yp = np.arange(len(pairs_c))[::-1]
    h = 0.34
    for si, (sname, slab, scol) in enumerate([
        ("Coronary_PanTposSpots_Pooled", "冠脉 Pan-T (n=131)", "#2B6CB0"),
        ("Carotid_PanTposSpots_Pooled", "颈动脉 Pan-T (n=335)", "#D95F02"),
    ]):
        rs, fdrs = [], []
        for pkey, _ in pairs_c:
            row = sp_df[(sp_df["cohort_slice"] == sname) & (sp_df["feature"] == pkey)].iloc[0]
            rs.append(row["spearman_r"])
            fdrs.append(row["fdr"])
        y_shift = yp + (0.18 if si == 0 else -0.18)
        ax_c.barh(y_shift, rs, height=h, color=scol, alpha=0.85, label=slab, edgecolor="#222222", linewidth=0.5)
        for yi, rv, qv in zip(y_shift, rs, fdrs):
            st = "**" if qv < 0.01 else ("*" if qv < 0.05 else "")
            ha = "left" if rv >= 0 else "right"
            off = 0.012 if rv >= 0 else -0.012
            ax_c.text(rv + off, yi, f"{rv:+.2f}{st}", va="center", ha=ha, fontsize=7.6)
    ax_c.axvline(0, color="#222222", linewidth=1.0)
    ax_c.set_yticks(yp)
    ax_c.set_yticklabels([p[1] for p in pairs_c], fontsize=8.3)
    ax_c.set_xlim(-0.34, 0.44)
    ax_c.set_xlabel("k=6 邻域 Spearman r (* FDR<0.05, ** FDR<0.01)", fontsize=8.5)
    ax_c.set_title("C. 空间 6-近邻生态位共定位（Pan-T 斑点）", fontsize=10.5, fontweight="bold", pad=8)
    ax_c.legend(loc="upper left", fontsize=7.8, frameon=True, facecolor="white", framealpha=0.92)
    ax_c.spines["top"].set_visible(False)
    ax_c.spines["right"].set_visible(False)
    ax_c.grid(axis="x", linestyle="--", alpha=0.28)

    # Panel D: Honest Cross-Platform Synthesis Box
    ax_d.axis("off")
    ax_d.set_title("D. 三套空间数据交叉复核结论与方法边界", fontsize=10.5, fontweight="bold", pad=8)
    card_text = (
        "1. 一致支持“空间分层”（而非病变整体数量失衡）:\n"
        "   • 冠脉 GeoMx 同供体 (n=33 ROI): 外膜 ZeroSum_T25 (+0.78, p=0.021)、\n"
        "     E2 (+0.71, p=0.020)、TCF7 (+0.71, p=0.010)、SELL (+0.78, p=0.018)\n"
        "     与归巢因子 CCL21 (+0.94, p=0.006) 高于斑块；斑块极强富集\n"
        "     SPP1 (-2.42, FDR=1.1e-4) 与 TREM2 (-1.40)。\n"
        "   • Visium 颈动脉 CD8+/PanT+ 与冠脉 PanT+: 斑块巨噬核心区\n"
        "     EffCyto7/GZMB 显著更高，外膜区 E2 平衡与 ZeroSum_T25 更高；\n"
        "     k=6 邻域中 EffCyto7 与巨噬核心正相关 (冠脉 r=+0.28, 颈 r=+0.19)。\n\n"
        "2. 诚实披露的阴性与局限（不可过度外推）:\n"
        "   • 冠脉 GeoMx 仅有 3 例供体（仅 2 例同时含外膜与斑块），外膜\n"
        "     分级趋势 (Normal→Severe) 剔除低深度供体 S461585 后不显著。\n"
        "   • 冠脉 Visium CD8A/B+ 斑点极少（每张仅 7–9 个，需扩至 PanT+）；\n"
        "     且 Visium 55 μm 斑点混杂多细胞，EarlyMem7 单独未在外膜高于斑块\n"
        "     （平衡偏移主要由斑块内效应杀伤升高驱动）。\n"
        "   • 均未直测蛋白 CD45RO/CD127，cDC1 (XCR1/CLEC9A) 未见外膜聚集。"
    )
    ax_d.text(
        0.02, 0.96, card_text, transform=ax_d.transAxes, va="top", ha="left", fontsize=8.35,
        linespacing=1.42, color="#1F2937",
        bbox={"boxstyle": "round,pad=0.55", "facecolor": "#F8FAFC", "edgecolor": "#CBD5E1", "linewidth": 1.1},
    )

    for ext in ("png", "pdf"):
        out_p = FIG / f"Fig2_Visium_Coronary_and_Carotid_Spatial_Maps.{ext}"
        fig.savefig(out_p, dpi=300 if ext == "png" else None)
    plt.close(fig)


def main():
    setup_fonts()
    s1 = pd.read_csv(TAB / "S1_GSE277170_ROI_Metadata_and_Scores.csv")
    s2 = pd.read_csv(TAB / "S2_GSE277170_Adventitia_vs_Plaque_Tests.csv")
    s3 = pd.read_csv(TAB / "S3_GSE277170_Adventitia_Grade_Trend.csv")
    s5 = pd.read_csv(TAB / "S5_Visium4Sections_Spatial_Colocalization.csv")
    spots = pd.read_csv(TAB / "S6_Visium4Sections_Spot_Coords_and_Scores.csv.gz")

    make_fig1(s1, s2, s3)
    make_fig2(spots, s5)
    print("[DONE] Rendered clean Fig1 and Fig2 PNG/PDF to", FIG)


if __name__ == "__main__":
    main()
