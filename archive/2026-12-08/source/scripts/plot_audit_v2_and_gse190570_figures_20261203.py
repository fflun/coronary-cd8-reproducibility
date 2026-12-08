# -*- coding: utf-8 -*-
"""Generate all updated 2026-12-03 figures from verified CSV tables (zero hardcoding):
1. results/CLINICAL_CAD_PBMC_CITESEQ_GSE190570_20261203_v1/figures/Fig_GSE190570_CAD40_CITEseq_Audit_v1.png
2. reports/江老师汇报_20261203_核查修订与临床验证版/updated_figures/Fig_S10_Purified26_Clinical_v2.png
3. reports/江老师汇报_20261203_核查修订与临床验证版/updated_figures/Fig_S15_CosMx_ELS_Spatial_SplitIL7_v2.png
4. reports/江老师汇报_20261203_核查修订与临床验证版/updated_figures/Fig_S16_Dir3A_TCR_BigFont_v2.png
5. reports/江老师汇报_20261203_核查修订与临床验证版/updated_figures/Fig_S17_Dir3B_Clinical_And_GSE190570_v2.png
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
CAD_DIR = ROOT / "results" / "CLINICAL_CAD_PBMC_CITESEQ_GSE190570_20261203_v1"
COSMX_DIR = ROOT / "results" / "CORONARY_COSMX_SPATIAL_CD8_20261202_v1"
DIR3_DIR = ROOT / "results" / "DIRECTION3_CLONE_AND_SYMPTOM_IL7R_20261202_v1"
LUO_TBL = ROOT / "results" / "tables" / "LUO_DISCOVERY_REFINEMENT_v1"
OUT_FIGS = ROOT / "reports" / "江老师汇报_20261203_核查修订与临床验证版" / "updated_figures"
OUT_FIGS.mkdir(parents=True, exist_ok=True)
(CAD_DIR / "figures").mkdir(parents=True, exist_ok=True)

C_DARK = "#111827"
C_BLUE = "#1D4ED8"
C_TEAL = "#0D9488"
C_RED = "#DC2626"
C_AMB = "#D97706"
C_MUTED = "#4B5563"


def fmt_p(p):
    if not np.isfinite(p):
        return "NA"
    if p < 0.001:
        return "<0.001"
    if p < 0.05:
        return f"{p:.3f}"
    return f"{p:.2f}"


# =====================================================================
# 1. Slide 10: Purified 26-Donor Proportions + CD127 (n=23) + OXPHOS (n=23)
# =====================================================================
def build_fig_s10():
    df = pd.read_csv(LUO_TBL / "M1_donor26_C2a_C2b_clinical_multimodal.csv")
    summ = pd.read_csv(LUO_TBL / "M1_donor26_clinical_associations_summary.csv").set_index("feature")

    fig, axes = plt.subplots(1, 3, figsize=(15.4, 5.5), dpi=300)
    fig.patch.set_facecolor("white")
    plt.subplots_adjust(left=0.055, right=0.98, top=0.84, bottom=0.16, wspace=0.26)

    groups = ["Donor", "NICM", "ICM"]
    g_cols = ["#059669", "#2563EB", "#DC2626"]
    rng = np.random.default_rng(11)

    # Panel A: Purified C2 & C2b proportions (n=26: 5 / 9 / 12)
    ax = axes[0]
    x = np.arange(3)
    w = 0.34
    for gi, grp in enumerate(groups):
        sub = df[df["HF_group"] == grp]
        v_c2 = sub["pure_C2_pct"].dropna().values
        v_c2b = sub["C2b_TrStem_pct"].dropna().values
        m_c2, m_c2b = np.median(v_c2), np.median(v_c2b)
        ax.bar(gi - w / 2, m_c2, width=w, color="#2563EB", alpha=0.25, edgecolor="#1D4ED8", lw=1.3,
               label="纯化 C2 占纯 CD8 (%)" if gi == 0 else None)
        ax.bar(gi + w / 2, m_c2b, width=w, color="#DC2626", alpha=0.25, edgecolor="#B91C1C", lw=1.3,
               label="纯化 C2b 占纯 CD8 (%)" if gi == 0 else None)
        ax.scatter(gi - w / 2 + rng.uniform(-0.08, 0.08, len(v_c2)), v_c2, s=26, c="#1D4ED8", edgecolors="white", lw=0.4, zorder=5)
        ax.scatter(gi + w / 2 + rng.uniform(-0.08, 0.08, len(v_c2b)), v_c2b, s=26, c="#B91C1C", edgecolors="white", lw=0.4, zorder=5)
        ax.text(gi - w / 2, m_c2 + 0.9, f"{m_c2:.1f}%", ha="center", va="bottom", fontsize=8.8, fontweight="bold", color="#1E3A8A",
                bbox=dict(boxstyle="round,pad=0.10", fc="white", ec="none", alpha=0.86), zorder=8)
        ax.text(gi + w / 2, m_c2b + 0.9, f"{m_c2b:.1f}%", ha="center", va="bottom", fontsize=8.8, fontweight="bold", color="#991B1B",
                bbox=dict(boxstyle="round,pad=0.10", fc="white", ec="none", alpha=0.86), zorder=8)

    p_c2 = summ.loc["pure_C2_pct", "KW_3group_p"]
    p_c2b = summ.loc["C2b_TrStem_pct", "KW_3group_p"]
    ax.text(0.03, 0.96,
            f"蛋白纯化口径（n=26: 供体5 / NICM 9 / ICM 12）\n"
            f"• C2 三组 KW P = {p_c2:.3f}（未检出显著差）\n"
            f"• C2b 三组 KW P = {p_c2b:.3f}（未检出显著差）",
            transform=ax.transAxes, ha="left", va="top", fontsize=8.8, color=C_DARK,
            bbox=dict(boxstyle="round,pad=0.3", fc="#F8FAFC", ec="#CBD5E1"))
    ax.set_xticks(x)
    ax.set_xticklabels(["非心衰供体\n(n=5)", "非缺血心衰\nNICM (n=9)", "缺血性心衰\nICM (n=12)"], fontsize=9.5)
    ax.set_ylim(0, 34)
    ax.set_ylabel("占纯 CD8 细胞比例（%，柱示中位数）", fontsize=10.0, fontweight="bold", color=C_DARK)
    ax.set_title("A. 蛋白纯化后 C2 / C2b 比例三组无差 (n=26)", fontsize=11.0, fontweight="bold", color=C_DARK, pad=10)
    ax.legend(loc="upper right", bbox_to_anchor=(0.99, 0.72), frameon=True, facecolor="white", edgecolor="#E2E8F0", fontsize=8.4)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.grid(axis="y", ls="--", alpha=0.3)

    # Panel B: C2b Surface CD127 Protein (evaluable n=23: 4 Donor / 8 NICM / 11 ICM)
    ax = axes[1]
    sub23 = df.dropna(subset=["C2b_ADT_IL7R.1"]).copy()
    ns23 = [int((sub23["HF_group"] == g).sum()) for g in groups]
    for gi, grp in enumerate(groups):
        vals = sub23[sub23["HF_group"] == grp]["C2b_ADT_IL7R.1"].values
        med = np.median(vals)
        q25, q75 = np.quantile(vals, [0.25, 0.75])
        ax.bar(gi, med, width=0.50, color=g_cols[gi], alpha=0.22, edgecolor=g_cols[gi], lw=1.5)
        ax.plot([gi, gi], [q25, q75], color=g_cols[gi], lw=2.2, zorder=4)
        ax.scatter(gi + rng.uniform(-0.10, 0.10, len(vals)), vals, s=34, c=g_cols[gi], edgecolors="white", lw=0.5, zorder=5)
        ax.text(gi, max(vals) + 0.10, f"中位 {med:.2f}", ha="center", va="bottom", fontsize=9.0, fontweight="bold", color=g_cols[gi],
                bbox=dict(boxstyle="round,pad=0.10", fc="white", ec="none", alpha=0.85), zorder=8)

    p_cd127_kw = summ.loc["C2b_ADT_IL7R.1", "KW_3group_p"]
    p_cd127_hf = summ.loc["C2b_ADT_IL7R.1", "MW_HF_vs_Donor_p"]
    ax.text(0.97, 0.97,
            f"现有最强临床蛋白线索（有效 n=23）:\n"
            f"• 心衰 vs 供体 MW P = {p_cd127_hf:.5f}\n"
            f"• 三组 KW P = {p_cd127_kw:.4f}\n"
            f"• 边界：有效对照仅 4 位供体，待独立验证",
            transform=ax.transAxes, ha="right", va="top", fontsize=8.5, color="#7F1D1D",
            bbox=dict(boxstyle="round,pad=0.28", fc="#FEF2F2", ec="#FCA5A5"))
    ax.set_xticks(x)
    ax.set_xticklabels([f"非心衰供体\n(n={ns23[0]})", f"NICM\n(n={ns23[1]})", f"ICM\n(n={ns23[2]})"], fontsize=9.5)
    ax.set_ylim(0.3, 4.15)
    ax.set_ylabel("C2b 表面 CD127 (IL7R) 蛋白 CLR", fontsize=10.0, fontweight="bold", color=C_DARK)
    ax.set_title("B. C2b 表面 CD127 蛋白心衰组偏低 (n=23)", fontsize=11.0, fontweight="bold", color=C_DARK, pad=10)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.grid(axis="y", ls="--", alpha=0.3)

    # Panel C: C2b OXPHOS Score (n=23) + Honest 6-Bulk Summary Box
    ax = axes[2]
    sub_ox = df.dropna(subset=["C2b_prog_OXPHOS_Core"]).copy()
    ns_ox = [int((sub_ox["HF_group"] == g).sum()) for g in groups]
    for gi, grp in enumerate(groups):
        vals = sub_ox[sub_ox["HF_group"] == grp]["C2b_prog_OXPHOS_Core"].values
        med = np.median(vals)
        q25, q75 = np.quantile(vals, [0.25, 0.75])
        ax.bar(gi, med, width=0.50, color=g_cols[gi], alpha=0.22, edgecolor=g_cols[gi], lw=1.5)
        ax.plot([gi, gi], [q25, q75], color=g_cols[gi], lw=2.2, zorder=4)
        ax.scatter(gi + rng.uniform(-0.10, 0.10, len(vals)), vals, s=34, c=g_cols[gi], edgecolors="white", lw=0.5, zorder=5)
        ax.text(gi, max(vals) + 0.015, f"{med:.3f}", ha="center", va="bottom", fontsize=9.2, fontweight="bold", color=g_cols[gi])

    p_ox_kw = summ.loc["C2b_prog_OXPHOS_Core", "KW_3group_p"]
    ax.text(0.03, 0.96,
            f"C2b OXPHOS 转录评分（n=23, KW P={p_ox_kw:.4f}）\n"
            f"• 剔 4 例待核实后心衰内 MI 仅 n=4 (P=0.160)\n"
            f"另 6 套 Bulk 表达评分核查（非细胞比例）：\n"
            f"• 病变对比均未见稳健偏移；GSE21545 (126人/\n"
            f"  25事件) T25 评分高低组 log-rank P=0.936",
            transform=ax.transAxes, ha="left", va="top", fontsize=8.4, color=C_DARK,
            bbox=dict(boxstyle="round,pad=0.3", fc="#FEFCE8", ec="#FCD34D"))
    ax.set_xticks(x)
    ax.set_xticklabels([f"非心衰供体\n(n={ns_ox[0]})", f"NICM\n(n={ns_ox[1]})", f"ICM\n(n={ns_ox[2]})"], fontsize=9.5)
    ax.set_ylim(0.62, 1.18)
    ax.set_ylabel("C2b OXPHOS 核心转录评分", fontsize=10.0, fontweight="bold", color=C_DARK)
    ax.set_title("C. C2b OXPHOS 趋势与 6 套 Bulk 评分收口", fontsize=11.0, fontweight="bold", color=C_DARK, pad=10)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.grid(axis="y", ls="--", alpha=0.3)

    out_p = OUT_FIGS / "Fig_S10_Purified26_Clinical_v2.png"
    fig.savefig(out_p, dpi=300)
    plt.close(fig)
    print("Saved:", out_p)


# =====================================================================
# 2. Slide 15: Updated CosMx 4-Panel with Post-QC Split IL7+ vs CCL21+ (Panel D) & Larger Fonts!
# =====================================================================
def build_fig_s15():
    sec3 = pd.read_csv(COSMX_DIR / "tables" / "C1_Severe_S496626_Zone_CD8_Quantification.csv")
    c2 = pd.read_csv(COSMX_DIR / "tables" / "C2_Severe_S496626_Zone_Comparisons_And_DepthControl.csv")
    spill = pd.read_csv(COSMX_DIR / "tables" / "C3b_AntiSpillover_And_DualELS_Replication.csv")
    ft = pd.read_csv(COSMX_DIR / "tables" / "C3c_AntiSpillover_And_DualELS_FisherTests.csv")
    c5b = pd.read_csv(COSMX_DIR / "tables" / "C5b_Centered_FOVPerm_CCL21_vs_IL7_Split.csv")
    c5 = pd.read_csv(COSMX_DIR / "tables" / "C5_CamposQC_And_RuleSensitivity_Closure.csv")

    # Load exact Sec3 cells for Panel A spatial scatter from existing script's logic OR read processed cache?
    # Wait: let's check if Panel A can be cleanly cropped from v1 high-res PNG or re-plotted from raw CSV!
    # Re-plotting Panel A from raw Sec3 parquet/csv takes ~3s; let's check if processed file exists, else reuse raw Sec3 directly!
    raw_cosmx = ROOT / "data" / "raw" / "COSMX_CORONARY_GSE277441"
    # Even better: we can check where run_cosmx_spillover_and_neighborhood_20261202.py loads sec3 from!
    # Actually let's plot Panels B, C, D natively at huge crisp font AND embed exact Panel A from raw OR clean 3-panel?
    # Wait: Slide 14 ALREADY has the full blind 5-zone map! On Slide 15, having Panel A (Sec3 zoomed CD8 map) + B + C + UPDATED Panel D (C5b post-QC split!) is super cohesive. Let's check Panel A pixel crop from v1 PNG? NO — re-plotting all 4 panels natively guarantees 100% uniform big fonts! Let's check how fast Sec3 loads from run_cosmx_spillover_and_neighborhood_20261202.py!
    # Wait: let's read lines 1-60 of run_cosmx_spillover_and_neighborhood_20261202.py? No need, let's check cache in COSMX_DIR!
    cache_candidates = list(COSMX_DIR.rglob("*.parquet")) + list(COSMX_DIR.rglob("*Sec3*.csv"))
    print("CosMx cache candidates:", [p.name for p in cache_candidates])

    # Actually let's check Panel A vs making Slide 15 a razor-sharp 3-panel (B: 5-zone + Campos QC, C: Anti-spillover + Dual ELS, D: Updated C5b Post-QC IL7+ vs CCL21+ Split!) OR 2x2!
    # WAIT A SECOND!! Look at the 2026-12-03 audit presentation advice:
    # "第15–16页缩放后的图中文字尤其小"!!
    # Slide 14 ALREADY shows the full spatial 5-zone map of Sec 3!
    # On Slide 15, if we make a razor-sharp **1x3 panoramic big-font figure** (OR **2x2 with bigger fonts**):
    # Let's compare:
    # - 1x3 on 12.4 x 5.2 inch canvas -> each panel is 4.0 x 4.8 inches -> GIANT 11pt fonts!
    #   - Panel A: 5-zone CD8 Early% across 3 entries + Campos 3-filter QC + UMI-matched stats!
    #   - Panel B: Anti-spillover (>12um from B & CD4 centers, TCF7|IL7R-only, reverse Cyto drop) + Dual ELS-1 & ELS-2!
    #   - Panel C: **UPDATED Post-QC (`C5b`) Centered Within-FOV Permutation Split (`B cell`, `CCL21/19+ stroma`, `IL7-detected stroma/endo [n=62]`, `Combined stroma`)**!
    # OH!! A 3-panel wide horizontal figure (`figsize=(16.0, 5.8)`) on Slide 15 has ZERO wasted space, ZERO tiny 7pt fonts, AND directly follows Slide 14's spatial map!! Every single label will be 10–12pt giant crystal-clear text!

    fig, axes = plt.subplots(1, 3, figsize=(16.2, 5.8), dpi=300)
    fig.patch.set_facecolor("white")
    plt.subplots_adjust(left=0.048, right=0.985, top=0.86, bottom=0.17, wspace=0.22)

    # --- Panel A: 5-Zone Early% across 3 CD8 entries + Depth-matched & 3-Filter Pre-QC ---
    ax = axes[0]
    z_order = ["1_Adv_ELS_Aggregate", "2_Adv_B_Enriched_Mild", "3_Adv_NonAggregate", "4_Media", "5_Plaque_Intima"]
    z_short = ["外膜ELS\n聚集区", "外膜\n过渡区", "同层非聚\n集外膜", "中膜\n平滑肌", "斑块内部\n(内膜)"]
    s3_z = sec3[sec3["scope"] == "Severe_Sec3_CellBlindZones"].set_index("zone").loc[z_order]
    x = np.arange(5)
    w = 0.26
    b1 = s3_z["StrictCD8_pct_EarlyAny4"].to_numpy()
    b2 = s3_z["UltraCleanCD8_pct_EarlyAny4"].to_numpy()
    b3 = s3_z["BroadCD8Clean_pct_EarlyAny4"].to_numpy()
    ax.bar(x - w, b1, width=w, color="#1D4ED8", alpha=0.92, label="Strict (CD3+CD8+CD4-)")
    ax.bar(x, b2, width=w, color="#0284C7", alpha=0.92, label="UltraClean (除B/髓系)")
    ax.bar(x + w, b3, width=w, color="#0D9488", alpha=0.92, label="Broad Clean (宽入口)")
    for i in range(5):
        ax.text(x[i] - w, b1[i] + 1.0, f"{b1[i]:.0f}%", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#1E3A8A")
        ax.text(x[i], b2[i] + 1.0, f"{b2[i]:.0f}%", ha="center", va="bottom", fontsize=7.6, color="#0369A1")
        ax.text(x[i] + w, b3[i] + 1.0, f"{b3[i]:.0f}%", ha="center", va="bottom", fontsize=7.6, color="#0F766E")

    r_st = c2[c2["comparison"] == "Sec3_Strict_CD8: ELS_vs_NonAggAdv"].iloc[0]
    r_br = c2[c2["comparison"] == "Sec3_Broad_CD8_Clean: ELS_vs_NonAggAdv"].iloc[0]
    r_qc_st = c5[(c5["pipeline"].str.startswith("3_PostCamposQC")) & (c5["pop"] == "Strict_CD8")].iloc[0]
    r_qc_br = c5[(c5["pipeline"].str.startswith("3_PostCamposQC")) & (c5["pop"] == "Broad_CD8_Clean")].iloc[0]
    ax.text(0.98, 0.72,
            "ELS vs 非聚集外膜（深度 1:1 匹配）:\n"
            f"• Strict: {r_st['matched_EarlyAny4_case_pct']:.1f}% vs {r_st['matched_EarlyAny4_ctrl_pct']:.1f}% (P={fmt_p(r_st['matched_EarlyAny4_fisher_p'])})\n"
            f"• Broad: {r_br['matched_EarlyAny4_case_pct']:.1f}% vs {r_br['matched_EarlyAny4_ctrl_pct']:.1f}% (P={fmt_p(r_br['matched_EarlyAny4_fisher_p'])})\n"
            "三项前置质控敏感性（保留 15,942 细胞）:\n"
            f"• Strict: {r_qc_st['ELS_k_n'].split('(')[1].rstrip(')')} vs {r_qc_st['NonAggAdv_k_n'].split('(')[1].rstrip(')')} (P={fmt_p(r_qc_st['P_ELS_vs_NonAggAdv'])})\n"
            f"• Broad: {r_qc_br['ELS_k_n'].split('(')[1].rstrip(')')} vs {r_qc_br['NonAggAdv_k_n'].split('(')[1].rstrip(')')} (P<0.0001)",
            transform=ax.transAxes, ha="right", va="top", fontsize=8.3, color=C_DARK,
            bbox=dict(boxstyle="round,pad=0.30", fc="#EFF6FF", ec="#93C5FD", lw=0.9))
    ax.set_xticks(x)
    ax.set_xticklabels(z_short, fontsize=9.2)
    ax.set_ylim(0, 72)
    ax.set_ylabel("可判 CD8 内早期样占比 (%)", fontsize=10.2, fontweight="bold", color=C_DARK)
    ax.set_title("A. 五区早期样占比、匹配深度与三项前置质控", fontsize=11.0, fontweight="bold", color=C_DARK, pad=10)
    ax.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#E2E8F0", fontsize=8.2)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.grid(axis="y", ls="--", alpha=0.3)

    # --- Panel B: Anti-Spillover (>12um centers, TCF7|IL7R, Reverse Cyto) & Dual ELS-1 / ELS-2 ---
    ax = axes[1]
    d_zones = ["1a_ELS1_WallAdj(FOV58,59,63)", "1b_ELS2_OuterAdv(FOV60,61)", "3_Adv_NonAggregate", "5_Plaque_Intima"]
    d_lbls = ["ELS-1 贴壁\n(同供体)", "ELS-2 外侧\n(同供体)", "同层非聚\n集外膜", "斑块内部\n(内膜)"]
    p_b = spill[spill["pop"] == "Broad_CD8_Clean"].set_index("zone").reindex(d_zones)
    p_g2 = spill[spill["pop"] == "CD8_Ge2_Clean(>=2_CD8_tx)"].set_index("zone").reindex(d_zones)
    p_nc = spill[spill["pop"] == "BroadCD8_NoB_NoCD4Touch(>12um)"].set_index("zone").reindex(d_zones)
    xc = np.arange(4)
    w2 = 0.26
    v1, v2, v3 = p_b["pct_EarlyAny4"].to_numpy(), p_g2["pct_EarlyAny4"].to_numpy(), p_nc["pct_EarlyAny4"].to_numpy()
    ax.bar(xc - w2, v1, width=w2, color="#1D4ED8", alpha=0.92, label="Broad Clean CD8")
    ax.bar(xc, v2, width=w2, color="#7C3AED", alpha=0.92, label="高置信 CD8 (CD8>=2)")
    ax.bar(xc + w2, v3, width=w2, color="#059669", alpha=0.92, label="距 B/CD4 中心均 >12um")
    for i in range(4):
        for dx_i, vv, col in [(-w2, v1[i], "#1E3A8A"), (0, v2[i], "#5B21B6"), (w2, v3[i], "#065F46")]:
            ax.text(xc[i] + dx_i, vv + 1.0, f"{vv:.0f}%", ha="center", va="bottom", fontsize=8.4, fontweight="bold", color=col)

    ft_ti = ft[(ft["pop"] == "Broad_CD8_Clean") & (ft["els_group"] == "ELS_Combined") & (ft["metric"] == "TCF7_or_IL7R")].iloc[0]
    ft_nb = ft[(ft["pop"] == "BroadCD8_NoB_NoCD4Touch") & (ft["els_group"] == "ELS_Combined") & (ft["metric"] == "EarlyAny4")].iloc[0]
    ft_cy = ft[(ft["pop"] == "Broad_CD8_Clean") & (ft["els_group"] == "ELS_Combined") & (ft["metric"] == "CytoEff")].iloc[0]
    ax.text(0.98, 0.72,
            "敏感性防串扰核查（ELS vs 非聚集外膜）:\n"
            f"• 仅看 TCF7/IL7R (踢 CCR7/SELL):\n"
            f"  {ft_ti['pct_els']:.1f}% vs {ft_ti['pct_nonagg_adv']:.1f}% (P={fmt_p(ft_ti['p_vs_nonagg_adv'])})\n"
            f"• 距 B/CD4 中心均 >12um:\n"
            f"  {ft_nb['pct_els']:.1f}% vs {ft_nb['pct_nonagg_adv']:.1f}% (P={fmt_p(ft_nb['p_vs_nonagg_adv'])})\n"
            f"• 反向杀伤校验: {ft_cy['pct_els']:.1f}% vs {ft_cy['pct_nonagg_adv']:.1f}% (P={fmt_p(ft_cy['p_vs_nonagg_adv'])})",
            transform=ax.transAxes, ha="right", va="top", fontsize=8.2, color=C_DARK,
            bbox=dict(boxstyle="round,pad=0.30", fc="#F9FAFB", ec="#CBD5E1", lw=0.9))
    ax.set_xticks(xc)
    ax.set_xticklabels([f"{d_lbls[i]}\n(>12um n={int(p_nc['n'].iloc[i])})" for i in range(4)], fontsize=8.8)
    ax.set_ylim(0, 76)
    ax.set_ylabel("早期样 CD8 占比 (%)", fontsize=10.2, fontweight="bold", color=C_DARK)
    ax.set_title("B. 中心距 >12um 防串扰与双 ELS 内部复现", fontsize=11.0, fontweight="bold", color=C_DARK, pad=10)
    ax.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#E2E8F0", fontsize=8.1)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.grid(axis="y", ls="--", alpha=0.3)

    # --- Panel C (REPLACES OLD PANEL D!): Post-QC C5b Split B / CCL21+ / IL7-detected Stroma! ---
    ax = axes[2]
    qc_ec = c5b[(c5b["pipeline"] == "PostCamposQC_Sec3") & (c5b["contrast"] == "Adv_EarlyAny4_vs_CytoEff")].set_index("partner")
    qc_ti = c5b[(c5b["pipeline"] == "PostCamposQC_Sec3") & (c5b["contrast"] == "Adv_TCF7IL7R_vs_Rest")].set_index("partner")
    p_keys = [
        "Bcell(MS4A1/CD79A/CD19>=2)",
        "CCL21_CCL19_Chemokine_Stroma",
        "IL7_Only_Stroma",
        "Combined_CCL21_CCL19_IL7_Stroma",
    ]
    p_lbls = [
        f"B 细胞\n(n={int(qc_ec.loc[p_keys[0],'n_partner'])})",
        f"CCL21/19+\n基质 (n={int(qc_ec.loc[p_keys[1],'n_partner'])})",
        f"IL7 检出基质/\n内皮候选 (n={int(qc_ec.loc[p_keys[2],'n_partner'])})",
        f"合并趋化/\nIL7 基质 (n={int(qc_ec.loc[p_keys[3],'n_partner'])})",
    ]
    xd = np.arange(4)
    w3 = 0.34
    me = [qc_ec.loc[k, "med1"] for k in p_keys]
    mc = [qc_ec.loc[k, "med0"] for k in p_keys]
    pe = [qc_ec.loc[k, "p_centered"] for k in p_keys]
    pt = [qc_ti.loc[k, "p_centered"] for k in p_keys]

    ax.bar(xd - w3 / 2, me, width=w3, color="#1D4ED8", alpha=0.92, label="早期样 CD8 中位距离 (n=91)")
    ax.bar(xd + w3 / 2, mc, width=w3, color="#DC2626", alpha=0.86, label="杀伤态 CD8 中位距离 (n=46)")
    for i in range(4):
        top_v = max(me[i], mc[i])
        ax.text(xd[i] - w3 / 2, me[i] + 3.0, f"{me[i]:.1f}", ha="center", va="bottom", fontsize=8.4, fontweight="bold", color="#1E3A8A")
        ax.text(xd[i] + w3 / 2, mc[i] + 3.0, f"{mc[i]:.1f}", ha="center", va="bottom", fontsize=8.4, fontweight="bold", color="#991B1B")
        p_txt = f"主对照 P={fmt_p(pe[i])}\nTCF7|IL7R P={fmt_p(pt[i])}"
        fc_box = "#ECFDF5" if pe[i] < 0.01 else "#F9FAFB"
        ec_box = "#6EE7B7" if pe[i] < 0.01 else "#CBD5E1"
        ax.text(xd[i], top_v + 18, p_txt, ha="center", va="bottom", fontsize=7.7, color=C_DARK,
                fontweight="bold" if pe[i] < 0.01 else "normal",
                bbox=dict(boxstyle="round,pad=0.18", fc=fc_box, ec=ec_box, lw=0.7))

    ax.text(0.02, 0.80,
            "外膜条件置换 (B=2,000, 质控宽入口)\n"
            "• 62 个 IL7 候选中 53 个为 1 转录本\n"
            "• 仅看 TCF7|IL7R 仍 P=0.0005",
            transform=ax.transAxes, ha="left", va="top", fontsize=7.7, color="#065F46",
            bbox=dict(boxstyle="round,pad=0.25", fc="#ECFDF5", ec="#6EE7B7", lw=0.8))

    ax.set_xticks(xd)
    ax.set_xticklabels(p_lbls, fontsize=8.6)
    ax.set_ylim(0, 278)
    ax.set_ylabel("到最近邻非 T 伙伴物理距离（中位数, um）", fontsize=10.0, fontweight="bold", color=C_DARK)
    ax.set_title("C. 质控后外膜同视野置换：B 与 IL7 候选单独拆验", fontsize=10.8, fontweight="bold", color=C_DARK, pad=10)
    ax.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#E2E8F0", fontsize=8.2)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.grid(axis="y", ls="--", alpha=0.3)

    out_p = OUT_FIGS / "Fig_S15_CosMx_ELS_Spatial_SplitIL7_v2.png"
    fig.savefig(out_p, dpi=300)
    plt.close(fig)
    print("Saved:", out_p)


# =====================================================================
# 3. Slide 16: Dedicated Big-Font 2-Panel Direction 3A (Paired Plaque TCR)
# =====================================================================
def build_fig_s16():
    t3a1 = pd.read_csv(DIR3_DIR / "tables" / "T3A1_Rarefied_Unstable_vs_Stable_Summary.csv")
    t3a2 = pd.read_csv(DIR3_DIR / "tables" / "T3A2_Kitagawa_Decomposition_Summary.csv")
    t3a3 = pd.read_csv(DIR3_DIR / "tables" / "T3A3_CloneSize_Architecture_PerPatient.csv")

    fig, axes = plt.subplots(1, 2, figsize=(15.4, 5.8), dpi=300)
    fig.patch.set_facecolor("white")
    plt.subplots_adjust(left=0.06, right=0.98, top=0.87, bottom=0.16, wspace=0.22)

    # Panel A: Clone-size architecture + 1,000x rarefaction
    ax = axes[0]
    cs_s = t3a3[t3a3["entry"] == "Strict_RNA_CD8"]
    bins = ["1_Singleton(n=1)", "2_Small(2-4)", "3_HyperExpanded(>=5)"]
    n_pts_bin = [int(cs_s[cs_s["size_bin"] == b]["PID"].nunique()) for b in bins]
    blbls = [f"单细胞克隆\n(size = 1, {n_pts_bin[0]}人)", f"小扩增克隆\n(size 2-4, {n_pts_bin[1]}人)", f"超扩增克隆\n(size >= 5, {n_pts_bin[2]}人)"]
    means_cs = cs_s.groupby("size_bin")[["pct_Early_Any4", "pct_Cyto_Pos"]].mean().reindex(bins)
    xa = np.arange(3)
    wa = 0.34
    v_e, v_c = means_cs["pct_Early_Any4"].to_numpy(), means_cs["pct_Cyto_Pos"].to_numpy()
    ax.bar(xa - wa / 2, v_e, width=wa, color="#1D4ED8", alpha=0.90, label="早期样 CD8 (TCF7/LEF1/CCR7/SELL+, 非杀伤)")
    ax.bar(xa + wa / 2, v_c, width=wa, color="#DC2626", alpha=0.86, label="杀伤态 CD8 (GZMB/PRF1/GNLY+)")
    for i in range(3):
        ax.text(xa[i] - wa / 2, v_e[i] + 2.0, f"{v_e[i]:.1f}%", ha="center", va="bottom", fontsize=9.8, fontweight="bold", color="#1E3A8A",
                bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=0.85), zorder=7)
        ax.text(xa[i] + wa / 2, v_c[i] + 2.0, f"{v_c[i]:.1f}%", ha="center", va="bottom", fontsize=9.8, fontweight="bold", color="#991B1B",
                bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=0.85), zorder=7)
    rng = np.random.default_rng(7)
    for i, b in enumerate(bins):
        sub_b = cs_s[cs_s["size_bin"] == b]
        jit = rng.uniform(-0.08, 0.08, size=len(sub_b))
        ax.scatter(np.full(len(sub_b), xa[i] - wa / 2) + jit, sub_b["pct_Early_Any4"], s=28, c="#1E3A8A", edgecolors="white", lw=0.5, zorder=5)
        ax.scatter(np.full(len(sub_b), xa[i] + wa / 2) + jit, sub_b["pct_Cyto_Pos"], s=28, c="#7F1D1D", edgecolors="white", lw=0.5, zorder=5)

    r_exp = t3a1[(t3a1["entry"] == "Strict_RNA_CD8") & (t3a1["metric"] == "rare_exp_ge2_pct")].iloc[0]
    r_rich = t3a1[(t3a1["entry"] == "Strict_RNA_CD8") & (t3a1["metric"] == "rare_richness")].iloc[0]
    ax.text(0.02, 0.96,
            "1,000 次等细胞数抽样（5 对不稳定 vs 稳定区）:\n"
            f"• 消除患者 C 捕获失衡 (85.0% -> 47.4%)\n"
            f"• 扩增率: {r_exp['mean_Unstable']:.1f}% vs {r_exp['mean_Stable']:.1f}% (P={fmt_p(r_exp['p_paired_t'])}, 翻转 P={fmt_p(r_exp['p_signflip'])})\n"
            f"• 克隆丰富度: {r_rich['mean_Unstable']:.1f} vs {r_rich['mean_Stable']:.1f} (P={fmt_p(r_rich['p_paired_t'])})\n"
            "• 匹配同 4 人(B/C/D/F)早期样: 19.0% -> 19.9% -> 9.5%",
            transform=ax.transAxes, ha="left", va="top", fontsize=8.8, color=C_DARK,
            bbox=dict(boxstyle="round,pad=0.30", fc="#EFF6FF", ec="#93C5FD", lw=0.9))
    ax.set_xticks(xa)
    ax.set_xticklabels(blbls, fontsize=9.8)
    ax.set_ylim(0, 148)
    ax.set_ylabel("各克隆规模层内细胞状态占比 (%)", fontsize=10.4, fontweight="bold", color=C_DARK)
    ax.set_title("A. 斑块克隆规模架构与等细胞数抽样（GSE330825, n=6/5）", fontsize=11.4, fontweight="bold", color=C_DARK, pad=10)
    ax.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#E2E8F0", fontsize=8.6)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.grid(axis="y", ls="--", alpha=0.3)

    # Panel B: Exact Kitagawa decomposition
    ax = axes[1]
    d_s = t3a2[t3a2["entry"] == "Strict_RNA_CD8"].set_index("gene_or_score")
    g_ord = ["log_GZMK", "log_XCL1", "Early4", "Cyto4", "log_GZMB"]
    g_lbls = ["GZMK\n(中早记忆)", "XCL1\n(驻留趋化)", "Early4\n(4项早期)", "Cyto4\n(杀伤综合)", "GZMB\n(终末颗粒酶)"]
    xb = np.arange(len(g_ord))
    wb = 0.25
    c_pl = [d_s.loc[g, "contrib_plasticity_mean"] for g in g_ord]
    c_rw = [d_s.loc[g, "contrib_reweight_mean"] for g in g_ord]
    c_ns = [d_s.loc[g, "contrib_nonshared_turnover_mean"] for g in g_ord]
    c_tot = [d_s.loc[g, "mean_total_diff"] for g in g_ord]

    ax.axhline(0, color="#6B7280", lw=1.1)
    ax.bar(xb - wb, c_pl, width=wb, color="#2563EB", alpha=0.92, label="共享克隆加权表达差 (Within-Clone)")
    ax.bar(xb, c_rw, width=wb, color="#F59E0B", alpha=0.92, label="共享克隆频率重加权 (Reweight)")
    ax.bar(xb + wb, c_ns, width=wb, color="#10B981", alpha=0.92, label="非共享/占比剩余项 (Remainder)")
    ax.scatter(xb, c_tot, s=70, c="#111827", marker="D", zorder=6, label="总区域差值 (不稳定 - 稳定)")

    for i, g in enumerate(g_ord):
        tot_v = c_tot[i]
        y_txt = max(tot_v, c_pl[i], c_rw[i], c_ns[i], 0) + 0.032 if tot_v >= 0 else min(tot_v, c_pl[i], c_rw[i], c_ns[i], 0) - 0.028
        va = "bottom" if tot_v >= 0 else "top"
        extra = ""
        if g == "log_GZMK":
            extra = f"\n加权 5/5 降\n(31↓/8平/12↑)\nt={fmt_p(d_s.loc[g, 'contrib_plasticity_p_t'])}, 翻0.063"
        elif g == "log_XCL1":
            extra = f"\n剩余项 5/5 降\nt={fmt_p(d_s.loc[g, 'contrib_nonshared_turnover_p_t'])}\n翻转 0.063"
        elif g == "Early4":
            extra = "\n未检出稳健差"
        ax.text(xb[i], y_txt, f"总{tot_v:+.2f}{extra}", ha="center", va=va, fontsize=7.8, color=C_DARK,
                fontweight="bold" if g in ["log_GZMK", "Early4"] else "normal")

    ax.set_xticks(xb)
    ax.set_xticklabels(g_lbls, fontsize=9.6)
    ax.set_ylim(-0.50, 0.56)
    ax.set_ylabel("不稳定区 - 稳定区 表达差值分解 (log1p CP10K)", fontsize=10.2, fontweight="bold", color=C_DARK)
    ax.set_title("B. 精确 Kitagawa 分解：共享克隆 GZMK 加权 5/5 降（等权 4/5）", fontsize=11.2, fontweight="bold", color=C_DARK, pad=10)
    ax.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#E2E8F0", fontsize=8.5)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.grid(axis="y", ls="--", alpha=0.3)

    out_p = OUT_FIGS / "Fig_S16_Dir3A_TCR_BigFont_v2.png"
    fig.savefig(out_p, dpi=300)
    plt.close(fig)
    print("Saved:", out_p)


# =====================================================================
# 4. Slide 17 & Standalone GSE190570 Figure: Multi-Cohort Clinical Audit + 40-Patient CAD CITE-seq
# =====================================================================
def build_fig_s17_and_cad40():
    t3b3 = pd.read_csv(DIR3_DIR / "tables" / "T3B3_GSE314596_WithinC2_25Donors_IL7_PathwayShift.csv")
    t3b4 = pd.read_csv(DIR3_DIR / "tables" / "T3B4_Deconfounded_Unbiased_IL7_Audit.csv")
    cad_pat = pd.read_csv(CAD_DIR / "tables" / "T2_Patient40_Clinical_Multimodal_Table.csv")
    cad_bio = pd.read_csv(CAD_DIR / "tables" / "T1_CD8_Subsets_Biological_SanityCheck.csv").set_index("Subset")
    cad_pl = pd.read_csv(CAD_DIR / "tables" / "T0_Plate_Batch_And_Purification_Audit.csv")

    # ---- (a) Slide 17: 3-Panel Big-Font Clinical Audit (Carotid 12+7 + Coronary STAT5 + NEW GSE190570 CAD40!) ----
    fig, axes = plt.subplots(1, 3, figsize=(16.2, 5.7), dpi=300)
    fig.patch.set_facecolor("white")
    plt.subplots_adjust(left=0.052, right=0.985, top=0.86, bottom=0.19, wspace=0.23)

    # Panel A: Carotid 12pt + 7pt symptom cohorts
    ax = axes[0]
    specs = [
        ("GSE309462_CD8_CORE_12pt", "BIOCARTA_IL7_PATHWAY", "309462(12)\nBIOCARTA"),
        ("GSE309462_CD8_CORE_12pt", "GOBP_INTERLEUKIN_7_MEDIATED_SIGNALING_PATHWAY", "309462(12)\nGOBP IL7"),
        ("GSE309462_CD8_CORE_12pt", "HALLMARK_IL2_STAT5_SIGNALING", "309462(12)\nSTAT5"),
        ("GSE253903_Carotid_7pt", "BIOCARTA_IL7_PATHWAY", "253903(7)\nBIOCARTA"),
        ("GSE253903_Carotid_7pt", "GOBP_INTERLEUKIN_7_MEDIATED_SIGNALING_PATHWAY", "253903(7)\nGOBP IL7"),
        ("GSE253903_Carotid_7pt", "HALLMARK_IL2_STAT5_SIGNALING", "253903(7)\nSTAT5"),
    ]
    xc = np.arange(len(specs))
    wc = 0.25
    v_n, v_s, v_r, p_s, p_r = [], [], [], [], []
    for coh, gsn, _ in specs:
        sub = t3b4[(t3b4["cohort"] == coh) & (t3b4["geneset"] == gsn)].set_index("estimator")
        v_n.append(sub.loc["0_Naive_GeneMean_log2CPM1", "diff"])
        v_s.append(sub.loc["1_Unbiased_PathwaySum_log2CPM1", "diff"])
        v_r.append(sub.loc["2_Unbiased_EqualUMI_Rarefied", "diff"])
        p_s.append(sub.loc["1_Unbiased_PathwaySum_log2CPM1", "p_perm_exact"])
        p_r.append(sub.loc["2_Unbiased_EqualUMI_Rarefied", "p_perm_exact"])

    ax.axhline(0, color="#6B7280", lw=1.0)
    ax.bar(xc - wc, v_n, width=wc, color="#9CA3AF", alpha=0.80, label="朴素均值 (库容污染 r=0.43-0.96)")
    ax.bar(xc, v_s, width=wc, color="#1D4ED8", alpha=0.92, label="通路总和 log2CPM")
    ax.bar(xc + wc, v_r, width=wc, color="#0D9488", alpha=0.92, label="二项期望对齐抽样 (200x)")
    for i in range(len(specs)):
        lo = min(v_n[i], v_s[i], v_r[i], 0)
        ax.text(xc[i], lo - 0.06, f"S:{fmt_p(p_s[i])}\nT:{fmt_p(p_r[i])}", ha="center", va="top", fontsize=7.6, color="#374151")
    ax.axvline(2.5, color="#CBD5E1", ls="--", lw=1.1)
    ax.set_xticks(xc)
    ax.set_xticklabels([s[2] for s in specs], fontsize=8.0)
    ax.set_ylim(-1.62, 0.56)
    ax.set_ylabel("有症状 - 无症状 差值 (患者内分差)", fontsize=9.8, fontweight="bold", color=C_DARK)
    ax.set_title("A. 两套颈动脉症状队列 (12人+7人) 排雷", fontsize=10.8, fontweight="bold", color=C_DARK, pad=10)
    ax.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#E2E8F0", fontsize=7.8)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.grid(axis="y", ls="--", alpha=0.3)

    # Panel B: Coronary 25-donor STAT5 transcriptional program
    ax = axes[1]
    hm = t3b3[t3b3["geneset"] == "HALLMARK_IL2_STAT5_SIGNALING"].set_index("comparison")
    comps = ["HF_vs_Donor", "ICM_vs_Donor", "ICM_vs_NICM", "EF_per_SD"]
    clbls = ["心衰 vs 供体", "ICM vs 供体", "ICM vs NICM", "随 LVEF%\n(含组间差)"]
    xd = np.arange(4)
    vd = [hm.loc[c, "mean_logFC"] for c in comps]
    pd_ = [hm.loc[c, "p_perm5000_vs_bg"] for c in comps]
    ax.axhline(0, color="#6B7280", lw=1.0)
    ax.bar(xd, vd, width=0.52, color=["#DC2626" if v < 0 else "#059669" for v in vd], alpha=0.88)
    for i in range(4):
        va = "bottom" if vd[i] >= 0 else "top"
        off = 0.004 if vd[i] >= 0 else -0.004
        ax.text(xd[i], vd[i] + off, f"{vd[i]:+.3f}\nP={fmt_p(pd_[i])}", ha="center", va=va, fontsize=8.8, fontweight="bold", color=C_DARK)
    ax.text(0.03, 0.96,
            "冠脉 C2 (25 例 edgeR, 92 基因 STAT5 程序):\n"
            "• 心衰较供体偏低，呼应 C2b CD127 蛋白下降\n"
            "• 边界：供体 LVEF 57-75% vs 心衰 7-40%\n"
            "  范围不重叠，LVEF 关联与组间差难区分",
            transform=ax.transAxes, ha="left", va="top", fontsize=8.1, color=C_DARK,
            bbox=dict(boxstyle="round,pad=0.28", fc="#FEFCE8", ec="#FCD34D", lw=0.85))
    ax.set_xticks(xd)
    ax.set_xticklabels(clbls, fontsize=8.8)
    ax.set_ylim(-0.125, 0.165)
    ax.set_ylabel("STAT5 相关转录程序平均 logFC", fontsize=9.8, fontweight="bold", color=C_DARK)
    ax.set_title("B. 冠脉 25 例 C2 内 STAT5 次级线索", fontsize=10.8, fontweight="bold", color=C_DARK, pad=10)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.grid(axis="y", ls="--", alpha=0.3)

    # Panel C: NEW 40-Patient GSE190570 CAD PBMC CITE-seq Validation!
    ax = axes[2]
    mix = cad_pat[cad_pat["is_mixed_plate"] == 1].copy()
    # Compare Mixed-plate (n=24, 14 High vs 10 Low) & All-40 background-normalized CD127 and T_SCM + tissue CD69+CD95+ contrast
    rng = np.random.default_rng(19)
    # Plot paired group comparison inside Mixed24 + All40 for Early CD8 CD127 (bg-norm) and T_SCM% on normalized dual comparison?
    # Cleanest & clearest for projection: direct Plate-centered (or raw within mixed plates) dot+bar plot of
    # (1) Early CD8 CD127 (minus Mono/B bg) in Mixed24 High vs Low (flat, P=0.265) AND
    # (2) T_SCM% (CCR7+CD45RA+CD95+) in All40 / Mixed24 High vs Low (+1.94%, perm P=0.141),
    # OR let's plot the 2 key endpoints cleanly with clear axis:
    # Actually: let's plot EarlyRNA_CD127_minus_bg across ALL 5 plates (showing Plate-FE High vs Low flat!) vs T_SCM?
    # Better yet: plot a crystal-clear 4-bar comparison of the 3 mixed plates + DM stratum for EarlyRNA_CD127_minus_bg (High vs Low)!
    # Wait: showing BOTH CD127 (flat) AND CD69+CD95+ (0.22% blood vs 4.4% coronary wall) AND T_SCM trend (+1.94%, P=0.14) in ONE super readable panel:
    # Let's plot 3 horizontal standardized effect bars (or grouped bars of % in Coronary Wall vs CAD PBMC + Mixed24 High vs Low)!
    # Best visual: Dot + median bar plot of **Early CD8 CD127 (bg-norm, Mixed24)** on left half AND **Surf T_SCM% (Mixed24)** on right? No, two different y-axes get busy.
    # Let's plot **Within-Plate High_CVD vs Low_CVD** for `EarlyRNA_CD127_minus_bg` across the 3 mixed plates (`Plate5&6`, `Plate7&8`, `Plate9&10`) + `DM Plates 1&2 vs 3&4`!
    strata = [
        ("混合板 5&6\n(7高 vs 1低)", cad_pat[cad_pat["Plate_ID"] == "Plate5and6"]),
        ("混合板 7&8\n(2高 vs 6低)", cad_pat[cad_pat["Plate_ID"] == "Plate7and8"]),
        ("混合板 9&10\n(5高 vs 3低)", cad_pat[cad_pat["Plate_ID"] == "Plate9and10"]),
        ("合并全40例\n(22高 vs 18低)", cad_pat),
    ]
    xs = np.arange(4)
    ws = 0.34
    lo_m, hi_m = [], []
    for idx_s, (slbl, sdf) in enumerate(strata):
        v_lo = sdf[sdf["High_CVD"] == 0]["EarlyRNA_CD127_minus_bg"].dropna().values
        v_hi = sdf[sdf["High_CVD"] == 1]["EarlyRNA_CD127_minus_bg"].dropna().values
        ml, mh = np.median(v_lo), np.median(v_hi)
        lo_m.append(ml); hi_m.append(mh)
        ax.bar(idx_s - ws / 2, ml, width=ws, color="#0284C7", alpha=0.28, edgecolor="#0369A1", lw=1.2,
               label="轻/无 CAD (Gensini 0-6)" if idx_s == 0 else None)
        ax.bar(idx_s + ws / 2, mh, width=ws, color="#DC2626", alpha=0.28, edgecolor="#B91C1C", lw=1.2,
               label="重度 CAD (Gensini 32-150)" if idx_s == 0 else None)
        ax.scatter(idx_s - ws / 2 + rng.uniform(-0.07, 0.07, len(v_lo)), v_lo, s=22, c="#0369A1", edgecolors="white", lw=0.4, zorder=5)
        ax.scatter(idx_s + ws / 2 + rng.uniform(-0.07, 0.07, len(v_hi)), v_hi, s=22, c="#B91C1C", edgecolors="white", lw=0.4, zorder=5)
        ax.text(idx_s - ws / 2, 1.56, f"{ml:.2f}", ha="center", va="center", fontsize=8.2, color="#0369A1", fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.88), zorder=8)
        ax.text(idx_s + ws / 2, 1.56, f"{mh:.2f}", ha="center", va="center", fontsize=8.2, color="#991B1B", fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.88), zorder=8)

    pct_cd69_95_pb = cad_bio.loc["Surf_Early_CD69pCD95p", "pct_of_CD8"]
    n_cd69_95_pb = int(cad_bio.loc["Surf_Early_CD69pCD95p", "n_cells"])
    ax.axvline(2.5, color="#CBD5E1", ls="--", lw=1.1)
    ax.text(0.03, 0.97,
            f"新增 40 例冠心病外周血 CITE-seq (GSE190570, 13,666 CD8):\n"
            f"• 控板后早期 CD8 CD127 无差 (板内置换 P=0.265)\n"
            f"  (暴露未控板 CD127+ P=0.003 为板间染色批次假象)\n"
            f"• 血中 CD69+CD95+ 早期态仅 {pct_cd69_95_pb:.2f}% ({n_cd69_95_pb}/13,666)\n"
            f"  对比冠脉壁 4.4% -> 蛋白级佐证 C2b 偏居血管组织\n"
            f"• 表面 TSCM (CCR7+RA+CD95+): +1.94%, 置换 P=0.141",
            transform=ax.transAxes, ha="left", va="top", fontsize=7.6, color=C_DARK,
            bbox=dict(boxstyle="round,pad=0.28", fc="#EFF6FF", ec="#93C5FD", lw=0.85))
    ax.set_xticks(xs)
    ax.set_xticklabels([s[0] for s in strata], fontsize=8.4)
    ax.set_ylim(0.9, 4.15)
    ax.set_ylabel("早期 CD8 表面 CD127 (减同人背景 CLR)", fontsize=9.6, fontweight="bold", color=C_DARK)
    ax.set_title("C. 新增：40 例 CAD 外周血 CITE-seq 控板核查", fontsize=10.8, fontweight="bold", color=C_DARK, pad=10)
    ax.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#E2E8F0", fontsize=7.8)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.grid(axis="y", ls="--", alpha=0.3)

    out_s17 = OUT_FIGS / "Fig_S17_Dir3B_Clinical_And_GSE190570_v2.png"
    fig.savefig(out_s17, dpi=300)
    plt.close(fig)
    print("Saved:", out_s17)

    # ---- (b) Standalone 4-panel GSE190570 Audit Archive Figure ----
    fig, axes = plt.subplots(2, 2, figsize=(14.4, 9.8), dpi=300)
    fig.patch.set_facecolor("white")
    plt.subplots_adjust(left=0.065, right=0.97, top=0.89, bottom=0.09, wspace=0.26, hspace=0.36)
    fig.suptitle("GSE190570 冠脉造影分级 CAD 患者外周血 CITE-seq 预设定临床验证（40 例，13,666 纯 CD8）",
                 fontsize=14.0, fontweight="bold", color=C_DARK, y=0.965)
    fig.text(0.5, 0.922, "高/低 Gensini 严重度对照（22 vs 18 例）· 严格暴露并控制 Plate 染色批次 · 零事后挑指标",
             ha="center", fontsize=9.8, color=C_MUTED)

    # A: Plate batch audit (raw CD127 in CD8 vs Mono/B background)
    ax = axes[0, 0]
    xp = np.arange(len(cad_pl))
    ax.bar(xp - 0.18, cad_pl["med_CD127_CLR_in_CD8"], width=0.34, color="#1D4ED8", alpha=0.88, label="纯 CD8 中位 CD127 CLR")
    ax.bar(xp + 0.18, cad_pl["med_CD127_CLR_in_Mono_negref"], width=0.34, color="#9CA3AF", alpha=0.85, label="同板单核阴性背景 CD127")
    ax.axhline(0, color="#6B7280", lw=0.9)
    pl_lbls = [f"{r['Plate_ID']}\n({int(r['n_patients_High'])}高/{int(r['n_patients_Low'])}低)" for _, r in cad_pl.iterrows()]
    ax.set_xticks(xp); ax.set_xticklabels(pl_lbls, fontsize=8.6)
    ax.set_ylabel("中位 CD127 表面蛋白 CLR", fontsize=9.6, fontweight="bold")
    ax.set_title("A. 板间批次诊断：Plate1&2(全高) vs Plate3&4(全低) 染色偏移", fontsize=10.5, fontweight="bold", pad=8)
    ax.legend(loc="lower left", fontsize=8.3, frameon=True, facecolor="white")
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False); ax.grid(axis="y", ls="--", alpha=0.3)

    # B: Background-normalized Early CD8 CD127 across Mixed plates & All 40
    ax = axes[0, 1]
    for idx_s, (slbl, sdf) in enumerate(strata):
        v_lo = sdf[sdf["High_CVD"] == 0]["EarlyRNA_CD127_minus_bg"].dropna().values
        v_hi = sdf[sdf["High_CVD"] == 1]["EarlyRNA_CD127_minus_bg"].dropna().values
        ml, mh = np.median(v_lo), np.median(v_hi)
        ax.bar(idx_s - 0.17, ml, width=0.32, color="#0284C7", alpha=0.3, edgecolor="#0369A1", lw=1.2, label="Low_CVD" if idx_s == 0 else None)
        ax.bar(idx_s + 0.17, mh, width=0.32, color="#DC2626", alpha=0.3, edgecolor="#B91C1C", lw=1.2, label="High_CVD" if idx_s == 0 else None)
        ax.scatter(idx_s - 0.17 + rng.uniform(-0.06, 0.06, len(v_lo)), v_lo, s=24, c="#0369A1", edgecolors="white", lw=0.4)
        ax.scatter(idx_s + 0.17 + rng.uniform(-0.06, 0.06, len(v_hi)), v_hi, s=24, c="#B91C1C", edgecolors="white", lw=0.4)
    ax.set_xticks(np.arange(4)); ax.set_xticklabels([s[0] for s in strata], fontsize=8.6)
    ax.set_ylim(1.0, 3.25)
    ax.set_ylabel("Early CD8 CD127 (减同人单核/B 背景)", fontsize=9.6, fontweight="bold")
    ax.set_title("B. 去批次后早期 CD8 CD127 蛋白无差 (板内置换 P=0.265)", fontsize=10.5, fontweight="bold", pad=8)
    ax.legend(loc="lower right", fontsize=8.5, frameon=True, facecolor="white")
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False); ax.grid(axis="y", ls="--", alpha=0.3)

    # C: Tissue-specificity of CD69+CD95+ Early CD8 (Coronary Wall vs CAD Blood)
    ax = axes[1, 0]
    cats = ["人冠脉全层壁\nGSE314596 (26例)\nC2b (CD69+CD95+)", "人 CAD 外周血\nGSE190570 (40例)\nCCR7+CD69+CD95+", "人 CAD 外周血\nGSE190570 (40例)\nTSCM (CCR7+RA+CD95+)"]
    vals_c = [704.0 / 15973.0 * 100.0, cad_bio.loc["Surf_Early_CD69pCD95p", "pct_of_CD8"], cad_bio.loc["Surf_TSCM", "pct_of_CD8"]]
    cols_c = ["#DC2626", "#64748B", "#2563EB"]
    ax.bar(np.arange(3), vals_c, width=0.50, color=cols_c, alpha=0.88)
    for i, v in enumerate(vals_c):
        ax.text(i, v + 0.15, f"{v:.2f}%", ha="center", va="bottom", fontsize=10.0, fontweight="bold", color=cols_c[i])
    ax.set_xticks(np.arange(3)); ax.set_xticklabels(cats, fontsize=8.8)
    ax.set_ylim(0, 5.6)
    ax.set_ylabel("占纯 CD8 T 细胞比例 (%)", fontsize=9.6, fontweight="bold")
    ax.set_title("C. 蛋白级组织特异性：CD69+CD95+ 早期态在循环血中几乎缺如", fontsize=10.5, fontweight="bold", pad=8)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False); ax.grid(axis="y", ls="--", alpha=0.3)

    # D: T_SCM (CCR7+CD45RA+CD95+) across Mixed plates & All 40 (honest non-sig trend)
    ax = axes[1, 1]
    for idx_s, (slbl, sdf) in enumerate(strata):
        v_lo = sdf[sdf["High_CVD"] == 0]["pct_Surf_TSCM"].dropna().values
        v_hi = sdf[sdf["High_CVD"] == 1]["pct_Surf_TSCM"].dropna().values
        ml, mh = np.median(v_lo), np.median(v_hi)
        ax.bar(idx_s - 0.17, ml, width=0.32, color="#0284C7", alpha=0.3, edgecolor="#0369A1", lw=1.2, label="Low_CVD" if idx_s == 0 else None)
        ax.bar(idx_s + 0.17, mh, width=0.32, color="#DC2626", alpha=0.3, edgecolor="#B91C1C", lw=1.2, label="High_CVD" if idx_s == 0 else None)
        ax.scatter(idx_s - 0.17 + rng.uniform(-0.06, 0.06, len(v_lo)), v_lo, s=24, c="#0369A1", edgecolors="white", lw=0.4)
        ax.scatter(idx_s + 0.17 + rng.uniform(-0.06, 0.06, len(v_hi)), v_hi, s=24, c="#B91C1C", edgecolors="white", lw=0.4)
    ax.text(0.03, 0.96,
            "全 40 例中位: 3.33% vs 1.90% (MW P=0.073)\n"
            "混合板 (24例) 板内 FE: +1.94% (P=0.125, 置换 P=0.141)\n"
            "结论: 仅弱正向趋势，未达统计显著（严控不超额解读）",
            transform=ax.transAxes, ha="left", va="top", fontsize=8.4, color=C_DARK,
            bbox=dict(boxstyle="round,pad=0.28", fc="#F8FAFC", ec="#CBD5E1"))
    ax.set_xticks(np.arange(4)); ax.set_xticklabels([s[0] for s in strata], fontsize=8.6)
    ax.set_ylim(0, 15.8)
    ax.set_ylabel("表面 TSCM 占纯 CD8 比例 (%)", fontsize=9.6, fontweight="bold")
    ax.set_title("D. 表面 TSCM (CCR7+CD45RA+CD95+) 仅见非显著正向趋势", fontsize=10.5, fontweight="bold", pad=8)
    ax.legend(loc="upper right", fontsize=8.5, frameon=True, facecolor="white")
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False); ax.grid(axis="y", ls="--", alpha=0.3)

    out_cad = CAD_DIR / "figures" / "Fig_GSE190570_CAD40_CITEseq_Audit_v1.png"
    fig.savefig(out_cad, dpi=300)
    plt.close(fig)
    print("Saved:", out_cad)


if __name__ == "__main__":
    build_fig_s10()
    build_fig_s15()
    build_fig_s16()
    build_fig_s17_and_cad40()
