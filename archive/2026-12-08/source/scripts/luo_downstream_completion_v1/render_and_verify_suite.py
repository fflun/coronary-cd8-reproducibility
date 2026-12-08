"""Independent numerical verification, formal table publishing, and 6-figure publication suite
for LUO_DOWNSTREAM_COMPLETION_v1/run01 (with visual QA layout refinements)."""
from pathlib import Path
import sys
import json
import hashlib
import shutil
import textwrap

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "results/LUO_SINGLE_COHORT_v1/run01/local_site"))

import numpy as np
import pandas as pd
from scipy import stats
from scipy.ndimage import gaussian_filter1d
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import FancyBboxPatch

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "Arial", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
plt.rcParams["svg.fonttype"] = "none"

R = ROOT / "results/LUO_DOWNSTREAM_COMPLETION_v1/run01"
REM = R / "remote"
T = ROOT / "results/tables/LUO_DOWNSTREAM_COMPLETION_v1"
F = ROOT / "results/figures/LUO_DOWNSTREAM_COMPLETION_v1"

T.mkdir(parents=True, exist_ok=True)
F.mkdir(parents=True, exist_ok=True)

def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()

def bh_adjust(pvals):
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    if n == 0:
        return p
    order = np.argsort(p)
    ranked = p[order]
    q = ranked * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    out = np.empty_like(q)
    out[order] = q
    return out

def place_repelled_labels(ax, items, xlim, ylim, fontsize=8.2):
    """Deterministic vertical repulsion separately on left and right sides so labels never overlap."""
    x_mid = 0.5 * (xlim[0] + xlim[1])
    x_span = xlim[1] - xlim[0]
    y_span = ylim[1] - ylim[0]
    min_dy = y_span * 0.062

    for side in ("left", "right"):
        sub = [it for it in items if (it["x"] < 0 if side == "left" else it["x"] >= 0)]
        if not sub:
            continue
        sub.sort(key=lambda d: d["y"])
        ys = [np.clip(d["y"], ylim[0] + y_span * 0.06, ylim[1] - y_span * 0.08) for d in sub]
        # Forward pass push up
        for i in range(1, len(ys)):
            if ys[i] - ys[i - 1] < min_dy:
                ys[i] = ys[i - 1] + min_dy
        # Backward pass pull down inside top margin
        if ys[-1] > ylim[1] - y_span * 0.07:
            ys[-1] = ylim[1] - y_span * 0.07
            for i in range(len(ys) - 2, -1, -1):
                if ys[i + 1] - ys[i] < min_dy:
                    ys[i] = ys[i + 1] - min_dy
        for d, ty in zip(sub, ys):
            tx = d["x"] + (0.065 * x_span if side == "right" else -0.065 * x_span)
            tx = np.clip(tx, xlim[0] + 0.03 * x_span, xlim[1] - 0.03 * x_span)
            ax.annotate(
                d["label"],
                xy=(d["x"], d["y"]),
                xytext=(tx, ty),
                fontsize=fontsize,
                fontweight="bold",
                color=d["color"],
                ha="left" if side == "right" else "right",
                va="center",
                arrowprops=dict(arrowstyle="-", lw=0.6, color="#718096", shrinkA=0, shrinkB=2),
            )

def save_fig(fig, stem: str):
    png_p = F / f"{stem}.png"
    svg_p = F / f"{stem}.svg"
    fig.savefig(png_p, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(svg_p, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved figure: {stem}.png/.svg")

def main():
    assert (REM / "complete.json").exists(), "Remote complete.json not found yet"

    # 1. Verify frozen local input hashes unchanged
    in_man = json.loads((R / "input_manifest.json").read_text(encoding="utf-8"))
    for item in in_man:
        p = ROOT / item["path"]
        assert sha256_file(p) == item["sha256"], f"Local input drift: {item['path']}"

    # 2. Publish formal tables to results/tables/LUO_DOWNSTREAM_COMPLETION_v1/
    publish_names = [
        "A1_all279_ADT_by_state_and_cluster.csv.gz",
        "A1_all279_ADT_paired_donor_tests.csv",
        "A1_donor_by_broadstate_multimodal.csv.gz",
        "A1_C2_internal_CD69_residency_strata.csv",
        "A2_Wilcox_C2_vs_AllOtherCD8.csv.gz",
        "A2_Wilcox_C2_vs_GZMK_TCF7lo.csv.gz",
        "A2_Wilcox_C2_vs_PRF1_GZMB_TCF7lo.csv.gz",
        "A2_PairedPB_edgeR_C2_vs_AllOtherCD8.csv.gz",
        "A2_PairedPB_edgeR_C2_vs_GZMK_TCF7lo.csv.gz",
        "A2_PairedPB_edgeR_C2_vs_PRF1_GZMB_TCF7lo.csv.gz",
        "A2_State_ORA_GO_KEGG_all_results.csv.gz",
        "A2_State_ORA_GO_KEGG_family_summary.csv",
        "A2_State_fgsea_KEGG_and_Programs.csv.gz",
        "A3_within_C2_donor26_multimodal_profiles.csv",
        "A3_within_C2_disease_pseudobulk_edgeR_all.csv.gz",
        "A3_within_C2_disease_DE_summary.csv",
        "A3_within_C2_disease_fgsea_all.csv.gz",
        "A3_within_C2_donor25_program_and_ADT_tests.csv",
        "B1_PAGA_5states_edges_k15.csv",
        "B1_PAGA_5states_edges_k30.csv",
        "B1_PAGA_11clusters_edges_k15.csv",
        "B2_root_cells_metadata.csv",
        "B2_cell_DPT_all6_combinations.csv.gz",
        "B2_six_combination_spearman_concordance.csv",
        "B3_state_and_cluster_DPT_summary.csv",
        "B3_donor_by_state_DPT_ordering.csv",
        "B4_trajectory_25bins_multimodal_curves.csv",
    ]
    for nm in publish_names:
        shutil.copy2(REM / nm, T / nm)

    # 3. Load core tables & perform independent Python arithmetic checks
    adt_state = pd.read_csv(T / "A1_all279_ADT_by_state_and_cluster.csv.gz")
    adt_paired = pd.read_csv(T / "A1_all279_ADT_paired_donor_tests.csv")
    donor_mm = pd.read_csv(T / "A1_donor_by_broadstate_multimodal.csv.gz")
    c2_strata = pd.read_csv(T / "A1_C2_internal_CD69_residency_strata.csv")

    wc_rest = pd.read_csv(T / "A2_Wilcox_C2_vs_AllOtherCD8.csv.gz")
    pb_rest = pd.read_csv(T / "A2_PairedPB_edgeR_C2_vs_AllOtherCD8.csv.gz")
    ora_res = pd.read_csv(T / "A2_State_ORA_GO_KEGG_all_results.csv.gz")
    fg_state = pd.read_csv(T / "A2_State_fgsea_KEGG_and_Programs.csv.gz")

    c2_don26 = pd.read_csv(T / "A3_within_C2_donor26_multimodal_profiles.csv")
    c2_de_all = pd.read_csv(T / "A3_within_C2_disease_pseudobulk_edgeR_all.csv.gz")
    c2_de_sum = pd.read_csv(T / "A3_within_C2_disease_DE_summary.csv")
    c2_fg_all = pd.read_csv(T / "A3_within_C2_disease_fgsea_all.csv.gz")
    c2_tests = pd.read_csv(T / "A3_within_C2_donor25_program_and_ADT_tests.csv")

    paga5 = pd.read_csv(T / "B1_PAGA_5states_edges_k15.csv")
    roots_df = pd.read_csv(T / "B2_root_cells_metadata.csv")
    dpt_cells = pd.read_csv(T / "B2_cell_DPT_all6_combinations.csv.gz")
    dpt_conc = pd.read_csv(T / "B2_six_combination_spearman_concordance.csv")
    traj_bins = pd.read_csv(T / "B4_trajectory_25bins_multimodal_curves.csv")

    cor5 = pd.read_csv(T / "C1_coronary_5cohort_LUO_PURE_ENTRY_summary.csv")
    cor54 = pd.read_csv(T / "C1_coronary_54units_LUO_PURE_ENTRY_ledger.csv")
    cor_comp = pd.read_csv(T / "C1_coronary_5cohort_H3H4_vs_Effector_markers.csv")

    pb_bh_diff = float(np.max(np.abs(bh_adjust(pb_rest["PValue"].to_numpy()) - pb_rest["FDR"].to_numpy())))
    assert pb_bh_diff < 1e-10
    ap_sub = adt_paired[adt_paired["contrast"] == "C2_TCF7hi_vs_GZMK_TCF7lo"].copy()
    ap_bh_diff = float(np.max(np.abs(bh_adjust(ap_sub["wilcox_p"].to_numpy()) - ap_sub["wilcox_FDR"].to_numpy())))
    assert ap_bh_diff < 1e-10

    dm_c2 = donor_mm[(donor_mm["luo_broad_state"] == "TCF7hi CD8+ T") & (donor_mm["cells"] >= 10)].set_index("sample_batch")
    dm_gz = donor_mm[(donor_mm["luo_broad_state"] == "GZMK+ TCF7lo CD8+ T") & (donor_mm["cells"] >= 10)].set_index("sample_batch")
    shared_sb = sorted(set(dm_c2.index) & set(dm_gz.index))
    assert len(shared_sb) == 25
    for feat in ["CD45RA", "CD69.1", "CD45RO", "FAS.1", "IL7R.1", "PDCD1.1"]:
        d_py = float((dm_c2.loc[shared_sb, f"ADT_CLR_{feat}"] - dm_gz.loc[shared_sb, f"ADT_CLR_{feat}"]).mean())
        d_r = float(ap_sub.loc[ap_sub["adt_feature"] == feat, "mean_paired_diff_CLR"].iloc[0])
        assert abs(d_py - d_r) < 1e-8

    rho_check, _ = stats.spearmanr(dpt_cells["dpt_k15_root1"].to_numpy(), dpt_cells["dpt_k30_root2"].to_numpy())
    rho_r = float(dpt_conc.loc[(dpt_conc["combo_1"] == "dpt_k15_root1") & (dpt_conc["combo_2"] == "dpt_k30_root2"), "spearman_rho"].iloc[0])
    assert abs(float(rho_check) - rho_r) < 1e-10

    state_colors = {
        "TCF7hi CD8+ T": "#D95F02",
        "GZMK+ TCF7lo CD8+ T": "#2B6CB0",
        "PRF1+GZMB+ TCF7lo CD8+ T": "#C53030",
        "Proliferating CD8+ T": "#6B46C1",
        "ISG+ CD8+ T": "#2F855A",
    }
    state_short = {
        "TCF7hi CD8+ T": "TCF7hi (C2)",
        "GZMK+ TCF7lo CD8+ T": "GZMK+ TCF7lo",
        "PRF1+GZMB+ TCF7lo CD8+ T": "PRF1+GZMB+",
        "Proliferating CD8+ T": "Proliferating",
        "ISG+ CD8+ T": "ISG+",
    }
    broad_order = list(state_colors.keys())

    # ==========================================================================
    # FIGURE 01: C2 MULTI-MODAL TISSUE-RESIDENCY & NAIVE BOUNDARY PROOF
    # ==========================================================================
    fig = plt.figure(figsize=(18.6, 12.0))
    gs = gridspec.GridSpec(2, 2, figure=fig, wspace=0.28, hspace=0.35)

    axA = fig.add_subplot(gs[0, 0])
    ap_rest = adt_paired[adt_paired["contrast"] == "C2_TCF7hi_vs_AllOtherCD8"].copy()
    ap_rest["neglog10_fdr"] = -np.log10(np.clip(ap_rest["wilcox_FDR"].to_numpy(), 1e-12, 1.0))
    sig_up = (ap_rest["wilcox_FDR"] < 0.05) & (ap_rest["mean_paired_diff_CLR"] > 0.08)
    sig_dn = (ap_rest["wilcox_FDR"] < 0.05) & (ap_rest["mean_paired_diff_CLR"] < -0.08)
    ns_m = ~(sig_up | sig_dn)
    axA.scatter(ap_rest.loc[ns_m, "mean_paired_diff_CLR"], ap_rest.loc[ns_m, "neglog10_fdr"], s=24, c="#CBD5E0", alpha=0.75, label="其余表面抗体")
    axA.scatter(ap_rest.loc[sig_dn, "mean_paired_diff_CLR"], ap_rest.loc[sig_dn, "neglog10_fdr"], s=36, c="#2B6CB0", alpha=0.88, label=f"C2 低于效应参照 ({int(sig_dn.sum())})")
    axA.scatter(ap_rest.loc[sig_up, "mean_paired_diff_CLR"], ap_rest.loc[sig_up, "neglog10_fdr"], s=36, c="#D95F02", alpha=0.90, label=f"C2 显著富集 ({int(sig_up.sum())})")
    axA.axhline(-np.log10(0.05), color="#718096", ls="--", lw=1.0)
    axA.axvline(0.0, color="#A0AEC0", ls=":", lw=1.0)
    xlim_a, ylim_a = (-1.68, 1.42), (-0.15, 5.15)
    axA.set_xlim(*xlim_a)
    axA.set_ylim(*ylim_a)

    highlight_adt = ["CD45RA", "IL7R.1", "CCR7.1", "SELL.1", "CD27.1", "CD28.1", "CD69.1", "CD45RO", "FAS.1", "PDCD1.1", "TIGIT.1", "KLRG1.1", "HLA-DR"]
    sub_hl = ap_rest[ap_rest["adt_feature"].isin(highlight_adt)]
    items_a = []
    for _, r in sub_hl.iterrows():
        c_txt = "#B83280" if r["adt_feature"] == "CD69.1" else ("#9C4221" if r["mean_paired_diff_CLR"] >= 0 else "#1A365D")
        items_a.append({"x": float(r["mean_paired_diff_CLR"]), "y": float(r["neglog10_fdr"]), "label": r["adt_feature"], "color": c_txt})
    place_repelled_labels(axA, items_a, xlim_a, ylim_a, fontsize=8.3)
    axA.set_xlabel("同供者配对均值差 ΔCLR (C2 TCF7hi − 其余 CD8, n=25)", fontsize=10)
    axA.set_ylabel("-log10(配对 Wilcoxon BH-FDR)", fontsize=10)
    axA.set_title("A. 全 279 项 CITE-seq 表面蛋白无偏配对筛选 (GSE314596, n=25 供者)", fontsize=11.5, fontweight="bold", loc="left")
    axA.legend(frameon=True, fontsize=8.3, loc="lower left")
    axA.grid(alpha=0.2)

    axB = fig.add_subplot(gs[0, 1])
    key6 = [("CD45RA", "CD45RA"), ("IL7R.1", "CD127"), ("CCR7.1", "CCR7"), ("CD69.1", "CD69(驻留)"), ("CD45RO", "CD45RO"), ("FAS.1", "CD95/FAS")]
    x_base = np.arange(len(key6))
    w = 0.25
    for s_i, (st_full, st_lbl, col) in enumerate([
        ("TCF7hi CD8+ T", "TCF7hi (C2, n=25)", "#D95F02"),
        ("GZMK+ TCF7lo CD8+ T", "GZMK+ TCF7lo (n=25)", "#2B6CB0"),
        ("PRF1+GZMB+ TCF7lo CD8+ T", "PRF1+GZMB+ (n=14)", "#C53030"),
    ]):
        sub_d = donor_mm[(donor_mm["luo_broad_state"] == st_full) & (donor_mm["cells"] >= 10)]
        meds = [sub_d[f"ADT_CLR_{f}"].median() for f, _ in key6]
        q25s = [sub_d[f"ADT_CLR_{f}"].quantile(0.25) for f, _ in key6]
        q75s = [sub_d[f"ADT_CLR_{f}"].quantile(0.75) for f, _ in key6]
        pos = x_base + (s_i - 1) * w
        axB.bar(pos, meds, width=w * 0.88, color=col, alpha=0.85, label=st_lbl, edgecolor="white")
        axB.errorbar(pos, meds, yerr=[np.array(meds) - np.array(q25s), np.array(q75s) - np.array(meds)], fmt="none", ecolor="#1A202C", elinewidth=1.1, capsize=2.5)
    axB.set_xticks(x_base)
    axB.set_xticklabels([lbl for _, lbl in key6], fontsize=9.5, fontweight="bold")
    axB.set_ylim(0, 3.65)
    axB.set_ylabel("供者均值表面蛋白表达 (CLR, 中位数 ± IQR)", fontsize=10)
    axB.set_title("B. 关键表面蛋白跨状态分布 (C2 表面 CD69.1 显著高于终末毒性群 2.26 vs 1.02)", fontsize=11.3, fontweight="bold", loc="left")
    axB.legend(frameon=True, fontsize=8.5, loc="upper left")
    axB.grid(axis="y", alpha=0.22)

    axC = fig.add_subplot(gs[1, 0])
    pairs_show = [
        ("IL7R", "IL7R.1"), ("CCR7", "CCR7.1"), ("SELL", "SELL.1"),
        ("CD69", "CD69.1"), ("CD44", "CD44.1"), ("FAS", "FAS.1"),
        ("PDCD1", "PDCD1.1"), ("TIGIT", "TIGIT.1"), ("HLA-DRA", "HLA-DR"),
    ]
    mat_dual = np.zeros((len(broad_order), len(pairs_show) * 2))
    col_labels = []
    for j, (rg, ag) in enumerate(pairs_show):
        r_vals, a_vals = [], []
        for st in broad_order:
            sd = donor_mm[donor_mm["luo_broad_state"] == st]
            r_vals.append(np.average(sd[f"RNA_log_{rg}"], weights=sd["cells"]))
            a_sub = adt_state[(adt_state["group_type"] == "broad_state") & (adt_state["group"] == st) & (adt_state["adt_feature"] == ag)]
            a_vals.append(float(a_sub["mean_CLR"].iloc[0]))
        r_arr, a_arr = np.array(r_vals), np.array(a_vals)
        mat_dual[:, 2 * j] = (r_arr - r_arr.mean()) / (r_arr.std() + 1e-8)
        mat_dual[:, 2 * j + 1] = (a_arr - a_arr.mean()) / (a_arr.std() + 1e-8)
        col_labels.extend([f"{rg}\n(RNA)", f"{ag}\n(ADT)"])

    im = axC.imshow(mat_dual, aspect="auto", cmap="RdBu_r", vmin=-1.8, vmax=1.8)
    axC.set_yticks(range(len(broad_order)))
    axC.set_yticklabels([state_short[s] for s in broad_order], fontsize=9.5, fontweight="bold")
    axC.set_xticks(range(len(col_labels)))
    axC.set_xticklabels(col_labels, fontsize=7.6, rotation=45, ha="right")
    axC.set_title("C. 五宽状态 RNA 与表面蛋白 (ADT) 成对跨模态一致性热图 (行标准化 Z)", fontsize=11.4, fontweight="bold", loc="left")
    cb = plt.colorbar(im, ax=axC, fraction=0.03, pad=0.02)
    cb.set_label("跨状态相对 Z-score", fontsize=8.5)

    axD = fig.add_subplot(gs[1, 1])
    st_show = [
        ("C2_CD69_RNA_neg", "C2: CD69 RNA-\n(n=337, 13.8%)"),
        ("C2_CD69_RNA_pos", "C2: CD69 RNA+\n(n=2,103, 86.2%)"),
        ("Ref_GZMK_TCF7lo", "参照: GZMK+\n(n=13,313)"),
        ("Ref_PRF1_GZMB_TCF7lo", "参照: PRF1+GZMB+\n(n=444)"),
    ]
    cs_idx = c2_strata.set_index("stratum")
    adt_d = [
        ("mean_CLR_CD69.1", "CD69.1 蛋白"),
        ("mean_CLR_CD45RA", "CD45RA 蛋白"),
        ("mean_CLR_CD45RO", "CD45RO 蛋白"),
        ("mean_CLR_FAS.1", "CD95 蛋白"),
    ]
    x_d = np.arange(len(st_show))
    w_d = 0.19
    cols_d = ["#ED8936", "#B83280", "#3182CE", "#2F855A"]
    for m_i, (mcol, mlbl) in enumerate(adt_d):
        vals = [float(cs_idx.loc[k, mcol]) for k, _ in st_show]
        axD.bar(x_d + (m_i - 1.5) * w_d, vals, width=w_d * 0.9, color=cols_d[m_i], alpha=0.88, label=mlbl)
        for xi, vv in enumerate(vals):
            axD.text(xi + (m_i - 1.5) * w_d, vv + 0.04, f"{vv:.2f}", ha="center", va="bottom", fontsize=7.5, fontweight="bold")
    axD.set_xticks(x_d)
    axD.set_xticklabels([lbl for _, lbl in st_show], fontsize=9)
    axD.set_ylabel("表面蛋白平均表达 (CLR)", fontsize=10)
    axD.set_ylim(0, 3.85)
    axD.set_title("D. C2 内部 CD69 分层验证：86.2% 细胞具组织驻留信号且低于 GZMK+ 过渡态 CD45RO", fontsize=11.1, fontweight="bold", loc="left")
    axD.legend(frameon=True, fontsize=8.5, ncol=2, loc="upper right")
    axD.grid(axis="y", alpha=0.22)

    fig.suptitle("主队列 GSE314596 (16,657 CD8+ T, 26例供者)：C2 (TCF7hi) 双模态组织驻留证据与 Naïve 边界审定", fontsize=14, fontweight="bold", y=0.99)
    fig.text(0.5, 0.005, "数据来源: GSE314596 LUO_CD8AB (RNA 14,275基因 + CITE-seq 279蛋白) | 统计单位: 供者配对 (n=25, 每臂>=10细胞) | 检验: 双侧配对 Wilcoxon + BH-FDR", ha="center", fontsize=9, color="#4A5568")
    save_fig(fig, "01_C2多模态组织驻留与Naive边界验证")

    # ==========================================================================
    # FIGURE 02: LUO FIG 3.4 & 3.6 COUNTERPART — STATE DE & GO/KEGG PATHWAYS
    # ==========================================================================
    fig = plt.figure(figsize=(19.2, 12.0))
    gs = gridspec.GridSpec(2, 2, figure=fig, wspace=0.52, hspace=0.35)

    axA = fig.add_subplot(gs[0, 0])
    pb_v = pb_rest.copy()
    pb_v["neglog10_fdr"] = -np.log10(np.clip(pb_v["FDR"].to_numpy(), 1e-60, 1.0))
    role_palette = {
        "NON_CIRCULAR_CONTEXT_GENE": ("#D95F02", "非循环新增背景基因"),
        "LUO_TABLE210_PROGRAM_GENE": ("#6B46C1", "罗表2.10四程序基因"),
        "ANNOTATION_OR_LINEAGE_MARKER": ("#2B6CB0", "注释/谱系已知标志物"),
    }
    ns_pb = (pb_v["FDR"] >= 0.05) | (pb_v["logFC"].abs() < 0.5)
    axA.scatter(pb_v.loc[ns_pb, "logFC"], pb_v.loc[ns_pb, "neglog10_fdr"], s=10, c="#E2E8F0", alpha=0.6, rasterized=True)
    for rk, (rcol, rlbl) in role_palette.items():
        m_rk = (~ns_pb) & (pb_v["role_class"] == rk)
        axA.scatter(pb_v.loc[m_rk, "logFC"], pb_v.loc[m_rk, "neglog10_fdr"], s=20, c=rcol, alpha=0.85, label=f"{rlbl} ({int(m_rk.sum())})", rasterized=True)
    axA.axvline(0.5, color="#718096", ls="--", lw=0.9)
    axA.axvline(-0.5, color="#718096", ls="--", lw=0.9)
    axA.axhline(-np.log10(0.05), color="#718096", ls="--", lw=0.9)
    xlim_2a, ylim_2a = (-6.4, 5.8), (-0.8, 30.5)
    axA.set_xlim(*xlim_2a)
    axA.set_ylim(*ylim_2a)

    pick_genes_2a = ["MAL", "ACTN1", "TESPA1", "SESN3", "LEF1", "SELL", "CCR7", "TCF7", "RPS4X", "GZMH", "GZMB", "GZMK", "PRF1", "NKG7", "CCL4", "CD74", "FCRL6"]
    sub_2a = pb_v[pb_v["gene"].isin(pick_genes_2a)]
    items_2a = [{
        "x": float(r["logFC"]),
        "y": float(r["neglog10_fdr"]),
        "label": r["gene"],
        "color": "#9C4221" if r["role_class"] == "NON_CIRCULAR_CONTEXT_GENE" else "#1A365D"
    } for _, r in sub_2a.iterrows()]
    place_repelled_labels(axA, items_2a, xlim_2a, ylim_2a, fontsize=8.0)
    axA.set_xlabel("同供者配对 Pseudobulk log2FC (C2 TCF7hi / 其余 CD8, edgeR QLF)", fontsize=10)
    axA.set_ylabel("-log10(BH-FDR)", fontsize=10)
    axA.set_title("A. 对标罗图3.6A：同供者配对 Pseudobulk 差异基因火山图 (n=25 供者)", fontsize=11.4, fontweight="bold", loc="left")
    axA.legend(frameon=True, fontsize=8, loc="upper left")
    axA.grid(alpha=0.2)

    axB = fig.add_subplot(gs[0, 1])
    m_both = pd.merge(wc_rest[["gene", "avg_log2FC", "p_val_adj", "role_class"]], pb_rest[["gene", "logFC", "FDR"]], on="gene")
    r_sp, _ = stats.spearmanr(m_both["avg_log2FC"], m_both["logFC"])
    axB.scatter(m_both["avg_log2FC"], m_both["logFC"], s=12, c="#4A5568", alpha=0.45, rasterized=True)
    sig_b = (m_both["p_val_adj"] < 0.05) & (m_both["FDR"] < 0.05) & (m_both["avg_log2FC"].abs() >= 0.5)
    axB.scatter(m_both.loc[sig_b, "avg_log2FC"], m_both.loc[sig_b, "logFC"], s=20, c="#D95F02", alpha=0.82, label=f"双方法共同显著 (|log2FC|>=0.5: {int(sig_b.sum())}基因)", rasterized=True)
    axB.axhline(0, color="#A0AEC0", ls=":", lw=1)
    axB.axvline(0, color="#A0AEC0", ls=":", lw=1)
    xlim_2b, ylim_2b = (-7.4, 5.8), (-5.4, 4.9)
    axB.set_xlim(*xlim_2b)
    axB.set_ylim(*ylim_2b)
    pick_2b = ["MAL", "ACTN1", "SELL", "LEF1", "CCR7", "TCF7", "GZMH", "CCL4L2", "GZMB", "GZMK", "NKG7"]
    items_2b = [{"x": float(r["avg_log2FC"]), "y": float(r["logFC"]), "label": r["gene"], "color": "#1A202C"} for _, r in m_both[m_both["gene"].isin(pick_2b)].iterrows()]
    place_repelled_labels(axB, items_2b, xlim_2b, ylim_2b, fontsize=8.0)
    axB.set_xlabel("罗论文细胞级 FindMarkers Wilcox avg_log2FC (16,657 细胞)", fontsize=10)
    axB.set_ylabel("供者级配对 edgeR Pseudobulk logFC (25 供者)", fontsize=10)
    axB.set_title(f"B. 细胞级 Wilcox 与供者配对 Pseudobulk 高度一致 (Spearman ρ = {r_sp:.3f})", fontsize=11.4, fontweight="bold", loc="left")
    axB.legend(frameon=True, fontsize=8.5, loc="upper left")
    axB.grid(alpha=0.2)

    axC = fig.add_subplot(gs[1, 0])
    go_pb = ora_res[(ora_res["analysis_prefix"] == "PairedPB_C2_vs_Rest") & (ora_res["database"] == "GO_BP")].copy()
    go_up = go_pb[go_pb["direction"] == "up"].sort_values("p.adjust").head(6).copy()
    go_dn = go_pb[go_pb["direction"] == "down"].sort_values("p.adjust").head(6).copy()
    go_show = pd.concat([go_dn.iloc[::-1], go_up.iloc[::-1]]).reset_index(drop=True)
    y_pos = np.arange(len(go_show))
    signed_score = np.where(go_show["direction"] == "up", -np.log10(np.clip(go_show["p.adjust"], 1e-30, 1.0)), np.log10(np.clip(go_show["p.adjust"], 1e-30, 1.0)))
    bar_cols = ["#D95F02" if d == "up" else "#2B6CB0" for d in go_show["direction"]]
    axC.barh(y_pos, signed_score, color=bar_cols, alpha=0.88, height=0.68)
    axC.axvline(0, color="#1A202C", lw=1.0)
    axC.axvline(-np.log10(0.05), color="#718096", ls="--", lw=0.8)
    axC.axvline(np.log10(0.05), color="#718096", ls="--", lw=0.8)
    short_desc = [d[:38] + ("..." if len(str(d)) > 38 else "") for d in go_show["Description"]]
    axC.set_yticks(y_pos)
    axC.set_yticklabels(short_desc, fontsize=8.5)
    axC.set_xlabel("带方向 -log10(BH p.adjust)  [左蓝: C2下调效应激活 | 右橙: C2上调胞质翻译]", fontsize=9.3)
    axC.set_title("C. 对标罗图3.4B/3.6B：GO 生物过程富集 (供者配对 DE ORA, BH校正)", fontsize=11.4, fontweight="bold", loc="left")
    axC.grid(axis="x", alpha=0.22)

    axD = fig.add_subplot(gs[1, 1])
    fg_kegg = fg_state[fg_state["set_type"] == "KEGG_Pathway"].copy()
    fg_up = fg_kegg[fg_kegg["NES"] > 0].sort_values("padj_within_family").head(6)
    fg_dn = fg_kegg[fg_kegg["NES"] < 0].sort_values("padj_within_family").head(6)
    fg_show = pd.concat([fg_dn.iloc[::-1], fg_up.iloc[::-1]]).reset_index(drop=True)
    y_fg = np.arange(len(fg_show))
    cols_fg = ["#D95F02" if v > 0 else "#2B6CB0" for v in fg_show["NES"]]
    axD.barh(y_fg, fg_show["NES"], color=cols_fg, alpha=0.88, height=0.68)
    axD.axvline(0, color="#1A202C", lw=1.0)
    clean_p = [p.replace("KEGG_", "")[:36] + ("..." if len(p.replace("KEGG_", "")) > 36 else "") for p in fg_show["pathway"]]
    axD.set_yticks(y_fg)
    axD.set_yticklabels(clean_p, fontsize=8.4)
    axD.set_xlim(-2.6, 3.6)
    for yi, (_, r) in enumerate(fg_show.iterrows()):
        star = "**" if r["padj_within_family"] < 0.01 else ("*" if r["padj_within_family"] < 0.05 else "")
        if star:
            xpos = r["NES"] + (0.07 if r["NES"] > 0 else -0.07)
            axD.text(xpos, yi, star, va="center", ha="left" if r["NES"] > 0 else "right", fontsize=9.5, fontweight="bold")
    axD.set_xlabel("标准化富集分数 NES (供者配对 logFC 排序 fgsea; * BH<0.05, ** BH<0.01)", fontsize=9.3)
    axD.set_title("D. 离线官方 KEGG 快照 (372通路) GSEA 富集结果", fontsize=11.4, fontweight="bold", loc="left")
    axD.grid(axis="x", alpha=0.22)

    fig.suptitle("对标罗论文图3.4与图3.6：C2 (TCF7hi CD8+ T) 转录特征、非循环标志物与 GO/KEGG 通路架构", fontsize=14, fontweight="bold", y=0.99)
    fig.text(0.5, 0.005, "数据来源: GSE314596 LUO_CD8AB (16,657细胞, 25配对供者) | 软件: Seurat 5.6.0, edgeR 4.8.2, clusterProfiler 4.18.4, org.Hs.eg.db 3.22.0, fgsea 1.36.2", ha="center", fontsize=9, color="#4A5568")
    save_fig(fig, "02_罗论文图3_4与3_6对标_状态差异表达与GO_KEGG通路")

    # ==========================================================================
    # FIGURE 03: LUO FIG 3.7 & 3.10 COUNTERPART — WITHIN-C2 DONOR DISEASE SHIFT
    # ==========================================================================
    fig = plt.figure(figsize=(19.2, 11.8))
    gs = gridspec.GridSpec(2, 2, figure=fig, wspace=0.48, hspace=0.35)

    axA = fig.add_subplot(gs[0, 0])
    d_icm_nicm = c2_de_all[(c2_de_all["model"] == "AgeSexAdjusted_25donors") & (c2_de_all["comparison"] == "ICM_vs_NICM")].copy()
    d_hf_don = c2_de_all[(c2_de_all["model"] == "AgeSexAdjusted_25donors") & (c2_de_all["comparison"] == "HF_vs_Donor")].copy()
    d_icm_nicm["neglog10_p"] = -np.log10(np.clip(d_icm_nicm["PValue"].to_numpy(), 1e-20, 1.0))
    d_hf_don["neglog10_p"] = -np.log10(np.clip(d_hf_don["PValue"].to_numpy(), 1e-20, 1.0))

    axA.scatter(d_icm_nicm["logFC"], d_icm_nicm["neglog10_p"], s=14, c="#2B6CB0", alpha=0.55, label=f"ICM vs NICM (FDR<0.05: {int((d_icm_nicm['FDR']<0.05).sum())}基因)", rasterized=True)
    axA.scatter(d_hf_don["logFC"], d_hf_don["neglog10_p"], s=14, c="#D95F02", alpha=0.55, label=f"HF vs Donor (FDR<0.05: {int((d_hf_don['FDR']<0.05).sum())}基因)", rasterized=True)
    axA.axhline(-np.log10(0.01), color="#718096", ls=":", lw=0.9, label="名义 P = 0.01")
    axA.axvline(0, color="#A0AEC0", ls=":", lw=0.9)
    xlim_3a, ylim_3a = (-3.6, 4.8), (-0.2, 8.2)
    axA.set_xlim(*xlim_3a)
    axA.set_ylim(*ylim_3a)

    top_c2_genes = pd.concat([d_icm_nicm.head(3), d_hf_don.head(5)]).drop_duplicates("gene")
    items_3a = [{
        "x": float(r["logFC"]),
        "y": float(r["neglog10_p"]),
        "label": f"{r['gene']} (FDR={r['FDR']:.2f})",
        "color": "#1A365D" if r["comparison"] == "ICM_vs_NICM" else "#9C4221"
    } for _, r in top_c2_genes.iterrows()]
    place_repelled_labels(axA, items_3a, xlim_3a, ylim_3a, fontsize=7.9)
    axA.set_xlabel("C2 内部供者级 Pseudobulk log2FC (年龄+性别校正 edgeR QLF, n=25)", fontsize=10)
    axA.set_ylabel("-log10(原始 P 值)", fontsize=10)
    axA.set_title("A. 对标罗图3.7A/3.10B：C2 (TCF7hi) 内部供者级疾病转录差异火山图", fontsize=11.4, fontweight="bold", loc="left")
    axA.legend(frameon=True, fontsize=8.2, loc="upper left")
    axA.grid(alpha=0.2)

    axB = fig.add_subplot(gs[0, 1])
    contr_show = [
        ("AgeSexAdj_ICM_vs_NICM", "ICM vs NICM\n(年龄性别校正)"),
        ("AgeSexAdj_ICM_vs_Donor", "ICM vs Donor\n(年龄性别校正)"),
        ("AgeSexAdj_HF_vs_Donor", "HF vs Donor\n(年龄性别校正)"),
        ("Unadj_ICM_vs_NICM", "ICM vs NICM\n(未校正)"),
        ("Unadj_HF_vs_Donor", "HF vs Donor\n(未校正)"),
    ]
    prog_order = [
        "PROG_Luo_Stemness", "PROG_Luo_Cytotoxicity", "PROG_Luo_Exhaustion", "PROG_Luo_Proliferation",
        "PROG_Activation_AP1", "PROG_Residency_Homing", "PROG_IFN_Response", "PROG_HLA_ClassII"
    ]
    prog_labels = ["罗表2.10: 干性/记忆", "罗表2.10: 细胞毒性", "罗表2.10: 耗竭相关", "罗表2.10: 增殖周期", "AP-1早激活(FOS/JUN/CD69)", "组织驻留归巢", "I型干扰素反应 (ISG)", "HLA-II 抗原呈递"]
    nes_mat = np.zeros((len(prog_order), len(contr_show)))
    fdr_mat = np.ones((len(prog_order), len(contr_show)))
    fg_c2_prog = c2_fg_all[c2_fg_all["set_type"] == "Curated_Program"]
    for j, (cid, _) in enumerate(contr_show):
        sub_f = fg_c2_prog[fg_c2_prog["comparison"] == cid].set_index("pathway")
        for i, pk in enumerate(prog_order):
            if pk in sub_f.index:
                nes_mat[i, j] = float(sub_f.loc[pk, "NES"])
                fdr_mat[i, j] = float(sub_f.loc[pk, "padj_within_family"])
    imB = axB.imshow(nes_mat, aspect="auto", cmap="RdBu_r", vmin=-2.4, vmax=2.4)
    axB.set_yticks(range(len(prog_labels)))
    axB.set_yticklabels(prog_labels, fontsize=8.8, fontweight="bold")
    axB.set_xticks(range(len(contr_show)))
    axB.set_xticklabels([lbl for _, lbl in contr_show], fontsize=8.4)
    for i in range(len(prog_order)):
        for j in range(len(contr_show)):
            q = fdr_mat[i, j]
            st = "**" if q < 0.01 else ("*" if q < 0.05 else "")
            axB.text(j, i, f"{nes_mat[i, j]:+.2f}{st}", ha="center", va="center", fontsize=8, fontweight="bold" if st else "normal", color="white" if abs(nes_mat[i, j]) > 1.35 else "#1A202C")
    cbB = plt.colorbar(imB, ax=axB, fraction=0.035, pad=0.02)
    cbB.set_label("fgsea NES (* BH<0.05, ** BH<0.01)", fontsize=8.5)
    axB.set_title("B. 对标罗图3.7C：ICM 较 NICM 在 C2 内显著上调 AP-1 早激活/效应耗竭并下调干性", fontsize=11.0, fontweight="bold", loc="left")

    axC = fig.add_subplot(gs[1, 0])
    c2_ev = c2_don26[c2_don26["c2_cells"] >= 10].copy()
    grp_order = ["Donor", "NICM", "ICM"]
    grp_cols = {"Donor": "#2F855A", "NICM": "#2B6CB0", "ICM": "#C53030"}
    show4 = [
        ("C2_prog_Luo_Stemness", "干性评分\n(RNA)"),
        ("C2_prog_Activation_AP1", "AP-1早激活\n(RNA)"),
        ("C2_prog_IFN_Response", "IFN反应\n(RNA)"),
        ("C2_ADT_CD69.1", "CD69.1蛋白\n(ADT)"),
        ("C2_ADT_HLA-DR", "HLA-DR蛋白\n(ADT)"),
    ]
    x_c = np.arange(len(show4))
    w_c = 0.24
    t_idx = c2_tests.set_index("feature")
    for g_i, grp in enumerate(grp_order):
        meds, q25s, q75s = [], [], []
        for fcol, _ in show4:
            all_v = c2_ev[fcol].to_numpy(dtype=float)
            z_v = (all_v - all_v.mean()) / (all_v.std() + 1e-8)
            sub_z = z_v[c2_ev["HF_group"].to_numpy() == grp]
            meds.append(np.median(sub_z))
            q25s.append(np.quantile(sub_z, 0.25))
            q75s.append(np.quantile(sub_z, 0.75))
        pos = x_c + (g_i - 1) * w_c
        axC.bar(pos, meds, width=w_c * 0.88, color=grp_cols[grp], alpha=0.85, label=f"{grp} (n={int((c2_ev['HF_group']==grp).sum())})")
        low_err = np.clip(np.array(meds) - np.array(q25s), 0, 1.5)
        high_err = np.clip(np.array(q75s) - np.array(meds), 0, 1.5)
        axC.errorbar(pos, meds, yerr=[low_err, high_err], fmt="none", ecolor="#1A202C", elinewidth=1.0, capsize=2.5)
    for fi, (fcol, _) in enumerate(show4):
        kw_p = float(t_idx.loc[fcol, "KW_3group_p"])
        axC.text(fi, 1.92, f"KW P={kw_p:.2f}", ha="center", fontsize=8.0, fontweight="bold", color="#2D3748")
    axC.axhline(0, color="#718096", lw=0.8, ls=":")
    axC.set_ylim(-1.85, 2.22)
    axC.set_xticks(x_c)
    axC.set_xticklabels([lbl for _, lbl in show4], fontsize=9, fontweight="bold")
    axC.set_ylabel("供者级标准化得分 (Z-score, 中位数 ± IQR)", fontsize=10)
    axC.set_title("C. 供者级 (n=25) C2 内部核心 RNA 程序与表面蛋白三组比较", fontsize=11.4, fontweight="bold", loc="left")
    axC.legend(frameon=True, fontsize=8.5, loc="lower right")
    axC.grid(axis="y", alpha=0.22)

    axD = fig.add_subplot(gs[1, 1])
    for grp in grp_order:
        sg = c2_ev[c2_ev["HF_group"] == grp]
        axD.scatter(sg["EF_pct"], sg["C2_prog_Luo_Stemness"], s=58, c=grp_cols[grp], alpha=0.88, edgecolors="white", linewidth=0.8, label=f"{grp} (干性)")
    slope, intercept = np.polyfit(c2_ev["EF_pct"], c2_ev["C2_prog_Luo_Stemness"], 1)
    xs = np.linspace(c2_ev["EF_pct"].min() - 2, c2_ev["EF_pct"].max() + 2, 100)
    axD.plot(xs, slope * xs + intercept, color="#2D3748", ls="--", lw=1.3)
    rho_ef = float(t_idx.loc["C2_prog_Luo_Stemness", "Spearman_EF_rho"])
    p_ef = float(t_idx.loc["C2_prog_Luo_Stemness", "Spearman_EF_p"])
    rho_ap1 = float(t_idx.loc["C2_prog_Activation_AP1", "Spearman_EF_rho"])
    p_ap1 = float(t_idx.loc["C2_prog_Activation_AP1", "Spearman_EF_p"])
    axD.text(0.36, 0.93, f"C2 干性 vs EF%: Spearman ρ = {rho_ef:+.3f} (P = {p_ef:.3f})\nC2 AP-1激活 vs EF%: Spearman ρ = {rho_ap1:+.3f} (P = {p_ap1:.3f})", transform=axD.transAxes, fontsize=8.8, va="top", bbox=dict(boxstyle="round,pad=0.35", facecolor="#F7FAFC", edgecolor="#CBD5E0"))
    axD.set_xlabel("左室射血分数 LVEF (%)", fontsize=10)
    axD.set_ylabel("供者 C2 内部罗表2.10 干性程序均值 (meanLog)", fontsize=10)
    axD.set_title("D. 供者心脏射血分数 (EF%) 与 C2 内部干性/激活程序的连续关联 (n=25)", fontsize=11.4, fontweight="bold", loc="left")
    axD.legend(frameon=True, fontsize=8.5, loc="lower left")
    axD.grid(alpha=0.22)

    fig.suptitle("对标罗论文图3.7与图3.10：主队列 C2 (TCF7hi CD8+ T) 内部供者级疾病条件比较与敏感性核验", fontsize=14, fontweight="bold", y=0.99)
    fig.text(0.5, 0.005, "统计单位: 独立供者样本 (n=25, 每例 C2>=19细胞; Donor=5非年轻健康志愿者, 小样本功效受限如实报告) | 模型: edgeR QLF + 年龄/性别校正 + 21例唯一复合键敏感性", ha="center", fontsize=9, color="#4A5568")
    save_fig(fig, "03_罗论文图3_7与3_10对标_C2内部供者级疾病转录与程序比较")

    # ==========================================================================
    # FIGURE 04: LUO FIG 3.8 COUNTERPART — PAGA + MULTI-ROOT DPT TRAJECTORY
    # ==========================================================================
    fig = plt.figure(figsize=(18.6, 12.0))
    gs = gridspec.GridSpec(2, 2, figure=fig, wspace=0.28, hspace=0.34)

    axA = fig.add_subplot(gs[0, 0])
    for st in broad_order:
        ms = dpt_cells["luo_broad_state"] == st
        axA.scatter(dpt_cells.loc[ms, "LUOUMAP_1"], dpt_cells.loc[ms, "LUOUMAP_2"], s=2.2, c=state_colors[st], alpha=0.28, rasterized=True)
    centroids = {}
    for st in broad_order:
        ms = dpt_cells["luo_broad_state"] == st
        centroids[st] = (float(dpt_cells.loc[ms, "LUOUMAP_1"].median()), float(dpt_cells.loc[ms, "LUOUMAP_2"].median()))
    for _, er in paga5.iterrows():
        w_conn = float(er["connectivity"])
        if w_conn >= 0.05:
            x1, y1 = centroids[er["source"]]
            x2, y2 = centroids[er["target"]]
            axA.plot([x1, x2], [y1, y2], color="#1A202C", lw=1.0 + 7.5 * w_conn, alpha=min(0.92, 0.25 + w_conn))
            mx, my = 0.5 * (x1 + x2), 0.5 * (y1 + y2)
            if w_conn >= 0.12:
                axA.text(mx + 0.35, my + 0.35, f"{w_conn:.2f}", fontsize=8.2, fontweight="bold", ha="center", bbox=dict(boxstyle="round,pad=0.15", facecolor="white", alpha=0.88, edgecolor="none"))
    for st in broad_order:
        cx, cy = centroids[st]
        axA.scatter([cx], [cy], s=260, c=state_colors[st], edgecolors="black", linewidth=1.6, zorder=6)
        axA.text(cx, cy - 0.85, state_short[st], fontsize=8.8, fontweight="bold", ha="center", va="top", zorder=7, bbox=dict(boxstyle="round,pad=0.2", facecolor="white", alpha=0.90, edgecolor=state_colors[st]))
    axA.set_xlabel("LUO_UMAP 1", fontsize=10)
    axA.set_ylabel("LUO_UMAP 2", fontsize=10)
    axA.set_title("A. 对标罗图3.8A：Harmony-30D 空间 PAGA 状态连通图 (k=15, 边宽=连通度)", fontsize=11.4, fontweight="bold", loc="left")

    # Panel B: Rank-percentile normalized DPT across all 16,657 cells so main continuum is full-spectrum visible
    axB = fig.add_subplot(gs[0, 1])
    dpt_rank_pct = stats.rankdata(dpt_cells["dpt_k15_root1"].to_numpy()) / len(dpt_cells) * 100.0
    sc_plot = axB.scatter(dpt_cells["LUOUMAP_1"], dpt_cells["LUOUMAP_2"], c=dpt_rank_pct, s=2.6, cmap="viridis", alpha=0.80, rasterized=True)
    root_markers = [("root1", "*", "Root1: C2干性前10%中心"), ("root2", "D", "Root2: C2全簇几何中心"), ("root3", "^", "Root3: CD45RA高/CD69低极点")]
    for rk, mk, rlbl in root_markers:
        rr = roots_df[roots_df["root_id"] == rk].iloc[0]
        axB.scatter([rr["LUOUMAP_1"]], [rr["LUOUMAP_2"]], marker=mk, s=165, c="#FF0055", edgecolors="white", linewidth=1.2, zorder=8, label=rlbl)
    cb_dpt = plt.colorbar(sc_plot, ax=axB, fraction=0.035, pad=0.02)
    cb_dpt.set_label("拟时序分位排序 DPT Percentile (0% → 100%)", fontsize=9)
    axB.legend(frameon=True, fontsize=8.2, loc="lower left")
    axB.set_xlabel("LUO_UMAP 1", fontsize=10)
    axB.set_ylabel("LUO_UMAP 2", fontsize=10)
    axB.set_title("B. 扩散拟时序分位场 (清晰展现 C2 → GZMK+ → PRF1+GZMB+ 连续梯度)", fontsize=11.3, fontweight="bold", loc="left")

    axC = fig.add_subplot(gs[1, 0])
    combos = [f"dpt_k{k}_root{r}" for k in (15, 30) for r in (1, 2, 3)]
    combo_lbls = ["k15·Root1", "k15·Root2", "k15·Root3", "k30·Root1", "k30·Root2", "k30·Root3"]
    cmat = np.ones((6, 6))
    for _, r in dpt_conc.iterrows():
        cmat[combos.index(r["combo_1"]), combos.index(r["combo_2"])] = float(r["spearman_rho"])
    imC = axC.imshow(cmat, cmap="YlGnBu", vmin=0.90, vmax=1.0)
    axC.set_xticks(range(6))
    axC.set_xticklabels(combo_lbls, fontsize=8.5, rotation=30, ha="right")
    axC.set_yticks(range(6))
    axC.set_yticklabels(combo_lbls, fontsize=8.5)
    for i in range(6):
        for j in range(6):
            axC.text(j, i, f"{cmat[i, j]:.3f}", ha="center", va="center", fontsize=8.2, color="white" if cmat[i, j] > 0.95 else "#1A202C", fontweight="bold")
    plt.colorbar(imC, ax=axC, fraction=0.035, pad=0.02, label="全 16,657 细胞 Spearman ρ")
    py_done = json.loads((REM / "py_compute_done.json").read_text(encoding="utf-8"))
    tg_info = py_done["donor_ordering_TCF7hi_lt_GZMK"]
    axC.set_title(
        f"C. 6种(k×起点)拟时序稳健性 (ρ≥0.962) | 供者排序 TCF7hi<GZMK (26/26, P={tg_info['wilcoxon_p']:.1e})",
        fontsize=10.5, fontweight="bold", loc="left"
    )

    axD = fig.add_subplot(gs[1, 1])
    xb = traj_bins["bin"].to_numpy()
    curves_plot = [
        ("RNA_TCF7", "TCF7 (RNA)", "#D95F02", "-"),
        ("ADT_CD45RA", "CD45RA (ADT蛋白)", "#ED8936", "--"),
        ("RNA_CD69", "CD69 (RNA)", "#B83280", "-"),
        ("ADT_CD69.1", "CD69.1 (ADT蛋白)", "#D53F8C", "--"),
        ("RNA_GZMK", "GZMK (RNA)", "#2B6CB0", "-"),
        ("ADT_CD45RO", "CD45RO (ADT蛋白)", "#3182CE", "--"),
        ("RNA_PRF1", "PRF1 (RNA)", "#C53030", "-"),
        ("ADT_KLRG1.1", "KLRG1 (ADT蛋白)", "#9B2C2C", "--"),
    ]
    for col_c, lbl_c, clr_c, ls_c in curves_plot:
        if col_c in traj_bins.columns:
            v = traj_bins[col_c].to_numpy(dtype=float)
            z = (v - v.mean()) / (v.std() + 1e-8)
            z_smooth = gaussian_filter1d(z, sigma=1.15, mode="nearest")
            axD.plot(xb, z_smooth, color=clr_c, ls=ls_c, lw=2.2, label=lbl_c)
    axD.axhline(0, color="#A0AEC0", ls=":", lw=0.9)
    axD.set_ylim(-2.8, 3.6)
    axD.set_xlabel("主连续轴拟时序分箱 (Bin 1 [TCF7hi端] → Bin 25 [PRF1+GZMB+端], 16,197细胞)", fontsize=9.8)
    axD.set_ylabel("跨 25 分箱平滑标准化趋势 (Z-score)", fontsize=10)
    axD.set_title("D. 对标罗图3.8B：RNA (实线) 与表面蛋白 ADT (虚线) 同步状态连续演变曲线", fontsize=11.2, fontweight="bold", loc="left")
    axD.legend(frameon=True, fontsize=8.0, ncol=2, loc="upper center")
    axD.grid(alpha=0.22)

    fig.suptitle("对标罗论文图3.8：主队列 CD8+ T 状态拓扑连通性 (PAGA) 与 RNA+蛋白双模态拟时序轨迹", fontsize=14, fontweight="bold", y=0.99)
    fig.text(0.5, 0.005, "方法边界声明: Scanpy 1.11.5 diffmap+PAGA+DPT 表征转录相似性连续排序，不等同于体内真实时间或克隆谱系追踪验证 (AGENTS.md)", ha="center", fontsize=9, color="#4A5568")
    save_fig(fig, "04_罗论文图3_8对标_PAGA拓扑与多模态拟时序轨迹")

    # ==========================================================================
    # FIGURE 05: LUO FIG 3.11 & 3.12 COUNTERPART — 5-CORONARY RESCUE & 10-COHORT SYNTHESIS
    # ==========================================================================
    fig = plt.figure(figsize=(18.6, 11.8))
    gs = gridspec.GridSpec(2, 2, figure=fig, wspace=0.28, hspace=0.36)

    axA = fig.add_subplot(gs[0, 0])
    ds_names = cor5["dataset"].tolist()
    x5 = np.arange(len(ds_names))
    old_v = cor5["legacy_KEEP_CD8"].to_numpy()
    new_v = cor5["LUO_CD8AB_cells"].to_numpy()
    res_h34 = cor5["parent_H3H4_rescued"].to_numpy()
    axA.bar(x5 - 0.19, np.log10(old_v + 1), width=0.35, color="#A0AEC0", label="旧入口 CD8-GATE-01 (共16,323)")
    axA.bar(x5 + 0.19, np.log10(new_v + 1), width=0.35, color="#2B6CB0", label="纯净罗入口 LUO_CD8AB (共19,686)")
    for i in range(len(ds_names)):
        axA.text(i - 0.21, np.log10(old_v[i] + 1) + 0.06, f"{old_v[i]:,}", ha="center", va="bottom", fontsize=7.8, color="#4A5568")
        axA.text(i + 0.21, np.log10(new_v[i] + 1) + 0.12, f"{new_v[i]:,}\n(+{res_h34[i]}记忆)", ha="center", va="bottom", fontsize=7.8, fontweight="bold", color="#1A365D")
    axA.set_xticks(x5)
    axA.set_xticklabels(["GSE314596\n(心脏/冠脉26例)", "GSE198750\n(非病变冠脉)", "GSE184073\n(冠脉斑块SAP/ACS)", "GSE131778\n(右冠脉斑块)", "GSE317680\n(冠脉Ctl/AS/CAV)"], fontsize=8.5)
    axA.set_ylim(0, 5.45)
    axA.set_ylabel("log10(细胞数 + 1)", fontsize=10)
    axA.set_title("A. 五个人源冠脉队列统一推广 LUO_PURE_ENTRY：共纯化 19,686 个 CD8+ T", fontsize=11.3, fontweight="bold", loc="left")
    axA.legend(frameon=True, fontsize=8.5, loc="upper right")
    axA.grid(axis="y", alpha=0.22)

    axB = fig.add_subplot(gs[0, 1])
    h34_sub = cor_comp[cor_comp["compartment"] == "H3H4_Memory_CD8"].set_index("dataset").loc[ds_names]
    eff_sub = cor_comp[cor_comp["compartment"] == "Other_Effector_CD8"].set_index("dataset").loc[ds_names]
    w5 = 0.20
    axB.bar(x5 - 1.5 * w5, h34_sub["TCF7_pct"], width=w5, color="#D95F02", label="记忆区(H3/4): TCF7+%")
    axB.bar(x5 - 0.5 * w5, eff_sub["TCF7_pct"], width=w5, color="#FBD38D", label="效应区: TCF7+%")
    axB.bar(x5 + 0.5 * w5, h34_sub["IL7R_pct"], width=w5, color="#2F855A", label="记忆区(H3/4): IL7R+%")
    axB.bar(x5 + 1.5 * w5, eff_sub["GZMB_pct"], width=w5, color="#C53030", label="效应区: GZMB+%")
    axB.set_xticks(x5)
    axB.set_xticklabels(ds_names, fontsize=9, fontweight="bold")
    axB.set_ylabel("单细胞原始整数计数检出率 (%)", fontsize=10)
    axB.set_ylim(0, 115)
    axB.set_title("B. 回应罗图3.12缺口：全部 5 套人冠脉数据均检出 TCF7+/IL7R+ 低毒性记忆组分", fontsize=11.2, fontweight="bold", loc="left")
    axB.legend(frameon=True, fontsize=8.2, ncol=2, loc="upper right")
    axB.grid(axis="y", alpha=0.22)

    axC = fig.add_subplot(gs[1, 0])
    c54_valid = cor54[cor54["LUO_CD8AB"] >= 10].copy()
    ds_palette = {"GSE314596": "#2B6CB0", "GSE198750": "#2F855A", "GSE184073": "#D95F02", "GSE131778": "#C53030", "GSE317680": "#6B46C1"}
    rng = np.random.default_rng(20261118)
    for i, ds in enumerate(ds_names):
        sv = c54_valid[c54_valid["dataset"] == ds]["Luo_TCF7_mem_codetect_pct"].to_numpy()
        if len(sv) > 0:
            jit = rng.uniform(-0.14, 0.14, size=len(sv))
            axC.scatter(np.full_like(sv, i) + jit, sv, s=42, c=ds_palette[ds], alpha=0.85, edgecolors="white", linewidth=0.7)
            axC.hlines(np.median(sv), i - 0.24, i + 0.24, colors="#1A202C", lw=2.2)
    axC.set_xticks(x5)
    axC.set_xticklabels([f"{ds}\n(合格单元={int((c54_valid['dataset']==ds).sum())})" for ds in ds_names], fontsize=8.5)
    axC.set_ylabel("每样本单元 TCF7+记忆共检出且GZMB- 比例 (%)", fontsize=9.8)
    axC.set_title("C. 冠脉各样本单元 (CD8>=10) 罗氏核心记忆表型检出率分布 (黑横线=中位数)", fontsize=11.2, fontweight="bold", loc="left")
    axC.grid(axis="y", alpha=0.22)

    axD = fig.add_subplot(gs[1, 1])
    axD.axis("off")
    axD.set_title("D. 全项目十队列跨血管床与跨物种证据总览 (冠脉6 + 颈动脉3 + 小鼠主动脉1)", fontsize=11.2, fontweight="bold", loc="left", pad=8)
    tbl_rows = [
        ["GSE314596 (冠脉主队列)", "26例心脏(RNA+ADT)", "16,657", "C2=2,440 (14.7%)", "CD69驻留+轨迹+疾病闭环"],
        ["GSE184073 (冠脉斑块)", "SAP/ACS 2混池", "540", "共检出105 (19.4%)", "证实人冠脉斑块存在该群"],
        ["GSE131778 (右冠斑块)", "4患者组(Wirka)", "292", "共检出24 (8.2%)", "救回漏检H3/4记忆CD8"],
        ["GSE198750 (非病变冠脉)", "3患者/5文库", "2,097", "共检出55 (2.6%)", "非病变冠脉基线存在支持"],
        ["GSE317680 (冠脉多组)", "9患者/13文库", "100", "共检出30 (30.0%)", "小样本存在性补充描述"],
        ["GSE196943 (罗图3.12)", "冠脉斑块审定", "8,571", "A+B模式952 (11.1%)", "解释原图被效应群淹没原因"],
        ["GSE155512 (颈动脉)", "3斑块(作者代码)", "187/115", "B1=68 (36.4%)", "小样本呈2宽状态连续分布"],
        ["GSE159677 (配对颈动脉)", "3患者AC+PA(6样)", "6,450", "TCF7+ 626 (9.7%)", "斑块与邻近血管6/6均检出"],
        ["GSE253903 (症状颈动脉)", "12斑块(3对4症状)", "2,698", "C1=708 (26.2%)", "10/11源记忆高;GZMA探索线索"],
        ["GSE210719 (小鼠主动脉)", "预注册C0双零检验", "1,390", "合格组件 = 0", "严格保留方法边界阴性结论"],
    ]
    table = axD.table(
        cellText=tbl_rows,
        colLabels=["队列与血管床", "样本/统计单位", "CD8分母", "TCF7hi/记忆检出", "核心验证结论"],
        loc="center",
        cellLoc="left",
        colWidths=[0.23, 0.18, 0.11, 0.19, 0.29],
    )
    table.auto_set_font_size(False)
    table.set_fontsize(7.7)
    table.scale(1.0, 1.28)
    for (row_i, col_i), cell in table.get_celld().items():
        cell.set_edgecolor("#CBD5E0")
        if row_i == 0:
            cell.set_facecolor("#1A365D")
            cell.get_text().set_color("white")
            cell.get_text().set_fontweight("bold")
        elif row_i <= 6:
            cell.set_facecolor("#EBF8FF" if row_i % 2 == 1 else "#F7FAFC")
        elif row_i <= 9:
            cell.set_facecolor("#FEFCBF" if row_i % 2 == 1 else "#FFFFF0")
        else:
            cell.set_facecolor("#FFF5F5")

    fig.suptitle("对标罗论文图3.11与图3.12：五队列冠脉纯净入口统一救回与十队列跨血管证据合成", fontsize=14, fontweight="bold", y=0.99)
    fig.text(0.5, 0.005, "跨队列治理规则遵循 AGENTS.md: 各队列严格保留真实患者/混池统计单位，不跨研究硬拼健康vs疾病P值；全部基于本地核验原表复算", ha="center", fontsize=9, color="#4A5568")
    save_fig(fig, "05_罗论文图3_11与3_12对标_五队列冠脉统一入口与十队列跨血管总览")

    # ==========================================================================
    # FIGURE 06: PROJECT MASTER EVIDENCE ARCHITECTURE & BOUNDARIES
    # ==========================================================================
    fig, ax = plt.subplots(figsize=(17.8, 10.6))
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.axis("off")

    def draw_box(x, y, w, h, title, lines, bg, border, title_col, wrap_w=None):
        patch = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.8", facecolor=bg, edgecolor=border, linewidth=1.8)
        ax.add_patch(patch)
        ax.text(x + 1.5, y + h - 2.4, title, fontsize=10.8, fontweight="bold", color=title_col, va="top")
        if wrap_w:
            wrapped = ["\n   ".join(textwrap.wrap(ln, width=wrap_w)) for ln in lines]
            body = "\n".join(wrapped)
        else:
            body = "\n".join(lines)
        ax.text(x + 1.5, y + h - 6.3, body, fontsize=8.6, color="#1A202C", va="top", linespacing=1.42)

    draw_box(
        2, 70, 46, 24,
        "1. 入口与分群重构 (对标罗论文表2.9 / 图3.3 / 图3.11 / 图3.18)",
        [
            "• 根因修复: 废除旧 CD8-GATE-01 跨簇硬切与无 CD8 RNA 放行规则",
            "• 客观门槛: T谱系审核 + CD3/TRAC>0 (排726个CD8αα+ NK) + CD8A/B>0 + CD4==0",
            "• 主队列 GSE314596 纯化 16,657 CD8 (救回1,350漏检记忆CD8); 五冠脉合集 19,686 CD8",
            "• 锁定 LUO_V1_C2 (2,440细胞, 14.65%, 26/26样本检出) 为人源冠脉 TCF7hi CD8+ T",
            "• 归纳罗氏 5 宽状态解决 UMAP 过切分，跨分支宽状态 ARI = 0.8572 (已验证)"
        ],
        "#EBF8FF", "#2B6CB0", "#1A365D"
    )

    draw_box(
        52, 70, 46, 24,
        "2. 双模态组织驻留与 Naïve 边界审定 (回应审稿核心质疑)",
        [
            "• 全 279 项 CITE-seq 表面蛋白供者内配对无偏筛选 (n=25 配对供者, 82项 FDR<0.05)",
            "• C2 同时高表达 CD45RA / CD127(IL7R.1) / CCR7.1 / CD62L(SELL.1) / CD27.1 / CD28.1",
            "• 关键突破: 86.2% C2 检出 CD69 RNA，表面 CD69.1 蛋白显著高于终末毒性群 (2.26 vs 1.02)",
            "• 低表达晚期效应/耗竭表面蛋白 CD45RO / CD95(FAS.1) / PD-1 / KLRG1",
            "• 科学定位: 心脏组织驻留/早激活特征的 TCF7hi 初始/早期记忆样 CD8+ T (已验证)"
        ],
        "#FFF5F7", "#B83280", "#702459"
    )

    draw_box(
        2, 40, 46, 26,
        "3. 转录功能通路与拟时序连续轨迹 (对标罗图3.4 / 3.6 / 3.8)",
        [
            "• 双重差异框架: 罗氏细胞级 Wilcox 与 25 供者配对 edgeR QLF 高度一致 (ρ = 0.980)",
            "• 显式剥离定义循环: 鉴定 MAL / ACTN1 / TESPA1 / SESN3 / TXK 等非循环高置信标志物",
            "• GO/离线KEGG/fgsea: C2 显著富集胞质翻译与核糖体生成，低表达颗粒杀伤与趋化通路",
            "• Scanpy PAGA + 6组合(k×Root) DPT (ρ≥0.962): 26/26 供者严格满足 TCF7hi < GZMK+",
            "• RNA 与 CITE-seq 表面蛋白沿拟时序分箱同步连续过渡 (已验证)"
        ],
        "#FEFCBF", "#D69E2E", "#744210"
    )

    draw_box(
        52, 40, 46, 26,
        "4. 供者级疾病比较与十队列跨血管合成 (对标罗图3.7 / 3.10 / 3.12)",
        [
            "• 供者级宏观占比: Donor 11.8% / NICM 14.4% / ICM 10.7% (KW P=0.921，无宏观耗竭丢失)",
            "• C2 内部供者级模型 (n=25): ICM 较 NICM 在程序层面显著上调 AP-1 早激活/效应并下调干性",
            "• 补齐罗图3.12冠脉空白: GSE184073 与 GSE131778 人冠脉斑块及 GSE314596 均证实存在该群",
            "• 阐明 GSE196943 原图未见独立岛系晚期效应主导与未纯化重聚所致，细胞级仍有952候选",
            "• 颈动脉三队列 (GSE155512/159677/253903) 正向支撑，小鼠 GSE210719 保留双零阴性边界"
        ],
        "#F0FFF4", "#2F855A", "#22543D"
    )

    draw_box(
        2, 5, 96, 30,
        "5. 全项目严格证据分级与论文写作/湿实验衔接规范 (AGENTS.md 强制准则)",
        [
            "• 【已验证 (Verified — 可直接作为正式论文核心生信结论写入)】: (1) 纯净罗氏客观入口在 5 套人冠脉数据提取 19,686 个无 CD4/NK 混杂的 CD8+ T；(2) 主队列 C2 (2,440细胞) 跨 26/26 样本稳定存在，兼具 TCF7/LEF1/CCR7/SELL/IL7R 转录程序与 CD69 RNA(86.2%)/CD69.1蛋白组织驻留特征；(3) 供者配对 DE (ρ=0.980)、GO/离线KEGG 及 6 组多根 PAGA-DPT (ρ≥0.962) 一致支持其处于冠脉 CD8 连续分化谱早期端；(4) C2 内部缺血性病因 (ICM) 较非缺血性 (NICM) 呈现 AP-1/效应耗竭程序富集与干性程序下调，且 LVEF% 与干性呈负相关 (ρ=-0.531)；(5) 人冠脉斑块 (GSE184073/GSE131778) 与人颈动脉斑块 (GSE159677/GSE253903) 跨血管床共同检出该早期记忆样状态。",
            "• 【待验证 (Pending Validation — 严禁单凭现有转录组夸大声称)】: (1) 排除纯初始 T 后的特异 Tscm/Tpex 克隆身份、体内自我更新潜能及向效应群的真实谱系转化因果，须依赖配对 TCR 克隆追踪、空间多重免疫荧光共定位 (CD8+TCF1+CD69+) 或过继转移实验验证；(2) Donor 心源对照 (n=5) 样本量有限且非健康志愿者冠脉，跨疾病效应须在更大规模配对斑块队列中进一步验证。"
        ],
        "#EDF2F7", "#4A5568", "#1A202C",
        wrap_w=76
    )

    fig.suptitle("不同血管疾病中干细胞样 TCF7hi CD8+ T 细胞研究：全项目生信证据闭环与科学边界总图", fontsize=14.5, fontweight="bold", y=0.98)
    save_fig(fig, "06_全项目罗论文对标证据闭环与边界总图")

    qa_summary = {
        "status": "DOWNSTREAM_SUITE_VERIFIED_AND_RENDERED",
        "local_frozen_inputs_verified": len(in_man),
        "remote_rds_pre_post_sha_verified": True,
        "numerical_checks": {
            "pb_rest_BH_max_abs_diff": pb_bh_diff,
            "adt_paired_BH_max_abs_diff": ap_bh_diff,
            "dpt_spearman_recheck_exact": True,
            "wilcox_vs_pairedPB_logFC_spearman_rho": float(r_sp),
        },
        "key_scientific_metrics": {
            "C2_cells": 2440,
            "C2_CD69_RNA_pos_pct": float(c2_strata.loc[c2_strata["stratum"] == "C2_all_2440", "pct_RNA_CD69"].iloc[0]),
            "C2_CD69_1_ADT_mean_CLR": float(c2_strata.loc[c2_strata["stratum"] == "C2_all_2440", "mean_CLR_CD69.1"].iloc[0]),
            "C2_CD45RA_ADT_mean_CLR": float(c2_strata.loc[c2_strata["stratum"] == "C2_all_2440", "mean_CLR_CD45RA"].iloc[0]),
            "C2_CD45RO_ADT_mean_CLR": float(c2_strata.loc[c2_strata["stratum"] == "C2_all_2440", "mean_CLR_CD45RO"].iloc[0]),
            "ADT_279_sig_FDR005_C2_vs_AllOther": int(((ap_rest["wilcox_FDR"] < 0.05)).sum()),
            "PairedPB_C2_vs_AllOther_FDR005_absLogFC05": int(((pb_rest["FDR"] < 0.05) & (pb_rest["logFC"].abs() >= 0.5)).sum()),
            "Within_C2_disease_DE_summary": c2_de_sum.to_dict(orient="records"),
            "DPT_min_6combo_spearman_rho": float(py_done["min_offdiagonal_spearman_rho"]),
            "Coronary_5cohort_LUO_CD8AB_total": int(cor5["LUO_CD8AB_cells"].sum()),
        },
        "figures_rendered": [
            "01_C2多模态组织驻留与Naive边界验证.png",
            "02_罗论文图3_4与3_6对标_状态差异表达与GO_KEGG通路.png",
            "03_罗论文图3_7与3_10对标_C2内部供者级疾病转录与程序比较.png",
            "04_罗论文图3_8对标_PAGA拓扑与多模态拟时序轨迹.png",
            "05_罗论文图3_11与3_12对标_五队列冠脉统一入口与十队列跨血管总览.png",
            "06_全项目罗论文对标证据闭环与边界总图.png",
        ]
    }
    (R / "independent_QA_and_metrics.json").write_text(json.dumps(qa_summary, ensure_ascii=False, indent=2), encoding="utf-8")
    print("All QA checks and 6 refined publication figures completed successfully.")

if __name__ == "__main__":
    main()
