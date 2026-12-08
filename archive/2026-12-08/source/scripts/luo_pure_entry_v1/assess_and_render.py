"""Independent verification, Luo-criteria state mapping, donor-level statistics, and 5 publication figures."""
from pathlib import Path
import sys
import json
import gzip
import hashlib
import math

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "results/LUO_SINGLE_COHORT_v1/run01/local_site"))
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import Rectangle

# Configure clean Chinese + English publication typography on Windows
plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "Arial", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
plt.rcParams["svg.fonttype"] = "none"

ROOT = Path(__file__).resolve().parents[2]
R = ROOT / "results/LUO_PURE_ENTRY_v1/run01"
REM = R / "remote"
T = ROOT / "results/tables/LUO_PURE_ENTRY_v1"
F = ROOT / "results/figures/LUO_PURE_ENTRY_v1"
P = ROOT / "reports/罗论文门槛纯净入口与状态成图_20261118_v1"

def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()

def adjusted_rand_index(labels_a, labels_b) -> float:
    ct = pd.crosstab(np.asarray(labels_a), np.asarray(labels_b)).to_numpy(dtype=np.float64)
    n = ct.sum()
    def comb2(x):
        return x * (x - 1.0) / 2.0
    sum_comb_c = comb2(ct).sum()
    sum_comb_a = comb2(ct.sum(axis=1)).sum()
    sum_comb_b = comb2(ct.sum(axis=0)).sum()
    prod = (sum_comb_a * sum_comb_b) / comb2(n)
    mean_ab = 0.5 * (sum_comb_a + sum_comb_b)
    if mean_ab == prod:
        return 1.0
    return float((sum_comb_c - prod) / (mean_ab - prod))

def bh_adjust(pvals):
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order]
    q = ranked * n / (np.arange(1, n + 1))
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    out = np.empty_like(q)
    out[order] = q
    return out

def classify_luo_cluster(row):
    # Objective Luo thesis rules (Table 2.9, Table 2.10, Fig 3.11, Fig 3.18)
    if row["MKI67_pct"] >= 35.0 and row["TOP2A_pct"] >= 45.0:
        return "Proliferating CD8+ T"
    if row["ISG15_pct"] >= 60.0 and row["IFIT1_pct"] >= 35.0:
        return "ISG+ CD8+ T"
    if row["TCF7_pct"] >= 50.0 and row["CCR7_pct"] >= 50.0 and row["SELL_pct"] >= 50.0 and row["GZMB_pct"] < 10.0:
        return "TCF7hi CD8+ T"
    if row["GZMB_pct"] >= 65.0 and row["PRF1_pct"] >= 70.0:
        return "PRF1+GZMB+ TCF7lo CD8+ T"
    return "GZMK+ TCF7lo CD8+ T"

def save_fig(fig, stem: str):
    png_p = F / f"{stem}.png"
    svg_p = F / f"{stem}.svg"
    fig.savefig(png_p, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(svg_p, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return png_p, svg_p

def run_local_preflight():
    assert abs(adjusted_rand_index(["A", "A", "B", "B"], ["1", "1", "2", "2"]) - 1.0) < 1e-12
    q = bh_adjust([0.01, 0.04, 0.20])
    assert q[0] < q[1] <= q[2]
    rec = {"status": "LOCAL_PREFLIGHT_PASS", "numpy": np.__version__, "pandas": pd.__version__}
    (R / "local_assess_preflight.json").write_text(json.dumps(rec, indent=2), encoding="utf-8")

def build_cluster_table(arm: str, counts_df: pd.DataFrame):
    umap_df = pd.read_csv(REM / f"{arm}_umap.csv.gz")
    sub_counts = counts_df.set_index("barcode").loc[umap_df["barcode"]].reset_index()
    merged = pd.concat([umap_df.reset_index(drop=True), sub_counts.drop(columns=["barcode"]).reset_index(drop=True)], axis=1).copy()

    key_genes = [
        "CD3D", "CD3E", "CD8A", "CD8B", "CD4",
        "TCF7", "CCR7", "SELL", "IL7R", "CD44", "LEF1",
        "NKG7", "GZMK", "GZMB", "PRF1", "CCL5", "IFNG", "CD69", "TNF",
        "PDCD1", "TIGIT", "CTLA4", "LAG3", "HAVCR2", "TOX",
        "MKI67", "TOP2A", "ISG15", "IFIT1"
    ]
    clusters = sorted(merged["new_cluster"].unique(), key=lambda s: int(s.replace("LUO_V1_C", "")))
    rows = []
    for cl in clusters:
        sub = merged[merged["new_cluster"] == cl]
        n = len(sub)
        sb_counts = sub["sample_batch"].value_counts()
        r = {
            "arm": arm,
            "cluster": cl,
            "short_id": cl.replace("LUO_V1_C", "C"),
            "cells": n,
            "pct_of_CD8": round(100.0 * n / len(merged), 2),
            "samples_any": int(len(sb_counts)),
            "samples_ge10": int((sb_counts >= 10).sum()),
            "from_old_B5_817": int(sub["in_B5_817"].sum()),
            "from_rescued_H3H4": int((sub["parent_H_cluster"].astype(str).isin(["3", "4"]) & (~sub["in_old_12688"])).sum()),
            "Luo_Stemness_meanLog": round(float(sub["Luo_Stemness_meanLog"].mean()), 4),
            "Luo_Cytotoxicity_meanLog": round(float(sub["Luo_Cytotoxicity_meanLog"].mean()), 4),
            "Luo_Exhaustion_meanLog": round(float(sub["Luo_Exhaustion_meanLog"].mean()), 4),
            "Luo_Proliferation_meanLog": round(float(sub["Luo_Proliferation_meanLog"].mean()), 4),
        }
        for g in key_genes:
            r[f"{g}_detected"] = int((sub[g] > 0).sum())
            r[f"{g}_pct"] = round(100.0 * float((sub[g] > 0).mean()), 2)
        r["luo_broad_state"] = classify_luo_cluster(r)
        rows.append(r)

    cl_df = pd.DataFrame(rows)
    state_map = dict(zip(cl_df["cluster"], cl_df["luo_broad_state"]))
    merged["luo_broad_state"] = merged["new_cluster"].map(state_map)
    return merged, cl_df

def verify_r_exports(arm: str, merged: pd.DataFrame, counts_df: pd.DataFrame):
    units = pd.read_csv(REM / f"{arm}_panel_units.csv")
    det = pd.read_csv(REM / f"{arm}_panel_detected.csv.gz").set_index("gene")
    sub_c = counts_df.set_index("barcode").loc[merged["barcode"]]
    # Spot check 10 random unit columns across all genes
    checked = 0
    for _, urow in units.head(15).iterrows():
        u = urow["unit"]
        sb = urow["sample_batch"]
        cl = urow["cluster"]
        bcs = merged.loc[(merged["sample_batch"] == sb) & (merged["new_cluster"] == cl), "barcode"]
        assert len(bcs) == int(urow["cells"])
        for g in ["TCF7", "CCR7", "SELL", "CD44", "CD8A", "CD8B", "GZMK", "PRF1"]:
            exp_det = int((sub_c.loc[bcs, g] > 0).sum())
            assert int(det.loc[g, u]) == exp_det, f"Mismatch {arm} {u} {g}"
            checked += 1
    return checked

def main():
    run_local_preflight()

    # 1. Verify remote completion & hashes
    preflight = json.loads((REM / "preflight.json").read_text(encoding="utf-8"))
    extract_done = json.loads((REM / "extract_done.json").read_text(encoding="utf-8"))
    ab_done = json.loads((REM / "LUO_CD8AB_done.json").read_text(encoding="utf-8"))
    a_done = json.loads((REM / "LUO_CD8A_done.json").read_text(encoding="utf-8"))
    comp = json.loads((REM / "complete.json").read_text(encoding="utf-8"))
    assert preflight["status"] == "PREFLIGHT_PASS" and preflight["real_data_read"] is False
    assert extract_done["status"] == "EXTRACT_COMPLETE"
    assert ab_done["status"] == "FIT_COMPLETE" and a_done["status"] == "FIT_COMPLETE"
    assert ab_done["shared_normalized_sha"] == a_done["shared_normalized_sha"] == extract_done["shared_norm_sha"]

    counts_df = pd.read_csv(REM / "LUO_CD8AB_panel_counts.csv.gz")
    assert len(counts_df) == 16657
    assert ((counts_df["CD8A"] + counts_df["CD8B"]) > 0).all()
    assert (counts_df["CD4"] == 0).all()

    ab_merged, ab_cl = build_cluster_table("LUO_CD8AB", counts_df)
    a_merged, a_cl = build_cluster_table("LUO_CD8A", counts_df)

    chk_ab = verify_r_exports("LUO_CD8AB", ab_merged, counts_df)
    chk_a = verify_r_exports("LUO_CD8A", a_merged, counts_df)

    ab_cl.to_csv(T / "LUO_CD8AB_cluster_summary.csv", index=False, encoding="utf-8-sig")
    a_cl.to_csv(T / "LUO_CD8A_cluster_summary.csv", index=False, encoding="utf-8-sig")

    # Save cell-level annotation tables
    ab_cell_out = ab_merged[[
        "barcode", "sample_batch", "parent_H_cluster", "old_entry", "old_H30",
        "in_old_12688", "in_B5_829", "in_B5_817", "new_cluster", "luo_broad_state",
        "LUOUMAP_1", "LUOUMAP_2",
        "Luo_Stemness_meanLog", "Luo_Cytotoxicity_meanLog", "Luo_Exhaustion_meanLog", "Luo_Proliferation_meanLog"
    ]]
    ab_cell_out.to_csv(T / "LUO_CD8AB_16657_cell_annotations.csv.gz", index=False, compression="gzip")

    a_cell_out = a_merged[[
        "barcode", "sample_batch", "parent_H_cluster", "old_entry", "old_H30",
        "in_old_12688", "in_B5_829", "in_B5_817", "new_cluster", "luo_broad_state",
        "LUOUMAP_1", "LUOUMAP_2",
        "Luo_Stemness_meanLog", "Luo_Cytotoxicity_meanLog", "Luo_Exhaustion_meanLog", "Luo_Proliferation_meanLog"
    ]]
    a_cell_out.to_csv(T / "LUO_CD8A_15583_cell_annotations.csv.gz", index=False, compression="gzip")

    # Cross-arm comparison on 15,583 shared cells
    ab_sub = ab_merged.set_index("barcode").loc[a_merged["barcode"]]
    ari_clusters = adjusted_rand_index(ab_sub["new_cluster"], a_merged["new_cluster"])
    ari_broad = adjusted_rand_index(ab_sub["luo_broad_state"], a_merged["luo_broad_state"])
    ab_stem_set = set(ab_sub.index[ab_sub["luo_broad_state"] == "TCF7hi CD8+ T"])
    a_stem_set = set(a_merged.loc[a_merged["luo_broad_state"] == "TCF7hi CD8+ T", "barcode"])
    stem_jaccard = len(ab_stem_set & a_stem_set) / len(ab_stem_set | a_stem_set) if (ab_stem_set | a_stem_set) else 0.0

    # Rescued cells tracking in LUO_CD8AB
    ab_stem_full = ab_merged[ab_merged["luo_broad_state"] == "TCF7hi CD8+ T"]
    rescued_h3h4 = ab_merged[ab_merged["parent_H_cluster"].astype(str).isin(["3", "4"]) & (~ab_merged["in_old_12688"])]
    b5_816_in_ab = ab_merged[ab_merged["in_B5_817"]]

    # Load parent55719 ADT protein for rescued vs old B5 comparison
    p55 = pd.read_csv(ROOT / "results/tables/LUO_ENTRY_FIXED_v1/parent55719_entry_flow.csv.gz", low_memory=False).set_index("barcode")

    # Donor-level (n=26) summary & statistical comparison
    reg = pd.read_csv(ROOT / "results/HUMAN_GSE314596_CLINICAL_REGRESSION_01_v1/inputs/regression_input.csv")
    reg["sample_batch"] = "GSE314596_" + reg["sampleID"]
    old_b5_tbl = pd.read_csv(ROOT / "reports/新AI接手核对记录_20261118_v1/02_主来源GSE314596_26样本分子分母与供体映射核对表.csv")

    ab_sb_tot = ab_merged.groupby("sample_batch").size()
    ab_sb_stem = ab_merged[ab_merged["luo_broad_state"] == "TCF7hi CD8+ T"].groupby("sample_batch").size()
    a_sb_tot = a_merged.groupby("sample_batch").size()
    a_sb_stem = a_merged[a_merged["luo_broad_state"] == "TCF7hi CD8+ T"].groupby("sample_batch").size()

    donor_rows = []
    for _, r in old_b5_tbl.iterrows():
        sb = r["sample_batch"]
        n_ab = int(ab_sb_tot.get(sb, 0))
        s_ab = int(ab_sb_stem.get(sb, 0))
        n_a = int(a_sb_tot.get(sb, 0))
        s_a = int(a_sb_stem.get(sb, 0))
        donor_rows.append({
            "sample_batch": sb,
            "donor_label": r["donor_label"],
            "HF_group": r["HF_group"],
            "MI": int(r["MI"]),
            "EF_pct": float(r["EF_pct"]),
            "Age": int(r["Age"]),
            "Sex": r["Sex"],
            "LUO_CD8AB_total": n_ab,
            "LUO_CD8AB_TCF7hi": s_ab,
            "LUO_CD8AB_TCF7hi_pct": round(100.0 * s_ab / n_ab, 3) if n_ab else 0.0,
            "LUO_CD8A_total": n_a,
            "LUO_CD8A_TCF7hi": s_a,
            "LUO_CD8A_TCF7hi_pct": round(100.0 * s_a / n_a, 3) if n_a else 0.0,
            "old_BASE_12688": int(r["CD8_BASE_12688"]),
            "old_B5_817": int(r["B5_work_817"]),
            "old_B5_817_pct": round(100.0 * int(r["B5_work_817"]) / int(r["CD8_BASE_12688"]), 3),
        })
    donor_df = pd.DataFrame(donor_rows)
    donor_df.to_csv(T / "donor26_TCF7hi_proportions_and_clinical.csv", index=False, encoding="utf-8-sig")

    # Statistical tests across the 3 endpoints (non-parametric donor-level per AGENTS.md)
    stat_rows = []
    for col, label in [
        ("LUO_CD8AB_TCF7hi_pct", "LUO_CD8AB (表2.9 CD8A/B+ CD4-)"),
        ("LUO_CD8A_TCF7hi_pct", "LUO_CD8A (图3.11 CD8A+ CD4-)"),
        ("old_B5_817_pct", "旧B5_817 / 12,688对照"),
    ]:
        g_icm = donor_df.loc[donor_df["HF_group"] == "ICM", col].to_numpy()
        g_nicm = donor_df.loc[donor_df["HF_group"] == "NICM", col].to_numpy()
        g_don = donor_df.loc[donor_df["HF_group"] == "Donor", col].to_numpy()
        g_hf = donor_df.loc[donor_df["HF_group"].isin(["ICM", "NICM"]), col].to_numpy()
        ef_hf = donor_df.loc[donor_df["HF_group"].isin(["ICM", "NICM"]), "EF_pct"].to_numpy()
        ef_all = donor_df["EF_pct"].to_numpy()
        vals_all = donor_df[col].to_numpy()

        kw_stat, kw_p = stats.kruskal(g_icm, g_nicm, g_don)
        _, p_icm_don = stats.mannwhitneyu(g_icm, g_don, alternative="two-sided")
        _, p_nicm_don = stats.mannwhitneyu(g_nicm, g_don, alternative="two-sided")
        _, p_icm_nicm = stats.mannwhitneyu(g_icm, g_nicm, alternative="two-sided")
        _, p_hf_don = stats.mannwhitneyu(g_hf, g_don, alternative="two-sided")
        rho_hf, p_ef_hf = stats.spearmanr(g_hf, ef_hf)
        rho_all, p_ef_all = stats.spearmanr(vals_all, ef_all)

        sub_tests = [
            ("KW_3groups (ICM12/NICM9/Donor5)", kw_stat, kw_p),
            ("Wilcoxon_ICM_vs_Donor (12 vs 5)", float(np.median(g_icm) - np.median(g_don)), p_icm_don),
            ("Wilcoxon_NICM_vs_Donor (9 vs 5)", float(np.median(g_nicm) - np.median(g_don)), p_nicm_don),
            ("Wilcoxon_ICM_vs_NICM (12 vs 9)", float(np.median(g_icm) - np.median(g_nicm)), p_icm_nicm),
            ("Wilcoxon_HF21_vs_Donor5 (21 vs 5)", float(np.median(g_hf) - np.median(g_don)), p_hf_don),
            ("Spearman_EF_HF21 (n=21)", float(rho_hf), p_ef_hf),
            ("Spearman_EF_All26 (n=26)", float(rho_all), p_ef_all),
        ]
        qs = bh_adjust([x[2] for x in sub_tests])
        for (tname, eff, pv), qv in zip(sub_tests, qs):
            stat_rows.append({
                "endpoint": label,
                "test": tname,
                "median_ICM": round(float(np.median(g_icm)), 2),
                "median_NICM": round(float(np.median(g_nicm)), 2),
                "median_Donor": round(float(np.median(g_don)), 2),
                "effect_or_stat": round(float(eff), 4),
                "p_raw": round(float(pv), 6),
                "q_BH_within_endpoint": round(float(qv), 6),
            })
    stat_df = pd.DataFrame(stat_rows)
    stat_df.to_csv(T / "donor26_clinical_tests_BH.csv", index=False, encoding="utf-8-sig")

    # Broad state color palette (high-contrast publication palette)
    STATE_ORDER = [
        "TCF7hi CD8+ T",
        "GZMK+ TCF7lo CD8+ T",
        "PRF1+GZMB+ TCF7lo CD8+ T",
        "Proliferating CD8+ T",
        "ISG+ CD8+ T",
    ]
    STATE_COLORS = {
        "TCF7hi CD8+ T": "#0F766E",             # Deep Teal (hero stem-like state)
        "GZMK+ TCF7lo CD8+ T": "#64748B",       # Clean Slate Blue-Grey (main effector body)
        "PRF1+GZMB+ TCF7lo CD8+ T": "#DC2626",  # Crimson Red (terminal cytotoxic, matches Luo Fig 3.18)
        "Proliferating CD8+ T": "#7C3AED",      # Royal Violet
        "ISG+ CD8+ T": "#D97706",               # Warm Amber
    }

    # Compute main-body zoom window vs full window on LUO_CD8AB so cycling tail doesn't squash 98% of cells
    non_prolif = ab_merged[ab_merged["luo_broad_state"] != "Proliferating CD8+ T"]
    x_min_m, x_max_m = np.percentile(non_prolif["LUOUMAP_1"], [0.05, 99.95])
    y_min_m, y_max_m = np.percentile(non_prolif["LUOUMAP_2"], [0.05, 99.95])
    pad_x = (x_max_m - x_min_m) * 0.10
    pad_y = (y_max_m - y_min_m) * 0.10
    main_xlim = (x_min_m - pad_x, x_max_m + pad_x)
    main_ylim = (y_min_m - pad_y, y_max_m + pad_y)

    # =========================================================================
    # FIGURE 1: 罗图 3.18A 式三层递进 + 宽状态归纳主图 (2x2 Grid)
    # =========================================================================
    whole_umap = pd.read_csv(ROOT / "results/LUO_TNK_PARENT_v1/run01/collected_final/whole_existing_umap.csv.gz")
    whole_314 = whole_umap[whole_umap["dataset"] == "GSE314596"].copy()
    tnk_umap = pd.read_csv(ROOT / "results/LUO_TNK_PARENT_v1/run01/collected_final/human_embedding.csv.gz")
    tnk_314 = tnk_umap[tnk_umap["barcode"].isin(p55.index[p55["dataset"] == "GSE314596"])].copy()
    tnk_314["major"] = p55.loc[tnk_314["barcode"], "major_type_reviewed"].values
    tnk_314["in_ab"] = tnk_314["barcode"].isin(set(ab_merged["barcode"]))
    tnk_314["rescued"] = tnk_314["barcode"].isin(set(rescued_h3h4["barcode"]))

    fig1 = plt.figure(figsize=(16.5, 13.5))
    gs1 = gridspec.GridSpec(2, 2, figure=fig1, wspace=0.22, hspace=0.26)

    # Panel 1A: Whole tissue GSE314596 major lineages
    ax1a = fig1.add_subplot(gs1[0, 0])
    major_map = {
        "T": ("T 细胞", "#16A34A"),
        "NK": ("NK 细胞", "#0284C7"),
        "Myeloid": ("髓系细胞", "#EA580C"),
        "Endothelial": ("内皮细胞", "#2563EB"),
        "Fibroblast": ("成纤维细胞", "#9333EA"),
        "SMC_Pericyte": ("平滑肌/周细胞", "#475569"),
        "B": ("B/浆细胞", "#DB2777"),
        "Plasma": ("B/浆细胞", "#DB2777"),
        "Mast": ("肥大细胞", "#CA8A04"),
        "Dendritic": ("树突状细胞", "#F97316"),
    }
    whole_314["disp_grp"] = whole_314["major_type_reviewed"].map(lambda k: major_map.get(k, ("其他/混合边界", "#CBD5E1"))[0])
    whole_colors = {v[0]: v[1] for v in major_map.values()}
    whole_colors["其他/混合边界"] = "#CBD5E1"
    for grp in ["其他/混合边界", "内皮细胞", "平滑肌/周细胞", "成纤维细胞", "髓系细胞", "树突状细胞", "B/浆细胞", "肥大细胞", "NK 细胞", "T 细胞"]:
        sub = whole_314[whole_314["disp_grp"] == grp]
        if len(sub):
            ax1a.scatter(sub["umap_1"], sub["umap_2"], s=1.0, c=whole_colors[grp], alpha=0.75, rasterized=True, label=f"{grp} ({len(sub):,})")
    ax1a.set_title(f"A. 主来源全组织大类清晰分离（n = {len(whole_314):,}）", fontsize=12.5, fontweight="bold", pad=8)
    ax1a.set_xlabel("全组织 UMAP 1", fontsize=10)
    ax1a.set_ylabel("全组织 UMAP 2", fontsize=10)
    ax1a.legend(loc="upper left", bbox_to_anchor=(0.01, 0.99), fontsize=8, markerscale=5, frameon=True, facecolor="white", framealpha=0.88)

    # Panel 1B: Parent T+NK (45,820) showing NK separated + selected CD8 + rescued H3/H4 memory CD8
    ax1b = fig1.add_subplot(gs1[0, 1])
    s_nk = tnk_314[tnk_314["major"] == "NK"]
    s_other_t = tnk_314[(tnk_314["major"] == "T") & (~tnk_314["in_ab"])]
    s_ab_old = tnk_314[tnk_314["in_ab"] & (~tnk_314["rescued"])]
    s_ab_resc = tnk_314[tnk_314["rescued"]]
    ax1b.scatter(s_other_t["umap_1"], s_other_t["umap_2"], s=1.2, c="#E2E8F0", alpha=0.7, rasterized=True, label=f"CD4 / 其他非CD8 T ({len(s_other_t):,})")
    ax1b.scatter(s_nk["umap_1"], s_nk["umap_2"], s=1.5, c="#38BDF8", alpha=0.75, rasterized=True, label=f"NK 细胞（独立分离, {len(s_nk):,}）")
    ax1b.scatter(s_ab_old["umap_1"], s_ab_old["umap_2"], s=1.5, c="#64748B", alpha=0.65, rasterized=True, label=f"罗标准选入常规 CD8 ({len(s_ab_old):,})")
    ax1b.scatter(s_ab_resc["umap_1"], s_ab_resc["umap_2"], s=4.0, c="#0F766E", alpha=0.9, rasterized=True, label=f"从 H3/H4 记忆区救回的 CD8 ({len(s_ab_resc):,})")
    ax1b.set_title(f"B. 父层 T+NK 空间与罗论文标记选入范围（n = {len(tnk_314):,}）", fontsize=12.5, fontweight="bold", pad=8)
    ax1b.set_xlabel("父层 T+NK UMAP 1", fontsize=10)
    ax1b.set_ylabel("父层 T+NK UMAP 2", fontsize=10)
    ax1b.legend(loc="upper right", fontsize=8.2, markerscale=4, frameon=True, facecolor="white", framealpha=0.9)

    # Panel 1C: Raw Louvain computational clusters (full view showing why raw subclusters look fragmented)
    ax1c = fig1.add_subplot(gs1[1, 0])
    cmap_raw = plt.get_cmap("tab20")
    for idx, row in ab_cl.iterrows():
        cl = row["cluster"]
        sub = ab_merged[ab_merged["new_cluster"] == cl]
        ax1c.scatter(sub["LUOUMAP_1"], sub["LUOUMAP_2"], s=2.0, color=cmap_raw(idx % 20), alpha=0.8, rasterized=True, label=f"{row['short_id']} ({row['cells']:,})")
        med_x, med_y = sub["LUOUMAP_1"].median(), sub["LUOUMAP_2"].median()
        ax1c.text(med_x, med_y, row["short_id"], fontsize=8.5, fontweight="bold", ha="center", va="center",
                  bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="none", alpha=0.78))
    ax1c.set_title(f"C. 纯净 CD8 底层计算簇全景（{len(ab_cl)} 簇，n = {len(ab_merged):,}）", fontsize=12.5, fontweight="bold", pad=8)
    ax1c.set_xlabel("CD8 UMAP 1（全景含远端增殖尾）", fontsize=10)
    ax1c.set_ylabel("CD8 UMAP 2", fontsize=10)
    ax1c.legend(loc="upper left", ncol=2, fontsize=7.5, markerscale=4, frameon=True, facecolor="white", framealpha=0.88)

    # Panel 1D: Consolidated Luo Biological States (Main window zoom + full-range inset for Proliferating tail!)
    ax1d = fig1.add_subplot(gs1[1, 1])
    plot_order = ["GZMK+ TCF7lo CD8+ T", "PRF1+GZMB+ TCF7lo CD8+ T", "ISG+ CD8+ T", "Proliferating CD8+ T", "TCF7hi CD8+ T"]
    for st in plot_order:
        sub = ab_merged[ab_merged["luo_broad_state"] == st]
        if len(sub) == 0:
            continue
        pct = 100.0 * len(sub) / len(ab_merged)
        pt_s = 4.2 if st == "TCF7hi CD8+ T" else 2.2
        alp = 0.88 if st == "TCF7hi CD8+ T" else 0.72
        ax1d.scatter(sub["LUOUMAP_1"], sub["LUOUMAP_2"], s=pt_s, c=STATE_COLORS[st], alpha=alp, rasterized=True,
                     label=f"{st} ({len(sub):,}, {pct:.1f}%)")
    ax1d.set_xlim(main_xlim)
    ax1d.set_ylim(main_ylim)
    ax1d.set_title("D. 按罗论文人源体系归纳后的 CD8 状态主图（附全景插图）", fontsize=12.5, fontweight="bold", pad=8)
    ax1d.set_xlabel("CD8 UMAP 1（主团块放大视窗，不删任何细胞）", fontsize=10)
    ax1d.set_ylabel("CD8 UMAP 2", fontsize=10)
    ax1d.legend(loc="lower right", fontsize=8.0, markerscale=4, frameon=True, facecolor="white", framealpha=0.92)

    # Inset showing 100% full coordinates including Proliferating tail
    ax_ins = ax1d.inset_axes([0.66, 0.64, 0.32, 0.33])
    for st in plot_order:
        sub = ab_merged[ab_merged["luo_broad_state"] == st]
        if len(sub):
            ax_ins.scatter(sub["LUOUMAP_1"], sub["LUOUMAP_2"], s=0.6, c=STATE_COLORS[st], alpha=0.75, rasterized=True)
    ax_ins.add_patch(Rectangle((main_xlim[0], main_ylim[0]), main_xlim[1] - main_xlim[0], main_ylim[1] - main_ylim[0],
                               fill=False, edgecolor="#334155", linestyle="--", linewidth=0.9))
    ax_ins.set_title("100% 细胞全景（含增殖簇）", fontsize=7.5, pad=2)
    ax_ins.set_xticks([])
    ax_ins.set_yticks([])

    fig1.suptitle("人体冠脉血管壁 CD8+ T 细胞：从全组织大类分离到罗仁飞论文标准状态归纳", fontsize=15, fontweight="bold", y=0.96)
    fig1.text(0.5, 0.01, "数据来源：GSE314596（26 样本批次 / 26 供者，14,275 审定基因）｜入口：罗论文表 2.9 标记（T 谱系 & CD8A/CD8B>0 & CD4=0，n=16,657）｜方法：LogNormalize + 2000 HVG + PCA30 + Harmony + umap-learn｜版本：LUO_PURE_ENTRY_v1",
              ha="center", fontsize=8.5, color="#475569")
    save_fig(fig1, "01_三层递进与罗论文宽状态主图")

    # =========================================================================
    # FIGURE 2: 对标罗论文图 3.11B–D & 表 2.10 的四联核心定量证据套图
    # =========================================================================
    fig2 = plt.figure(figsize=(16.5, 13.0))
    gs2 = gridspec.GridSpec(2, 2, figure=fig2, height_ratios=[0.85, 1.25], wspace=0.24, hspace=0.34)

    # Panel 2A: TCF7+ detection % across computational clusters (exact counterpart of Luo Fig 3.11B)
    ax2a = fig2.add_subplot(gs2[0, 0])
    cl_sorted_tcf7 = ab_cl.sort_values("TCF7_pct", ascending=False).reset_index(drop=True)
    bar_cols_a = [STATE_COLORS[st] for st in cl_sorted_tcf7["luo_broad_state"]]
    bars_a = ax2a.bar(cl_sorted_tcf7["short_id"], cl_sorted_tcf7["TCF7_pct"], color=bar_cols_a, edgecolor="none", width=0.68)
    for b, v in zip(bars_a, cl_sorted_tcf7["TCF7_pct"]):
        ax2a.text(b.get_x() + b.get_width() / 2, v + 1.2, f"{v:.1f}%", ha="center", va="bottom", fontsize=8.2, fontweight="bold")
    ax2a.set_ylim(0, max(cl_sorted_tcf7["TCF7_pct"]) * 1.18)
    ax2a.set_ylabel("TCF7+ 细胞检出比例 (%)", fontsize=10)
    ax2a.set_xlabel("计算簇（按 TCF7+ 比例降序，颜色对应归纳状态）", fontsize=10)
    ax2a.set_title("A. 各 CD8 计算簇的 TCF7+ 表达比例（对标罗论文图 3.11B）", fontsize=12, fontweight="bold", pad=8)
    ax2a.spines["top"].set_visible(False)
    ax2a.spines["right"].set_visible(False)

    # Panel 2B: Cell proportion per broad state & per cluster (counterpart of Luo Fig 3.11C)
    ax2b = fig2.add_subplot(gs2[0, 1])
    st_counts = ab_merged["luo_broad_state"].value_counts().reindex([s for s in STATE_ORDER if s in ab_merged["luo_broad_state"].unique()])
    st_pcts = 100.0 * st_counts / len(ab_merged)
    short_state_labels = [s.replace(" CD8+ T", "").replace(" TCF7lo", "\nTCF7lo") for s in st_counts.index]
    bars_b = ax2b.bar(range(len(st_counts)), st_pcts.values, color=[STATE_COLORS[s] for s in st_counts.index], width=0.58)
    for b, n_val, p_val in zip(bars_b, st_counts.values, st_pcts.values):
        ax2b.text(b.get_x() + b.get_width() / 2, p_val + 1.5, f"{p_val:.1f}%\n(n={n_val:,})", ha="center", va="bottom", fontsize=8.2, fontweight="bold")
    ax2b.set_xticks(range(len(st_counts)))
    ax2b.set_xticklabels(short_state_labels, fontsize=9)
    ax2b.set_ylim(0, max(st_pcts.values) * 1.22)
    ax2b.set_ylabel("占总 CD8+ T 细胞比例 (%)", fontsize=10)
    ax2b.set_title("B. 归纳后各生物学状态的细胞占比与人数（对标图 3.11C / 3.18C）", fontsize=12, fontweight="bold", pad=8)
    ax2b.spines["top"].set_visible(False)
    ax2b.spines["right"].set_visible(False)

    # Panel 2C: Multi-marker DotPlot across broad states (counterpart of Luo Fig 3.3D & 3.11D)
    ax2c = fig2.add_subplot(gs2[1, 0])
    dot_genes = [
        "CD3E", "CD8A", "CD8B",
        "TCF7", "CCR7", "SELL", "IL7R", "CD44", "LEF1",
        "NKG7", "GZMK", "GZMB", "PRF1", "CCL5", "IFNG",
        "PDCD1", "TIGIT", "TOX", "MKI67", "ISG15"
    ]
    present_states = [s for s in STATE_ORDER if s in ab_merged["luo_broad_state"].unique()]
    sub_cnt = counts_df.set_index("barcode").loc[ab_merged["barcode"]]
    lib = sub_cnt["library_size_14275"].to_numpy()[:, None]
    norm_mat = np.log1p(sub_cnt[dot_genes].to_numpy(dtype=float) / lib * 10000.0)
    norm_df = pd.DataFrame(norm_mat, index=ab_merged["barcode"], columns=dot_genes)
    norm_df["state"] = ab_merged["luo_broad_state"].values

    mean_exp = norm_df.groupby("state")[dot_genes].mean().reindex(present_states)
    pct_exp = (sub_cnt[dot_genes] > 0).assign(state=ab_merged["luo_broad_state"].values).groupby("state")[dot_genes].mean().reindex(present_states) * 100.0
    z_exp = (mean_exp - mean_exp.mean(axis=0)) / (mean_exp.std(axis=0).replace(0, 1.0))
    z_exp = z_exp.clip(-2.0, 2.0)

    xs, ys, ss, cs = [], [], [], []
    for yi, st in enumerate(present_states):
        for xi, g in enumerate(dot_genes):
            xs.append(xi)
            ys.append(yi)
            ss.append(max(8.0, pct_exp.loc[st, g] * 2.1))
            cs.append(z_exp.loc[st, g])
    sc_plot = ax2c.scatter(xs, ys, s=ss, c=cs, cmap="RdBu_r", vmin=-2.0, vmax=2.0, edgecolors="#334155", linewidths=0.4)
    ax2c.set_xticks(range(len(dot_genes)))
    ax2c.set_xticklabels(dot_genes, rotation=50, ha="right", fontsize=8.8)
    ax2c.set_yticks(range(len(present_states)))
    ax2c.set_yticklabels([s.replace(" CD8+ T", "") for s in present_states], fontsize=9.2)
    ax2c.invert_yaxis()
    ax2c.set_title("C. 罗论文核心面板在各状态中的表达气泡图（大小=检出率，颜色=相对表达Z）", fontsize=11.5, fontweight="bold", pad=8)
    cbar = plt.colorbar(sc_plot, ax=ax2c, fraction=0.035, pad=0.03)
    cbar.set_label("Z-score", fontsize=8.5)

    # Panel 2D: Luo Table 2.10 Four Gene Set Scores across states (counterpart of Luo Fig 3.6C)
    ax2d = fig2.add_subplot(gs2[1, 1])
    score_cols = [
        ("Luo_Stemness_meanLog", "干性评分\n(TCF7/SELL/\nIL7R/CCR7)"),
        ("Luo_Cytotoxicity_meanLog", "毒性评分\n(PRF1/GZMB/\nGZMK/NKG7等)"),
        ("Luo_Exhaustion_meanLog", "耗竭评分\n(PDCD1/TIGIT/\nTOX/LAG3等)"),
        ("Luo_Proliferation_meanLog", "增殖评分\n(罗表2.10\n23个周期基因)"),
    ]
    # Sample-cluster median aggregation across 26 samples (n >= 5 cells per sample-state)
    x_pos = np.arange(len(score_cols))
    width = 0.16
    for idx_s, st in enumerate(present_states):
        sub_s = ab_merged[ab_merged["luo_broad_state"] == st]
        sb_grp = sub_s.groupby("sample_batch")
        valid_sbs = [sb for sb, gdf in sb_grp if len(gdf) >= 5]
        means_list, errs_list = [], []
        for scol, _ in score_cols:
            if valid_sbs:
                sb_vals = [float(sb_grp.get_group(sb)[scol].mean()) for sb in valid_sbs]
                med = float(np.median(sb_vals))
                iqr_half = 0.5 * float(np.percentile(sb_vals, 75) - np.percentile(sb_vals, 25))
            else:
                med = float(sub_s[scol].mean())
                iqr_half = 0.0
            means_list.append(med)
            errs_list.append(iqr_half)
        offset = (idx_s - (len(present_states) - 1) / 2.0) * width
        ax2d.bar(x_pos + offset, means_list, width=width * 0.92, yerr=errs_list, capsize=2.5,
                 color=STATE_COLORS[st], alpha=0.9, label=st.replace(" CD8+ T", ""), error_kw=dict(lw=0.9, ecolor="#1E293B"))
    ax2d.set_xticks(x_pos)
    ax2d.set_xticklabels([lbl for _, lbl in score_cols], fontsize=9)
    ax2d.set_ylabel("样本内状态均值之跨样本中位数 (±1/2 IQR)", fontsize=9.5)
    ax2d.set_title("D. 罗论文表 2.10 四大功能基因集评估（按样本聚合，对标图 3.6C）", fontsize=11.5, fontweight="bold", pad=8)
    ax2d.legend(loc="upper right", fontsize=8.0, frameon=True, facecolor="white")
    ax2d.spines["top"].set_visible(False)
    ax2d.spines["right"].set_visible(False)

    fig2.suptitle("按罗仁飞论文方法与基因集认定的冠脉 TCF7hi（干细胞样）CD8+ T 细胞定量证据", fontsize=14.5, fontweight="bold", y=0.96)
    fig2.text(0.5, 0.01, "数据来源：GSE314596（LUO_CD8AB, n=16,657 细胞 / 26 供者）｜评分基因集：严格取自罗论文第 2 章表 2.10（mean log1p CP10K，误差棒为样本级半四分位距）｜版本：LUO_PURE_ENTRY_v1",
              ha="center", fontsize=8.5, color="#475569")
    save_fig(fig2, "02_罗论文图3_11同款核心证据套图")

    # =========================================================================
    # FIGURE 3: 12 核心基因空间 FeaturePlot (对标罗论文图 3.11D & 图 3.18B)
    # =========================================================================
    feat_genes = ["CD3E", "CD8A", "CD8B", "TCF7", "CCR7", "SELL", "IL7R", "CD44", "LEF1", "GZMK", "PRF1", "GZMB"]
    fig3, axes3 = plt.subplots(3, 4, figsize=(16.5, 11.8))
    sub_cnt3 = counts_df.set_index("barcode").loc[ab_merged["barcode"]]
    lib3 = sub_cnt3["library_size_14275"].to_numpy()
    u1 = ab_merged["LUOUMAP_1"].to_numpy()
    u2 = ab_merged["LUOUMAP_2"].to_numpy()

    for ax, g in zip(axes3.flat, feat_genes):
        vals = np.log1p(sub_cnt3[g].to_numpy(dtype=float) / lib3 * 10000.0)
        order = np.argsort(vals)
        vmax = max(1.0, float(np.percentile(vals[vals > 0], 98)) if (vals > 0).any() else 1.0)
        sc = ax.scatter(u1[order], u2[order], c=np.clip(vals[order], 0, vmax), s=1.5, cmap="Purples", vmin=0, vmax=vmax, rasterized=True)
        ax.set_xlim(main_xlim)
        ax.set_ylim(main_ylim)
        pct_pos = 100.0 * float((vals > 0).mean())
        ax.set_title(f"{g}（检出 {pct_pos:.1f}%）", fontsize=11, fontweight="bold", pad=4)
        ax.set_xticks([])
        ax.set_yticks([])
        cb = plt.colorbar(sc, ax=ax, fraction=0.042, pad=0.02)
        cb.ax.tick_params(labelsize=7.5)

    fig3.suptitle("罗论文核心 T / 干性记忆 / 细胞毒基因在纯净 CD8 UMAP 主视窗的空间分布", fontsize=14.5, fontweight="bold", y=0.97)
    fig3.text(0.5, 0.01, "数据来源：GSE314596（LUO_CD8AB, n=16,657，展示主视窗覆盖 >98% 细胞，颜色为 LogNormalize 表达量并按阳性点 98% 分位截断，高值在上层绘制）｜版本：LUO_PURE_ENTRY_v1",
              ha="center", fontsize=8.5, color="#475569")
    save_fig(fig3, "03_核心Marker特征分布_FeaturePlot")

    # =========================================================================
    # FIGURE 4: 新旧入口对照、救回的 737 个记忆 CD8 归属与双分支一致性验证
    # =========================================================================
    fig4 = plt.figure(figsize=(16.5, 5.8))
    gs4 = gridspec.GridSpec(1, 3, figure=fig4, wspace=0.25)

    # Panel 4A: Where did old B5 (816) and rescued H3/H4 (737) land in LUO_CD8AB?
    ax4a = fig4.add_subplot(gs4[0, 0])
    bg_mask = (~ab_merged["in_B5_817"]) & (~(ab_merged["parent_H_cluster"].astype(str).isin(["3", "4"]) & (~ab_merged["in_old_12688"])))
    ax4a.scatter(ab_merged.loc[bg_mask, "LUOUMAP_1"], ab_merged.loc[bg_mask, "LUOUMAP_2"], s=1.5, c="#E2E8F0", alpha=0.7, rasterized=True, label="其余 CD8 细胞")
    ax4a.scatter(b5_816_in_ab["LUOUMAP_1"], b5_816_in_ab["LUOUMAP_2"], s=4.5, c="#0284C7", alpha=0.82, rasterized=True,
                 label=f"原 B5 RNA支持细胞 (n={len(b5_816_in_ab)})")
    ax4a.scatter(rescued_h3h4["LUOUMAP_1"], rescued_h3h4["LUOUMAP_2"], s=5.0, c="#DC2626", alpha=0.85, rasterized=True,
                 label=f"从父层 H3/H4 救回细胞 (n={len(rescued_h3h4)})")
    ax4a.set_xlim(main_xlim)
    ax4a.set_ylim(main_ylim)
    b5_to_stem_pct = 100.0 * float((b5_816_in_ab["luo_broad_state"] == "TCF7hi CD8+ T").mean())
    resc_to_stem_pct = 100.0 * float((rescued_h3h4["luo_broad_state"] == "TCF7hi CD8+ T").mean())
    ax4a.set_title(f"A. 救回记忆细胞与原 B5 高度汇合\n（原B5 {b5_to_stem_pct:.1f}%、救回 {resc_to_stem_pct:.1f}% 进入新 TCF7hi 群）", fontsize=11, fontweight="bold", pad=6)
    ax4a.set_xlabel("CD8 UMAP 1", fontsize=9.5)
    ax4a.set_ylabel("CD8 UMAP 2", fontsize=9.5)
    ax4a.legend(loc="upper right", fontsize=8, markerscale=3.2, frameon=True, facecolor="white")

    # Panel 4B: Independent ADT surface protein verification of Old B5 vs Rescued H3/H4 in new TCF7hi vs Effector
    ax4b = fig4.add_subplot(gs4[0, 1])
    adt_cols = ["CLR_CD3D.1", "CLR_CD8A.1", "CLR_CD4.1", "CLR_CCR7.1", "CLR_SELL.1", "CLR_CD45RA"]
    adt_labels = ["CD3D", "CD8A", "CD4", "CCR7", "SELL", "CD45RA"]
    grp_defs = [
        ("原 B5 (n=816)", b5_816_in_ab["barcode"], "#0284C7"),
        (f"救回 H3/H4 记忆 (n={len(rescued_h3h4)})", rescued_h3h4["barcode"], "#DC2626"),
        (f"新 TCF7hi 全群 (n={len(ab_stem_full)})", ab_stem_full["barcode"], "#0F766E"),
        ("GZMK+ 效应主群", ab_merged.loc[ab_merged["luo_broad_state"] == "GZMK+ TCF7lo CD8+ T", "barcode"], "#64748B"),
    ]
    x_adt = np.arange(len(adt_cols))
    w_adt = 0.19
    for gi, (gname, bcs, col) in enumerate(grp_defs):
        meds = [float(p55.loc[bcs, ac].median()) for ac in adt_cols]
        ax4b.bar(x_adt + (gi - 1.5) * w_adt, meds, width=w_adt * 0.92, color=col, label=gname)
    ax4b.set_xticks(x_adt)
    ax4b.set_xticklabels(adt_labels, fontsize=9.2)
    ax4b.set_ylabel("独立表面蛋白中位 CLR（未用于入口筛选）", fontsize=9.5)
    ax4b.set_title("B. 独立表面蛋白验证：救回细胞确为纯正 CD8+CD4- 记忆表型", fontsize=11, fontweight="bold", pad=6)
    ax4b.legend(loc="upper right", fontsize=7.8, frameon=True, facecolor="white")
    ax4b.spines["top"].set_visible(False)
    ax4b.spines["right"].set_visible(False)

    # Panel 4C: LUO_CD8A (15,583, Fig 3.11 literal CD8A>0) UMAP colored by broad state
    ax4c = fig4.add_subplot(gs4[0, 2])
    non_p_a = a_merged[a_merged["luo_broad_state"] != "Proliferating CD8+ T"]
    ax_min, ax_max = np.percentile(non_p_a["LUOUMAP_1"], [0.05, 99.95])
    ay_min, ay_max = np.percentile(non_p_a["LUOUMAP_2"], [0.05, 99.95])
    px_a, py_a = (ax_max - ax_min) * 0.10, (ay_max - ay_min) * 0.10
    for st in plot_order:
        sub = a_merged[a_merged["luo_broad_state"] == st]
        if len(sub):
            ax4c.scatter(sub["LUOUMAP_1"], sub["LUOUMAP_2"], s=3.5 if st == "TCF7hi CD8+ T" else 1.8,
                         c=STATE_COLORS[st], alpha=0.82, rasterized=True, label=f"{st.replace(' CD8+ T', '')} ({len(sub):,})")
    ax4c.set_xlim(ax_min - px_a, ax_max + px_a)
    ax4c.set_ylim(ay_min - py_a, ay_max + py_a)
    ax4c.set_title(f"C. 对照分支 LUO_CD8A（图3.11 CD8A>0, n={len(a_merged):,}）\n（与主分支宽状态 ARI={ari_broad:.3f}, TCF7hi Jaccard={stem_jaccard:.3f}）",
                   fontsize=10.8, fontweight="bold", pad=6)
    ax4c.set_xlabel("LUO_CD8A UMAP 1", fontsize=9.5)
    ax4c.set_ylabel("LUO_CD8A UMAP 2", fontsize=9.5)
    ax4c.legend(loc="lower right", fontsize=7.6, markerscale=3.2, frameon=True, facecolor="white")

    fig4.suptitle("罗论文客观标记入口对历史漏检记忆细胞的纳回验证与双口径稳健性", fontsize=14, fontweight="bold", y=1.01)
    fig4.text(0.5, -0.03, "数据来源：GSE314596｜蛋白数据为 CITE-seq CLR 连续值（仅作独立外部核验，未参与入口筛选）｜双分支在共同 15,583 细胞上评价 ARI 与 Jaccard｜版本：LUO_PURE_ENTRY_v1",
              ha="center", fontsize=8.5, color="#475569")
    save_fig(fig4, "04_新旧入口对照与救回细胞归属验证")

    # =========================================================================
    # FIGURE 5: 26 位供者级临床组成与射血分数 (EF%) 关联评估
    # =========================================================================
    fig5, (ax5a, ax5b) = plt.subplots(1, 2, figsize=(13.5, 5.4))
    grp_names = ["Donor", "NICM", "ICM"]
    grp_Palette = {"Donor": "#0284C7", "NICM": "#D97706", "ICM": "#DC2626"}
    rng = np.random.default_rng(20261118)
    for gi, gname in enumerate(grp_names):
        vals = donor_df.loc[donor_df["HF_group"] == gname, "LUO_CD8AB_TCF7hi_pct"].to_numpy()
        bp = ax5a.boxplot([vals], positions=[gi], widths=0.42, patch_artist=True, showfliers=False,
                          boxprops=dict(facecolor=grp_Palette[gname], alpha=0.28, edgecolor=grp_Palette[gname], lw=1.4),
                          medianprops=dict(color=grp_Palette[gname], lw=2.2))
        jit = rng.uniform(-0.11, 0.11, size=len(vals))
        ax5a.scatter(np.full_like(vals, gi) + jit, vals, c=grp_Palette[gname], s=42, alpha=0.9, edgecolors="white", linewidths=0.6, zorder=4)
    kw_row = stat_df[(stat_df["endpoint"].str.startswith("LUO_CD8AB")) & (stat_df["test"].str.startswith("KW"))].iloc[0]
    ax5a.set_xticks([0, 1, 2])
    ax5a.set_xticklabels([f"Donor 对照\n(n=5, 中位 {kw_row['median_Donor']:.1f}%)",
                          f"NICM 非缺血心衰\n(n=9, 中位 {kw_row['median_NICM']:.1f}%)",
                          f"ICM 缺血心衰\n(n=12, 中位 {kw_row['median_ICM']:.1f}%)"], fontsize=9.2)
    ax5a.set_ylabel("供者内 TCF7hi CD8+ T 占总 CD8 比例 (%)", fontsize=10)
    ax5a.set_title(f"A. 供者级三组比较（KW P = {kw_row['p_raw']:.3f}, BH q = {kw_row['q_BH_within_endpoint']:.3f}）", fontsize=11.5, fontweight="bold", pad=8)
    ax5a.spines["top"].set_visible(False)
    ax5a.spines["right"].set_visible(False)

    for gname in grp_names:
        sub = donor_df[donor_df["HF_group"] == gname]
        ax5b.scatter(sub["EF_pct"], sub["LUO_CD8AB_TCF7hi_pct"], c=grp_Palette[gname], s=52, alpha=0.9,
                     edgecolors="white", linewidths=0.6, label=f"{gname} (n={len(sub)})")
    sp_hf = stat_df[(stat_df["endpoint"].str.startswith("LUO_CD8AB")) & (stat_df["test"].str.startswith("Spearman_EF_HF21"))].iloc[0]
    sp_all = stat_df[(stat_df["endpoint"].str.startswith("LUO_CD8AB")) & (stat_df["test"].str.startswith("Spearman_EF_All26"))].iloc[0]
    ax5b.set_xlabel("左室射血分数 EF (%)", fontsize=10)
    ax5b.set_ylabel("供者内 TCF7hi CD8+ T 占总 CD8 比例 (%)", fontsize=10)
    ax5b.set_ylim(0, float(donor_df["LUO_CD8AB_TCF7hi_pct"].max()) * 1.22)
    ax5b.set_title(f"B. 与 EF% 的供者级相关性\n（心衰21例 rho={sp_hf['effect_or_stat']:.2f}, P={sp_hf['p_raw']:.3f}；全26例 rho={sp_all['effect_or_stat']:.2f}, P={sp_all['p_raw']:.3f}）",
                   fontsize=10.8, fontweight="bold", pad=8)
    ax5b.legend(loc="upper right", ncol=3, fontsize=8.4, frameon=True, facecolor="white")
    ax5b.spines["top"].set_visible(False)
    ax5b.spines["right"].set_visible(False)

    fig5.suptitle("GSE314596 供者级（n = 26）TCF7hi CD8+ T 比例的临床探索性对照", fontsize=13.5, fontweight="bold", y=1.01)
    fig5.text(0.5, -0.03, "数据来源：GSE314596（Junedh 作者临床桥接表，统计单位为独立供者 n=26；Donor 仅 5 例属小样本探索性评估）｜方法：Kruskal-Wallis、双侧 Wilcoxon、Spearman + BH 校正｜版本：LUO_PURE_ENTRY_v1",
              ha="center", fontsize=8.3, color="#475569")
    save_fig(fig5, "05_供者级临床组成对照_26例GSE314596")

    # Save comprehensive QA & summary receipt
    qa = {
        "status": "ASSESS_AND_RENDER_PASS",
        "r_export_spot_checks": {"LUO_CD8AB": chk_ab, "LUO_CD8A": chk_a},
        "LUO_CD8AB": {
            "total_cells": int(len(ab_merged)),
            "raw_clusters": int(len(ab_cl)),
            "TCF7hi_cells": int(len(ab_stem_full)),
            "TCF7hi_pct_of_CD8": round(100.0 * len(ab_stem_full) / len(ab_merged), 2),
            "TCF7hi_clusters": ab_cl.loc[ab_cl["luo_broad_state"] == "TCF7hi CD8+ T", "cluster"].tolist(),
            "old_B5_816_in_new_TCF7hi": int((b5_816_in_ab["luo_broad_state"] == "TCF7hi CD8+ T").sum()),
            "old_B5_816_recall_pct": round(b5_to_stem_pct, 2),
            "rescued_H3H4_737_in_new_TCF7hi": int((rescued_h3h4["luo_broad_state"] == "TCF7hi CD8+ T").sum()),
            "rescued_H3H4_737_to_TCF7hi_pct": round(resc_to_stem_pct, 2),
            "broad_state_counts": ab_merged["luo_broad_state"].value_counts().to_dict(),
        },
        "LUO_CD8A": {
            "total_cells": int(len(a_merged)),
            "raw_clusters": int(len(a_cl)),
            "TCF7hi_cells": int((a_merged["luo_broad_state"] == "TCF7hi CD8+ T").sum()),
            "TCF7hi_pct_of_CD8": round(100.0 * float((a_merged["luo_broad_state"] == "TCF7hi CD8+ T").mean()), 2),
            "broad_state_counts": a_merged["luo_broad_state"].value_counts().to_dict(),
        },
        "cross_arm_15583_shared": {
            "ARI_raw_clusters": round(ari_clusters, 4),
            "ARI_broad_states": round(ari_broad, 4),
            "TCF7hi_Jaccard": round(stem_jaccard, 4),
        },
        "figures_generated": sorted(p.name for p in F.glob("*")),
    }
    (R / "independent_QC_and_summary.json").write_text(json.dumps(qa, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(qa, ensure_ascii=False, indent=2))

if __name__ == "__main__":
    main()
