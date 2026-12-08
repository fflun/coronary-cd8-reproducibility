# -*- coding: utf-8 -*-
"""冠脉大类与全量 T 细胞状态重绘（2026-11-27 v2）：
1. 保留所有历史 v1 文件零改动；
2. 解决原图 1B 与高亮图的不均等抽样放大问题：从冻结本地全量表重建 40,655 / 41,110 (98.9%) T 细胞坐标（与 N1_v2 抽样交集 10,671/10,673 = 99.981% 一致），全量绘制不抽样；
3. 统一图例名称：图 A “胶质及未定谱系增殖¹”，图 B “T 细胞（亚型未定）”；
4. 输出 3 张 300-DPI 高清 PNG、1 份三页合并 PDF 及核验表/JSON。
"""

from pathlib import Path
import hashlib
import json
import platform

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.font_manager import fontManager
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

ROOT = Path(r"C:\Users\CYZ20\Documents\单细胞测序")
VERSION = "冠脉大类与T细胞状态_20261127_v2"
FIG = ROOT / "results/figures" / VERSION
TAB = ROOT / "results/tables" / VERSION
N1 = ROOT / "results/tables/LUO_CLOSURE_ERRATA_v2"
CF = ROOT / "results/LUO_TNK_PARENT_v1/run01/collected_final"

FILES = {
    "whole_coordinates": N1 / "N1_whole_coronary_umap_plot_coords_v2.csv.gz",
    "fine_totals": N1 / "N1_whole_coronary_150339_celltype_summary_v2.csv",
    "sample_totals": N1 / "N1_coronary_26sample_ecosystem_proportions_v2.csv",
    "t_coordinates": CF / "old_T_umap.csv.gz",
    "adt_cells": CF / "ADT_cells.csv.gz",
    "rna_panel": CF / "context_raw_panel.csv.gz",
    "parent_qc": CF / "parent_QC_fields.csv.gz",
    "cd8": ROOT / "results/LUO_CLOSURE_ERRATA_v2/run01/m1_pure_15973_cells.csv.gz",
}

SEED = 20261127
PREFIX = "atlas_GSE314596_"

T_MAP = {
    "常规 CD4 T": ["CD4_Tconv"],
    "调节性 T（Treg）": ["CD4_Treg"],
    "CD8 · C2 早期记忆样": ["CD8_C2a_Naive", "CD8_C2b_TrStem"],
    "CD8 · GZMK+ 过渡态": ["CD8_GZMK_Trans"],
    "CD8 · 细胞毒性": ["CD8_PRF1_GZMB_Cyto"],
    "CD8 · 增殖": ["CD8_Prolif"],
    "CD8 · 干扰素应答": ["CD8_ISG"],
    "T 细胞（亚型未定）": ["T_Other_Unassigned"],
}

MAJOR_MAP = {
    "T 细胞": [f for group in T_MAP.values() for f in group],
    "NK 样细胞": ["NK_Innate"],
    "B 及浆细胞": ["BCells", "PlasmaCells"],
    "髓系（含肥大细胞）": [
        "cDC1_XCR1_CLEC9A", "cDC2_CD1C", "pDC",
        "Macro_Foamy_TREM2", "Macro_Inflam_IL1B", "Macro_Resident_LYVE1", "Mono_CD14_CD16", "Mast"
    ],
    "内皮（含淋巴内皮）": ["Endothelium", "Lymphatic"],
    "平滑肌及周细胞": ["ModSMC", "SMCPericyte"],
    "成纤维细胞": ["Fibroblast1", "Fibroblast2"],
    "胶质及未定谱系增殖¹": ["Glia", "Proliferating"],
}

CD8_MAP = {
    "C2a · C2 内其余细胞": ["C2a: Naive-like CD8+ T"],
    "C2b · CD69 / CD95 双阳": ["C2b: Resident Stem-like CD8+ T"],
    "GZMK+ 过渡态": ["GZMK+ TCF7lo CD8+ T"],
    "细胞毒性": ["PRF1+GZMB+ TCF7lo CD8+ T"],
    "增殖": ["Proliferating CD8+ T"],
    "干扰素应答": ["ISG+ CD8+ T"],
}

MAJOR_COL = ["#146981", "#9776B1", "#D28831", "#49775E", "#539DAB", "#B45E70", "#907656", "#A3AAB1"]
T_COL = ["#4B83A0", "#A178BA", "#A83552", "#C99F55", "#5168A2", "#D47142", "#3F9681", "#B2B7BF"]
CD8_COL = ["#D88C9C", "#9F244A", "#C99F55", "#5168A2", "#D47142", "#3F9681"]
INK, MUTED, RULE = "#202D3A", "#495D6B", "#D4DDE0"
FAMILY = "Microsoft YaHei"


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def reverse(groups):
    flat = [fine for fine_list in groups.values() for fine in fine_list]
    assert len(set(flat)) == len(flat)
    return {fine: name for name, fine_list in groups.items() for fine in fine_list}


def load_data():
    whole = pd.read_csv(FILES["whole_coordinates"])
    full = pd.read_csv(FILES["fine_totals"]).set_index("fine_compartment").cells
    per = pd.read_csv(FILES["sample_totals"]).set_index("sampleID_short")
    cd = pd.read_csv(FILES["cd8"], usecols=["barcode", "sample_batch", "LUOUMAP_1", "LUOUMAP_2", "refined_6state"])

    assert len(whole) == 41285 and int(full.sum()) == 150339 and len(per) == 26
    assert len(cd) == 15973 and cd.barcode.is_unique
    whole["major_display"] = whole.fine_compartment.map(reverse(MAJOR_MAP))
    cd["state"] = cd.refined_6state.map(reverse(CD8_MAP))

    # Reconstruct full 40,655 T-cell map matching r_niche_errata_v2.R lines 610-635 exactly
    adt = pd.read_csv(FILES["adt_cells"], usecols=[
        "barcode", "sample_batch", "author_cell_type", "CLR_CD4.1", "CLR_NCAM1.1", "CLR_FCGR3A.1"
    ])
    rna = pd.read_csv(FILES["rna_panel"], usecols=["barcode", "FOXP3", "KLRF1", "TYROBP", "CD4"])
    ot = pd.read_csv(FILES["t_coordinates"])
    qc = pd.read_csv(FILES["parent_qc"], usecols=["barcode", "nCount_RNA"])

    df = adt.merge(rna, on="barcode", validate="one_to_one").merge(ot, on="barcode", validate="one_to_one").merge(qc, on="barcode", validate="one_to_one")
    m1_map = dict(zip(cd["barcode"], cd["refined_6state"]))
    st_short = {
        "C2a: Naive-like CD8+ T": "CD8_C2a_Naive",
        "C2b: Resident Stem-like CD8+ T": "CD8_C2b_TrStem",
        "GZMK+ TCF7lo CD8+ T": "CD8_GZMK_Trans",
        "PRF1+GZMB+ TCF7lo CD8+ T": "CD8_PRF1_GZMB_Cyto",
        "Proliferating CD8+ T": "CD8_Prolif",
        "ISG+ CD8+ T": "CD8_ISG",
    }

    is_m1 = df["barcode"].isin(m1_map)
    sub = df[is_m1 | (df["author_cell_type"] == "TCells")].copy().reset_index(drop=True)
    is_m1_s = sub["barcode"].isin(m1_map)
    fg = np.full(len(sub), "", dtype=object)
    fg[is_m1_s] = sub.loc[is_m1_s, "barcode"].map(m1_map).map(st_short).to_numpy()

    rem = ~is_m1_s
    cd4_adt = sub.loc[rem, "CLR_CD4.1"].fillna(0).to_numpy()
    cd56_adt = sub.loc[rem, "CLR_NCAM1.1"].fillna(0).to_numpy()
    cd16_adt = sub.loc[rem, "CLR_FCGR3A.1"].fillna(0).to_numpy()
    foxp3_r = sub.loc[rem, "FOXP3"].to_numpy()
    klrf1_r = sub.loc[rem, "KLRF1"].to_numpy()
    tyrobp_l = np.log1p(10000.0 * sub.loc[rem, "TYROBP"].to_numpy() / np.maximum(sub.loc[rem, "nCount_RNA"].to_numpy(), 1.0))
    cd4_r = sub.loc[rem, "CD4"].to_numpy()

    is_nk = ((klrf1_r > 0) | (tyrobp_l > 1.0) | (cd56_adt > 1.2) | (cd16_adt > 1.5)) & (cd4_adt < 1.2)
    is_treg = (~is_nk) & (foxp3_r > 0)
    is_cd4 = (~is_nk) & (~is_treg) & ((cd4_adt >= 1.0) | (cd4_r > 0))
    rem_idx = np.where(rem)[0]
    fg[rem_idx[is_nk]] = "NK_Innate"
    fg[rem_idx[is_treg]] = "CD4_Treg"
    fg[rem_idx[is_cd4]] = "CD4_Tconv"
    fg[rem_idx[~is_nk & ~is_treg & ~is_cd4]] = "T_Other_Unassigned"
    sub["fine_compartment"] = fg

    # Parity check against frozen sampled whole coords
    w_chk = whole[["cell", "fine_compartment"]].copy()
    w_chk["barcode"] = PREFIX + w_chk["cell"]
    ov = sub.merge(w_chk[["barcode", "fine_compartment"]], on="barcode", suffixes=("_local", "_frozen"))
    parity_matches = int((ov["fine_compartment_local"] == ov["fine_compartment_frozen"]).sum())
    parity_total = len(ov)
    assert parity_matches / parity_total > 0.999, f"Unexpected parity drop: {parity_matches}/{parity_total}"

    t_full = sub[sub["fine_compartment"] != "NK_Innate"].copy().reset_index(drop=True)
    t_full["t_display"] = t_full["fine_compartment"].map(reverse(T_MAP))
    assert t_full["t_display"].notna().all()
    assert len(t_full) == 40655
    assert int((t_full["t_display"] == "CD8 · C2 早期记忆样").sum()) == 2153
    assert t_full["sample_batch"].nunique() == 26
    return whole, full, t_full, cd, (parity_matches, parity_total)


def txt(fig, x, y, value, size=12, color=INK, bold=False, align="left"):
    fig.text(x, y, value, ha=align, va="center", fontsize=size, color=color,
             fontweight="bold" if bold else "normal")


def hline(fig, x1, x2, y):
    fig.add_artist(Line2D([x1, x2], [y, y], color=RULE, lw=0.85, transform=fig.transFigure))


def scatter_base(fig, rect, data, xy, group, colors, size, alpha=0.82):
    ax = fig.add_axes(rect)
    order = np.random.default_rng(SEED).permutation(len(data))
    plot = data.iloc[order]
    ax.scatter(plot[xy[0]], plot[xy[1]], s=size, c=plot[group].map(colors),
               linewidths=0, alpha=alpha, rasterized=True)
    ax.set_aspect("equal", adjustable="box")
    ax.margins(0.045)
    ax.set_xlabel("UMAP 1", fontsize=9, color=MUTED, labelpad=1)
    ax.set_ylabel("UMAP 2", fontsize=9, color=MUTED, labelpad=1)
    ax.tick_params(labelsize=8, colors=MUTED, length=2, width=0.55, pad=2)
    ax.locator_params(axis="both", nbins=5, integer=True)
    for side in ["top", "right"]:
        ax.spines[side].set_visible(False)
    for side in ["left", "bottom"]:
        ax.spines[side].set_color(RULE)
    return ax


def draw_legend_2col(fig, start, width, labels, palette, totals):
    for i, label in enumerate(labels):
        column, row = divmod(i, 4)
        x, y = start + column * width / 2, 0.293 - row * 0.040
        fig.add_artist(Line2D([x], [y], marker="o", lw=0, markersize=7.5,
                              color=palette[i], transform=fig.transFigure))
        txt(fig, x + 0.010, y, label, 10.4)
        txt(fig, x + width / 2 - 0.012, y, f"{int(totals[label]):,}", 10.0, MUTED, align="right")


def make_page1_overview(whole, full, t_full):
    fig = plt.figure(figsize=(15.2, 8.6), facecolor="white")
    txt(fig, 0.048, 0.944, "人冠状动脉细胞图谱（全量 T 细胞修正版）", 25, bold=True)
    txt(fig, 0.952, 0.944, "GSE314596   /   26 份冠脉样本", 13, MUTED, align="right")
    hline(fig, 0.048, 0.952, 0.899)

    for x, letter, title, sub in [
        (0.048, "A", "全组织 · 八个大类", "150,339 个细胞  ·  分层绘制 41,285 个点"),
        (0.524, "B", "T 细胞的主要状态（全量绘制）", "41,110 个 T 细胞  ·  40,655 个（98.9%）全量绘入，无下采样"),
    ]:
        txt(fig, x, 0.854, letter, 17, "#196B78", bold=True)
        txt(fig, x + 0.024, 0.854, title, 17.5, bold=True)
        txt(fig, x + 0.024, 0.811, sub, 11.2, MUTED)

    scatter_base(fig, [0.066, 0.373, 0.396, 0.406], whole, ("wnnUMAP_1", "wnnUMAP_2"), "major_display",
                 dict(zip(MAJOR_MAP, MAJOR_COL)), size=2.3, alpha=0.86)
    # Full 40,655 T cells with smaller crisp dot size so all 40.6k cells stay readable at true proportion!
    scatter_base(fig, [0.540, 0.373, 0.392, 0.406], t_full, ("umap_1", "umap_2"), "t_display",
                 dict(zip(T_MAP, T_COL)), size=1.15, alpha=0.72)

    totals_a = full.groupby(full.index.map(reverse(MAJOR_MAP))).sum()
    t_labels = reverse(T_MAP)
    totals_b = full[full.index.isin(t_labels)].groupby(full[full.index.isin(t_labels)].index.map(t_labels)).sum()
    draw_legend_2col(fig, 0.052, 0.432, list(MAJOR_MAP.keys()), MAJOR_COL, totals_a)
    draw_legend_2col(fig, 0.528, 0.428, list(T_MAP.keys()), T_COL, totals_b)

    hline(fig, 0.048, 0.952, 0.136)
    txt(fig, 0.048, 0.105, "图例为完整队列细胞数。A 为全组织 RNA＋蛋白 WNN UMAP（分层抽样 41,285 点，点密度与真实占比略有差异）。", 10.2, MUTED)
    txt(fig, 0.048, 0.071, "B 为 T 细胞独立 Harmony UMAP（40,655 / 41,110 = 98.9% 全量不抽样绘制，C2 真实占比 5.3% 还原）；C2 合并 C2a 与 C2b。", 10.2, MUTED)
    txt(fig, 0.048, 0.037, "¹ 胶质细胞 884 个、谱系未定的增殖细胞 292 个。B 中亚型未定（2,555 个）为规则未能进一步归类的 T 细胞。", 10.2, MUTED)
    txt(fig, 0.952, 0.037, "冻结结果全量重绘  ·  2026-11-27", 9.5, MUTED, align="right")
    return fig


def make_page2_highlight(t_full):
    fig = plt.figure(figsize=(12.0, 7.6), facecolor="white")
    txt(fig, 0.055, 0.925, "全量 T 细胞地图中 C2 早期记忆样 CD8 的真实分布", 22, bold=True)
    txt(fig, 0.055, 0.862, "GSE314596  ·  26 份样本  ·  40,655 个 T 细胞全量绘入（与图 B 相同坐标，无下采样放大）", 11.8, MUTED)
    hline(fig, 0.055, 0.945, 0.816)

    ax = fig.add_axes([0.16, 0.21, 0.68, 0.56])
    is_c2 = (t_full["t_display"] == "CD8 · C2 早期记忆样").to_numpy()
    bg = t_full[~is_c2]
    fg = t_full[is_c2]
    ax.scatter(bg["umap_1"], bg["umap_2"], s=1.2, c="#CBD5E1", alpha=0.55, linewidths=0, zorder=1, rasterized=True)
    ax.scatter(fg["umap_1"], fg["umap_2"], s=2.6, c="#A83552", alpha=0.82, linewidths=0, zorder=2, rasterized=True)
    ax.set_aspect("equal", adjustable="box")
    ax.margins(0.045)
    ax.set_xlabel("UMAP 1", fontsize=10, color=MUTED, labelpad=2)
    ax.set_ylabel("UMAP 2", fontsize=10, color=MUTED, labelpad=2)
    ax.tick_params(labelsize=8.5, colors=MUTED, length=2, width=0.55, pad=2)
    ax.locator_params(axis="both", nbins=5, integer=True)
    for side in ["top", "right"]:
        ax.spines[side].set_visible(False)
    for side in ["left", "bottom"]:
        ax.spines[side].set_color(RULE)

    # Bottom clean legend
    n_c2 = int(is_c2.sum())
    n_rest = int((~is_c2).sum())
    fig.add_artist(Line2D([0.21], [0.118], marker="o", lw=0, markersize=8.5, color="#A83552", transform=fig.transFigure))
    txt(fig, 0.228, 0.118, f"C2 早期记忆样  ·  {n_c2:,} 个点（占绘入 T 细胞 {100*n_c2/len(t_full):.1f}%）", 11.5, bold=True)
    fig.add_artist(Line2D([0.59], [0.118], marker="o", lw=0, markersize=8.5, color="#CBD5E1", transform=fig.transFigure))
    txt(fig, 0.608, 0.118, f"其余 T 细胞  ·  {n_rest:,} 个点", 11.5, MUTED)

    hline(fig, 0.055, 0.945, 0.080)
    txt(fig, 0.055, 0.044, "注：全量绘入 40,655 / 41,110（98.9%）个 T 细胞，消除了前版下采样导致的视觉占比放大；C2 在右上方较集中，中央与静息 CD4 等交错。", 10.0, MUTED)
    return fig


def make_page3_cd8(cd):
    fig = plt.figure(figsize=(12.0, 7.2), facecolor="white")
    txt(fig, 0.052, 0.926, "冠脉 CD8 T 细胞的六种状态（全量绘制）", 23.5, bold=True)
    txt(fig, 0.052, 0.860, "GSE314596  ·  26 份样本  ·  蛋白质控后 15,973 个纯 CD8 T 细胞 100% 绘入", 12, MUTED)
    hline(fig, 0.052, 0.948, 0.809)
    scatter_base(fig, [0.063, 0.20, 0.48, 0.54], cd, ("LUOUMAP_1", "LUOUMAP_2"), "state",
                 dict(zip(CD8_MAP, CD8_COL)), size=4.0, alpha=0.86)
    n = cd.state.value_counts()
    txt(fig, 0.60, 0.736, "CD8 状态", 13, bold=True)
    txt(fig, 0.939, 0.736, "细胞数", 10.8, MUTED, align="right")
    for i, (label, col) in enumerate(zip(CD8_MAP, CD8_COL)):
        y = 0.665 - i * 0.069
        fig.add_artist(Line2D([0.605], [y], marker="o", color=col, markersize=8, lw=0, transform=fig.transFigure))
        txt(fig, 0.623, y, label, 12)
        txt(fig, 0.939, y, f"{n[label]:,}", 12, MUTED, align="right")
    hline(fig, 0.052, 0.948, 0.152)
    txt(fig, 0.052, 0.103, "C2 为参照罗论文人颈动脉簇级 marker 识别的早期记忆样群。C2b 由本项目在 C2 内按 CD69、CD95 蛋白划分。", 10.7, MUTED)
    txt(fig, 0.052, 0.057, "点的位置来自 CD8 专属 RNA UMAP；C2a 与 C2b 由表面蛋白区分，故在 RNA 坐标的同一区域交错。", 10.7, MUTED)
    txt(fig, 0.948, 0.057, "冻结结果重绘  ·  2026-11-27", 9.2, MUTED, align="right")
    return fig


def main():
    for f in ["msyh.ttc", "msyhbd.ttc"]:
        fontManager.addfont(str(Path("C:/Windows/Fonts") / f))
    mpl.rcParams.update({"font.family": FAMILY, "pdf.fonttype": 42, "axes.unicode_minus": False})

    whole, full, t_full, cd, (p_ok, p_tot) = load_data()
    FIG.mkdir(parents=True, exist_ok=True)
    TAB.mkdir(parents=True, exist_ok=True)

    # Export exact audit CSV
    t_counts_full = t_full["fine_compartment"].value_counts()
    mapping = pd.DataFrame({
        "原细类": full.index,
        "全队列细胞数": full.values,
        "总图大类": full.index.map(reverse(MAJOR_MAP)),
        "T子图状态": full.index.map(reverse(T_MAP)),
        "图A分层绘点数": full.index.map(whole.fine_compartment.value_counts()).astype(int),
        "图B全量绘点数": full.index.map(t_counts_full).fillna(0).astype(int),
    })
    mapping.to_csv(TAB / "细类归并与全量绘点核对_v2.csv", index=False, encoding="utf-8-sig")

    p1 = make_page1_overview(whole, full, t_full)
    p2 = make_page2_highlight(t_full)
    p3 = make_page3_cd8(cd)

    p1.savefig(FIG / "01_冠脉全组织与全量T细胞状态.png", dpi=300)
    p2.savefig(FIG / "02_全量T细胞UMAP_C2单色高亮.png", dpi=300)
    p3.savefig(FIG / "03_CD8内部六种状态.png", dpi=300)
    with PdfPages(FIG / "冠脉分层UMAP图_全量修正版.pdf") as pdf:
        pdf.savefig(p1, dpi=300)
        pdf.savefig(p2, dpi=300)
        pdf.savefig(p3, dpi=300)
    plt.close("all")

    qa = {
        "version": VERSION,
        "status": "PASS",
        "full_t_matched_cells": len(t_full),
        "full_t_total_n1_v2": 41110,
        "full_t_coverage_pct": round(100.0 * len(t_full) / 41110, 2),
        "c2_visual_share_pct": round(100.0 * 2153 / len(t_full), 2),
        "c2_true_share_pct": round(100.0 * 2153 / 41110, 2),
        "parity_on_sampled_overlap": {"matches": p_ok, "total": p_tot, "pct": round(100.0 * p_ok / p_tot, 3)},
        "input_sha256": {str(p.relative_to(ROOT)): sha256_file(p) for p in FILES.values()},
        "output_sha256": {
            str(p.relative_to(ROOT)): sha256_file(p)
            for p in sorted(list(FIG.glob("*")) + list(TAB.glob("*.csv")))
        },
        "versions": {"Python": platform.python_version(), "matplotlib": mpl.__version__},
    }
    (TAB / "绘图核验_v2.json").write_text(json.dumps(qa, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"DONE! Plotted {len(t_full)}/41,110 ({qa['full_t_coverage_pct']}%) T cells; C2 visual={qa['c2_visual_share_pct']}% vs true={qa['c2_true_share_pct']}%; parity={p_ok}/{p_tot}.")


if __name__ == "__main__":
    main()
