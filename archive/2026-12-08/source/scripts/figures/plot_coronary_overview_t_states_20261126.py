"""Draw the GSE314596 advisor figures from frozen coordinates and state labels."""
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

ROOT = Path(__file__).resolve().parents[2]
VERSION = "冠脉大类与T细胞状态_20261126_v1"
FIG = ROOT / "results/figures" / VERSION
TAB = ROOT / "results/tables" / VERSION
N1 = ROOT / "results/tables/LUO_CLOSURE_ERRATA_v2"
FILES = {
    "whole_coordinates": N1 / "N1_whole_coronary_umap_plot_coords_v2.csv.gz",
    "fine_totals": N1 / "N1_whole_coronary_150339_celltype_summary_v2.csv",
    "sample_totals": N1 / "N1_coronary_26sample_ecosystem_proportions_v2.csv",
    "t_coordinates": ROOT / "results/LUO_TNK_PARENT_v1/run01/collected_final/old_T_umap.csv.gz",
    "cd8": ROOT / "results/LUO_CLOSURE_ERRATA_v2/run01/m1_pure_15973_cells.csv.gz",
}
SEED = 20261126  # controls point drawing order only
PREFIX = "atlas_GSE314596_"
T = {
    "常规 CD4 T": ["CD4_Tconv"],
    "调节性 T（Treg）": ["CD4_Treg"],
    "CD8 · C2 早期记忆样": ["CD8_C2a_Naive", "CD8_C2b_TrStem"],
    "CD8 · GZMK+ 过渡态": ["CD8_GZMK_Trans"],
    "CD8 · 细胞毒性": ["CD8_PRF1_GZMB_Cyto"],
    "CD8 · 增殖": ["CD8_Prolif"],
    "CD8 · 干扰素应答": ["CD8_ISG"],
    "其他 T（状态未定）": ["T_Other_Unassigned"],
}
MAJOR = {
    "T 细胞": [f for group in T.values() for f in group],
    "NK 样细胞": ["NK_Innate"],
    "B 及浆细胞": ["BCells", "PlasmaCells"],
    "髓系（含肥大细胞）": ["cDC1_XCR1_CLEC9A", "cDC2_CD1C", "pDC",
        "Macro_Foamy_TREM2", "Macro_Inflam_IL1B", "Macro_Resident_LYVE1", "Mono_CD14_CD16", "Mast"],
    "内皮（含淋巴内皮）": ["Endothelium", "Lymphatic"],
    "平滑肌及周细胞": ["ModSMC", "SMCPericyte"],
    "成纤维细胞": ["Fibroblast1", "Fibroblast2"],
    "其他¹": ["Glia", "Proliferating"],
}
CD8 = {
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


def reverse(groups):
    flat = [fine for fine_list in groups.values() for fine in fine_list]
    assert len(set(flat)) == len(flat)
    return {fine: name for name, fine_list in groups.items() for fine in fine_list}


def load_data():
    whole = pd.read_csv(FILES["whole_coordinates"])
    full = pd.read_csv(FILES["fine_totals"]).set_index("fine_compartment").cells
    per = pd.read_csv(FILES["sample_totals"]).set_index("sampleID_short")
    tw = pd.read_csv(FILES["t_coordinates"])
    cd = pd.read_csv(FILES["cd8"], usecols=["barcode", "sample_batch", "LUOUMAP_1", "LUOUMAP_2", "refined_6state"])
    assert full.index.is_unique and per.index.is_unique and len(per) == 26
    assert set(full.index) == set(reverse(MAJOR)) == set(whole.fine_compartment)
    assert (per[full.index].sum() == full).all() and (per[full.index].sum(axis=1) == per.total_cells).all()
    assert whole.cell.is_unique and tw.barcode.is_unique and cd.barcode.is_unique
    assert len(whole) == 41285 and full.sum() == 150339 and set(whole.sampleID) == set(per.index)
    whole["major_display"] = whole.fine_compartment.map(reverse(MAJOR))
    whole["t_display"] = whole.fine_compartment.map(reverse(T))
    subset = whole.loc[whole.t_display.notna(), ["cell", "sampleID", "fine_compartment", "t_display"]].copy()
    subset["barcode"] = PREFIX + subset.cell
    ti = subset.merge(tw, on="barcode", how="inner", validate="one_to_one")
    assert len(subset) == 10798 and len(ti) == 10468 and ti.sampleID.nunique() == 26
    cd["state"] = cd.refined_6state.map(reverse(CD8))
    assert len(cd) == 15973 and cd.state.notna().all() and cd.sample_batch.nunique() == 26
    cd_lookup = dict(zip(cd.barcode, cd.refined_6state))
    same = ti[ti.fine_compartment.str.startswith("CD8_")]
    current_labels = {
        "CD8_C2a_Naive": list(CD8.values())[0][0], "CD8_C2b_TrStem": list(CD8.values())[1][0],
        "CD8_GZMK_Trans": list(CD8.values())[2][0], "CD8_PRF1_GZMB_Cyto": list(CD8.values())[3][0],
        "CD8_Prolif": list(CD8.values())[4][0], "CD8_ISG": list(CD8.values())[5][0],
    }
    assert same.barcode.map(cd_lookup).equals(same.fine_compartment.map(current_labels))
    assert (cd.barcode.str.startswith(PREFIX)).all()
    for data, x, y in [(whole, "wnnUMAP_1", "wnnUMAP_2"), (ti, "umap_1", "umap_2"), (cd, "LUOUMAP_1", "LUOUMAP_2")]:
        assert np.isfinite(data[[x, y]].to_numpy()).all()
    return whole, full, ti, cd


def txt(fig, x, y, value, size=12, color=INK, bold=False, align="left"):
    fig.text(x, y, value, ha=align, va="center", fontsize=size, color=color,
             fontweight="bold" if bold else "normal")


def line(fig, x1, x2, y):
    fig.add_artist(Line2D([x1, x2], [y, y], color=RULE, lw=.85, transform=fig.transFigure))


def scatter(fig, rect, data, xy, group, colors, size):
    ax = fig.add_axes(rect)
    order = np.random.default_rng(SEED).permutation(len(data))
    plot = data.iloc[order]
    ax.scatter(plot[xy[0]], plot[xy[1]], s=size, c=plot[group].map(colors),
               linewidths=0, alpha=.86, rasterized=True)
    ax.set_aspect("equal", adjustable="box")
    ax.margins(.045)
    ax.set_xlabel("UMAP 1", fontsize=9, color=MUTED, labelpad=1)
    ax.set_ylabel("UMAP 2", fontsize=9, color=MUTED, labelpad=1)
    ax.tick_params(labelsize=8, colors=MUTED, length=2, width=.55, pad=2)
    ax.locator_params(axis="both", nbins=5, integer=True)
    for side in ["top", "right"]:
        ax.spines[side].set_visible(False)
    for side in ["left", "bottom"]:
        ax.spines[side].set_color(RULE)
    return ax


def legend(fig, start, width, labels, palette, totals):
    for i, label in enumerate(labels):
        column, row = divmod(i, 4)
        x, y = start + column * width / 2, .293 - row * .040
        fig.add_artist(Line2D([x], [y], marker="o", lw=0, markersize=7.5,
                             color=palette[i], transform=fig.transFigure))
        txt(fig, x+.010, y, label, 10.6)
        txt(fig, x+width/2-.014, y, f"{int(totals[label]):,}", 10.2, MUTED, align="right")


def make_overview(whole, full, ti):
    fig = plt.figure(figsize=(15, 8.5), facecolor="white")
    txt(fig, .049, .944, "人冠状动脉细胞图谱", 26, bold=True)
    txt(fig, .951, .944, "GSE314596   /   26 份冠脉样本", 13, MUTED, align="right")
    line(fig, .049, .951, .899)
    for x, letter, title, sub in [
        (.049, "A", "全组织细胞大类", "150,339 个细胞  ·  分层绘制 41,285 个点"),
        (.525, "B", "T 细胞的主要状态", "41,110 个 T 细胞  ·  10,468 个点匹配独立 T 细胞坐标"),
    ]:
        txt(fig, x, .854, letter, 17, "#196B78", bold=True)
        txt(fig, x+.024, .854, title, 18, bold=True)
        txt(fig, x+.024, .811, sub, 11.5, MUTED)
    scatter(fig, [.067,.373,.397,.406], whole, ("wnnUMAP_1","wnnUMAP_2"), "major_display",
            dict(zip(MAJOR,MAJOR_COL)), 2.3)
    scatter(fig, [.541,.373,.392,.406], ti, ("umap_1","umap_2"), "t_display",
            dict(zip(T,T_COL)), 3.1)
    totals_a=full.groupby(full.index.map(reverse(MAJOR))).sum()
    t_labels=reverse(T)
    t_totals=full[full.index.isin(t_labels)]
    totals_b=t_totals.groupby(t_totals.index.map(t_labels)).sum()
    legend(fig, .055,.426,MAJOR,MAJOR_COL,totals_a)
    legend(fig, .531,.424,T,T_COL,totals_b)
    line(fig,.049,.951,.136)
    txt(fig,.049,.105,"图例为完整队列细胞数。两图沿用各层原坐标；分层取点使图上的点密度与细胞比例有所不同。",10.4,MUTED)
    txt(fig,.049,.071,"A 为全组织 RNA＋蛋白 WNN UMAP。B 取自跨队列 T 细胞 Harmony UMAP，仅展示本冠脉队列；C2 合并显示 C2a 与 C2b。",10.4,MUTED)
    txt(fig,.049,.037,"¹ 其他含胶质细胞与谱系未定的增殖细胞。",10.4,MUTED)
    txt(fig,.951,.037,"冻结结果重绘  ·  2026-11-26",9.5,MUTED,align="right")
    return fig


def make_cd8(cd):
    fig=plt.figure(figsize=(12,7.2),facecolor="white")
    txt(fig,.052,.926,"冠脉 CD8 T 细胞的六种状态",24,bold=True)
    txt(fig,.052,.860,"GSE314596  ·  26 份样本  ·  蛋白质控后 15,973 个 CD8 T 细胞全部绘入",12,MUTED)
    line(fig,.052,.948,.809)
    scatter(fig,[.063,.20,.48,.54],cd,("LUOUMAP_1","LUOUMAP_2"),"state",dict(zip(CD8,CD8_COL)),4)
    n=cd.state.value_counts()
    txt(fig,.60,.736,"CD8 状态",13,bold=True)
    txt(fig,.939,.736,"细胞数",10.8,MUTED,align="right")
    for i,(label,col) in enumerate(zip(CD8,CD8_COL)):
        y=.665-i*.069
        fig.add_artist(Line2D([.605],[y],marker="o",color=col,markersize=8,lw=0,transform=fig.transFigure))
        txt(fig,.623,y,label,12)
        txt(fig,.939,y,f"{n[label]:,}",12,MUTED,align="right")
    line(fig,.052,.948,.152)
    txt(fig,.052,.103,"C2 为参照罗论文人颈动脉簇级 marker 识别的早期记忆样群。C2b 由本项目在 C2 内按 CD69、CD95 蛋白划分。",10.7,MUTED)
    txt(fig,.052,.057,"点的位置来自 CD8 层 RNA UMAP；两种蛋白表型可在同一区域交错。",10.7,MUTED)
    txt(fig,.948,.057,"冻结结果重绘  ·  2026-11-26",9.2,MUTED,align="right")
    return fig


def main():
    for f in ["msyh.ttc","msyhbd.ttc"]:
        fontManager.addfont(str(Path("C:/Windows/Fonts")/f))
    mpl.rcParams.update({"font.family": FAMILY, "pdf.fonttype":42, "axes.unicode_minus":False})
    whole, full, ti, cd=load_data()
    FIG.mkdir(parents=True,exist_ok=True)
    TAB.mkdir(parents=True,exist_ok=True)
    mapping=pd.DataFrame({"原细类":full.index,"全队列细胞数":full.values,
                          "总图大类":full.index.map(reverse(MAJOR)), "T子图状态":full.index.map(reverse(T))})
    mapping["总图绘点数"]=mapping["原细类"].map(whole.fine_compartment.value_counts()).astype(int)
    mapping["T子图绘点数"]=mapping["原细类"].map(ti.fine_compartment.value_counts()).fillna(0).astype(int)
    mapping.to_csv(TAB/"细类归并与绘图分母.csv",index=False,encoding="utf-8-sig")
    a,b=make_overview(whole,full,ti),make_cd8(cd)
    a.savefig(FIG/"01_冠脉全组织与T细胞状态.png",dpi=300)
    b.savefig(FIG/"02_CD8内部六种状态.png",dpi=300)
    with PdfPages(FIG/"冠脉分层UMAP图.pdf") as pdf:
        pdf.savefig(a,dpi=300)
        pdf.savefig(b,dpi=300)
    plt.close("all")
    report={"source":"GSE314596","samples":26,"frozen_inputs_sha256":{
        str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in FILES.values()},
        "A":{"base":int(full.sum()),"plotted":len(whole),"classes":8,"embedding":"frozen full-tissue wnn.umap"},
        "B":{"base":int(full.loc[list(reverse(T))].sum()),"sampled_T":int(whole.t_display.notna().sum()),
             "plotted":len(ti),"embedding":"frozen multicohort T Harmony UMAP, restricted to GSE314596",
             "unmatched_sampled_T_by_fine_label":whole.loc[whole.t_display.notna() & ~whole.cell.isin(ti.cell),"fine_compartment"].value_counts().to_dict()},
        "CD8":{"plotted":len(cd),"states":cd.state.value_counts().to_dict(),"embedding":"frozen LUOUMAP"},
        "drawing_order_seed":SEED,"versions":{"Python":platform.python_version(),"matplotlib":mpl.__version__,"pandas":pd.__version__,"numpy":np.__version__}}
    (TAB/"绘图核验.json").write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding="utf-8")
    print(json.dumps({k:report[k] for k in ["A","B","CD8"]},ensure_ascii=False))


if __name__=="__main__":
    main()
