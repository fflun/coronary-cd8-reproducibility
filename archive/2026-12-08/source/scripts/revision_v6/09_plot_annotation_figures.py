"""Draw revision_v6 annotation figures from official tables. No RDS."""
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib as mpl
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
TAB = ROOT / "results" / "tables"
FIG = ROOT / "results" / "figures" / "revision_v6"
FIG.mkdir(parents=True, exist_ok=True)

mpl.rcParams.update({
    "font.family": "Microsoft YaHei",
    "font.size": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.8,
    "figure.dpi": 160,
    "savefig.dpi": 220,
    "savefig.bbox": "tight",
    "savefig.facecolor": "white",
    "axes.facecolor": "white",
})

SIX = ["GSE314596", "GSE198750", "GSE184073", "GSE218166", "GSE131778", "GSE317680"]
SHORT = {
    "GSE314596": "314596\n主队列",
    "GSE198750": "198750\n对照冠脉",
    "GSE184073": "184073\nCD45+",
    "GSE218166": "218166\nplate",
    "GSE131778": "131778\n斑块",
    "GSE317680": "317680\nCtl/Athero",
}
PAL = {
    "CD4_memory": "#4C78A8",
    "CD4_naive_Tcm": "#72B7B2",
    "Treg": "#F58518",
    "Treg_pending": "#F2CF5B",
    "MAIT_like_pending": "#54A24B",
    "CD8_GZMK_em": "#E45756",
    "CD8_cytotoxic": "#B279A2",
    "CD8_Temra_like": "#FF9DA6",
    "CD8_Temra_NK_mixed": "#D4A6C8",
    "CD8_stemlike_candidate": "#1B9E77",
    "CD8_naive_Tcm": "#66C2A5",
    "CD8_cytotoxic_memory": "#8C6D31",
    "CD8_cytotoxic_pending": "#BAB0AC",
    "CD8_mixed": "#9D755D",
    "CD8_T": "#D7B5A6",
    "mixed_conventional_T": "#B0B0B0",
    "mixed_T": "#7F7F7F",
    "CD4_T": "#4C78A8",
    "CD8_T_lin": "#E45756",
    "MAIT_like": "#54A24B",
}
FOOT = "revision_v6 | 单位：细胞数或细胞百分比 | 非推断统计"


def read_csv(name: str) -> list[dict]:
    with (TAB / name).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def tf(x) -> bool:
    return str(x).upper() in {"TRUE", "T", "1"}


def save(fig, name: str) -> Path:
    path = FIG / name
    fig.savefig(path)
    plt.close(fig)
    print("WROTE", path)
    return path


def footnote(fig, extra: str = "") -> None:
    fig.text(0.01, 0.005, FOOT + ((" | " + extra) if extra else ""),
             fontsize=7.5, color="#555555")


def fig01_overview():
    s = {r["dataset"]: r for r in read_csv("revision_v6_six_dataset_summary.csv")}
    x = np.arange(len(SIX))
    w = 0.27
    t = [int(s[d]["T_kept"]) for d in SIX]
    c = [int(s[d]["CD8_locked"]) for d in SIX]
    st = [int(s[d]["CD8_stemlike_official"]) for d in SIX]
    fig, ax = plt.subplots(figsize=(8.4, 4.6))
    ax.bar(x - w, t, w, label="T 保留", color="#4C78A8")
    ax.bar(x, c, w, label="锁定 CD8", color="#E45756")
    ax.bar(x + w, st, w, label="stem-like 664", color="#1B9E77")
    ax.set_xticks(x)
    ax.set_xticklabels([SHORT[d] for d in SIX])
    ax.set_ylabel("细胞数")
    ax.set_title("六个目标队列：T 保留、锁定 CD8 与 stem-like")
    ax.legend(frameon=False)
    ax.set_yscale("log")
    ax.set_ylim(0.8, max(t) * 3)
    for i, v in enumerate(t):
        ax.text(i - w, v * 1.08, f"{v:,}", ha="center", va="bottom", fontsize=7, rotation=90)
    footnote(fig, "来源：revision_v6_six_dataset_summary.csv")
    save(fig, "Fig01_six_dataset_overview.png")


def fig02_lineage():
    rows = read_csv("revision_v6_six_dataset_Tcell_lineage_wide.csv")
    labs = [r["label"] for r in rows]
    order = ["CD4_T", "CD8_T", "MAIT_like", "mixed_T"]
    labs = [x for x in order if x in labs] + [x for x in labs if x not in order]
    pretty = {"CD4_T": "CD4 T", "CD8_T": "CD8 T（含 pending）", "MAIT_like": "MAIT-like", "mixed_T": "mixed"}
    fig, ax = plt.subplots(figsize=(8.4, 4.6))
    bottom = np.zeros(len(SIX))
    colors = ["#4C78A8", "#E45756", "#54A24B", "#B0B0B0"]
    for i, lab in enumerate(labs):
        rec = next(r for r in rows if r["label"] == lab)
        vals = np.array([int(rec[d]) for d in SIX], dtype=float)
        tot = np.array([sum(int(r[d]) for r in rows) for d in SIX], dtype=float)
        pct = np.divide(vals, tot, out=np.zeros_like(vals), where=tot > 0) * 100
        ax.bar(range(len(SIX)), pct, bottom=bottom, label=pretty.get(lab, lab), color=colors[i % len(colors)])
        bottom += pct
    ax.set_xticks(range(len(SIX)))
    ax.set_xticklabels([SHORT[d] for d in SIX])
    ax.set_ylabel("占 T 保留的 %")
    ax.set_ylim(0, 100)
    ax.set_title("T 保留细胞的谱系组成")
    ax.legend(frameon=False, loc="upper right")
    footnote(fig, "来源：revision_v6_six_dataset_Tcell_lineage_wide.csv；CD8 T 含 Low pending，不等于锁定 CD8")
    save(fig, "Fig02_T_lineage_percent.png")


def fig03_subtype():
    rows = read_csv("revision_v6_six_dataset_Tcell_subtype_wide.csv")
    keep = [
        "CD4_memory", "CD4_naive_Tcm", "Treg", "MAIT_like_pending",
        "CD8_GZMK_em", "CD8_cytotoxic", "CD8_Temra_like", "CD8_Temra_NK_mixed",
        "CD8_mixed", "CD8_T", "CD8_cytotoxic_pending", "mixed_conventional_T",
    ]
    pretty = {
        "CD4_memory": "CD4 memory", "CD4_naive_Tcm": "CD4 naive/Tcm", "Treg": "Treg",
        "MAIT_like_pending": "MAIT-like", "CD8_GZMK_em": "CD8 GZMK",
        "CD8_cytotoxic": "CD8 cytotoxic", "CD8_Temra_like": "CD8 Temra",
        "CD8_Temra_NK_mixed": "Temra/NK mix", "CD8_mixed": "CD8 mixed",
        "CD8_T": "CD8 (broad)", "CD8_cytotoxic_pending": "CD8 pending",
        "mixed_conventional_T": "mixed conventional T",
    }
    colors = [PAL.get(k, "#999999") for k in keep]
    fig, ax = plt.subplots(figsize=(8.6, 5.0))
    bottom = np.zeros(len(SIX))
    tot = np.array([sum(int(r[d]) for r in rows) for d in SIX], dtype=float)
    shown = set()
    for lab, col in zip(keep, colors):
        rec = next((r for r in rows if r["label"] == lab), None)
        if rec is None:
            continue
        vals = np.array([int(rec[d]) for d in SIX], dtype=float)
        pct = np.divide(vals, tot, out=np.zeros_like(vals), where=tot > 0) * 100
        if pct.max() < 0.4:
            continue
        ax.bar(range(len(SIX)), pct, bottom=bottom, label=pretty[lab], color=col)
        bottom += pct
        shown.add(lab)
    other = 100 - bottom
    if other.max() > 0.2:
        ax.bar(range(len(SIX)), other, bottom=bottom, label="其他", color="#DDDDDD")
    ax.set_xticks(range(len(SIX)))
    ax.set_xticklabels([SHORT[d] for d in SIX])
    ax.set_ylabel("占 T 保留的 %")
    ax.set_ylim(0, 100)
    ax.set_title("T 亚型组成（现行 v6）")
    ax.legend(frameon=False, ncol=1, fontsize=8, loc="center left", bbox_to_anchor=(1.01, 0.5))
    footnote(fig, "来源：revision_v6_six_dataset_Tcell_subtype_wide.csv")
    save(fig, "Fig03_T_subtype_percent.png")


def fig04_cd8_states():
    cd8 = read_csv("revision_v6_six_dataset_CD8_annotation.csv")
    from collections import Counter
    by = {}
    for r in cd8:
        by.setdefault(r["dataset"], Counter())[r["final_subtype"]] += 1
    order_lab = [
        "CD8_stemlike_candidate", "CD8_naive_Tcm", "CD8_GZMK_em",
        "CD8_cytotoxic", "CD8_cytotoxic_memory", "CD8_Temra_like", "CD8_T",
    ]
    pretty = {
        "CD8_stemlike_candidate": "stem-like 664",
        "CD8_naive_Tcm": "naive/Tcm",
        "CD8_GZMK_em": "GZMK em",
        "CD8_cytotoxic": "cytotoxic",
        "CD8_cytotoxic_memory": "cytotoxic memory",
        "CD8_Temra_like": "Temra",
        "CD8_T": "CD8 (broad)",
    }
    fig, ax = plt.subplots(figsize=(8.4, 4.8))
    x = np.arange(len(SIX))
    bottom = np.zeros(len(SIX))
    for lab in order_lab:
        vals = np.array([by.get(d, Counter()).get(lab, 0) for d in SIX], dtype=float)
        if vals.sum() == 0:
            continue
        ax.bar(x, vals, bottom=bottom, label=pretty[lab], color=PAL.get(lab, "#999"))
        bottom += vals
    ax.set_xticks(x)
    ax.set_xticklabels([SHORT[d] for d in SIX])
    ax.set_ylabel("锁定 CD8 细胞数")
    ax.set_title("锁定 CD8 的状态组成")
    ax.legend(frameon=False, fontsize=8)
    footnote(fig, "来源：revision_v6_six_dataset_CD8_annotation.csv；218166 锁定 CD8=0")
    save(fig, "Fig04_CD8_state_counts.png")


def fig05_confidence():
    t = read_csv("revision_v6_six_dataset_Tcell_annotation.csv")
    from collections import Counter
    fig, ax = plt.subplots(figsize=(8.4, 4.6))
    x = np.arange(len(SIX))
    high, mod, low = [], [], []
    for d in SIX:
        c = Counter(r["confidence"] for r in t if r["dataset"] == d and tf(r["keep_for_type_analysis"]))
        n = sum(c.values()) or 1
        high.append(100 * c.get("High", 0) / n)
        mod.append(100 * c.get("Moderate", 0) / n)
        low.append(100 * c.get("Low", 0) / n)
    ax.bar(x, high, label="High", color="#1B9E77")
    ax.bar(x, mod, bottom=high, label="Moderate", color="#F2CF5B")
    ax.bar(x, low, bottom=np.array(high) + np.array(mod), label="Low", color="#E45756")
    ax.set_xticks(x)
    ax.set_xticklabels([SHORT[d] for d in SIX])
    ax.set_ylabel("%")
    ax.set_ylim(0, 100)
    ax.set_title("T 保留细胞的注释置信度")
    ax.legend(frameon=False)
    footnote(fig, "来源：revision_v6_six_dataset_Tcell_annotation.csv")
    save(fig, "Fig05_confidence.png")


def fig06_stem_markers():
    g = {r["qc_group"]: r for r in read_csv("revision_v6_stemlike664_group_qc_summary.csv")}
    genes = ["TCF7", "LEF1", "CCR7", "SELL", "IL7R", "GZMK", "NKG7", "GZMB", "FGFBP2"]
    a = np.array([float(g["strict664"][f"pct_{x}"]) for x in genes])
    b = np.array([float(g["wide1904_not_old691"][f"pct_{x}"]) for x in genes])
    x = np.arange(len(genes))
    w = 0.38
    fig, ax = plt.subplots(figsize=(8.2, 4.6))
    ax.bar(x - w / 2, a, w, label="正式 664", color="#1B9E77")
    ax.bar(x + w / 2, b, w, label="宽口径多出的 1,240", color="#E45756")
    ax.set_xticks(x)
    ax.set_xticklabels(genes, rotation=30, ha="right")
    ax.set_ylabel("阳性细胞 %")
    ax.set_title("stem-like 664 vs 宽口径多余细胞：RNA marker")
    ax.legend(frameon=False)
    footnote(fig, "来源：unified CD8 GSE314596 + 纯化对象；阳性=RNA data>0")
    save(fig, "Fig06_stem_marker_664_vs_1240.png")


def fig07_adt():
    g = {r["qc_group"]: r for r in read_csv("revision_v6_stemlike664_group_qc_summary.csv")}
    labs = ["ADT CD8+", "ADT CD45RA 中位", "ADT CD45RO 中位"]
    a = [
        float(g["strict664"]["pctpos_adt_CD8A_1"]),
        float(g["strict664"]["med_adt_CD45RA"]),
        float(g["strict664"]["med_adt_CD45RO"]),
    ]
    b = [
        float(g["wide1904_not_old691"]["pctpos_adt_CD8A_1"]),
        float(g["wide1904_not_old691"]["med_adt_CD45RA"]),
        float(g["wide1904_not_old691"]["med_adt_CD45RO"]),
    ]
    fig, axes = plt.subplots(1, 2, figsize=(8.4, 4.2))
    x = np.arange(2)
    w = 0.35
    axes[0].bar(x - w / 2, [a[1], a[2]], w, label="664", color="#1B9E77")
    axes[0].bar(x + w / 2, [b[1], b[2]], w, label="多余 1,240", color="#E45756")
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(["CD45RA", "CD45RO"])
    axes[0].set_ylabel("ADT 中位")
    axes[0].set_title("蛋白表型")
    axes[0].legend(frameon=False)
    axes[1].bar(["664", "多余 1,240", "其余 CD8"], [
        float(g["strict664"]["pctpos_adt_CD8A_1"]),
        float(g["wide1904_not_old691"]["pctpos_adt_CD8A_1"]),
        float(g["other_cd8"]["pctpos_adt_CD8A_1"]),
    ], color=["#1B9E77", "#E45756", "#4C78A8"])
    axes[1].set_ylabel("ADT CD8+ %")
    axes[1].set_ylim(0, 110)
    axes[1].set_title("ADT CD8 阳性率")
    fig.suptitle("GSE314596 CITE-seq ADT 复核", y=1.02)
    footnote(fig, "来源：GSE314596_CD8_purified.rds ADT data 层")
    save(fig, "Fig07_stem_ADT.png")


def fig08_donor_hf():
    rows = read_csv("revision_v6_GSE314596_donor_stemlike_HF_descriptive.csv")
    hf = ["Donor", "ICM", "NICM"]
    fig, ax = plt.subplots(figsize=(7.6, 4.6))
    x = np.arange(len(hf))
    w = 0.36
    wide = [float(next(r["median_pct"] for r in rows if r["HF"] == h and r["metric"] == "pct_wide1904")) for h in hf]
    strict = [float(next(r["median_pct"] for r in rows if r["HF"] == h and r["metric"] == "pct_strict664")) for h in hf]
    ax.bar(x - w / 2, wide, w, label="宽口径 1,904 中位 %", color="#E45756")
    ax.bar(x + w / 2, strict, w, label="正式 664 中位 %", color="#1B9E77")
    ax.set_xticks(x)
    ax.set_xticklabels(["Donor (n=6)", "ICM (n=11)", "NICM (n=9)"])
    ax.set_ylabel("占该供体锁定 CD8 的中位 %")
    ax.set_title("供体级比例：宽口径看起来均匀，664 并不均匀")
    ax.legend(frameon=False)
    footnote(fig, "26 个供体，n_CD8≥20；仅描述，未做检验；HF 编码待补充表核实")
    save(fig, "Fig08_donor_HF_median.png")


def fig09_donor_points():
    rows = read_csv("revision_v6_GSE314596_donor_stemlike_three_calipers.csv")
    fig, ax = plt.subplots(figsize=(8.4, 4.8))
    cols = {"Donor": "#4C78A8", "ICM": "#E45756", "NICM": "#1B9E77"}
    rng = np.random.default_rng(1)
    for i, hf in enumerate(["Donor", "ICM", "NICM"]):
        xs = [float(r["pct_strict664"]) for r in rows if r["HF"] == hf]
        jitter = i + rng.uniform(-0.12, 0.12, len(xs))
        ax.scatter(jitter, xs, s=42, color=cols[hf], zorder=3, label=hf)
        ax.hlines(np.median(xs), i - 0.22, i + 0.22, color="black", lw=1.6, zorder=4)
    ax.set_xticks([0, 1, 2])
    ax.set_xticklabels(["Donor", "ICM", "NICM"])
    ax.set_ylabel("664 / 该供体 CD8（%）")
    ax.set_title("每个供体的 stem-like 664 比例（横线=中位）")
    ax.legend(frameon=False)
    footnote(fig, "9 个供体为 0；sample25 一个点约 30%，不能写成疾病差异")
    save(fig, "Fig09_donor_664_points.png")


def fig10_concentration():
    rows = read_csv("revision_v6_GSE314596_donor_stemlike_three_calipers.csv")
    rows = sorted(rows, key=lambda r: -int(r["n_strict664"]))
    top = rows[:8]
    rest_n = sum(int(r["n_strict664"]) for r in rows[8:])
    labels = [r["sampleID"] + "\n" + r["HF"] for r in top] + [f"其余 {len(rows)-8} 个供体"]
    sizes = [int(r["n_strict664"]) for r in top] + [rest_n]
    colors = ["#1B9E77", "#66C2A5", "#A6D854", "#FC8D62", "#8DA0CB", "#E78AC3", "#FFD92F", "#E5C494", "#B3B3B3"]
    fig, ax = plt.subplots(figsize=(7.6, 5.2))
    wedges, *_ = ax.pie(sizes, colors=colors[:len(sizes)], startangle=90,
                        wedgeprops={"linewidth": 0.6, "edgecolor": "white"})
    ax.legend(wedges, [f"{lb}: {n}" for lb, n in zip(labels, sizes)],
              loc="center left", bbox_to_anchor=(1.0, 0.5), frameon=False, fontsize=8)
    ax.set_title("664 个细胞来自哪些供体")
    footnote(fig, "sample25+WashU1+sample36 = 439/664 = 66%")
    save(fig, "Fig10_664_donor_share.png")


def fig11_quality_gate():
    s = {r["dataset"]: r for r in read_csv("revision_v6_six_dataset_summary.csv")}
    labels = [SHORT[d].replace("\n", " ") for d in SIX]
    kept = np.array([int(s[d]["T_kept"]) for d in SIX])
    low = np.array([int(s[d]["T_low_confidence_kept"]) for d in SIX])
    highmod = kept - low
    fig, ax = plt.subplots(figsize=(8.4, 4.4))
    x = np.arange(len(SIX))
    ax.barh(x, highmod, color="#1B9E77", label="High/Moderate")
    ax.barh(x, low, left=highmod, color="#E45756", label="Low")
    ax.set_yticks(x)
    ax.set_yticklabels(labels)
    ax.set_xlabel("T 保留细胞数")
    ax.set_title("哪些队列的注释真正能用")
    ax.legend(frameon=False, loc="lower right")
    ax.invert_yaxis()
    footnote(fig, "218166 全部 Low；131778 一半以上 Low")
    save(fig, "Fig11_usable_vs_low.png")


def main():
    fig01_overview()
    fig02_lineage()
    fig03_subtype()
    fig04_cd8_states()
    fig05_confidence()
    fig06_stem_markers()
    fig07_adt()
    fig08_donor_hf()
    fig09_donor_points()
    fig10_concentration()
    fig11_quality_gate()
    print("PLOTS_DONE", FIG)


if __name__ == "__main__":
    main()
