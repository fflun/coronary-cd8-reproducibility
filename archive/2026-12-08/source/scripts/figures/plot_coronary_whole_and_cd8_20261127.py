"""One-page advisor figure with the frozen whole-artery and CD8 embeddings."""
from pathlib import Path

import matplotlib as mpl
from matplotlib.font_manager import fontManager

from plot_coronary_overview_t_states_20261126 import (
    CD8, CD8_COL, FAMILY, MAJOR, MAJOR_COL, MUTED, ROOT,
    legend, line, load_data, plt, reverse, scatter, txt,
)


def main():
    for font in ("msyh.ttc", "msyhbd.ttc"):
        fontManager.addfont(str(Path("C:/Windows/Fonts") / font))
    mpl.rcParams.update({"font.family": FAMILY, "pdf.fonttype": 42, "axes.unicode_minus": False})
    whole, full, _, cd = load_data()
    major_counts = full.groupby(full.index.map(reverse(MAJOR))).sum()
    cd_counts = cd.state.value_counts()
    assert major_counts.sum() == 150339 and cd_counts.sum() == 15973
    fig = plt.figure(figsize=(15, 8.5), facecolor="white")
    txt(fig, .049, .944, "人冠状动脉细胞大类与 CD8 T 细胞状态", 24, bold=True)
    txt(fig, .951, .944, "GSE314596   /   26 份冠脉样本", 13, MUTED, align="right")
    line(fig, .049, .951, .899)
    for x, letter, title, description in [
        (.049, "A", "全组织 · 八个大类", "150,339 个细胞，分层绘出 41,285 个点"),
        (.525, "B", "CD8 T 细胞 · 六种状态", "蛋白质控后 15,973 个 CD8 T 细胞全部绘入"),
    ]:
        txt(fig, x, .854, letter, 17, "#196B78", bold=True)
        txt(fig, x + .024, .854, title, 18, bold=True)
        txt(fig, x + .024, .811, description, 11.5, MUTED)
    scatter(fig, [.067, .373, .397, .406], whole, ("wnnUMAP_1", "wnnUMAP_2"),
            "major_display", dict(zip(MAJOR, MAJOR_COL)), 2.3)
    scatter(fig, [.541, .373, .392, .406], cd, ("LUOUMAP_1", "LUOUMAP_2"),
            "state", dict(zip(CD8, CD8_COL)), 2.9)
    # One existing display category contains the two rare groups; retain both explicitly.
    legend_a = ["胶质及未定谱系增殖¹" if k == "其他¹" else k for k in MAJOR]
    counts_a = dict(zip(legend_a, (major_counts[k] for k in MAJOR)))
    legend(fig, .055, .426, legend_a, MAJOR_COL, counts_a)
    legend(fig, .531, .424, CD8, CD8_COL, cd_counts)
    line(fig, .049, .951, .136)
    txt(fig, .049, .105, "A 为全组织 RNA＋蛋白 WNN UMAP。图例给出完整队列细胞数；点密度受分层抽样影响。", 10.5, MUTED)
    txt(fig, .049, .071, "B 为 CD8 专属 RNA UMAP。C2 含 2,153 个早期记忆样细胞，其中 704 个按 CD69、CD95 蛋白双阳定义为 C2b。", 10.5, MUTED)
    txt(fig, .049, .037, "¹ 胶质细胞 884 个、谱系未定的增殖细胞 292 个。", 10.2, MUTED)
    txt(fig, .951, .037, "冻结结果重绘  ·  2026-11-27", 9.5, MUTED, align="right")
    out = ROOT / "results/figures/冠脉全组织八大类与CD8六态_20261127_v1"
    out.mkdir(parents=True, exist_ok=True)
    for extension in ("png", "pdf"):
        fig.savefig(out / f"全组织八大类与CD8六态.{extension}", dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    main()
