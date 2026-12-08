"""Highlight C2 in exactly the cells and coordinates of the advisor's T-cell panel."""
from pathlib import Path

import matplotlib as mpl
import numpy as np
from matplotlib.font_manager import fontManager
from matplotlib.lines import Line2D

from plot_coronary_overview_t_states_20261126 import FAMILY, MUTED, ROOT, line, load_data, plt, txt


def main():
    for font in ("msyh.ttc", "msyhbd.ttc"):
        fontManager.addfont(str(Path("C:/Windows/Fonts") / font))
    mpl.rcParams.update({"font.family": FAMILY, "axes.unicode_minus": False})
    _, full, data, _ = load_data()
    focus = data.fine_compartment.isin(["CD8_C2a_Naive", "CD8_C2b_TrStem"])
    assert focus.sum() == full.loc[["CD8_C2a_Naive", "CD8_C2b_TrStem"]].sum() == 2153
    assert len(data) == 10468
    xy = data[["umap_1", "umap_2"]].to_numpy()
    fig = plt.figure(figsize=(8.2, 6.65), facecolor="white")
    txt(fig, .07, .926, "C2 早期记忆样 CD8 T 细胞的位置", 20, bold=True)
    txt(fig, .07, .858, "GSE314596  ·  26 份冠脉样本  ·  与 T 细胞状态图使用相同坐标", 10.8, MUTED)
    line(fig, .07, .93, .817)
    ax = fig.add_axes([.15, .20, .69, .57])
    for selected, color, alpha, size in [(~focus, "#BDC5CB", .65, 2.6), (focus, "#A83552", .84, 3.2)]:
        ax.scatter(*xy[selected].T, s=size, c=color, alpha=alpha, linewidths=0)
    ax.set_aspect("equal")
    pad = np.ptp(xy, axis=0) * .045
    ax.set_xlim(xy[:, 0].min() - pad[0], xy[:, 0].max() + pad[0])
    ax.set_ylim(xy[:, 1].min() - pad[1], xy[:, 1].max() + pad[1])
    ax.set(xlabel="UMAP 1", ylabel="UMAP 2")
    ax.tick_params(colors=MUTED, labelsize=9, width=.6)
    ax.locator_params(nbins=5, integer=True)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#D4DDE0")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for x, color, label in [(.19, "#A83552", "C2 早期记忆样  ·  2,153 个点"), (.57, "#BDC5CB", "其他 T 细胞  ·  8,315 个点")]:
        fig.add_artist(Line2D([x], [.105], marker="o", color=color, lw=0,
                              markersize=7, transform=fig.transFigure))
        txt(fig, x + .018, .105, label, 10.5)
    txt(fig, .5, .045, "分层展示的 10,468 个 T 细胞；图中点数不代表各状态的实际占比。", 9.5, MUTED, align="center")
    out = ROOT / "results/figures/冠脉T细胞C2高亮_20261127_v1"
    out.mkdir(exist_ok=True, parents=True)
    fig.savefig(out / "T细胞UMAP_C2高亮.png", dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    main()
