from __future__ import annotations

import csv
import hashlib
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image, ImageDraw, ImageEnhance, ImageFont


ROOT = Path(r"C:\Users\CYZ20\Documents\单细胞测序")
FIG = ROOT / "results" / "figures"
TAB = ROOT / "results" / "tables"
OUT = FIG / "report01_polished"
LOG = TAB / "ATLAS-REPORT-01_figure_optimization_log.csv"

OUT.mkdir(parents=True, exist_ok=True)

FONT_REGULAR = Path(r"C:\Windows\Fonts\arial.ttf")
FONT_BOLD = Path(r"C:\Windows\Fonts\arialbd.ttf")

mpl.rcParams.update(
    {
        "font.family": "Arial",
        "font.size": 10,
        "axes.titlesize": 15,
        "axes.labelsize": 11,
        "axes.edgecolor": "#4B5563",
        "axes.linewidth": 0.8,
        "xtick.color": "#374151",
        "ytick.color": "#374151",
        "text.color": "#1F2937",
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
        "savefig.bbox": "tight",
    }
)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def read_csv_rows(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def pil_font(path: Path, size: int) -> ImageFont.FreeTypeFont:
    return ImageFont.truetype(str(path), size=size)


def fit_inside(image: Image.Image, width: int, height: int) -> Image.Image:
    scale = min(width / image.width, height / image.height)
    size = (max(1, round(image.width * scale)), max(1, round(image.height * scale)))
    return image.resize(size, Image.Resampling.LANCZOS)


def polish_umap(
    source: Path,
    target: Path,
    crop_right: int,
    title: str,
    subtitle: str,
) -> None:
    """Crop redundant raster legend and add a neutral report header.

    The plotted coordinates, point colors, labels and axes are not reconstructed
    or altered. Contrast/sharpness changes are deliberately small and affect
    display only.
    """
    im = Image.open(source).convert("RGB")
    body = im.crop((0, 55, crop_right, min(im.height - 5, 1135)))
    body = ImageEnhance.Contrast(body).enhance(1.06)
    body = ImageEnhance.Color(body).enhance(1.05)
    body = ImageEnhance.Sharpness(body).enhance(1.10)

    canvas = Image.new("RGB", (1650, 1300), "white")
    draw = ImageDraw.Draw(canvas)
    draw.text((70, 28), title, font=pil_font(FONT_BOLD, 42), fill="#1F2937")
    draw.text((70, 79), subtitle, font=pil_font(FONT_REGULAR, 25), fill="#5B6775")
    body = fit_inside(body, 1560, 1140)
    x = (canvas.width - body.width) // 2
    canvas.paste(body, (x, 135))
    canvas.save(target, dpi=(300, 300), optimize=True)


def replace_raster_header(
    source: Path,
    target: Path,
    title: str,
    subtitle: str,
    header_height: int,
    footer_note: str | None = None,
) -> None:
    im = Image.open(source).convert("RGB")
    draw = ImageDraw.Draw(im)
    draw.rectangle((0, 0, im.width, header_height), fill="white")
    scale = im.width / 1800
    left = round(65 * scale)
    draw.text((left, round(20 * scale)), title, font=pil_font(FONT_BOLD, max(25, round(34 * scale))), fill="#1F2937")
    draw.text((left, round(62 * scale)), subtitle, font=pil_font(FONT_REGULAR, max(18, round(23 * scale))), fill="#5B6775")
    if footer_note:
        footer_h = max(40, round(im.height * 0.032))
        draw.rectangle((0, im.height - footer_h, im.width, im.height), fill="white")
        draw.text(
            (left, im.height - footer_h + 6),
            footer_note,
            font=pil_font(FONT_REGULAR, max(14, round(16 * scale))),
            fill="#6B7280",
        )
    im = ImageEnhance.Sharpness(im).enhance(1.06)
    im.save(target, dpi=(300, 300), optimize=True)


def reframe_raster(
    source: Path,
    target: Path,
    title: str,
    subtitle: str,
    crop_top: int,
    crop_bottom: int,
    footer_note: str,
) -> None:
    """Place an unchanged raster plot body under a clean report header/footer."""
    im = Image.open(source).convert("RGB")
    body = im.crop((0, crop_top, im.width, im.height - crop_bottom))
    header_h = 145
    footer_h = 55
    canvas = Image.new("RGB", (im.width, header_h + body.height + footer_h), "white")
    draw = ImageDraw.Draw(canvas)
    draw.text((70, 24), title, font=pil_font(FONT_BOLD, 52), fill="#1F2937")
    draw.text((70, 82), subtitle, font=pil_font(FONT_REGULAR, 31), fill="#5B6775")
    canvas.paste(body, (0, header_h))
    draw.text((70, canvas.height - 40), footer_note, font=pil_font(FONT_REGULAR, 22), fill="#6B7280")
    canvas = ImageEnhance.Sharpness(canvas).enhance(1.04)
    canvas.save(target, dpi=(300, 300), optimize=True)


def plot_composition(target: Path) -> None:
    src = TAB / "atlas_reviewed_v1_dataset_major_sample_summary.csv"
    rows = read_csv_rows(src)
    datasets = ["GSE131778", "GSE198750", "GSE314596", "GSE317680"]
    lineages = [
        "T",
        "SMC_Pericyte",
        "Plasma",
        "NK",
        "Myeloid",
        "Mast",
        "Lymphatic_Endothelial",
        "Glial",
        "Fibroblast",
        "Endothelial",
        "Dendritic",
        "B",
    ]
    colors = {
        "T": "#F65A9D",
        "SMC_Pericyte": "#E65AD9",
        "Plasma": "#B56BE8",
        "NK": "#5B8FF9",
        "Myeloid": "#16A9D8",
        "Mast": "#17B6B0",
        "Lymphatic_Endothelial": "#12B886",
        "Glial": "#19A950",
        "Fibroblast": "#7AAE00",
        "Endothelial": "#C6A500",
        "Dendritic": "#E58A0B",
        "B": "#F7766D",
    }

    pivot = {(r["dataset"], r["major_type_reviewed"]): float(r["mean_pct"]) for r in rows}
    fig, ax = plt.subplots(figsize=(10.4, 6.1))
    bottom = np.zeros(len(datasets))
    x = np.arange(len(datasets))
    for lineage in lineages:
        vals = np.array([pivot.get((dataset, lineage), 0.0) for dataset in datasets], dtype=float)
        ax.bar(x, vals, bottom=bottom, width=0.78, color=colors[lineage], edgecolor="white", linewidth=0.35, label=lineage)
        bottom += vals
    ax.set_ylim(0, 100)
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.set_ylabel("Mean sample proportion (%)")
    ax.set_xticks(x, datasets)
    ax.grid(axis="y", color="#E5E7EB", linewidth=0.8)
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)
    fig.text(0.08, 0.955, "Major-cell composition by dataset", fontsize=17, weight="bold", color="#1F2937")
    fig.text(0.08, 0.915, "Mean of sample-level proportions; each bar sums to 100%; descriptive only", fontsize=10.5, color="#5B6775")
    handles, labels = ax.get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=4, frameon=False, fontsize=9, bbox_to_anchor=(0.5, 0.015), handlelength=1.2, columnspacing=1.5)
    fig.subplots_adjust(left=0.08, right=0.98, top=0.86, bottom=0.23)
    fig.savefig(target, dpi=300)
    plt.close(fig)


def plot_cd8_dotplot(target: Path) -> None:
    src = TAB / "atlas_CD8_only_provisional_v1_cluster_x_marker.csv"
    rows = [r for r in read_csv_rows(src) if r["available_in_RNA"].strip().lower() in {"true", "1", "t"}]
    markers = [
        "CD3D", "CD3E", "TRAC", "CD8A", "CD8B", "CD4",
        "CCR7", "SELL", "IL7R", "TCF7", "LEF1", "LTB", "MAL",
        "GZMK", "CCL5", "NKG7", "PRF1", "GZMB", "GNLY", "GZMH",
        "FGFBP2", "CX3CR1", "KLRD1", "FCGR3A",
    ]
    rows = [r for r in rows if r["marker"] in markers]
    clusters = list(range(11))
    xmap = {v: i for i, v in enumerate(markers)}

    fig, ax = plt.subplots(figsize=(12.2, 6.8))
    x = np.array([xmap[r["marker"]] for r in rows], dtype=int)
    y = np.array([int(r["cluster"]) for r in rows], dtype=int)
    pct = np.array([max(0.0, min(100.0, float(r["pct_cells_expressing"] or 0))) for r in rows], dtype=float)
    expr_raw = np.array([float(r["average_normalized_expression"] or 0) for r in rows], dtype=float)
    expr = np.zeros_like(expr_raw)
    for marker in markers:
        idx = np.array([r["marker"] == marker for r in rows], dtype=bool)
        values = expr_raw[idx]
        sd = values.std(ddof=1)
        expr[idx] = 0.0 if sd == 0 else (values - values.mean()) / sd
    expr = np.clip(expr, -2.5, 2.5)
    sizes = 8 + 180 * (pct / 100.0) ** 0.9
    sc = ax.scatter(x, y, s=sizes, c=expr, cmap="Blues", vmin=-2.5, vmax=2.5, edgecolors="#FFFFFF", linewidths=0.25)

    ax.set_xticks(range(len(markers)), markers, rotation=45, ha="right")
    ax.set_yticks(clusters)
    ax.set_ylabel("Frozen cluster")
    ax.set_xlabel("")
    ax.grid(color="#E5E7EB", linewidth=0.65)
    ax.set_axisbelow(True)
    ax.spines[:].set_visible(False)
    fig.text(0.07, 0.965, "Canonical marker evidence across frozen CD8 clusters", fontsize=17, weight="bold", color="#1F2937")
    fig.text(0.07, 0.925, "Relative average RNA expression (column-wise z-score; color) and detection fraction (size); n = 16,323", fontsize=10.5, color="#5B6775")
    cbar = fig.colorbar(sc, ax=ax, fraction=0.025, pad=0.015)
    cbar.set_label("Average expression", fontsize=9)
    for pct_ref in (25, 50, 75):
        ax.scatter([], [], s=8 + 180 * (pct_ref / 100.0) ** 0.9, color="#2F5D7E", edgecolors="white", label=f"{pct_ref}%")
    leg = ax.legend(title="Detected", frameon=False, bbox_to_anchor=(1.06, 0.40), loc="center left", labelspacing=1.0)
    leg.get_title().set_fontsize(9)
    fig.subplots_adjust(left=0.07, right=0.88, top=0.86, bottom=0.22)
    fig.savefig(target, dpi=300)
    plt.close(fig)


def plot_program_heatmap(target: Path) -> None:
    src = TAB / "atlas_CD8_state01_cluster_program_summary.csv"
    rows = read_csv_rows(src)
    programs = [
        "competing_lineage_contamination",
        "NK_like_boundary",
        "immediate_early_stress",
        "activation_HLAII",
        "IFN_response",
        "cycling",
        "cytotoxic_terminal",
        "GZMK_transitional",
        "activation_dysfunction_context",
        "memory_preserving_candidate",
        "naive_Tcm",
        "T_CD8_identity",
    ]
    display = {
        "competing_lineage_contamination": "Competing-lineage",
        "NK_like_boundary": "NK-like boundary",
        "immediate_early_stress": "Immediate-early / stress",
        "activation_HLAII": "Activation / HLA-II",
        "IFN_response": "IFN response",
        "cycling": "Cycling",
        "cytotoxic_terminal": "Cytotoxic / terminal",
        "GZMK_transitional": "GZMK transitional",
        "activation_dysfunction_context": "Activation / dysfunction context",
        "memory_preserving_candidate": "Memory-preserving candidate",
        "naive_Tcm": "Naive / Tcm",
        "T_CD8_identity": "T / CD8 identity",
    }
    score = {(r["program"], int(r["cluster"])): float(r["mean_score"]) for r in rows}
    matrix = np.array([[score.get((program, cluster), np.nan) for cluster in range(11)] for program in programs], dtype=float)

    fig, ax = plt.subplots(figsize=(10.4, 6.8))
    im = ax.imshow(matrix, cmap="Blues", vmin=0, vmax=1, aspect="auto")
    ax.set_xticks(range(11), range(11))
    ax.set_yticks(range(len(programs)), [display[p] for p in programs])
    ax.set_xlabel("Frozen cluster")
    ax.tick_params(length=0)
    for x in np.arange(-0.5, 11, 1):
        ax.axvline(x, color="white", linewidth=0.6)
    for y in np.arange(-0.5, len(programs), 1):
        ax.axhline(y, color="white", linewidth=0.6)
    ax.spines[:].set_visible(False)
    fig.text(0.16, 0.965, "Program evidence across the frozen CD8 partition", fontsize=17, weight="bold", color="#1F2937")
    fig.text(0.16, 0.925, "Relative mean program scores; 16,323 cells; no new partition or annotation", fontsize=10.5, color="#5B6775")
    cbar = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.02)
    cbar.set_label("Mean score", fontsize=9)
    fig.subplots_adjust(left=0.25, right=0.92, top=0.86, bottom=0.12)
    fig.savefig(target, dpi=300)
    plt.close(fig)


def main() -> None:
    sources = {
        "F2": FIG / "FigA_atlas_major_reviewed_v1_UMAP.png",
        "F3": TAB / "atlas_reviewed_v1_dataset_major_sample_summary.csv",
        "F4": FIG / "FigA_T_reviewed_v1_subtype_UMAP.png",
        "F5": FIG / "atlas_CD8_only_provisional_v1_UMAP_cluster.png",
        "F6": TAB / "atlas_CD8_only_provisional_v1_cluster_x_marker.csv",
        "F7": TAB / "atlas_CD8_state01_cluster_program_summary.csv",
        "F9": FIG / "atlas_CD8_target01_joint_program_overview.png",
    }
    missing = [str(p) for p in sources.values() if not p.exists()]
    if missing:
        raise FileNotFoundError("Missing reviewed figure/table input(s): " + "; ".join(missing))

    outputs = {
        "F2": OUT / "Fig01_whole_tissue_UMAP_reviewed_v1.png",
        "F3": OUT / "Fig02_dataset_major_composition_reviewed_v1.png",
        "F4": OUT / "Fig03_unified_T_UMAP_reviewed_v1.png",
        "F5": OUT / "Fig04_CD8_frozen_partition_UMAP.png",
        "F6": OUT / "Fig05_CD8_canonical_marker_dotplot.png",
        "F7": OUT / "Fig06_CD8_program_heatmap.png",
        "F9": OUT / "Fig07_CD8_candidate_program_overview.png",
    }

    polish_umap(
        sources["F2"],
        outputs["F2"],
        crop_right=1260,
        title="Coronary whole-tissue atlas | reviewed-v1 broad lineages",
        subtitle="262,773 cells · four primary datasets · mixed-lineage boundary labels retained for QC",
    )
    plot_composition(outputs["F3"])
    polish_umap(
        sources["F4"],
        outputs["F4"],
        crop_right=1285,
        title="Unified T-cell atlas | reviewed-v1 working labels",
        subtitle="49,783 cells · 15 subtype/state labels · cycling and IFN-high remain states",
    )
    replace_raster_header(
        sources["F5"],
        outputs["F5"],
        title="CD8-only atlas | frozen 11-cluster partition",
        subtitle="16,323 cells · resolution 0.6 · CD8_atlas_reviewed_partition_v1",
        header_height=105,
    )
    plot_cd8_dotplot(outputs["F6"])
    plot_program_heatmap(outputs["F7"])
    reframe_raster(
        sources["F9"],
        outputs["F9"],
        title="CD8 candidate evidence | multi-program comparison",
        subtitle="Candidate arms versus naive/Tcm, GZMK, cytotoxic/NK and state controls",
        crop_top=118,
        crop_bottom=48,
        footer_note="Reviewed evidence; candidate identity remains provisional and is not equivalent to stem-like, progenitor-like or Tpex.",
    )

    methods = {
        "F2": "cropped redundant legend; neutral header; mild contrast/sharpness only",
        "F3": "replotted existing reviewed sample-level summary; no recalculation",
        "F4": "cropped redundant legend; neutral header; mild contrast/sharpness only",
        "F5": "replaced historical provisional title only; plot body unchanged",
        "F6": "replotted existing reviewed cluster×marker table; larger labels and legends",
        "F7": "replotted existing reviewed cluster×program summary; concise labels",
        "F9": "replaced internal task/proposed-status header and footer only; plot body unchanged",
    }
    with LOG.open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["figure_id", "source", "source_sha256", "optimized_output", "output_sha256", "display_only_method", "scientific_semantics_changed"])
        for key in outputs:
            writer.writerow([key, str(sources[key]), sha256(sources[key]), str(outputs[key]), sha256(outputs[key]), methods[key], "FALSE"])

    print("ATLAS_REPORT01_FIGURE_POLISH_DONE")
    for key, path in outputs.items():
        with Image.open(path) as im:
            print(key, path.name, im.size, path.stat().st_size)


if __name__ == "__main__":
    main()
