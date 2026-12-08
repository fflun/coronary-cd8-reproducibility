# -*- coding: utf-8 -*-
"""生成面向江老师的极简学术风格（去 AI 味）16:9 更新版汇报 PPT（16 页）及配套 Word 复盘指南。

在 2026-11-27 13 页极简版基础上，严格保持“纯白底、无 KPI 框、无彩色胶囊、图占主画面 75%~85%、
底部 2 条精简事实、完整口语演讲备注”的统一风格，新增 3 页经两轮独立复核修订后的 v3 结果：
  - Slide 13: 6 套斑块 Bulk 队列 + 冠脉 26 例生态位核查（含 B1 15,973 CD8 修正分母）
  - Slide 14: 人冠脉 GeoMx 空间外膜 vs 斑块区域对比 + 6 标本基因集敏感性核查
  - Slide 15: Visium 4 张人冠脉/颈动脉切片分区 + 完整 4x5 空间区块均值置换敏感性核查
  - Slide 16: 更新版阶段现状、已排雷项与下一步请示（无虚高期刊/例数承诺）

严格写入独立目录 reports/江老师汇报_20261128_极简版/，不动任何历史封存及 11-27 目录。
"""

from pathlib import Path
import numpy as np
from PIL import Image
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.oxml import parse_xml
from pptx.oxml.ns import nsdecls
from pptx.util import Inches, Pt
import docx
from docx.shared import Pt as DocxPt, RGBColor as DocxRGB, Inches as DocxInches

ROOT = Path(r"C:\Users\CYZ20\Documents\单细胞测序")
OUT_DIR = ROOT / "reports" / "江老师汇报_20261128_极简版"
ASSETS = OUT_DIR / "slides_assets"
OUT_PPTX = OUT_DIR / "冠脉早期记忆样CD8研究进展与方向请示_20261128.pptx"
OUT_MD = OUT_DIR / "01_课题全流程通俗复盘与汇报指南_20261128.md"
OUT_DOCX = OUT_DIR / "01_课题全流程通俗复盘与汇报指南_20261128.docx"

# Source figures (read-only)
SRC_NEW01 = ROOT / "results/figures/冠脉大类与T细胞状态_20261127_v2/01_冠脉全组织与全量T细胞状态.png"
SRC_NEW02 = ROOT / "results/figures/冠脉大类与T细胞状态_20261127_v2/02_全量T细胞UMAP_C2单色高亮.png"
SRC_NEW03 = ROOT / "results/figures/冠脉大类与T细胞状态_20261127_v2/03_CD8内部六种状态.png"
SRC_FIG01 = ROOT / "results/figures/LUO_DISCOVERY_REFINEMENT_v1/Fig01_Module1_DualModality_Purification_C2a_C2b_and_4Stage_Trajectory.png"
SRC_FIG10 = ROOT / "reports/给老师检查的阶段汇报_20261124/figures_ppt_clean/Fig10_v2_RNA_Surrogate_Benchmark_and_Carotid_Independent_Protein.png"
SRC_FIG03 = ROOT / "reports/给老师检查的阶段汇报_20261124/figures_ppt_clean/Fig03_clean_layout_for_PPT.png"
SRC_FIG02 = ROOT / "results/figures/LUO_DISCOVERY_REFINEMENT_v1/Fig02_LiveCell_Surface_Surrogate_CD26_CD49f_LODO_and_Carotid_Validation.png"
SRC_FIG04 = ROOT / "results/figures/LUO_CLOSURE_ERRATA_v3/Fig04_v3_SingleCell_TCR_Clonal_Sharing_737_Official_STARTRAC_and_Paired_Plaque.png"
SRC_FIG07 = ROOT / "reports/给老师检查的阶段汇报_20261124/figures_ppt_clean/Fig07_clean_layout_for_PPT.png"
SRC_FIG08 = ROOT / "results/figures/LUO_CLOSURE_ERRATA_v3/Fig08_v3_MultiCohort_DoRothEA_Decoupler_TF_Regulon_Network.png"
SRC_FIG05 = ROOT / "results/figures/LUO_CLOSURE_ERRATA_v4/Fig05_v4_Observational_OXPHOS_Transcriptional_Score_CD127_and_Clean_KEGG.png"

# New v3 revised Bulk + Spatial figures (read-only)
SRC_V3_BULK = ROOT / "results/PLAQUE_BULK_AND_SPATIAL_REVISED_20261128_v3/figures/Fig1_Bulk6Cohorts_Revised_v3.png"
SRC_V3_GEOMX = ROOT / "results/PLAQUE_BULK_AND_SPATIAL_REVISED_20261128_v3/figures/Fig2_Coronary_GeoMx_Revised_v3.png"
SRC_V3_VISIUM = ROOT / "results/PLAQUE_BULK_AND_SPATIAL_REVISED_20261128_v3/figures/Fig3_Visium_Spatial_Revised_v3.png"

for p in [SRC_NEW01, SRC_NEW02, SRC_NEW03, SRC_FIG01, SRC_FIG10, SRC_FIG03,
          SRC_FIG02, SRC_FIG04, SRC_FIG07, SRC_FIG08, SRC_FIG05,
          SRC_V3_BULK, SRC_V3_GEOMX, SRC_V3_VISIUM]:
    assert p.exists(), f"Missing source image: {p}"

# Clean academic monochrome + subtle deep slate accent palette (identical to 11-27 minimal deck)
FONT = "Microsoft YaHei"
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
BLACK = RGBColor(0x11, 0x18, 0x27)
INK = RGBColor(0x2D, 0x37, 0x48)
MUTED = RGBColor(0x64, 0x74, 0x8B)
ACCENT = RGBColor(0x1E, 0x40, 0x6B)
RULE = RGBColor(0xE2, 0xE8, 0xF0)
ROW_ALT = RGBColor(0xF8, 0xFA, 0xFC)
TBL_HDR = RGBColor(0x1E, 0x3A, 0x5F)

TOTAL_SLIDES = 16


def tight_trim(im: Image.Image, pad: int = 16) -> Image.Image:
    arr = np.asarray(im.convert("RGB"))
    mask = (arr < 248).any(axis=2)
    ys = np.where(mask.any(axis=1))[0]
    xs = np.where(mask.any(axis=0))[0]
    if len(ys) == 0 or len(xs) == 0:
        return im
    y0 = max(0, int(ys[0]) - pad)
    y1 = min(arr.shape[0], int(ys[-1]) + 1 + pad)
    x0 = max(0, int(xs[0]) - pad)
    x1 = min(arr.shape[1], int(xs[-1]) + 1 + pad)
    return im.crop((x0, y0, x1, y1))


def crop_vertical(src: Path, dst: Path, y0: int, y1: int, pad: int = 14) -> Path:
    im = Image.open(src).convert("RGB")
    w, h = im.size
    sub = im.crop((0, max(0, y0), w, min(h, y1)))
    sub = tight_trim(sub, pad=pad)
    sub.save(dst, optimize=True)
    return dst


def build_fig07_niche_no_old_umap(src: Path, dst: Path) -> Path:
    im = Image.open(src).convert("RGB")
    arr = np.asarray(im)
    h, w, _ = arr.shape
    bot_slice = arr[1990:3420, :, :]
    col_density = (bot_slice < 245).any(axis=2).mean(axis=0)
    d_end = 1950 + int(np.argmin(col_density[1950:2650]))
    pB = tight_trim(im.crop((2850, 345, 4240, 1765)), pad=12)
    pC = tight_trim(im.crop((4250, 345, w, 1765)), pad=12)
    pD = tight_trim(im.crop((0, 1990, d_end, 3420)), pad=12)
    pF = tight_trim(im.crop((4540, 1990, w, 3420)), pad=12)

    gap_x, gap_y, row_h = 90, 75, 1350
    def scale_to_h(panel: Image.Image, target_h: int) -> Image.Image:
        nw = int(round(panel.width * target_h / panel.height))
        return panel.resize((nw, target_h), Image.Resampling.LANCZOS)

    pB_s, pC_s = scale_to_h(pB, row_h), scale_to_h(pC, row_h)
    pD_s, pF_s = scale_to_h(pD, row_h), scale_to_h(pF, row_h)
    w_top = pB_s.width + gap_x + pC_s.width
    w_bot = pD_s.width + gap_x + pF_s.width
    canvas_w = max(w_top, w_bot) + 40
    canvas_h = row_h * 2 + gap_y + 40
    canvas = Image.new("RGB", (canvas_w, canvas_h), (255, 255, 255))
    x_top0 = (canvas_w - w_top) // 2
    canvas.paste(pB_s, (x_top0, 20))
    canvas.paste(pC_s, (x_top0 + pB_s.width + gap_x, 20))
    x_bot0 = (canvas_w - w_bot) // 2
    canvas.paste(pD_s, (x_bot0, 20 + row_h + gap_y))
    canvas.paste(pF_s, (x_bot0 + pD_s.width + gap_x, 20 + row_h + gap_y))
    canvas.save(dst, optimize=True)
    return dst


def prepare_assets() -> dict:
    ASSETS.mkdir(parents=True, exist_ok=True)
    out = {}
    out["new01"] = crop_vertical(SRC_NEW01, ASSETS / "s03_coronary_8major_fullT.png", 285, 2212, pad=10)
    out["new02"] = crop_vertical(SRC_NEW02, ASSETS / "s04a_fullT_C2_highlight.png", 435, 2085, pad=10)
    out["new03"] = crop_vertical(SRC_NEW03, ASSETS / "s04b_pureCD8_6states.png", 430, 1826, pad=10)
    out["fig01"] = crop_vertical(SRC_FIG01, ASSETS / "s05_Fig01_C2a_C2b.png", 320, 3218, pad=12)
    out["fig10"] = crop_vertical(SRC_FIG10, ASSETS / "s06_Fig10_v2_RNA_carotid.png", 345, 3260, pad=12)
    out["fig03"] = crop_vertical(SRC_FIG03, ASSETS / "s07_Fig03_4coronary_RPCA.png", 295, 3280, pad=12)
    out["fig02"] = crop_vertical(SRC_FIG02, ASSETS / "s08_Fig02_surface_panel.png", 320, 3210, pad=12)
    out["fig04"] = crop_vertical(SRC_FIG04, ASSETS / "s09_Fig04_v3_TCR_paired.png", 340, 3255, pad=12)
    out["fig07"] = build_fig07_niche_no_old_umap(SRC_FIG07, ASSETS / "s10_Fig07_niche_BCDF.png")
    out["fig08"] = crop_vertical(SRC_FIG08, ASSETS / "s11_Fig08_v3_regulons.png", 310, 3315, pad=12)
    out["fig05"] = crop_vertical(SRC_FIG05, ASSETS / "s12_Fig05_v4_clinical.png", 340, 3305, pad=12)
    # New v3 figures: strip ONLY outer super-title/subtitle (and Fig1 bottom footnote rule)
    out["v3_bulk"] = crop_vertical(SRC_V3_BULK, ASSETS / "s13_v3_Bulk6_Niche.png", 365, 3180, pad=12)
    out["v3_geomx"] = crop_vertical(SRC_V3_GEOMX, ASSETS / "s14_v3_Coronary_GeoMx.png", 315, 3270, pad=12)
    out["v3_visium"] = crop_vertical(SRC_V3_VISIUM, ASSETS / "s15_v3_Visium_4Sections.png", 310, 3540, pad=12)
    return out


# ---------------- PPT Helpers ----------------

def disable_shadow(shape):
    shape.shadow.inherit = False
    spPr = shape._element.spPr
    for child in list(spPr):
        if child.tag.endswith("effectLst"):
            spPr.remove(child)
    spPr.append(parse_xml(f"<a:effectLst {nsdecls('a')}/>"))


def enable_cjk_kinsoku(paragraph):
    pPr = paragraph._p.get_or_add_pPr()
    pPr.set("eaLnBrk", "1")
    pPr.set("hangingPunct", "1")
    pPr.set("latinLnBrk", "0")


def style_run(run, text, size, color, bold=False):
    run.text = text
    run.font.name = FONT
    run.font.size = Pt(size)
    run.font.bold = bold
    run.font.color.rgb = color
    rPr = run._r.get_or_add_rPr()
    rPr.set("lang", "zh-CN")
    rPr.set("altLang", "en-US")
    for tag in ("ea", "latin"):
        for child in list(rPr):
            if child.tag.endswith(f"}}{tag}"):
                rPr.remove(child)
        rPr.append(parse_xml(f'<a:{tag} {nsdecls("a")} typeface="{FONT}"/>'))


def set_white_bg(slide):
    fill = slide.background.fill
    fill.solid()
    fill.fore_color.rgb = WHITE


def add_line(slide, x, y, w, h=0.012, color=RULE):
    shp = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(x), Inches(y), Inches(w), Inches(h))
    shp.fill.solid()
    shp.fill.fore_color.rgb = color
    shp.line.fill.background()
    disable_shadow(shp)
    return shp


def add_text(slide, x, y, w, h, text, size=13, color=INK, bold=False,
             align=PP_ALIGN.LEFT, valign=MSO_ANCHOR.TOP, line_spacing=1.24):
    tb = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.vertical_anchor = valign
    tf.margin_left = Inches(0.02)
    tf.margin_right = Inches(0.02)
    tf.margin_top = Inches(0.01)
    tf.margin_bottom = Inches(0.01)
    lines = text.split("\n")
    for i, line in enumerate(lines):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.alignment = align
        p.line_spacing = line_spacing
        if i < len(lines) - 1:
            p.space_after = Pt(3)
        enable_cjk_kinsoku(p)
        style_run(p.add_run(), line, size=size, color=color, bold=bold)
    return tb


def add_header_clean(slide, title, page_num, subtitle=None):
    set_white_bg(slide)
    add_text(slide, 0.55, 0.24, 11.4, 0.44, title, size=19.2, color=BLACK, bold=True, valign=MSO_ANCHOR.MIDDLE)
    if subtitle:
        add_text(slide, 10.8, 0.28, 1.98, 0.34, subtitle, size=10.0, color=MUTED,
                 align=PP_ALIGN.RIGHT, valign=MSO_ANCHOR.MIDDLE)
    add_line(slide, 0.55, 0.74, 12.23, 0.014, RULE)
    add_text(slide, 11.6, 7.12, 1.18, 0.24, f"{page_num} / {TOTAL_SLIDES}",
             size=9.5, color=MUTED, align=PP_ALIGN.RIGHT)


def add_bottom_facts(slide, lines, y=6.24):
    add_line(slide, 0.55, y - 0.08, 12.23, 0.010, RULE)
    tb = slide.shapes.add_textbox(Inches(0.55), Inches(y), Inches(12.23), Inches(0.88))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = Inches(0.01)
    for i, line in enumerate(lines):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.line_spacing = 1.20
        p.space_after = Pt(2.2)
        enable_cjk_kinsoku(p)
        style_run(p.add_run(), "• ", size=10.4, color=ACCENT, bold=True)
        style_run(p.add_run(), line, size=10.4, color=INK, bold=False)


def add_picture_fit(slide, img_path: Path, x, y, w, h):
    with Image.open(img_path) as im:
        iw, ih = im.size
    scale = min(w / iw, h / ih)
    pw, ph = iw * scale, ih * scale
    px = x + (w - pw) / 2
    py = y + (h - ph) / 2
    slide.shapes.add_picture(str(img_path), Inches(px), Inches(py), width=Inches(pw), height=Inches(ph))


def set_notes(slide, text):
    slide.notes_slide.notes_text_frame.text = text


def style_table(tbl, rows, col_widths, font_size=10.2, header_size=10.8):
    for ci, cw in enumerate(col_widths):
        tbl.columns[ci].width = Inches(cw)
    for ri, row in enumerate(rows):
        for ci, val in enumerate(row):
            cell = tbl.cell(ri, ci)
            cell.vertical_anchor = MSO_ANCHOR.MIDDLE
            cell.margin_left = Inches(0.09)
            cell.margin_right = Inches(0.09)
            cell.margin_top = Inches(0.05)
            cell.margin_bottom = Inches(0.05)
            cell.fill.solid()
            if ri == 0:
                cell.fill.fore_color.rgb = TBL_HDR
            elif ri % 2 == 1:
                cell.fill.fore_color.rgb = WHITE
            else:
                cell.fill.fore_color.rgb = ROW_ALT
            tf = cell.text_frame
            tf.word_wrap = True
            for li, line in enumerate(val.split("\n")):
                p = tf.paragraphs[0] if li == 0 else tf.add_paragraph()
                p.line_spacing = 1.15
                enable_cjk_kinsoku(p)
                style_run(
                    p.add_run(),
                    line,
                    size=header_size if ri == 0 else font_size,
                    color=WHITE if ri == 0 else (BLACK if ci == 0 else INK),
                    bold=(ri == 0 or ci == 0),
                )


def build_ppt():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    assets = prepare_assets()

    prs = Presentation()
    prs.slide_width = Inches(13.333)
    prs.slide_height = Inches(7.5)
    blank = prs.slide_layouts[6]

    # Slide 1: Cover
    s1 = prs.slides.add_slide(blank)
    set_white_bg(s1)
    add_line(s1, 0.85, 1.95, 0.07, 2.45, ACCENT)
    add_text(s1, 1.18, 1.90, 10.9, 1.55,
             "人冠状动脉早期记忆样 CD8 T 细胞的\n表型异质性、Bulk 核查与空间线索",
             size=32, color=BLACK, bold=True, line_spacing=1.22)
    add_text(s1, 1.18, 3.62, 10.0, 0.65,
             "课题阶段进展汇报与下一步方向请示（补充 Bulk 6 队列与空间转录组核查）",
             size=16.5, color=MUTED)
    add_line(s1, 1.18, 5.05, 10.6, 0.012, RULE)
    add_text(s1, 1.18, 5.26, 10.8, 1.25,
             "单细胞主队列：GSE314596 人冠脉血管壁（26 份样本，150,339 细胞，RNA + 表面蛋白）\n"
             "外部单细胞对照：另 4 套纯冠脉 RNA、2 套人颈动脉斑块、1 例升主动脉夹层 TCR\n"
             "本轮新增核查：6 套公开斑块 Bulk 队列 + 3 套人血管空间转录组（冠脉 GeoMx + 冠脉/颈动脉 Visium）\n"
             "汇报日期：2026 年 11 月 28 日",
             size=11.5, color=MUTED, line_spacing=1.42)
    set_notes(s1,
        "江老师您好，今天向您汇报人冠脉早期记忆样 CD8 T 细胞的全部阶段进展，除了之前收口的单细胞与蛋白结果外，"
        "本轮还把公开的 6 套斑块 Bulk 队列和 3 套人血管空间转录组都跑完并做了两轮独立复核。"
        "一句话先给结论：目前最扎实的主结果仍是 26 份人冠脉里的 C2 早期记忆样 CD8 群，以及群内用 CD69/CD95 蛋白拆出的 C2b（独立蛋白 CD45RO 20/21 更高）；"
        "新增的 Bulk 核查说明整块匀浆测不出比例偏移；新增的 2 例配对冠脉空间数据提示外膜侧的早期记忆相对效应评分更高，给了我们下一步去切片里直接验证的明确靶区。")

    # Slide 2: Background & Datasets (5 clean blocks)
    s2 = prs.slides.add_slide(blank)
    add_header_clean(s2, "研究背景与所用全部公开数据集", 2)
    add_text(s2, 0.55, 0.90, 12.23, 0.96,
             "背景：罗论文在人颈动脉（图 3.11）按 TCF7/CCR7/SELL/CD44 识别出早期记忆样 CD8 群，但在人冠脉（图 3.12）未见明显对应群。\n"
             "我们依次回答四个问题：① 人冠脉是否存在稳定的对应群（C2）及蛋白亚群（C2b）；② 其他冠脉/颈动脉单细胞能重复哪些特征；"
             "③ 公开斑块 Bulk 队列能否看到病变/预后差异；④ 公开空间转录组对外膜与斑块层位有何探索线索。",
             size=11.6, color=INK, line_spacing=1.32)
    rows_data = [
        ["数据模块与取材部位", "样本与细胞 / 斑点规模", "测序模态", "本研究用途与边界"],
        ["1. 冠脉主队列\nGSE314596（含外膜）", "26 份样本（5 供体 / 9 非缺血 / 12 缺血心衰）\n全组织 150,339；纯 CD8 15,973（含 188 ISG）",
         "scRNA-seq +\n200+ 表面蛋白", "核心主结果：全组织八大类、识别 C2、CD69/CD95 划出 C2b、独立 CD45RO 检验、RNA 模型与微环境"],
        ["2. 外部单细胞对照\n4 套纯冠脉 + 2 套颈动脉\n+ 1 例主动脉夹层 TCR", "4 套纯冠脉：3,029 纯 CD8；\n颈动脉：GSE159677（3 例）+ GSE253902（6 例蛋白）；\n主动脉夹层：GSE222318（N=1, 737 TCR）",
         "scRNA-seq /\n表面蛋白 /\nscTCR-seq", "验证跨队列冠脉 RNA 信号、6 例颈动脉独立蛋白呼应（CD127/CD26/CCR5）与单病变克隆共存旁证"],
        ["3. 新增：6 套斑块 Bulk\nGSE43292 / 100927 / 28829\n120521 / 163154 / 21545", "4 套病变对比 + 1 套缺配对号出血描述队列\n（43 段/24 例）+ 1 套术后随访（126 斑块/97 PBMC）",
         "芯片 / Bulk\nRNA-seq", "检验组织匀浆评分对基因与权重的敏感性，及与术后缺血事件是否有关联（不推断细胞迁入）"],
        ["4. 新增：3 套血管空间\nGSE277170 / 243179 /\n241346", "冠脉 GeoMx：2 例配对供体（外膜 20 vs 斑块 13 微区）；\nVisium FFPE：2 张冠脉 + 2 张颈动脉切片",
         "GeoMx WTA /\n10x Visium", "探索外膜侧与斑块/巨噬富集区的 RNA 表达差，为后续病理切片验证定靶区（非单细胞+蛋白同测）"],
    ]
    tbl_s2 = s2.shapes.add_table(5, 4, Inches(0.55), Inches(1.98), Inches(12.23), Inches(4.85)).table
    style_table(tbl_s2, rows_data, [2.45, 3.70, 1.48, 4.60], font_size=10.1, header_size=10.8)
    set_notes(s2,
        "这一页总览我们用到的全部四类公开数据。前两行是之前已经核完的单细胞数据，后两行是本轮新补的 6 套斑块 Bulk 队列和 3 套血管空间转录组。"
        "每一套数据能回答什么、不能回答什么，我们都提前划清楚了边界。")

    # Slide 3: Whole Coronary 8 Major + Full 40,655 T States
    s3 = prs.slides.add_slide(blank)
    add_header_clean(s3, "人冠脉全组织八大类与全量 T 细胞状态分布", 3, subtitle="GSE314596")
    add_picture_fit(s3, assets["new01"], 0.45, 0.84, 12.43, 5.22)
    add_bottom_facts(s3, [
        "左图（A）：150,339 个冠脉细胞归并为 8 个大类（WNN 坐标，分层绘出 41,285 点），T 细胞共 41,110 个，大类边界清楚。",
        "右图（B）：40,655 / 41,110（98.9%）个 T 细胞无下采样全量绘入（T 细胞独立 RNA 坐标），目标群 C2 占 5.3%（2,153 个），亚型未定 T 细胞占 6.2%（2,555 个）。",
    ])
    set_notes(s3,
        "先看全组织八大类，再放大看全部 4 万多个 T 细胞。右图没有下采样，红色目标群 C2 真实占比是 5.3%。"
        "因为图 B 是纯 RNA 坐标，早期记忆 CD8 和静息 CD4 共享整套记忆基因（TCF7/LEF1/CCR7/IL7R），所以在纯 RNA 图上靠在一起——下一页用表面蛋白把纯 CD8 剥出来就清楚了。")

    # Slide 4: C2 Highlight in Full T + Pure CD8 6 States
    s4 = prs.slides.add_slide(blank)
    add_header_clean(s4, "全 T 图中 C2 分布与蛋白纯化后 CD8 六种状态", 4, subtitle="GSE314596")
    add_text(s4, 0.55, 0.84, 5.90, 0.30, "A. 全量 T 细胞 RNA 图中 C2 的位置（40,655 点）", size=12.0, color=ACCENT, bold=True)
    add_text(s4, 6.80, 0.84, 5.98, 0.30, "B. 蛋白质控后 15,973 个纯 CD8 的六种状态", size=12.0, color=ACCENT, bold=True)
    add_picture_fit(s4, assets["new02"], 0.48, 1.18, 6.02, 4.88)
    add_line(s4, 6.64, 1.05, 0.010, 4.96, RULE)
    add_picture_fit(s4, assets["new03"], 6.78, 1.18, 6.06, 4.88)
    add_bottom_facts(s4, [
        "左图（A）：C2（2,153 个）80.9% 落在全 T 图上半区，逐细胞核验 CD8A/B RNA 100% 阳性、CD4 0%，仅因共享记忆基因与静息 CD4 在 RNA 图上重叠。",
        "右图（B）：结合 CD4/CD8 表面蛋白纯化为 15,973 个纯 CD8（六态含 188 个 ISG）后，C2 完整聚于左上角，按 CD69/CD95 蛋白拆为 C2a（1,449）与 C2b（704）。",
    ])
    set_notes(s4,
        "左图把其他 T 细胞压灰，可以看到 C2 集中分布；右图用表面蛋白去掉 CD4 后，15,973 个纯 CD8 单独画图，C2 聚在左上角。"
        "浅粉 C2a 和深红 C2b 在纯 RNA 坐标里相互穿插，说明单看 RNA 很难把它俩彻底切开，需要靠表面蛋白 CD69 和 CD95。")

    # Slide 5: C2 Protein Subtyping & Independent CD45RO Validation
    s5 = prs.slides.add_slide(blank)
    add_header_clean(s5, "核心主结果：C2 内 CD69⁺CD95⁺ 亚群（C2b）与独立蛋白 CD45RO 验证", 5, subtitle="GSE314596")
    add_picture_fit(s5, assets["fig01"], 0.45, 0.84, 12.43, 5.22)
    add_bottom_facts(s5, [
        "蛋白纯化剔除 684 个隐匿 CD4 混杂后保留 15,973 纯 CD8（C2 = 2,153，26/26 样本均有）；C2 内按 CD69、CD95 双阳划出 C2b（704），其余 1,449 为非双阳对照（750 双低 + 699 单阳）。",
        "关键独立验证：未参与分组的蛋白 CD45RO 在 20 / 21 份可配对冠脉中均为 C2b 更高（保留其独立读数地位，不将 C2b 改写为逐细胞三阳门）；拟时序呈 C2a < C2b < GZMK⁺ < PRF1⁺。",
    ])
    set_notes(s5,
        "这是整项课题最硬的主结果。先用蛋白去掉 684 个混进来的 CD4，再在 2,153 个 C2 里用 CD69 和 CD95 两个蛋白划出 704 个双阳 C2b。"
        "最关键的是，完全没参与切分的记忆蛋白 CD45RO，在 21 份可配对冠脉里有 20 份都是 C2b 更高——这说明 C2b 不是人为硬画的阈值，而是跨供者真实存在的蛋白表型差异。"
        "注意写作时保留 CD45RO 作为独立读数，不把 C2b 改成三阳门。")

    # Slide 6: 41-Gene RNA Benchmark & Carotid Independent Protein Check
    s6 = prs.slides.add_slide(blank)
    add_header_clean(s6, "41 基因 RNA 识别实测与 6 例颈动脉独立蛋白呼应", 6, subtitle="冠脉 + 颈动脉")
    add_picture_fit(s6, assets["fig10"], 0.45, 0.84, 12.43, 5.22)
    add_bottom_facts(s6, [
        "冠脉留一供者验证（A–B）：41 基因认 C2 命中 82.1%、找回 80.7%；全 CD8 认 C2b 命中 24.1%（472/1,956）、找回 67.0%，C2 内 AUC = 0.701。",
        "6 例颈动脉独立蛋白检验（C–D，已完成）：冻结不含 IL7R/DPP4/CCR5 的 R6 模型取各患者前 10%（136 细胞），6/6 呈 CD127↑（P=2.2e-4）、CD26↑（P=0.0027）、CCR5↓（P=0.0051）；CD69 非零仅 23.3%。",
    ])
    set_notes(s6,
        "这一页说明没有蛋白时 RNA 能做到哪一步，以及颈动脉能不能重复。冠脉里 RNA 认 C2 大群很准（82.1%），但抠里面的 C2b 容易混进同簇 C2a（命中 24.1%），说明测蛋白确实带来增量。"
        "在 6 例外部颈动脉斑块中，用去掉 IL7R、DPP4、CCR5 的冠脉模型排各患者前 10%，6 个患者全部一致呈现 CD127 更高、CD26 更高、CCR5 更低；而颈动脉 CD69 蛋白检出很稀疏，所以只报重复了部分早期记忆蛋白特征，不推断颈动脉 C2b 比例。")

    # Slide 7: 4 External Pure Coronary RNA Cohorts
    s7 = prs.slides.add_slide(blank)
    add_header_clean(s7, "另 4 套纯冠脉壁 / 斑块 RNA 整合验证（3,029 纯 CD8）", 7, subtitle="4 套外部冠脉")
    add_picture_fit(s7, assets["fig03"], 0.45, 0.84, 12.43, 5.22)
    add_bottom_facts(s7, [
        "4 套独立冠脉共 3,029 纯 CD8：Seurat RPCA 整合后混合熵 0.07 → 0.51，共同贡献至低杀伤簇 RPCA_C6（197 细胞：76/51/45/25，GZMB 5%）。",
        "方法敏感性：197 细胞按罗方法迁移回查，76 归早期记忆样、89 归 GZMK⁺、32 归杀伤态；GSE184073 急/稳斑块每组仅 1 混池，仅作描述。",
    ])
    set_notes(s7,
        "另外 4 套纯冠脉单细胞数据合并后，都能共同聚出 197 个低杀伤早期记忆样细胞，说明不是主队列独有的现象；但换用不同整合方法后一部分细胞会归到 GZMK+ 过渡态，因此作为外部 RNA 辅助证据。")

    # Slide 8: Live-Cell Surface Antibody Panel
    s8 = prs.slides.add_slide(blank)
    add_header_clean(s8, "面向活细胞分选的表面抗体组合筛选", 8, subtitle="冠脉 + 颈动脉")
    add_picture_fit(s8, assets["fig02"], 0.45, 0.84, 12.43, 5.22)
    add_bottom_facts(s8, [
        "不含 CD69/CD95 的 6 抗组合（CD127⁺ CD26⁺ CD49f⁺ CD62L⁺ CCR5⁻ PD-1⁻）在冠脉全 CD8 中留一识别 C2 的 AUC = 0.938。",
        "在 C2 内部区分 C2b 与其余 C2：仅用上述 6 个非定义抗体留一 AUROC = 0.789（AUPRC = 0.620）；加回定义门 CD69、CD95 后为 0.970。",
    ])
    set_notes(s8,
        "如果将来有新鲜标本需要分选活细胞做功能实验，TCF7 在核内没法直接活选，我们筛出了这套 6 个表面抗体候选组合，不用 CD69/CD95 认 C2 的留一 AUC 为 0.938。")

    # Slide 9: Carotid Paired Core & Aortic Dissection TCR
    s9 = prs.slides.add_slide(blank)
    add_header_clean(s9, "颈动脉斑块分区配对与主动脉夹层 TCR 克隆共享（旁证）", 9, subtitle="跨血管旁证")
    add_picture_fit(s9, assets["fig04"], 0.45, 0.84, 12.43, 5.22)
    add_bottom_facts(s9, [
        "颈动脉分区配对（GSE159677，3 例同体，D–E）：钙化斑块核心 CD8 的 TCF7 检出率均高于自身邻近血管壁（7.0 vs 3.3%、9.3 vs 8.6%、15.6 vs 11.2%）。",
        "主动脉夹层 TCR（GSE222318，N=1，737 纯 CD8，A–C）：47/56 扩增克隆同时含记忆态与杀伤态（置换期望 53.75，P = 0.967，仅观察到共存，不推断分化方向）。",
    ])
    set_notes(s9,
        "两项窄范围旁证：3 例颈动脉斑块核心的 TCF7 检出率高于同体邻近血管；1 例主动脉夹层里看到同一 TCR 克隆可以同时包含早期记忆和杀伤细胞，但置换检验 P=0.967 且并非动脉粥样硬化，不外推斑块内分化。")

    # Slide 10: Microenvironment Candidate Niche
    s10 = prs.slides.add_slide(blank)
    add_header_clean(s10, "全冠脉 15 万细胞微环境构成与候选配受体信号", 10, subtitle="GSE314596")
    add_picture_fit(s10, assets["fig07"], 0.45, 0.84, 12.43, 5.22)
    add_bottom_facts(s10, [
        "输入信号候选（图 C）：淋巴管内皮、成纤维细胞与血管内皮高表达 IL7、CCL21、CXCL12，与 C2b 受体配对（20–26/26 例动脉检出）。",
        "输出信号分化（图 D、F）：C2b 偏好表达 FLT3L、CD40LG、XCL1 指向 cDC1，而杀伤态转向 IFNG、CCL5 指向巨噬细胞（纯转录候选，空间接触待切片验证）。",
    ])
    set_notes(s10,
        "在 15 万全冠脉细胞里看配受体线索：成纤维和淋巴管内皮表达 IL7、CCL21、CXCL12 与 C2b 对应，而杀伤态主要指向巨噬细胞。这也直接启发了后面去空间数据里看外膜 CCL21 和斑块巨噬区。")

    # Slide 11: Upstream TF Regulons
    s11 = prs.slides.add_slide(blank)
    add_header_clean(s11, "跨血管队列的上游转录因子调控子趋势", 11, subtitle="DoRothEA ULM")
    add_picture_fit(s11, assets["fig08"], 0.45, 0.84, 12.43, 5.22)
    add_bottom_facts(s11, [
        "冠脉 6 态（图 A–C）：沿 C2a → C2b → GZMK⁺ → PRF1⁺ 轴线，FOXO1、MYC、LEF1、RUNX3 活性递减，IRF1、TBX21、PRDM1 递升；另 4 套纯冠脉方向一致（图 E）。",
        "6 例颈动脉斑块配对验证（图 F）：大方向一致，271 项多重校正后仅 RUNX3 达 FDR < 0.05（FDR = 0.018，属候选机制线索）。",
    ])
    set_notes(s11,
        "上游转录因子趋势一致，6 例颈动脉严格多重校正后只有 RUNX3 通过 0.05，作为候选线索保留。")

    # Slide 12: Exploratory Clinical Clues in Single-Cell
    s12 = prs.slides.add_slide(blank)
    add_header_clean(s12, "冠脉主队列临床分组与代谢通路的探索性分析", 12, subtitle="GSE314596")
    add_picture_fit(s12, assets["fig05"], 0.45, 0.84, 12.43, 5.22)
    add_bottom_facts(s12, [
        "供体（5）、非缺血（9）、缺血心衰（12）三组 C2 中位占比 11.8% / 14.4% / 10.7%（P = 0.921）；心衰 C2b CD127 低于供体（供体仅 n=4，心衰内与 LVEF r = 0.062）。",
        "心衰内既往心梗与 OXPHOS 评分呈负向趋势，剔除 4 份无法唯一匹配样本后仅余 4 例心梗（C2 / C2b 校正 P = 0.056 / 0.160），样本量不足以下临床定论。",
    ])
    set_notes(s12,
        "在 26 例冠脉单细胞里按心衰病因分组，C2 比例没有差异（P=0.921）；心梗亚组唯一匹配后只剩 4 个人，临床关联检验力不够。所以我们紧接着去查了 6 套公开斑块 Bulk 队列和 3 套空间转录组。")

    # =========================================================================
    # NEW Slide 13: Bulk 6 Cohorts + Coronary 26 Niche (v3 Revised)
    # =========================================================================
    s13 = prs.slides.add_slide(blank)
    add_header_clean(s13, "新增补充（一）：6 套斑块 Bulk 队列与冠脉 26 例生态位核查", 13, subtitle="v3 复核版")
    add_picture_fit(s13, assets["v3_bulk"], 0.45, 0.84, 12.43, 5.22)
    add_bottom_facts(s13, [
        "组织匀浆评分对基因与权重敏感（图 A–C）：6 队列回答不同问题，平衡评分 T25 与两版 E2 均无稳定偏移；GSE163154（43 段/24 例缺配对号）仅示方向；GSE21545 随访未检出缺血事件关联（斑块 P=0.936）。",
        "冠脉 26 例全组织生态位（图 D）：补齐 188 个 CD8_ISG（总 CD8 分母 15,973；20 类非 CD8 组分和为分母）后，80 项相关最小 BH-FDR = 0.089，均未通过 0.05。",
    ])
    set_notes(s13,
        "这页开始是本轮新补的验证。我们先把 6 套公开人斑块 Bulk 数据全部测了一遍，想看病变加重或术后发生缺血事件时 C2 信号有没有变化。"
        "结果很清楚：第一，旧的 41 基因原始打分看着往下掉，但换成正负权重平衡后的 T25 或两版 7 基因平衡分 E2，各个队列都没有稳定偏移，说明整块组织匀浆对基因选法和权重很敏感；"
        "第二，多个病变队列里早期记忆和杀伤两套 RNA 信号其实是同步升高的，126 例颈动脉斑块术后随访（GSE21545）也没看到评分和缺血事件有关（P=0.936）；"
        "第三，26 例冠脉单细胞内部把 CD8 分母补齐到 15,973 后，80 项生态位比例相关也都未过 0.05（最小 FDR=0.089）。结论就是：把整段血管打碎匀浆，看不出 C2 相对比例变化。")

    # =========================================================================
    # NEW Slide 14: Coronary GeoMx Spatial + 6-Specimen Sensitivity (v3 Revised)
    # =========================================================================
    s14 = prs.slides.add_slide(blank)
    add_header_clean(s14, "新增补充（二）：人冠脉 GeoMx 空间外膜与斑块区域对比", 14, subtitle="GSE277170")
    add_picture_fit(s14, assets["v3_geomx"], 0.45, 0.84, 12.43, 5.22)
    add_bottom_facts(s14, [
        "2 例同供体双层取材冠脉（S461591 + S461588，外膜 20 vs 斑块 13 微区）：外膜侧 T25 两例均高（+0.30 / +0.39，供体 FE 名义 P=0.021、签名组 FDR=0.075），外膜 CCL21 更高（单基因组 FDR=0.035）。",
        "跨 6 个空间标本中，T25 均指向外膜侧较高（2 张浅测序 Visium 仅 +0.014/+0.023），而 E2 换 7 基因版本后 3/6 变号（图 C）；CD45⁺CD4⁻ 仅 1 例配对且含其他免疫细胞，仅作单供体描述（图 F）。",
    ])
    set_notes(s14,
        "既然整块匀浆把外膜和斑块混在一起看不出差别，我们接着查了保留组织位置的人冠脉 GeoMx 空间转录组（GSE277170）。"
        "里面有 2 位供体同时取到了外膜和斑块微区：解剖正对照很干净，斑块富集 SPP1/TREM2，外膜富集 DCN 和归巢因子 CCL21（单基因组 FDR=0.035）；"
        "两位供体的外膜侧 T25 评分（早期记忆减效应程序）都比斑块高（+0.30 和 +0.39，供体固定效应名义 P=0.021、签名组 FDR=0.075）。"
        "我们也如实做了敏感性核查：7 基因简化分 E2 换一版基因列表就会有 3/6 标本变号，只有 T25 在 6 个标本里方向都朝外膜侧偏高；"
        "另外 CD45+CD4- 只有 1 位供体两侧有取材，而且包含 NK/髓系，所以我们不引 P 值、也不宣称已经定位到 C2b，只把它当成“值得优先去外膜看切片”的探索线索。")

    # =========================================================================
    # NEW Slide 15: Visium 4 Sections + Intact 4x5 Block-Mean Sensitivity (v3 Revised)
    # =========================================================================
    s15 = prs.slides.add_slide(blank)
    add_header_clean(s15, "新增补充（三）：Visium 4 张血管切片分区与完整区块核查", 15, subtitle="冠脉 + 颈动脉")
    add_picture_fit(s15, assets["v3_visium"], 0.45, 0.84, 12.43, 5.22)
    add_bottom_facts(s15, [
        "4 张 FFPE 切片按结构/巨噬基因划出外膜样、中膜样与巨噬富集区；改用完整非空 4×5 空间区块均值逐块置换（B=9,999）后，颈动脉切片 2 巨噬邻域杀伤程序仍为正（EffCyto7_B r=+0.607, 名义 P=0.0072）。",
        "冠脉切片 2 的 T25-外膜邻域关联在完整区块均值核查下由斑点 r=+0.281 降至 +0.082（P=0.733），对统计单位敏感，不作稳健邻域显著性引用；Visium 无单细胞蛋白分辨率。",
    ])
    set_notes(s15,
        "再看 4 张 10x Visium 动脉切片（2 张冠脉、2 张颈动脉）。因为相邻斑点互相共享邻居，直接算斑点相关会夸大显著性，我们按独立复核意见把每张切片切成完整非空 4×5 区块，按区块均值做 9,999 次逐块置换。"
        "结果分得非常清楚：颈动脉第 2 张切片里，巨噬细胞标志富集区偏向杀伤程序（EffCyto7_B 区块均值 r=+0.607，名义 P=0.0072；T25 r=-0.453，P=0.053），值得保留为探索线索；"
        "而冠脉第 2 张切片的外膜邻域关联一换成完整区块均值就掉到 r=+0.082（P=0.733），对统计单位很敏感，所以我们如实收紧，不把冠脉这张 Visium 当作稳健邻域证据。")

    # =========================================================================
    # Slide 16: Updated Status & Realistic Next Steps for Prof. Jiang
    # =========================================================================
    s16 = prs.slides.add_slide(blank)
    add_header_clean(s16, "阶段总结、已明确边界与下一步请示", 16)
    add_text(s16, 0.55, 0.90, 12.23, 1.08,
             "主结果已扎实：26 份人冠脉均检出早期记忆样 CD8（C2）；CD69/CD95 划出的 C2b 在 20/21 份配对冠脉中独立蛋白 CD45RO 更高；6 例颈动脉排除 IL7R 后重复 CD127↑/CD26↑/CCR5↓（6/6）。\n"
             "新增摸底边界清楚：6 套 Bulk 表明整块匀浆测不出稳健比例偏移（随访亦无关联）；2 例配对冠脉 GeoMx 提示外膜侧 T25 与 CCL21 较高、颈动脉 Visium S2 提示巨噬区偏向杀伤，均属探索线索，尚未证实 C2b 富集在外膜。",
             size=11.1, color=INK, line_spacing=1.34)

    dir_rows = [
        ["推进事项", "具体内容与设计要点", "能回答什么问题 / 现实边界"],
        ["1. 现在即可启动：\n撰写核心表型文稿",
         "以人冠脉 C2/C2b 跨模态表型（保留 CD45RO 独立验证读数）、RNA 识别实测、6 例颈动脉独立蛋白呼应及 Bulk/空间审校为主线整理正文与图件。",
         "不依赖新标本即可把已核平的数据落成完整表型研究初稿；若无湿实验，则如实将空间定位与干性功能标为待验证问题。"],
        ["2. 向江老师请示的核心问题：\n人冠脉双层切片原位验证",
         "先盘点组内或合作临床有没有【同一患者、同时保留外膜和斑块、病理边界清楚】的人冠脉切片（颈动脉单列作跨血管验证）。\n若有材料：预先定好病理区域与染色门（CD8 + TCF7 + CD69 + CD95 + CD45RO），同患者内同时记录【单位面积目标细胞数】与【占总 CD8 比例】。",
         "直接验证空间线索究竟对应 C2/C2b 的真实分布差异，还是周围其他细胞与杀伤程序的变化；即使两层最终无差异，也能给出明确答案。\n注：所需例数需结合每例可用 CD8 数和个体差异评估，且一次横断面染色不能证明长期驻留或自我更新。"],
        ["3. 远期功能拓展（视立项决定）：\n流式分选或小鼠模型",
         "仅在原位定位明确、且课题组决定长期深挖机制时再启动：用已筛出的表面抗体面板做活细胞分选（存活/增殖/分化），或在动脉粥样硬化小鼠中检验驻留与分化功能。",
         "真正回答“是否具备干性自我更新、是否持续补充斑块效应 T 细胞及对斑块进展的因果作用”；周期较长，待老师定夺。"],
    ]
    tbl_s16 = s16.shapes.add_table(4, 3, Inches(0.55), Inches(2.12), Inches(12.23), Inches(4.78)).table
    style_table(tbl_s16, dir_rows, [2.55, 5.28, 4.40], font_size=10.3, header_size=11.0)
    set_notes(s16,
        "江老师，以上就是加上 Bulk 和空间核查之后的完整进展。现在整体脉络已经很清楚：主结果是人冠脉里的 C2 和 C2b 蛋白表型，这一块已经够扎实，我可以先开始起草表型部分的文稿。"
        "新增的 2 例配对冠脉空间数据给了我们一个很具体的下一步问题，想重点请示您：咱们课题组或合作临床手头有没有同一患者、同时保留外膜和斑块、病理位置清楚的人冠脉切片？"
        "如果有材料，我们可以先按同患者直接数外膜和斑块的单位面积细胞数和占总 CD8 比例，先把空间分布这道题做实；如果暂时没有，我们就先按严谨的人冠脉表型和跨平台核查来收口成文。请老师把关指导，谢谢！")

    prs.save(str(OUT_PPTX))
    print(f"[PPTX v3] SAVED: {OUT_PPTX} ({OUT_PPTX.stat().st_size:,} bytes, {len(prs.slides)} slides)")


def build_docx_from_md():
    if not OUT_MD.exists():
        print("[DOCX] Markdown not found yet, skipping:", OUT_MD)
        return
    text = OUT_MD.read_text(encoding="utf-8")
    doc = docx.Document()
    for sec in doc.sections:
        sec.top_margin = DocxInches(0.85)
        sec.bottom_margin = DocxInches(0.85)
        sec.left_margin = DocxInches(0.90)
        sec.right_margin = DocxInches(0.90)
    normal = doc.styles["Normal"]
    normal.font.name = "Microsoft YaHei"
    normal.font.size = DocxPt(10.5)

    lines = text.splitlines()
    i = 0
    while i < len(lines):
        ln = lines[i].rstrip()
        if not ln.strip():
            i += 1
            continue
        if ln.startswith("# "):
            p = doc.add_heading(ln[2:].strip(), level=1)
            for r in p.runs:
                r.font.name = "Microsoft YaHei"
                r.font.color.rgb = DocxRGB(0x11, 0x18, 0x27)
        elif ln.startswith("## "):
            p = doc.add_heading(ln[3:].strip(), level=2)
            for r in p.runs:
                r.font.name = "Microsoft YaHei"
                r.font.color.rgb = DocxRGB(0x1E, 0x40, 0x6B)
        elif ln.startswith("### "):
            p = doc.add_heading(ln[4:].strip(), level=3)
            for r in p.runs:
                r.font.name = "Microsoft YaHei"
                r.font.color.rgb = DocxRGB(0x1E, 0x40, 0x6B)
        elif ln.startswith("|") and i + 1 < len(lines) and lines[i + 1].strip().startswith("|---"):
            tbl_lines = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                tbl_lines.append(lines[i].strip())
                i += 1
            rows = []
            for tl in tbl_lines:
                if set(tl.replace("|", "").replace("-", "").replace(":", "").strip()) == set():
                    continue
                rows.append([c.strip().replace("<br>", "\n") for c in tl.strip("|").split("|")])
            if rows:
                t = doc.add_table(rows=len(rows), cols=len(rows[0]))
                t.style = "Table Grid"
                for ri, row in enumerate(rows):
                    for ci, val in enumerate(row):
                        cell = t.cell(ri, ci)
                        cell.text = val.replace("**", "").replace("`", "")
                        for p in cell.paragraphs:
                            for r in p.runs:
                                r.font.name = "Microsoft YaHei"
                                r.font.size = DocxPt(9.5)
                                if ri == 0:
                                    r.bold = True
            continue
        elif ln.startswith("> "):
            p = doc.add_paragraph()
            p.paragraph_format.left_indent = DocxInches(0.25)
            r = p.add_run(ln[2:].replace("**", "").replace("`", ""))
            r.font.name = "Microsoft YaHei"
            r.font.size = DocxPt(10.0)
            r.font.color.rgb = DocxRGB(0x1E, 0x40, 0x6B)
        elif ln.startswith("---"):
            pass
        else:
            clean = ln.replace("**", "").replace("`", "")
            if clean.lstrip().startswith("- "):
                p = doc.add_paragraph(clean.lstrip()[2:], style="List Bullet")
            else:
                p = doc.add_paragraph(clean)
            for r in p.runs:
                r.font.name = "Microsoft YaHei"
                r.font.size = DocxPt(10.5)
        i += 1
    doc.save(str(OUT_DOCX))
    print(f"[DOCX] SAVED: {OUT_DOCX} ({OUT_DOCX.stat().st_size:,} bytes)")


if __name__ == "__main__":
    build_ppt()
    build_docx_from_md()
