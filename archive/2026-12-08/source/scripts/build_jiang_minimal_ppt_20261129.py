# -*- coding: utf-8 -*-
"""生成面向江老师的极简学术风格（去 AI 味）16:9 完整复核版汇报 PPT（18 页）及配套 Word 复盘指南。

在 2026-11-28 16 页极简版基础上，严格保持“纯白底、无 KPI 框、无彩色胶囊、图占主画面 75%~85%、
底部 2 条精简事实、完整口语演讲备注”的统一风格，新增 2 页经独立复核勘误与去混杂验证的结果：
  - Slide 16: 同患者“动脉斑块 vs 外周血”配对对比（跨冠脉+颈动脉 9 例）与 6 例斑块多患者 TCR
  - Slide 17: 独立复核去混杂核查——控测序深度与初始/记忆状态后的真实边界（含邻近亚群对照）
  - Slide 18: 更新版阶段总结、已排雷项、文章定位评估与下一步向江老师请示的明确问题

严格写入独立目录 reports/江老师汇报_20261129_完整复核版/，不动任何历史封存及 11-27/11-28 目录。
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
OUT_DIR = ROOT / "reports" / "江老师汇报_20261129_完整复核版"
ASSETS = OUT_DIR / "slides_assets"
OUT_PPTX = OUT_DIR / "冠脉早期记忆样CD8研究进展与方向请示_20261129.pptx"
OUT_MD = OUT_DIR / "01_课题全流程通俗复盘与汇报指南_20261129.md"
OUT_DOCX = OUT_DIR / "01_课题全流程通俗复盘与汇报指南_20261129.docx"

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
SRC_V3_BULK = ROOT / "results/PLAQUE_BULK_AND_SPATIAL_REVISED_20261128_v3/figures/Fig1_Bulk6Cohorts_Revised_v3.png"
SRC_V3_GEOMX = ROOT / "results/PLAQUE_BULK_AND_SPATIAL_REVISED_20261128_v3/figures/Fig2_Coronary_GeoMx_Revised_v3.png"
SRC_V3_VISIUM = ROOT / "results/PLAQUE_BULK_AND_SPATIAL_REVISED_20261128_v3/figures/Fig3_Visium_Spatial_Revised_v3.png"

# New 2026-11-29 audit-proof paired Blood vs Plaque + Deconfounded figures (read-only)
SRC_S16_PAIRED = ROOT / "results/PAIRED_BLOOD_PLAQUE_DECONFOUNDED_20261129_v2/figures/Fig_Slide16_Paired_AuditProof_v2.png"
SRC_S17_DECONF = ROOT / "results/PAIRED_BLOOD_PLAQUE_DECONFOUNDED_20261129_v2/figures/Fig_Deconfounded_C2b_Audit_v2.png"

for p in [SRC_NEW01, SRC_NEW02, SRC_NEW03, SRC_FIG01, SRC_FIG10, SRC_FIG03,
          SRC_FIG02, SRC_FIG04, SRC_FIG07, SRC_FIG08, SRC_FIG05,
          SRC_V3_BULK, SRC_V3_GEOMX, SRC_V3_VISIUM, SRC_S16_PAIRED, SRC_S17_DECONF]:
    assert p.exists(), f"Missing source image: {p}"

FONT = "Microsoft YaHei"
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
BLACK = RGBColor(0x11, 0x18, 0x27)
INK = RGBColor(0x2D, 0x37, 0x48)
MUTED = RGBColor(0x64, 0x74, 0x8B)
ACCENT = RGBColor(0x1E, 0x40, 0x6B)
RULE = RGBColor(0xE2, 0xE8, 0xF0)
ROW_ALT = RGBColor(0xF8, 0xFA, 0xFC)
TBL_HDR = RGBColor(0x1E, 0x3A, 0x5F)

TOTAL_SLIDES = 18


def tight_trim(im: Image.Image, pad: int = 14) -> Image.Image:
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


def crop_vertical(src: Path, dst: Path, y0: int, y1: int, pad: int = 12) -> Path:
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
    out["v3_bulk"] = crop_vertical(SRC_V3_BULK, ASSETS / "s13_v3_Bulk6_Niche.png", 365, 3180, pad=12)
    out["v3_geomx"] = crop_vertical(SRC_V3_GEOMX, ASSETS / "s14_v3_Coronary_GeoMx.png", 315, 3270, pad=12)
    out["v3_visium"] = crop_vertical(SRC_V3_VISIUM, ASSETS / "s15_v3_Visium_4Sections.png", 310, 3540, pad=12)
    # New Slide 16 & Slide 17 assets
    out["s16_paired"] = crop_vertical(SRC_S16_PAIRED, ASSETS / "s16_Paired_Blood_Plaque_TCR.png", 0, 2760, pad=12)
    out["s17_deconf"] = crop_vertical(SRC_S17_DECONF, ASSETS / "s17_Deconfounded_C2b_v2.png", 255, 2040, pad=12)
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
    add_text(slide, 0.55, 0.24, 11.4, 0.44, title, size=19.0, color=BLACK, bold=True, valign=MSO_ANCHOR.MIDDLE)
    if subtitle:
        add_text(slide, 10.6, 0.28, 2.18, 0.34, subtitle, size=9.8, color=MUTED,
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
        style_run(p.add_run(), "• ", size=10.2, color=ACCENT, bold=True)
        style_run(p.add_run(), line, size=10.2, color=INK, bold=False)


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


def style_table(tbl, rows, col_widths, font_size=9.8, header_size=10.4):
    for ci, cw in enumerate(col_widths):
        tbl.columns[ci].width = Inches(cw)
    for ri, row in enumerate(rows):
        for ci, val in enumerate(row):
            cell = tbl.cell(ri, ci)
            cell.vertical_anchor = MSO_ANCHOR.MIDDLE
            cell.margin_left = Inches(0.08)
            cell.margin_right = Inches(0.08)
            cell.margin_top = Inches(0.04)
            cell.margin_bottom = Inches(0.04)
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
                p.line_spacing = 1.14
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
    add_line(s1, 0.85, 1.75, 0.07, 2.55, ACCENT)
    add_text(s1, 1.18, 1.70, 10.9, 1.55,
             "人冠状动脉早期记忆样 CD8 T 细胞的\n表型异质性、跨队列核查与实验请示",
             size=31, color=BLACK, bold=True, line_spacing=1.22)
    add_text(s1, 1.18, 3.45, 10.6, 0.65,
             "课题阶段完整汇报（含 Bulk、空间转录组及同患者“斑块 vs 外周血”去混杂复核）",
             size=15.8, color=MUTED)
    add_line(s1, 1.18, 4.78, 10.8, 0.012, RULE)
    add_text(s1, 1.18, 4.98, 11.0, 1.65,
             "主队列：GSE314596 人冠脉血管壁（26 份样本，150,339 细胞，scRNA-seq + 200+ 表面蛋白）\n"
             "外部单细胞对照：另 4 套纯冠脉 RNA、2 套人颈动脉斑块、1 例升主动脉夹层 TCR\n"
             "Bulk 与空间核查：6 套斑块 Bulk 队列 + 3 套空间转录组（GeoMx / Visium；另预查 Xenium 缺核基因已排除）\n"
             "本轮最新补充：2 套同患者“动脉斑块 vs 外周血”配对队列（冠脉 3 对 + 颈动脉 6 对及多患者 TCR）与去混杂复核\n"
             "汇报日期：2026 年 11 月 29 日",
             size=11.0, color=MUTED, line_spacing=1.40)
    set_notes(s1,
        "江老师您好，今天向您汇报人冠脉早期记忆样 CD8 T 细胞的全部阶段进展。这套材料已经完成了全部公开生信资源的摸底和多轮独立复核："
        "一句话先亮底牌：最硬的主发现仍是 26 例人冠脉 CITE-seq 里拆出的 C2a/C2b 蛋白异质性（独立蛋白 CD45RO 20/21 更高）；"
        "外部补完 Bulk、空间和同人配对“斑块 vs 外周血”后，确认了血液与斑块在早期 CD8 组成和归巢基因（SELL 8/8 降）上存在明确差异，"
        "但纯 RNA 公开数据已经挖到天花板，无法直接证明斑块局部诱导 C2b 蛋白或关联临床事件——今天想重点请示您课题定位及是否补人体蛋白/切片验证。")

    # Slide 2: Background & All Datasets (6-row compact table)
    s2 = prs.slides.add_slide(blank)
    add_header_clean(s2, "研究背景与所用全部公开数据集（五类摸底）", 2)
    add_text(s2, 0.55, 0.86, 12.23, 0.84,
             "背景：罗论文在人颈动脉（图 3.11）按 TCF7/CCR7/SELL/CD44 识别出早期记忆样 CD8 群，但在人冠脉（图 3.12）未见明显对应群。\n"
             "我们围绕五类公开数据依次核实：① 冠脉是否存在 C2 及蛋白亚群 C2b；② 外部冠脉/颈动脉单细胞能重复什么；③ Bulk 与空间能否见临床或层位差异；"
             "④ 同人配对“斑块 vs 外周血”在控测序深度与细胞状态后，真正站得住的差异是什么。",
             size=11.0, color=INK, line_spacing=1.28)
    rows_data = [
        ["数据模块与取材部位", "样本与细胞 / 斑点规模", "测序模态", "本研究用途与已核清边界"],
        ["1. 冠脉主队列\nGSE314596（含外膜）", "26 份样本（5 供体 / 9 非缺血 / 12 缺血心衰）\n全组织 150,339；纯 CD8 15,973（含 188 ISG）",
         "scRNA-seq +\n200+ 蛋白", "核心主结果：全组织八大类、识别 C2、CD69/CD95 划 C2b、独立 CD45RO（20/21）与微环境"],
        ["2. 外部单细胞对照\n4 冠脉 + 2 颈动脉 + 夹层", "4 套纯冠脉 3,029 CD8；颈动脉 GSE159677（3 例）+\nGSE253902（6 例蛋白）；夹层 GSE222318（N=1 TCR）",
         "scRNA-seq /\n蛋白 / TCR", "验证跨队列冠脉 RNA、6 例颈动脉独立蛋白呼应（CD127/CD26/CCR5）与单病变克隆旁证"],
        ["3. 斑块 Bulk 核查\n6 套公开队列", "4 套病变对比 + 1 套出血描述（43 段/24 例）+\n1 套术后随访（GSE21545，126 斑块 / 97 PBMC）",
         "芯片 / Bulk\nRNA-seq", "检验匀浆评分对基因与权重敏感性及随访关联（均无稳健偏移，不外推细胞迁入）"],
        ["4. 血管空间核查\n3 套空间 + 1 套预查排除", "冠脉 GeoMx 2 例配对（外膜 20 vs 斑块 13 区）；\nVisium 2 冠脉 + 2 颈动脉；Xenium GSE294466 预查缺核基因",
         "GeoMx WTA /\n10x Visium", "外膜 T25/CCL21 探索线索与完整 4×5 区块核查；Xenium 探针缺 TCF7/CD69/CCR7 已放弃"],
        ["5. 新增：同人血 vs 斑块\nGSE196943 & GSE330825", "冠脉 GSE196943：12 斑块 7,388 + 3 血 632 = 8,020 CD8；\n颈动脉 GSE330825：6 对血/斑块（5 对稳/不稳）+ 2,337 严格 TCR",
         "配对 scRNA\n+ scTCR", "检验血液与斑块部位差异、6 例多患者斑块 TCR 及控深度/状态去混杂（外部分析无蛋白）"],
    ]
    tbl_s2 = s2.shapes.add_table(6, 4, Inches(0.55), Inches(1.80), Inches(12.23), Inches(5.16)).table
    style_table(tbl_s2, rows_data, [2.35, 3.88, 1.32, 4.68], font_size=9.5, header_size=10.3)
    set_notes(s2,
        "这一页总览我们动用的全部五类公开数据。前四行涵盖主队列、常规外部单细胞、6 套 Bulk 和 3 套空间（其中还提前抽检了 2025 年底公开的 Xenium GSE294466，发现两套探针表都缺 TCF7/CCR7/SELL/IL7R/CD69/FAS，果断放弃没白费功夫）。"
        "第 5 行是本轮最新补齐的两套同人配对“动脉斑块 vs 外周血”单细胞与多患者 TCR 队列，而且每一项我们都把样本分母和证据边界核到了逐人逐细胞级别。")

    # Slide 3: Whole Coronary 8 Major + Full 40,655 T States
    s3 = prs.slides.add_slide(blank)
    add_header_clean(s3, "人冠脉全组织八大类与全量 T 细胞状态分布", 3, subtitle="GSE314596")
    add_picture_fit(s3, assets["new01"], 0.45, 0.84, 12.43, 5.22)
    add_bottom_facts(s3, [
        "左图（A）：150,339 个冠脉细胞归并为 8 个大类（WNN 坐标，分层绘出 41,285 点），T 细胞共 41,110 个，大类边界清楚。",
        "右图（B）：40,655 / 41,110（98.9%）个 T 细胞无下采样全量绘入（T 细胞独立 RNA 坐标），目标群 C2 占 5.3%（2,153 个），亚型未定 T 细胞占 6.2%（2,555 个）。",
    ])
    set_notes(s3,
        "先看主队列全貌：15 万冠脉细胞分成八大类，右图把全部 4 万多个 T 细胞无下采样全画出来，红色目标群 C2 占 5.3%（2,153 个）。"
        "因为图 B 只用 RNA 画坐标，早期记忆 CD8 和静息 CD4 共享整套记忆基因，所以挨在一起——下一页用表面蛋白把纯 CD8 剥出来就清楚了。")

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
        "左图压灰其他 T 细胞标出 C2；右图再用表面蛋白做“二次安检”，去掉混进来的隐匿 CD4 后保留 15,973 个纯 CD8，C2 完整聚在左上角。"
        "注意浅粉 C2a 和深红 C2b 在纯 RNA 坐标里相互穿插——这就预告了单靠 RNA 分不开它俩，必须靠表面蛋白。")

    # Slide 5: C2 Protein Subtyping & Independent CD45RO Validation
    s5 = prs.slides.add_slide(blank)
    add_header_clean(s5, "核心主结果：C2 内 CD69⁺CD95⁺ 亚群（C2b）与独立蛋白 CD45RO 验证", 5, subtitle="GSE314596")
    add_picture_fit(s5, assets["fig01"], 0.45, 0.84, 12.43, 5.22)
    add_bottom_facts(s5, [
        "蛋白纯化剔除 684 个隐匿 CD4 混杂后保留 15,973 纯 CD8（C2 = 2,153，26/26 样本均有）；C2 内按 CD69、CD95 双阳（约 2 SD 阈值）划出 C2b（704），其余 1,449 为非双阳对照。",
        "关键独立验证：未参与分组的记忆蛋白 CD45RO 在 20 / 21 份可配对冠脉中均为 C2b 更高（保留独立读数地位，不改写为三阳门）；拟时序呈 C2a < C2b < GZMK⁺ < PRF1⁺。",
    ])
    set_notes(s5,
        "这是整项课题最硬的核心主结果。先用蛋白剔除 684 个隐匿 CD4，再在 2,153 个 C2 里用 CD69 和 CD95 双高（约 2 个标准差，落在低/高双峰自然谷底）切出 704 个双阳 C2b。"
        "最关键的独立检验是：完全没参与切分的记忆蛋白 CD45RO，在 21 份可配对冠脉里有 20 份都是 C2b 更高，证明 C2b 不是纯初始新兵，而是人冠脉壁里真实存在的经历过抗原的早期记忆亚群。")

    # Slide 6: 41-Gene RNA Benchmark & Carotid Independent Protein Check
    s6 = prs.slides.add_slide(blank)
    add_header_clean(s6, "41 基因 RNA 识别实测与 6 例颈动脉独立蛋白呼应", 6, subtitle="冠脉 + 颈动脉")
    add_picture_fit(s6, assets["fig10"], 0.45, 0.84, 12.43, 5.22)
    add_bottom_facts(s6, [
        "冠脉留一供者验证（A–B）：41 基因认 C2 命中 82.1%、找回 80.7%；全 CD8 认 C2b 命中 24.1%（472/1,956）、找回 67.0%，C2 内 AUC = 0.701。",
        "6 例颈动脉独立蛋白检验（C–D）：冻结不含 IL7R/DPP4/CCR5 的 R6 模型取各患者前 10%（136 细胞），6/6 呈 CD127↑（P=2.2e-4）、CD26↑（P=0.0027）、CCR5↓（P=0.0051）；CD69 蛋白非零仅 23.3%。",
    ])
    set_notes(s6,
        "这一页说明测表面蛋白到底带来了什么增量：纯 RNA 认 C2 大群很准（命中 82.1%），但抠里面的 C2b 命中率掉到 24.1%，说明纯 RNA 很容易把 C2a/C2b 混在一起。"
        "在 6 例独立颈动脉 CITE-seq 中，去掉目标蛋白对应基因后排前 10%，6/6 患者全部重复 CD127↑、CD26↑、CCR5↓，而颈动脉 CD69 蛋白检出稀疏，因此如实只报早期记忆蛋白呼应。")

    # Slide 7: 4 External Pure Coronary RNA Cohorts
    s7 = prs.slides.add_slide(blank)
    add_header_clean(s7, "另 4 套纯冠脉壁 / 斑块 RNA 整合验证（3,029 纯 CD8）", 7, subtitle="4 套外部冠脉")
    add_picture_fit(s7, assets["fig03"], 0.45, 0.84, 12.43, 5.22)
    add_bottom_facts(s7, [
        "4 套独立冠脉共 3,029 纯 CD8：Seurat RPCA 整合后混合熵 0.07 → 0.51，共同贡献至低杀伤簇 RPCA_C6（197 细胞：76/51/45/25，GZMB 5%）。",
        "方法敏感性：197 细胞按罗方法迁移回查，76 归早期记忆样、89 归 GZMK⁺、32 归杀伤态；GSE184073 急/稳斑块每组仅 1 混池，仅作描述。",
    ])
    set_notes(s7,
        "另外 4 套公开纯冠脉单细胞整合后，都能共同聚出低杀伤的早期记忆簇（197 细胞），说明 C2 群不是主队列偶然现象；但不同整合方法边界有移动，定位为外部 RNA 辅证。")

    # Slide 8: Live-Cell Surface Antibody Panel
    s8 = prs.slides.add_slide(blank)
    add_header_clean(s8, "面向活细胞分选的表面抗体组合筛选", 8, subtitle="冠脉 + 颈动脉")
    add_picture_fit(s8, assets["fig02"], 0.45, 0.84, 12.43, 5.22)
    add_bottom_facts(s8, [
        "不含 CD69/CD95 的 6 抗组合（CD127⁺ CD26⁺ CD49f⁺ CD62L⁺ CCR5⁻ PD-1⁻）在冠脉全 CD8 中留一识别 C2 的 AUC = 0.938。",
        "在 C2 内部区分 C2b 与其余 C2：仅用上述 6 个非定义抗体留一 AUROC = 0.789（AUPRC = 0.620）；加回定义门 CD69、CD95 后为 0.970。",
    ])
    set_notes(s8,
        "因为 TCF7 在细胞核内、分选活细胞时不能直接破膜染色，我们提前从 200 多个抗体里筛出了一套纯表面 6 抗组合，留一识别 C2 的 AUC 达 0.938，供后续流式或活选实验备用。")

    # Slide 9: Carotid Paired Core & Aortic Dissection TCR
    s9 = prs.slides.add_slide(blank)
    add_header_clean(s9, "颈动脉斑块分区配对与主动脉夹层 TCR 克隆共享（旁证）", 9, subtitle="跨血管旁证")
    add_picture_fit(s9, assets["fig04"], 0.45, 0.84, 12.43, 5.22)
    add_bottom_facts(s9, [
        "颈动脉分区配对（GSE159677，3 例同体，D–E）：钙化斑块核心 CD8 的 TCF7 检出率均高于自身邻近血管壁（7.0 vs 3.3%、9.3 vs 8.6%、15.6 vs 11.2%）。",
        "主动脉夹层 TCR（GSE222318，N=1，737 纯 CD8，A–C）：47/56 扩增克隆同时含记忆态与杀伤态（置换 P = 0.967）；第 16 页已补 6 例人颈动脉斑块多患者 TCR。",
    ])
    set_notes(s9,
        "这两项是早期跨血管旁证：3 例颈动脉斑块核心 TCF7 检出率均高于自身邻近血管；1 例主动脉夹层看到记忆态和杀伤态共享 TCR 但置换 P=0.967 且仅 1 例——后面第 16 页我们已补齐了 6 例真正人动脉斑块的多患者 TCR。")

    # Slide 10: Microenvironment Candidate Niche
    s10 = prs.slides.add_slide(blank)
    add_header_clean(s10, "全冠脉 15 万细胞微环境构成与候选配受体信号", 10, subtitle="GSE314596")
    add_picture_fit(s10, assets["fig07"], 0.45, 0.84, 12.43, 5.22)
    add_bottom_facts(s10, [
        "输入信号候选（图 C）：淋巴管内皮、成纤维细胞与血管内皮高表达 IL7、CCL21、CXCL12，与 C2b 受体配对（20–26/26 例动脉检出）。",
        "输出信号分化（图 D、F）：C2b 偏好表达 FLT3L、CD40LG、XCL1 指向 cDC1，而杀伤态转向 IFNG、CCL5 指向巨噬细胞（纯转录候选，空间接触待切片验证）。",
    ])
    set_notes(s10,
        "看 15 万细胞全微环境配受体：成纤维和淋巴管内皮表达 IL7/CCL21/CXCL12 对应 C2b，而 C2b 输出 XCL1/FLT3L 指向 cDC1，杀伤态则指向巨噬细胞——这直接引出了后面去空间数据查外膜 CCL21 和斑块巨噬区。")

    # Slide 11: Upstream TF Regulons
    s11 = prs.slides.add_slide(blank)
    add_header_clean(s11, "跨血管队列的上游转录因子调控子趋势", 11, subtitle="DoRothEA ULM")
    add_picture_fit(s11, assets["fig08"], 0.45, 0.84, 12.43, 5.22)
    add_bottom_facts(s11, [
        "冠脉 6 态（图 A–C）：沿 C2a → C2b → GZMK⁺ → PRF1⁺ 轴线，FOXO1、MYC、LEF1、RUNX3 活性递减，IRF1、TBX21、PRDM1 递升；另 4 套纯冠脉方向一致（图 E）。",
        "6 例颈动脉斑块配对验证（图 F）：大方向一致，271 项多重校正后仅 RUNX3 达 FDR < 0.05（FDR = 0.018，属候选机制线索）。",
    ])
    set_notes(s11,
        "上游转录因子沿 C2a→C2b→GZMK+→PRF1+ 呈现平滑切换，6 例颈动脉严格多重校正后只有 RUNX3 过 0.05，作为候选机制线索保留。")

    # Slide 12: Exploratory Clinical Clues in Single-Cell
    s12 = prs.slides.add_slide(blank)
    add_header_clean(s12, "冠脉主队列临床分组与代谢通路的探索性分析", 12, subtitle="GSE314596")
    add_picture_fit(s12, assets["fig05"], 0.45, 0.84, 12.43, 5.22)
    add_bottom_facts(s12, [
        "供体（5）、非缺血（9）、缺血心衰（12）三组 C2 中位占比 11.8% / 14.4% / 10.7%（P = 0.921）；按冠脉本身有/无病变（17 vs 9）对比 C2/C2b 占比亦无差（P = 0.92 / 0.95）。",
        "心衰内既往心梗与 OXPHOS 呈负向趋势，剔除 4 份无法唯一匹配样本后仅余 4 例心梗（C2 / C2b 校正 P = 0.056 / 0.160），单细胞样本量不足以下临床定论。",
    ])
    set_notes(s12,
        "在 26 例冠脉主队列里，不管按心衰病因还是按血管本身有/无斑块病变去分，C2 和 C2b 的总体占比都是平的（P 都大于 0.90）；既往心梗严格匹配后只剩 4 人。于是我们紧接着去查 Bulk、空间和同人配对血 vs 斑块。")

    # Slide 13: Bulk 6 Cohorts + Coronary 26 Niche
    s13 = prs.slides.add_slide(blank)
    add_header_clean(s13, "新增补充（一）：6 套斑块 Bulk 队列与冠脉 26 例生态位核查", 13, subtitle="v3 复核版")
    add_picture_fit(s13, assets["v3_bulk"], 0.45, 0.84, 12.43, 5.22)
    add_bottom_facts(s13, [
        "组织匀浆评分对基因与权重敏感（图 A–C）：6 队列平衡评分 T25 与两版 E2 均无稳定偏移；GSE163154（43 段/24 例缺配对号）仅示方向；GSE21545 术后随访无缺血事件关联（P=0.936）。",
        "冠脉 26 例全组织生态位（图 D）：补齐 188 个 CD8_ISG（总 CD8 分母 15,973）后，80 项相关最小 BH-FDR = 0.089，均未通过 0.05。",
    ])
    set_notes(s13,
        "6 套公开人斑块 Bulk 队列跑完的结论非常干脆：换成正负平衡的评分后，各病变队列与 126 例术后随访（P=0.936）都没有稳定比例偏移；26 例冠脉内部生态位相关也未过 0.05。说明整块血管打碎匀浆看不出比例差。")

    # Slide 14: Coronary GeoMx Spatial
    s14 = prs.slides.add_slide(blank)
    add_header_clean(s14, "新增补充（二）：人冠脉 GeoMx 空间外膜与斑块区域对比", 14, subtitle="GSE277170")
    add_picture_fit(s14, assets["v3_geomx"], 0.45, 0.84, 12.43, 5.22)
    add_bottom_facts(s14, [
        "2 例同供体双层取材冠脉（外膜 20 vs 斑块 13 微区）：外膜侧 T25 两例均高（+0.30 / +0.39，供体 FE 名义 P=0.021、签名组 FDR=0.075），外膜 CCL21 更高（单基因组 FDR=0.035）。",
        "跨 6 个空间标本 T25 均指向外膜侧较高，而 E2 换 7 基因版后 3/6 变号（图 C）；CD45⁺CD4⁻ 仅 1 例配对且含其他免疫细胞，仅作单供体探索描述（图 F）。",
    ])
    set_notes(s14,
        "查保留组织位置的人冠脉 GeoMx（2 例同体双层取材）：斑块富集 SPP1/TREM2，外膜富集 DCN 和 CCL21（FDR=0.035），两例外膜侧 T25 都比斑块高（+0.30 / +0.39）。仅作为优先看外膜切片的探索线索，不宣称已定位到 C2b。")

    # Slide 15: Visium 4 Sections + Xenium Pre-Screen Note
    s15 = prs.slides.add_slide(blank)
    add_header_clean(s15, "新增补充（三）：Visium 4 张血管切片分区与完整区块核查", 15, subtitle="冠脉 + 颈动脉")
    add_picture_fit(s15, assets["v3_visium"], 0.45, 0.84, 12.43, 5.22)
    add_bottom_facts(s15, [
        "改用完整非空 4×5 空间区块均值逐块置换（B=9,999）后，颈动脉切片 2 巨噬邻域杀伤程序仍为正（EffCyto7_B r=+0.607, 名义 P=0.0072）；冠脉切片 2 外膜关联降至 r=+0.082（P=0.733）。",
        "另预查 2025.12 公开单细胞空间 Xenium（GSE294466）：两套固定探针面板（314/345 基因）均缺 TCF7、CCR7、SELL、IL7R、CD69、FAS、CCL21，已提前排除。",
    ])
    set_notes(s15,
        "4 张 Visium 按完整 4×5 区块均值重算置换后，只保留颈动脉 S2 巨噬邻域偏向杀伤的探索线索，冠脉 S2 对统计单位敏感已主动收紧。"
        "此外我们特意先抽检了新公开的 10x Xenium 颈动脉空间（GSE294466），发现两套探针面板都没放 TCF7、CCR7、SELL、CD69、FAS 等核心基因，果断排除了。")

    # =========================================================================
    # NEW Slide 16: Paired Blood vs Plaque (9 Patients) & 6-Patient Plaque TCR
    # =========================================================================
    s16 = prs.slides.add_slide(blank)
    add_header_clean(s16, "新增补充（四）：同患者“斑块 vs 外周血”配对对比与 6 例斑块 TCR", 16, subtitle="冠脉 3 对 + 颈动脉 6 对")
    add_picture_fit(s16, assets["s16_paired"], 0.42, 0.82, 12.49, 5.28)
    add_bottom_facts(s16, [
        "跨血管最一致变化（A、C）：参照罗论文的 TCF7 适配规则下，8/8 例斑块侧循环归巢基因 SELL 均更低（1.094→0.361, q=0.022）；全 CD8 中 41 基因模型判阳占比 8 降 1 平（21.7%→3.3%, 去平局符号 P=0.0078）；颈动脉作者注释记忆占比 24.1%→89.7%（5/5↑，属部位细胞组成差）。",
        "冠脉差异与多患者 TCR 边界（B、D）：冠脉 3/3 例冻结 C2 内 CD69 RNA 由 33.9%→89.6%（1500-UMI 均等抽样 9.3%→70.1%, P=0.014），但颈动脉无同趋势（80.9%→78.6%）；6 例颈动脉斑块严格 CD8 含 2,337 TCR，纯斑块 4/6（41g 模型 2/6）见共享克隆但置换 P=0.37~0.99，77 共有克隆 C2b 评分 3 升 3 降，5 对稳/不稳区 P=0.59。",
    ])
    set_notes(s16,
        "既然“血管 vs 血管”差异很小，我们换了一个生物学反差最大的维度：找同一个病人的“动脉斑块 vs 外周血”配对单细胞，挖到 2 套高质量公开队列——人冠脉 GSE196943（3 对血+斑块）和 2026 年 11 月刚公开的人颈动脉 GSE330825（6 对血+斑块，其中 5 对还拆了稳/不稳区，并自带 2,337 个严格 CD8 配对 TCR）。"
        "最稳、跨冠脉和颈动脉完全一致的发现是：斑块与外周血的早期 CD8 细胞构成和归巢状态明显不同——8/8 例斑块侧 SELL 全部显著降低（q=0.022），全 CD8 中 41 基因早期占比 8 降 1 平（患者 D 两侧均为 0%），颈动脉作者注释记忆占比由 24.1% 升至 89.7%（但注意患者 B 血液基线已有 80%，反映的是部位组成差异）。"
        "人冠脉 3 例中 CD69 RNA 哪怕做 1,500 UMI 均等抽样也从 9.3% 跃升到 70.1%，但颈动脉没有同样模式且外部没有蛋白抗体。"
        "右下角 6 例斑块多患者 TCR 补足了第 9 页只有 1 例夹层的短板，但我们也把边界说透：置换检验均未超随机期望，77 个血-斑块共有克隆按人比 C2b 评分正好 3 升 3 降，5 对稳定 vs 不稳定斑块也没有差异（P=0.59）。")

    # =========================================================================
    # NEW Slide 17: Independent Audit Deconfounding Check (Depth + State)
    # =========================================================================
    s17 = prs.slides.add_slide(blank)
    add_header_clean(s17, "新增补充（五）：同人配对去混杂核查（控测序深度与细胞状态）", 17, subtitle="独立复核 v2")
    add_picture_fit(s17, assets["s17_deconf"], 0.42, 0.86, 12.49, 5.18)
    add_bottom_facts(s17, [
        "评分拆解与深度混杂（A–B）：适配规则下 C2b 相对 C2a 评分净升 +0.344（q=0.027）中约 63% 来自 C2a 初始侧减弱（4 基因与门控重叠）、37% 来自未参与门控的 C2b_30（6/8↑）；9/9 例血液 UMI 均高于斑块，仅控深度后 C2b_30 升至 7/8↑（OLS P=0.012）。",
        "同时控状态+深度后两队列分叉与邻近对照（B–C）：拉平初始/记忆状态与深度后，合并 C2b_30 减弱消失（4↑/4↓, P=0.61）——颈动脉归零（主由初始/记忆组成差驱动），冠脉 3/3 仍升（P=0.039）但邻近非 C2 记忆/效应 CD8 呈同等升高（+0.13~+0.21），故纯 RNA 尚不足以证明斑块局部特异诱导 C2b。",
    ])
    set_notes(s17,
        "为了防止对上面那页的配对结果过度解读，我们按独立复核的思路专门做了这页最硬核的“去混杂拆解”："
        "第一（图 A），把综合得分拆回两组基因，发现 63% 的净差其实来自 C2a 初始特征减弱，只有 37% 来自未参与门控的 C2b 侧 30 个基因，而且我们也把每个人的细胞数都标在坐标轴上（比如颈动脉 A、B 血里只有 4 和 5 个细胞）。"
        "第二（图 B），我们查出 9/9 例患者血液的测序深度都高于斑块！如果只拉平深度，C2b_30 反而变强到 7/8 上升（P=0.012）；但一旦把“初始/记忆细胞状态”和“测序深度”同时拉平，两队列合并结果就明显减弱并消失（4 升 4 降，P=0.61）——其中颈动脉归零，说明颈动脉的原始差异主要是初始和记忆细胞比例不同；"
        "而人冠脉 3 例虽仍全部升高（P=0.039），但看图 C 的邻近对照，非 C2 的 GZMK 记忆和杀伤细胞在冠脉斑块里也升了同样幅度（+0.13~+0.21），而且只有 3 个人。这把公开纯 RNA 数据的天花板彻底摸透了。")

    # =========================================================================
    # Slide 18: Final Summary, Clear Boundaries & Decision Requests for Prof. Jiang
    # =========================================================================
    s18 = prs.slides.add_slide(blank)
    add_header_clean(s18, "阶段总结、已明确边界与下一步向老师请示", 18)
    add_text(s18, 0.55, 0.86, 12.23, 1.12,
             "【最扎实结果】① 26 例人冠脉 CITE-seq 稳定拆出 C2 与 CD69⁺CD95⁺ 亚群 C2b（独立记忆蛋白 CD45RO 20/21 更高），且证实纯 RNA 难以精准替代蛋白分群；② 6 例颈动脉独立蛋白重复 CD127↑/CD26↑/CCR5↓（6/6）；③ 跨冠脉+颈动脉 9 例同人配对证实血液与斑块在早期 CD8 组成及循环归巢基因 SELL（8/8↓）上存在一致差异，6 例斑块多患者 TCR 补足原 N=1 短板。\n"
             "【已排雷与诚实边界】6 套 Bulk、26 例冠脉病变分组、5 对不稳定 vs 稳定斑块区均未见 C2b 临床/稳定性偏移；Xenium GSE294466 缺核基因已排除；77 个血-斑块共享克隆 3 升 3 降，且同态同深度去混杂表明现有纯 RNA 无法直接证明斑块局部特异诱导 C2b 蛋白。",
             size=10.3, color=INK, line_spacing=1.30)

    dir_rows = [
        ["请示方向与定位", "具体实施要点", "预期解决的问题与文章档次评估"],
        ["1. 即可启动收口：\n多模态表型与跨队列复核初稿",
         "以“人冠脉 C2/C2b 表面蛋白异质性 + 纯 RNA 分群局限 + 跨血管配对组成差异与方法学审校”为主线整理文稿，如实标出空间与功能边界。",
         "不依赖新标本即可完成高质量学位论文核心章及扎实表型/资源类期刊初稿（纯生信约中等专业期刊档次，避免虚夸临床预后）。"],
        ["2. 重点请示（性价比最高一刀）：\n人体冠脉切片 / 配对流式蛋白验证",
         "请示组内或合作临床是否有：① 同患者保留【外膜+斑块】的人冠脉切片做多色免疫荧光（CD8 + TCF7 + CD69 + CD95 + CD45RO）；② 若有新鲜标本，补少量同人外周血 + 冠脉/斑块多色流式蛋白验证。",
         "一举攻克纯 RNA 无法回答的两道终极问题：① C2b 在人冠脉外膜还是斑块的真实空间分布；② 同类早期记忆 CD8 在蛋白水平是否真有斑块特异富集。补齐后可明显提升投稿档次。"],
        ["3. 远期机制拓展（视立项决定）：\n活细胞分选或小鼠模型",
         "仅在人体蛋白/空间定位明确、且课题组决定长期深挖因果机制时启动：利用已筛出的 6 抗表面面板活选功能验证，或在动脉粥样硬化小鼠中检验 XCL1–cDC1 与驻留分化因果。",
         "回答干性自我更新、是否持续补充效应细胞及对斑块进展的因果作用；周期长、投入大，待老师定夺课题定位后再推进。"],
    ]
    tbl_s18 = s18.shapes.add_table(4, 3, Inches(0.55), Inches(2.12), Inches(12.23), Inches(4.80)).table
    style_table(tbl_s18, dir_rows, [2.58, 5.15, 4.50], font_size=10.0, header_size=10.7)
    set_notes(s18,
        "江老师，以上就是经过全部公开数据摸底和独立复核后的完整进展。一句话总结：纯生信这条线我们已经基本挖到天花板、把能证的和不能证的都核清楚了，再继续在电脑上调参数或找公开纯 RNA 数据收益已经很小。"
        "今天最想向您请示两个核心决定：第一，这篇文章我们准备怎么定位——是按“多模态蛋白表型 + 跨队列系统复核”尽快收口写稿，还是冲更高档次的心血管专业期刊？"
        "第二，如果要往高档次冲，实验室或合作临床能不能支持那最关键的一刀人体蛋白验证——比如同患者带外膜和斑块的人冠脉切片做多色免疫荧光，或者几例同人外周血加斑块的多色流式？请老师指导把关，谢谢！")

    prs.save(str(OUT_PPTX))
    print(f"[PPTX v4 / 20261129] SAVED: {OUT_PPTX} ({OUT_PPTX.stat().st_size:,} bytes, {len(prs.slides)} slides)")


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
