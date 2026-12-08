# -*- coding: utf-8 -*-
"""生成面向江老师的 2026-12-03 核查修订与临床验证版 16:9 汇报 PPT（19 页）及同步 Word 讲稿。

全面落实《江老师汇报独立核查_20261203_v1/核查意见与逐页修改清单.md》全部修订意见，
并纳入新增的 GSE190570（40 例冠脉造影分级 CAD 外周血 CITE-seq）预设定临床验证结果：
  - Slide 5: 改回准确蛋白 CLR GMM 阈值（CD69.1>=2.0573, FAS.1>=1.9478），写明 C2a 组成与 C2/C2b 归属
  - Slide 8: 改为“待流式验证候选表面组合”，标明 0.938 属现有数据留供者预测、0.970 属重建原门
  - Slide 10: 换入新图 Fig_S10_Purified26_Clinical_v2.png，统一蛋白纯化 C2 P=0.949 / C2b P=0.471、CD127 有效 n=23(4供体)、Bulk 为表达评分非比例
  - Slide 11: 统一“8 位可评患者均为斑块侧 SELL 较低，合并患者级配对检验 q=0.022”
  - Slide 14: 标题/副标题标明“单供体探索·重度冠脉 1 个重点横断面”，致敬 Campos 2025 原文并说明双 ELS 属同供体
  - Slide 15: 换入大字号新图 Fig_S15_CosMx_ELS_Spatial_SplitIL7_v2.png（图 C 直接展示 C5b 质控版 B / CCL21+ / IL7 候选单独拆验），收紧 14×/中心距>12um/62 候选(53个1转录本) 表述
  - Slide 16: 独立拆页展示方案三 A 配对斑块 TCR 大字号双联图（Fig_S16_Dir3A_TCR_BigFont_v2.png）
  - Slide 17: 独立拆页展示方案三 B 临床排雷 + 新增 40 例 CAD 外周血 CITE-seq 验证大字号三联图（Fig_S17_Dir3B_Clinical_And_GSE190570_v2.png）
  - Slide 18-19: 全链证据总账 + 去掉过度承诺，按可获临床材料分轨设计后续验证方案

严格写入全新独立目录：
  C:\\Users\\CYZ20\\Documents\\单细胞测序\\reports\\江老师汇报_20261203_核查修订与临床验证版\\
不修改任何历史目录（含 20261202）。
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
OUT_DIR = ROOT / "reports" / "江老师汇报_20261203_核查修订与临床验证版"
ASSETS = OUT_DIR / "slides_assets"
UPD_FIGS = OUT_DIR / "updated_figures"
OUT_PPTX = OUT_DIR / "冠脉早期记忆样CD8空间定位与临床验证进展_20261203.pptx"
OUT_MD = OUT_DIR / "01_课题全流程通俗复盘与逐页讲稿_20261203.md"
OUT_DOCX = OUT_DIR / "01_课题全流程通俗复盘与逐页讲稿_20261203.docx"

# Verified source figures (read-only)
SRC_NEW01 = ROOT / "results/figures/冠脉大类与T细胞状态_20261127_v2/01_冠脉全组织与全量T细胞状态.png"
SRC_NEW02 = ROOT / "results/figures/冠脉大类与T细胞状态_20261127_v2/02_全量T细胞UMAP_C2单色高亮.png"
SRC_NEW03 = ROOT / "results/figures/冠脉大类与T细胞状态_20261127_v2/03_CD8内部六种状态.png"
SRC_FIG01 = ROOT / "results/figures/LUO_DISCOVERY_REFINEMENT_v1/Fig01_Module1_DualModality_Purification_C2a_C2b_and_4Stage_Trajectory.png"
SRC_FIG10 = ROOT / "reports/给老师检查的阶段汇报_20261124/figures_ppt_clean/Fig10_v2_RNA_Surrogate_Benchmark_and_Carotid_Independent_Protein.png"
SRC_FIG03 = ROOT / "reports/给老师检查的阶段汇报_20261124/figures_ppt_clean/Fig03_clean_layout_for_PPT.png"
SRC_FIG02 = ROOT / "results/figures/LUO_DISCOVERY_REFINEMENT_v1/Fig02_LiveCell_Surface_Surrogate_CD26_CD49f_LODO_and_Carotid_Validation.png"
SRC_FIG07 = ROOT / "reports/给老师检查的阶段汇报_20261124/figures_ppt_clean/Fig07_clean_layout_for_PPT.png"
SRC_V3_GEOMX = ROOT / "results/PLAQUE_BULK_AND_SPATIAL_REVISED_20261128_v3/figures/Fig2_Coronary_GeoMx_Revised_v3.png"
SRC_S16_PAIRED = ROOT / "results/PAIRED_BLOOD_PLAQUE_DECONFOUNDED_20261129_v2/figures/Fig_Slide16_Paired_AuditProof_v2.png"
SRC_S17_DECONF = ROOT / "results/PAIRED_BLOOD_PLAQUE_DECONFOUNDED_20261129_v2/figures/Fig_Deconfounded_C2b_Audit_v2.png"
SRC_COSMX_5ZONE = ROOT / "results/CORONARY_COSMX_SPATIAL_CD8_20261202_v1/figures/C1_Severe_S496626_Blind_5Zone_Verification.png"

# Brand-new 2026-12-03 updated large-font figures
SRC_S10_V2 = UPD_FIGS / "Fig_S10_Purified26_Clinical_v2.png"
SRC_S15_V2 = UPD_FIGS / "Fig_S15_CosMx_ELS_Spatial_SplitIL7_v2.png"
SRC_S16_V2 = UPD_FIGS / "Fig_S16_Dir3A_TCR_BigFont_v2.png"
SRC_S17_V2 = UPD_FIGS / "Fig_S17_Dir3B_Clinical_And_GSE190570_v2.png"

for p in [SRC_NEW01, SRC_NEW02, SRC_NEW03, SRC_FIG01, SRC_FIG10, SRC_FIG03,
          SRC_FIG02, SRC_FIG07, SRC_V3_GEOMX, SRC_S16_PAIRED, SRC_S17_DECONF,
          SRC_COSMX_5ZONE, SRC_S10_V2, SRC_S15_V2, SRC_S16_V2, SRC_S17_V2]:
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

TOTAL_SLIDES = 19


def tight_trim(im: Image.Image, pad: int = 12) -> Image.Image:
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
    out["fig07"] = build_fig07_niche_no_old_umap(SRC_FIG07, ASSETS / "s09_Fig07_niche_BCDF.png")
    out["s10_v2"] = crop_vertical(SRC_S10_V2, ASSETS / "s10_Purified26_Clinical_v2.png", 0, 2000, pad=10)
    out["s11_paired"] = crop_vertical(SRC_S16_PAIRED, ASSETS / "s11_Paired_Blood_Plaque_TCR.png", 0, 2760, pad=12)
    out["s12_deconf"] = crop_vertical(SRC_S17_DECONF, ASSETS / "s12_Deconfounded_C2b_v2.png", 255, 2040, pad=12)
    out["v3_geomx"] = crop_vertical(SRC_V3_GEOMX, ASSETS / "s13_v3_Coronary_GeoMx.png", 315, 3270, pad=12)
    out["cosmx_5zone"] = crop_vertical(SRC_COSMX_5ZONE, ASSETS / "s14_CosMx_Blind_5Zone.png", 120, 1364, pad=12)
    out["s15_v2"] = crop_vertical(SRC_S15_V2, ASSETS / "s15_CosMx_ELS_SplitIL7_v2.png", 0, 2500, pad=10)
    out["s16_v2"] = crop_vertical(SRC_S16_V2, ASSETS / "s16_Dir3A_TCR_BigFont_v2.png", 0, 2500, pad=10)
    out["s17_v2"] = crop_vertical(SRC_S17_V2, ASSETS / "s17_Dir3B_Clinical_GSE190570_v2.png", 0, 2500, pad=10)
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
    title_w = 9.7 if subtitle else 12.1
    add_text(slide, 0.55, 0.22, title_w, 0.46, title, size=18.2, color=BLACK, bold=True, valign=MSO_ANCHOR.MIDDLE)
    if subtitle:
        add_text(slide, 10.25, 0.26, 2.53, 0.36, subtitle, size=9.4, color=MUTED,
                 align=PP_ALIGN.RIGHT, valign=MSO_ANCHOR.MIDDLE)
    add_line(slide, 0.55, 0.72, 12.23, 0.014, RULE)
    add_text(slide, 11.6, 7.12, 1.18, 0.24, f"{page_num} / {TOTAL_SLIDES}",
             size=9.5, color=MUTED, align=PP_ALIGN.RIGHT)


def add_bottom_facts(slide, lines, y=6.18, font_size=9.7):
    add_line(slide, 0.55, y - 0.07, 12.23, 0.010, RULE)
    tb = slide.shapes.add_textbox(Inches(0.55), Inches(y), Inches(12.23), Inches(0.94))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = Inches(0.01)
    for i, line in enumerate(lines):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.line_spacing = 1.18
        p.space_after = Pt(2.0)
        enable_cjk_kinsoku(p)
        style_run(p.add_run(), "• ", size=font_size, color=ACCENT, bold=True)
        style_run(p.add_run(), line, size=font_size, color=INK, bold=False)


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


def style_table(tbl, rows, col_widths, font_size=9.2, header_size=9.9, pad_v=0.035):
    for ci, cw in enumerate(col_widths):
        tbl.columns[ci].width = Inches(cw)
    for ri, row in enumerate(rows):
        for ci, val in enumerate(row):
            cell = tbl.cell(ri, ci)
            cell.vertical_anchor = MSO_ANCHOR.MIDDLE
            cell.margin_left = Inches(0.07)
            cell.margin_right = Inches(0.07)
            cell.margin_top = Inches(pad_v)
            cell.margin_bottom = Inches(pad_v)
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
                p.line_spacing = 1.13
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

    # =========================================================================
    # Slide 1: Cover
    # =========================================================================
    s1 = prs.slides.add_slide(blank)
    set_white_bg(s1)
    add_line(s1, 0.85, 1.56, 0.07, 2.78, ACCENT)
    add_text(s1, 1.18, 1.52, 11.2, 1.65,
             "人冠状动脉早期记忆样 CD8 T 细胞：\n表型异质性、外膜空间定位与临床队列验证",
             size=30, color=BLACK, bold=True, line_spacing=1.22)
    add_text(s1, 1.18, 3.36, 11.0, 0.72,
             "课题阶段核查修订汇报（含冠脉单细胞空间 CosMx、配对 TCR 分解与 40 例 CAD 外周血 CITE-seq 验证）",
             size=14.6, color=MUTED)
    add_line(s1, 1.18, 4.60, 10.9, 0.012, RULE)
    add_text(s1, 1.18, 4.80, 11.2, 2.00,
             "研究主线：冠脉多模态蛋白表型（C2a/C2b，26 例）→ 单供体冠脉空间锁定外膜聚集区局部富集（CosMx）\n"
             "          → 配对斑块等细胞数 TCR 揭示共享克隆 GZMK 差异 → 多队列症状与 40 例 CAD 外周血 CITE-seq 预设定临床核查\n"
             "冠脉与斑块队列：GSE314596（26 例蛋白+RNA）、4 冠脉 + 2 颈动脉、2 套血/斑块配对与 TCR（GSE196943 / GSE330825）\n"
             "空间与临床对照：GeoMx（GSE277170）→ 连续切片 CosMx（GSE277441）、6 Bulk、2 颈动脉症状队列 + 新增 GSE190570（40 例 CAD 蛋白）\n"
             "汇报日期：2026 年 12 月 3 日（按独立核查清单统一口径与图表修订版）",
             size=10.5, color=MUTED, line_spacing=1.40)
    set_notes(s1,
        "江老师您好，今天向您汇报人冠脉早期记忆样 CD8 T 细胞的阶段研究进展与后续实验请示。"
        "本版汇报已经按独立核查清单逐项对齐了细胞定义、统计口径和推论边界，并新补跑了一套 40 例冠脉造影分级 CAD 患者的外周血 CITE-seq 临床蛋白队列（GSE190570）。"
        "最值得向您汇报的三块核心观察是：第一，26 例人冠脉多模态数据中的早期 CD8 蛋白异质性（C2b 及独立读数 CD45RO 20/21 更高）；"
        "第二，重度冠脉单供体单细胞空间切片中，早期样 CD8 在外膜 B 细胞聚集区的局部富集与邻近关系；"
        "第三，5 例颈动脉配对斑块里跨区共享克隆在不稳定区表现出较低的 GZMK 表达。同时也把临床比例阴性、CD127 线索与 40 例外周血验证边界如实汇报，请您共同商定下一步多供体验证材料。")

    # =========================================================================
    # Slide 2: Strategic Pivot & 6-Category Data Overview Table
    # =========================================================================
    s2 = prs.slides.add_slide(blank)
    add_header_clean(s2, "课题主线升级（对标陆瑶团队思路）与全部公开数据总览", 2)
    add_text(s2, 0.55, 0.80, 12.23, 0.82,
             "思路升级：借鉴陆瑶团队（2023 ATVB 组织结构定位、2025 Circulation 跨时间通路、2026 Circulation 血管解剖定位→机制验证），"
             "把 C2a/C2b 放回“细胞表型描述”位置，为课题建立独立于细胞分组的血管空间与病变对照：早期记忆样 CD8 落在冠脉壁哪一结构？不同斑块区共享克隆状态是否变化？现有与新增临床队列可见哪些信号？",
             size=10.3, color=INK, line_spacing=1.24)
    rows_s2 = [
        ["数据模块与取材部位", "样本与细胞 / 区域规模", "测序模态", "核心产出与已核清边界"],
        ["1. 冠脉主队列\nGSE314596（含外膜）", "26 份（5 供体 / 9 NICM / 12 ICM）\n全组织 150,339；纯 CD8 15,973（含 188 ISG）",
         "scRNA +\n200+ 蛋白", "核心表型：识别 C2、GMM 蛋白阈值划 C2b（704）、独立 CD45RO（20/21）；C2b CD127 心衰偏低（有效 n=23，4 供体）"],
        ["2. 外部单细胞对照\n4 冠脉 + 2 颈动脉", "4 冠脉 3,029 纯 CD8；颈动脉 GSE253902（6 例蛋白）+\nGSE159677（3 例核心 vs 邻壁）",
         "scRNA /\n表面蛋白", "4 套冠脉复现低杀伤早期簇；6 例颈动脉独立蛋白部分呼应 CD127↑/CD26↑/CCR5↓（6/6），未直接确认冠脉 C2b 身份"],
        ["3. 同人血 vs 斑块 & TCR\nGSE196943 & GSE330825", "冠脉 3 对血/斑块（8,020 CD8）；颈动脉 6 对血/斑块\n（含 5 对稳/不稳区 + 2,337 严格配对 TCR）",
         "配对 scRNA\n+ scTCR", "8/8 患者斑块侧 SELL 均较低（合并 q=0.022）；等量抽样分解见共享克隆在不稳定区 GZMK 较低（加权 5/5 降）"],
        ["4. 冠脉空间定位\nGeoMx → CosMx（单供体）", "GeoMx GSE277170（2 例外膜 20 vs 斑块 13 区）→\n连续切片 CosMx GSE277441（重度横断面 3：22,724 细胞）",
         "GeoMx WTA +\nCosMx 单细胞", "单供体空间观察：盲法五区锁定早期样 CD8 局部富集于外膜 B 细胞聚集区并邻近 B 与 IL7 候选（待多供体蛋白验证）"],
        ["5. 临床排雷与新增验证\n6 Bulk + 2 症状 + CAD 血蛋白", "6 套 Bulk（表达评分）+ 2 套颈动脉症状（12 人 + 7 人）+\n新增 GSE190570（40 例冠造分级 CAD 外周血 13,666 CD8）",
         "Bulk / scRNA\n+ 51 蛋白", "两套症状队列未检出稳健差异；新增 40 例 CAD 外周血 CITE-seq 控板后 CD127 无差，且血中 CD69+CD95+ 仅 0.22%"],
        ["6. 预查排除 / 降级项\nVisium & Xenium", "Visium 4 切片（冠脉仅 7–9 个 CD8 信号点）；\nXenium GSE294466（探针缺 TCF7/CD69/CCR7）",
         "空间预查\n主动排雷", "提前排除低密度与缺核心探针数据；2025 Lai 等 TLS 空间存在 CNGBdb 需申请，多患者定位须靠本院切片验证"],
    ]
    tbl_s2 = s2.shapes.add_table(7, 4, Inches(0.55), Inches(1.70), Inches(12.23), Inches(5.30)).table
    style_table(tbl_s2, rows_s2, [2.30, 3.82, 1.28, 4.83], font_size=8.9, header_size=9.8, pad_v=0.028)
    set_notes(s2,
        "这一页总览我们升级后的问题框架与全部公开数据。表内已按核查意见明确区分了‘已验证观察’和‘探索边界’，"
        "第 5 行还纳入了今天刚刚完成的 40 例冠脉造影分级 CAD 患者外周血 CITE-seq（GSE190570）预设定临床验证，"
        "重点检验了表面 CD127 蛋白和循环早期 CD8 表型在重度 vs 轻度冠心病中的表现。")

    # =========================================================================
    # Slide 3: Whole Coronary 8 Major + Full 40,655 T States
    # =========================================================================
    s3 = prs.slides.add_slide(blank)
    add_header_clean(s3, "人冠脉全组织八大类与全量 T 细胞状态分布", 3, subtitle="GSE314596")
    add_picture_fit(s3, assets["new01"], 0.45, 0.82, 12.43, 5.24)
    add_bottom_facts(s3, [
        "左图（A）：26 份含外膜人冠脉壁共 150,339 个细胞归并为 8 大谱系（WNN 坐标，分层绘出 41,285 点），T 细胞共 41,110 个，谱系边界清晰。",
        "右图（B）：40,655 / 41,110（98.9%）个 T 细胞无下采样全量绘入独立 RNA 坐标，目标群 C2 占全量 T 细胞的 5.3%（2,153 个）。",
    ])
    set_notes(s3,
        "主队列 GSE314596 涵盖 26 份含外膜的人冠脉血管壁，150,339 个细胞清晰分成八大类；右图无下采样画了全部 40,655 个 T 细胞，目标群 C2 占 5.3%（2,153 个）。")

    # =========================================================================
    # Slide 4: C2 Highlight in Full T + Pure CD8 6 States
    # =========================================================================
    s4 = prs.slides.add_slide(blank)
    add_header_clean(s4, "全 T 图中 C2 位置与蛋白纯化后 15,973 纯 CD8 六态", 4, subtitle="GSE314596")
    add_text(s4, 0.55, 0.80, 5.90, 0.30, "A. 全量 T 细胞 RNA 图中 C2 的位置（40,655 点）", size=11.6, color=ACCENT, bold=True)
    add_text(s4, 6.80, 0.80, 5.98, 0.30, "B. 表面蛋白纯化后 15,973 个纯 CD8 的六种状态", size=11.6, color=ACCENT, bold=True)
    add_picture_fit(s4, assets["new02"], 0.48, 1.14, 6.02, 4.90)
    add_line(s4, 6.64, 1.02, 0.010, 4.98, RULE)
    add_picture_fit(s4, assets["new03"], 6.78, 1.14, 6.06, 4.90)
    add_bottom_facts(s4, [
        "左图（A）：C2（2,153 个）80.9% 落在全 T 上半区，逐细胞核验 CD8A/B RNA 100% 阳性、CD4 0%，仅因共享记忆基因与静息 CD4 在 RNA 图邻近。",
        "右图（B）：经 CD4/CD8 表面蛋白剔除 684 个隐匿 CD4 混杂后保留 15,973 个纯 CD8（含 188 ISG），C2 聚于左上角，按 CD69/CD95 蛋白拆为 C2b（704）与其余 C2a（1,449）。",
    ])
    set_notes(s4,
        "左图压灰其余 T 细胞高亮 C2；右图用表面蛋白剔除 684 个隐匿 CD4 混杂，保留 15,973 个纯 CD8。浅粉 C2a 与深红 C2b 在纯 RNA 坐标内穿插，提示单靠 RNA 难以稳定拆分。")

    # =========================================================================
    # Slide 5: Core Discovery 1 — C2b GMM CLR Subtyping & Independent CD45RO (AUDIT ITEM 1 FIXED!)
    # =========================================================================
    s5 = prs.slides.add_slide(blank)
    add_header_clean(s5, "核心发现（一）：C2 内 CD69+CD95+ 蛋白细分（C2b）与独立 CD45RO 验证", 5, subtitle="GSE314596")
    add_picture_fit(s5, assets["fig01"], 0.45, 0.82, 12.43, 5.20)
    add_bottom_facts(s5, [
        "定义归属与准确阈值：C2（2,153，26/26 均有）按罗论文人颈动脉部分簇级逻辑识别；C2b（704）为本项目新增蛋白细分，按蛋白 CLR 表达值的 GMM 阈值（CD69.1 ≥ 2.06 [2.0573] 且 FAS.1 ≥ 1.95 [1.9478]）划出；其余 1,449 个 C2a 含 750 双低与 699 单阳（非全为初始态）。",
        "最扎实独立读数：完全未参与分组的记忆蛋白 CD45RO 在 20 / 21 份可配对冠脉中均为 C2b 更高（严格保持独立检测读数地位，不并入三阳定义门）；拟时序呈 C2a < C2b < GZMK+ < PRF1+。",
    ], y=6.12, font_size=9.5)
    set_notes(s5,
        "这是我们第一块最扎实的分子与蛋白主发现。需要特别说明口径：C2 大群是参照罗论文人颈动脉部分的簇级逻辑识别出来的，而 C2b（704 个细胞）是我们本项目新增的蛋白细分——"
        "划分依据是蛋白 CLR 表达值的双峰混合模型（GMM）阈值，精确为 CD69.1 ≥ 2.0573、FAS.1 ≥ 1.9478（注：旧版曾口误写作约 2 SD，本版已按源表更正）。"
        "其余 1,449 个 C2a 包含 750 个双低和 699 个单阳细胞，不全是初始态。最硬的独立验证在于：完全未用来分组的经典记忆蛋白 CD45RO，在 21 份可配对冠脉里有 20 份都是 C2b 更高，且我们严格保持 CD45RO 作为独立检测读数，不并入分组门控。")

    # =========================================================================
    # Slide 6: 41-Gene RNA Benchmark & 6-Carotid Independent Protein Check
    # =========================================================================
    s6 = prs.slides.add_slide(blank)
    add_header_clean(s6, "纯 RNA 识别边界与 6 例颈动脉独立蛋白部分呼应", 6, subtitle="冠脉 + 颈动脉")
    add_picture_fit(s6, assets["fig10"], 0.45, 0.82, 12.43, 5.24)
    add_bottom_facts(s6, [
        "冠脉留一供者实测（A–B）：41 基因纯 RNA 识别 C2 大群命中 82.1%、找回 80.7%；但识别 C2b 命中率降至 24.1%（472/1,956），表明当前纯 RNA 模型难以替代蛋白分型。",
        "6 例颈动脉独立蛋白检验（C–D）：冻结不含 IL7R/DPP4/CCR5 的 R6 模型取前 10%（136 细胞），6/6 患者复现 CD127↑（P=2.2e-4）、CD26↑（P=0.0027）、CCR5↓（P=0.0051）；CD69 非零仅 23.3%，属早期记忆蛋白部分呼应，不直接等同冠脉 C2b 身份。",
    ], y=6.14, font_size=9.5)
    set_notes(s6,
        "这一页展示蛋白模态的不可替代性：纯 RNA 认 C2 大群很准（命中 82.1%），但抠 C2b 命中率掉到 24.1%。"
        "在 6 例独立颈动脉 CITE-seq 中，去掉目标蛋白对应基因排前 10%，6/6 患者全部重复 CD127 升、CD26 升、CCR5 降；因为 CD69 蛋白在颈动脉检出稀疏（23.3%），如实定位为早期记忆蛋白部分呼应，不宣称跨组织确认 C2b 身份。")

    # =========================================================================
    # Slide 7: 4 External Pure Coronary RNA Cohorts
    # =========================================================================
    s7 = prs.slides.add_slide(blank)
    add_header_clean(s7, "另 4 套纯冠脉壁 / 斑块 RNA 整合验证（3,029 纯 CD8）", 7, subtitle="4 套外部冠脉")
    add_picture_fit(s7, assets["fig03"], 0.45, 0.82, 12.43, 5.24)
    add_bottom_facts(s7, [
        "4 套独立外部冠脉共 3,029 纯 CD8：Seurat RPCA 整合后混合熵 0.07 → 0.51，共同聚出低杀伤早期簇 RPCA_C6（197 细胞：76/51/45/25，GZMB 仅 5%）。",
        "方法边界：197 细胞按罗论文迁移回查时 76 归早期记忆样、89 归 GZMK+、32 归杀伤态；提示不同冠脉队列均含低杀伤早期 CD8，但比例受取材与算法影响。",
    ])
    set_notes(s7,
        "另 4 套公开纯冠脉单细胞整合后均向低杀伤早期簇 RPCA_C6 贡献细胞，说明冠脉早期 CD8 并非单一队列偶然；但不同算法边界有移动，定位为外部存在性辅证。")

    # =========================================================================
    # Slide 8: Candidate Live-Cell Surface Panel (AUDIT ITEM 2 FIXED!)
    # =========================================================================
    s8 = prs.slides.add_slide(blank)
    add_header_clean(s8, "待流式验证的活细胞候选表面抗体组合筛选", 8, subtitle="候选工具（待实验验证）")
    add_picture_fit(s8, assets["fig02"], 0.45, 0.82, 12.43, 5.20)
    add_bottom_facts(s8, [
        "基于现有 CITE-seq 筛选候选组合（CD127+ CD26+ CD49f+ CD62L+ CCR5- PD-1-）：留供者预测模型识别 RNA 簇 C2 的 AUC = 0.938；在 C2 内区分 C2b 留一 AUROC = 0.789（加回定义门 CD69/CD95 后的 0.970 属重建原门，非额外独立验证）。",
        "实验边界：上述指标均来自现有 CITE-seq 预测模型，尚未在真实流式分选中验证纯度、回收率与独立表型；未来上机仍需配合基础谱系（CD3/CD8/CD4-）与活细胞门控。",
    ], y=6.14, font_size=9.5)
    set_notes(s8,
        "这一页我们从 200 多个表面抗体中筛出了一套面向活细胞分选的候选表面组合。需要严谨界定：AUC=0.938 是基于现有 CITE-seq 数据识别 RNA 簇 C2 的留供者预测模型结果，"
        "C2 内部加回 CD69/CD95 后的 0.970 属于重建原分组门而非额外独立验证——目前它属于‘待实际流式验证的候选抗体组合’，真正用于实验前还必须实测分选纯度、回收率并配合基础谱系与活细胞门控。")

    # =========================================================================
    # Slide 9: Whole-Coronary Microenvironment Niche -> Leads into Spatial!
    # =========================================================================
    s9 = prs.slides.add_slide(blank)
    add_header_clean(s9, "全冠脉 15 万细胞微环境候选线索：IL7 / CCL21 与 cDC1 互作", 9, subtitle="GSE314596")
    add_picture_fit(s9, assets["fig07"], 0.45, 0.82, 12.43, 5.24)
    add_bottom_facts(s9, [
        "微环境输入候选（图 C）：淋巴管内皮与成纤维细胞高表达 IL7、CCL21、CXCL12，与 C2b 受体配对（20–26/26 例检出），引出早期样 CD8 是否偏居外膜基质/淋巴结构的空间问题。",
        "微环境输出分化（图 D、F）：C2b 偏好表达 XCL1、FLT3L、CD40LG 指向 cDC1，而杀伤态转向 IFNG、CCL5 指向巨噬细胞（纯转录候选，真实空间邻近待空间数据与切片核验）。",
    ])
    set_notes(s9,
        "15 万细胞配受体分析给出重要空间线索：表达 IL7、CCL21、CXCL12 对接 C2b 的主要是淋巴管内皮和成纤维细胞，解剖上偏居血管外膜，而杀伤 CD8 指向巨噬细胞。这自然引出了后面往血管空间去验证的思路。")

    # =========================================================================
    # Slide 10: Purified 26-Donor Clinical Proportions + CD127 (n=23) + Bulk Scores (AUDIT ITEM 3 FIXED!)
    # =========================================================================
    s10 = prs.slides.add_slide(blank)
    add_header_clean(s10, "冠脉临床分组（蛋白纯化口径）、CD127 线索与 6 套 Bulk 评分核查", 10, subtitle="GSE314596 + 6 Bulk")
    add_picture_fit(s10, assets["s10_v2"], 0.42, 0.84, 12.49, 5.18)
    add_bottom_facts(s10, [
        "蛋白纯化比例（图 A，n=26：5 供体 / 9 NICM / 12 ICM）：C2 中位 10.62% / 12.72% / 9.79%（三组 KW P = 0.949），C2b 中位 3.19% / 2.54% / 4.46%（KW P = 0.471），均未检出显著组间差异；但 C2b 表面 CD127 蛋白在心衰组偏低（图 B，HF vs Donor MW P = 0.00090，三组 KW P = 0.0136，有效样本 n = 23，有效对照仅 4 位供体，待独立验证）。",
        "OXPHOS 与 Bulk 收口（图 C）：C2b OXPHOS 转录评分三组 KW P = 0.0104（剔除 4 例待核实后心衰内既往心梗仅 n = 4，P = 0.160）；另 6 套针对不同临床问题的 Bulk 分析未建立稳健的所检验表达评分关联（GSE21545 P = 0.936 为 126 人、25 事件的 T25 评分高低组 log-rank 检验，非 C2 比例），组织细胞混合可能影响结果。",
    ], y=6.12, font_size=9.3)
    set_notes(s10,
        "这一页按核查清单完全统一到了当前蛋白纯化口径并配了新图："
        "看图 A，26 例冠脉在蛋白纯化后，供体/NICM/ICM 三组的 C2 中位比例是 10.62%、12.72%、9.79%（KW P=0.949），C2b 中位比例是 3.19%、2.54%、4.46%（KW P=0.471），均未检出显著组间差异。"
        "但临床并非毫无信号——看图 B，C2b 细胞表面的 CD127（IL-7 受体）蛋白在心衰组显著低于供体（MW P=0.00090，三组 KW P=0.0136）；这里明确标出该蛋白终点有效样本为 23 人，有效非心衰对照只有 4 位供体，因此是值得追的临床关联线索，还必须独立验证。"
        "图 C 区分展示了 C2b 的 OXPHOS 转录评分（KW P=0.0104），并说明 6 套针对不同问题的 Bulk 检验的都是组织表达评分而非细胞比例（如 GSE21545 的 P=0.936 是 126 人、25 事件的 T25 表达评分高低组 log-rank 检验），均未建立稳健关联。")

    # =========================================================================
    # Slide 11: Paired Blood vs Plaque (AUDIT ITEM 4 FIXED!)
    # =========================================================================
    s11 = prs.slides.add_slide(blank)
    add_header_clean(s11, "同患者“斑块 vs 外周血”配对对比：跨血管部位差异观察", 11, subtitle="冠脉 3 对 + 颈动脉 6 对")
    add_picture_fit(s11, assets["s11_paired"], 0.42, 0.80, 12.49, 5.24)
    add_bottom_facts(s11, [
        "跨冠脉 + 颈动脉最稳部位观察（A、C）：8 位可评患者均为斑块侧早期 CD8 的循环归巢基因 SELL 较低（1.094 → 0.361，合并患者级配对检验 q = 0.022，属两部位横断面观察）；全 CD8 中 41 基因早期占比 8 降 1 平（去平局符号 P = 0.0078）。",
        "组织间差异与采样提示（B、D）：冠脉 3/3 例 C2 内 CD69 RNA 经 1,500 UMI 均等抽样亦由 9.3% 升至 70.1%（P = 0.014），颈动脉未见同趋势；原始多患者 TCR 捕获量受采样失衡干扰，第 16 页已用 1,000 次等细胞数抽样校正。",
    ], y=6.14, font_size=9.5)
    set_notes(s11,
        "接着我们看同一个病人的‘斑块 vs 外周血’配对单细胞（冠脉 3 对 + 颈动脉 6 对）。"
        "跨两种血管最一致的部位观察是：8 位可评价患者均为斑块侧的循环归巢基因 SELL 较低，合并患者级配对检验 q=0.022；这里严格表述为两个取材部位的横断面差异，不推论细胞实时迁入的时间顺序。"
        "右下角颈动脉稳/不稳区 TCR 存在显著捕获量不均，我们在第 16 页用等细胞数重抽做了专门处理。")

    # =========================================================================
    # Slide 12: Independent Audit Deconfounding (AUDIT ITEM 8 WORDING FIXED!)
    # =========================================================================
    s12 = prs.slides.add_slide(blank)
    add_header_clean(s12, "同人配对去混杂核查：当前纯 RNA 模型的识别局限", 12, subtitle="去混杂复核 v2")
    add_picture_fit(s12, assets["s12_deconf"], 0.42, 0.84, 12.49, 5.18)
    add_bottom_facts(s12, [
        "评分拆解与深度混杂（A–B）：C2b 相对 C2a 原始净升中约 63% 来自初始侧减弱、37% 来自 C2b_30；9/9 例血液测序深度高于斑块，仅控深度时 C2b_30 为 7/8 升（P = 0.012）。",
        "同时控初始/记忆状态与深度后（B–C）：合并结果降至 4 升 4 降（P = 0.61）——颈动脉归零，冠脉 3/3 仍升但邻近非 C2 CD8 呈同等幅度升高（+0.13~+0.21）；表明在当前模型与所检验条件下，纯 RNA 悬液尚不足以独立证明斑块特异诱导 C2b。",
    ], y=6.14, font_size=9.5)
    set_notes(s12,
        "对配对数据做去混杂压力测试后，把初始/记忆成熟度和测序深度同时拉平，两队列合并 C2b_30 降至 4 升 4 降（P=0.61）；"
        "冠脉 3 例虽仍升高但旁边的非 C2 细胞也升了同等幅度。这说明在当前模型与所检验条件下，单靠纯 RNA 悬液难以证明斑块局部特异诱导 C2b，因此我们将探索重心转向保留血管壁解剖结构的空间数据。")

    # =========================================================================
    # Slide 13: Spatial Pivot Step 1 — Coronary GeoMx Clue
    # =========================================================================
    s13 = prs.slides.add_slide(blank)
    add_header_clean(s13, "空间转向（铺垫）：人冠脉 GeoMx 提示外膜早期信号与 CCL21 线索", 13, subtitle="GSE277170")
    add_picture_fit(s13, assets["v3_geomx"], 0.45, 0.82, 12.43, 5.24)
    add_bottom_facts(s13, [
        "2 例同供体双层冠脉（外膜 20 vs 斑块 13 微区）：外膜早期相对效应评分均高于斑块（调供体/分段/T 表达/深度后 +0.397，P = 0.0179），外膜 CCL21 更高（FDR = 0.035），淋巴结构基因评分与之正相关（r = 0.741）。",
        "诚实边界与升级动因：外膜 20 区中 17 区属 CD4 富集分段，且按基因分排序第 9 区早期评分反为最高（1.315），GeoMx 无法区分具体 CD8 细胞或病理确认聚集区——由此转向同课题连续切片单细胞 CosMx。",
    ], y=6.14, font_size=9.5)
    set_notes(s13,
        "2 例同供体双层人冠脉 GeoMx 提示外膜早期评分与 CCL21 更高，且与淋巴结构基因相关（r=0.741）。"
        "但外膜 20 区里 17 区属 CD4 富集分段，基因分排第 9 的区域评分反而最高（1.315），GeoMx 不能把信号直接归给 CD8。因此我们转向了同课题公开的连续切片单细胞 CosMx（GSE277441）。")

    # =========================================================================
    # Slide 14: Core Observation 2A — Single-Donor CosMx Blind 5-Zone Map (AUDIT FIXED!)
    # =========================================================================
    s14 = prs.slides.add_slide(blank)
    add_header_clean(s14, "空间观察（一）：重度冠脉单细胞 CosMx 零循环盲法五区重建", 14, subtitle="单供体探索 · 重度横断面 3")
    add_picture_fit(s14, assets["cosmx_5zone"], 0.45, 0.80, 12.43, 3.80)

    rows_s14 = [
        ["CD8 筛选口径（重度横断面 3 盲法五区：平滑肌环 + 100 µm B 细胞邻域，零用 TCF7/CD8）",
         "外膜 B 细胞聚集区\n(ELS，0.46 mm²)",
         "外膜过渡区\n(0.95 mm²)",
         "同层非聚集外膜\n(2.81 mm²)",
         "中膜平滑肌环\n(2.38 mm²)",
         "内膜/斑块内部\n(4.84 mm²)"],
        ["Strict CD8（检出 CD3+CD8 且 CD4=0）",
         "35 / 72（48.6%）", "8 / 38（21.1%）", "6 / 29（20.7%）", "6 / 25（24.0%）", "18 / 79（22.8%）"],
        ["UltraClean CD8（再排除疑似 B/髓系混入）",
         "16 / 40（40.0%）", "6 / 23（26.1%）", "3 / 17（17.6%）", "4 / 15（26.7%）", "7 / 32（21.9%）"],
        ["Broad Clean CD8（允许 CD3 漏检宽入口）",
         "66 / 150（44.0%）", "19 / 71（26.8%）", "14 / 94（14.9%）", "9 / 49（18.4%）", "25 / 151（16.6%）"],
    ]
    tbl_s14 = s14.shapes.add_table(4, 6, Inches(0.55), Inches(4.66), Inches(12.23), Inches(1.38)).table
    style_table(tbl_s14, rows_s14, [4.32, 1.63, 1.50, 1.60, 1.53, 1.65], font_size=8.6, header_size=8.5, pad_v=0.025)

    add_bottom_facts(s14, [
        "研究定位与盲法分区：Campos 等（EMBO Mol Med 2025, Fig.5E）已报道该重度冠脉标本存在 B/CD4/HEV 类 ATLO 结构；本分析聚焦其中早期样 CD8 的局部富集——在横断面 3（22,724 细胞，54 FOV，并集 11.965 mm²）仅凭平滑肌环与 100 µm B 细胞数盲划五区，自然浮现同供体内的两处外膜聚集结构（ELS-1 贴壁与 ELS-2 外侧，属单供体内部支持而非两位患者）。",
        "多口径同向富集：三种 CD8 筛选口径下，早期样 CD8（TCF7/CCR7/SELL/IL7R 任一阳性且无杀伤基因）占比均在外膜 ELS 跃升至 40%–49%，而同层非聚集外膜与斑块内部均处 15%–23%（两区未检出稳健差异，P > 0.85）。",
    ], y=6.12, font_size=9.3)
    set_notes(s14,
        "这一页展示我们在单细胞分辨率人冠脉空间切片（GSE277441）上的核心观察，并在副标题明确标注为‘单供体探索·重度冠脉 1 个重点横断面’。"
        "首先尊重原文贡献：Campos 等 2025 年原文图 5E 已经描述了这例重度标本中的类 ATLO 聚集结构（主要讲 B 细胞、CD4 和高内皮微静脉）；"
        "我们新增的问题专门聚焦于：其中早期样 CD8 是否存在局部富集与相对邻近关系？"
        "盲法五区完全不碰 T 细胞或早期基因，只用平滑肌环和 100 微米半径内 B 细胞数划区，自然切出同供体内的两处聚集结构（ELS-1 和 ELS-2，注意这是同一供体内部支持，不是两位独立患者）。"
        "下表显示三种 CD8 口径全部同向：早期样占比在外膜聚集区跃升至 40%–49%，而同层非聚集外膜与斑块内部均只有 15%–23%。")

    # =========================================================================
    # Slide 15: Core Observation 2B — Big-Font Updated Split IL7+ & Anti-Spillover (AUDIT ITEM 5 FIXED!)
    # =========================================================================
    s15 = prs.slides.add_slide(blank)
    add_header_clean(s15, "空间观察（二）：外膜 ELS 敏感性防串扰与质控后 B / IL7 候选邻近拆验", 15, subtitle="单供体 · 质控拆验 v2")
    add_picture_fit(s15, assets["s15_v2"], 0.38, 0.82, 12.57, 5.20)
    add_bottom_facts(s15, [
        "密度、深度与防串扰（A–B）：外膜 ELS 内全部 UltraClean CD8 的网格面积密度约为非聚集外膜的 14 倍（87.0 vs 6.0 / mm²，属网格面积估计而非病理掩膜计量）；匹配 UMI（Strict 48.1% vs 18.5%，P=0.042）、三项前置质控敏感性分析（保留 15,942 细胞，Strict 47.9% vs 22.2%，P=0.0232）、距 B 与 CD4 细胞中心均 >12 µm 敏感性筛选（41.7% vs 14.4%，P=0.00025）、仅看 TCF7|IL7R（24.7% vs 5.3%，P=5e-5）及反向杀伤下降（8.0% vs 20.2%，P=0.0093）均同向成立。",
        "质控后单独拆验（C，质控版·宽入口·外膜同视野 2,000 次条件置换）：早期样 CD8 显著邻近 B 细胞（19.1 vs 66.0 µm，P=0.0005）与 62 个 IL7 检出基质/内皮候选（其中 53 个仅检出 1 条转录本；93.1 vs 152.6 µm，主对照与仅看 TCF7|IL7R 均 P=0.0005；CCL21/19+ 基质质控后 P=0.058）。边界：单供体 RNA 切片、CD4（65.2%）与 CD8 共享微环境，罗论文冠脉样本是否漏掉外膜仍属未核实假说。",
    ], y=6.08, font_size=9.1)
    set_notes(s15,
        "这一页已经按独立核查清单全新重绘为大字号三联图，并把图 C 直接替换为质控后 C5b 表的 B 细胞、CCL21/19+ 基质与 IL7 检出候选的单独拆验结果！"
        "有四处表述我们按核查意见严格精确化："
        "第一，约 14 倍指的是全部 UltraClean CD8 的网格面积密度比（87.0 vs 6.0 / mm²），而非单指早期群，也不等同于病理组织掩膜计量；"
        "第二，防串扰筛选写准为‘距 B 和 CD4 细胞中心均 >12 µm 的敏感性筛选’（41.7% vs 14.4%，P=0.00025）；"
        "第三，图 C 中那 62 个 IL7 检出基质/内皮候选中，有 53 个仅检出 1 条转录本，如实标出而非称作‘高表达’，但它在质控版、宽入口、外膜同视野 2,000 次置换中无论主对照还是仅看 TCF7|IL7R 均稳定为 P=0.0005（CCL21+ 基质质控后为边缘 P=0.058）；"
        "第四，这仍是单供体 RNA 探索观察（CD4 占 65.2% 共享微环境），而‘罗论文冠脉样本是否漏掉外膜’也仍属待核实假说，必须靠后续多供体含外膜冠脉切片蛋白验证。")

    # =========================================================================
    # Slide 16: Dedicated Big-Font Slide for Direction 3A (Paired Plaque TCR)
    # =========================================================================
    s16 = prs.slides.add_slide(blank)
    add_header_clean(s16, "方案三（A）：配对斑块等细胞数抽样 TCR 与精确 Kitagawa 分解", 16, subtitle="GSE330825 · n=6/5")
    add_picture_fit(s16, assets["s16_v2"], 0.42, 0.84, 12.49, 5.18)
    add_bottom_facts(s16, [
        "等细胞数抽样与克隆架构（A）：1,000 次等细胞数重抽消除患者 C 捕获失衡（稳定 21 vs 不稳 915 细胞，扩增率由虚高 85.0% 校回 47.4%），5 例汇总两区扩增率（36.6% vs 40.4%，P=0.73）与克隆丰富度（19.3 vs 21.3，P=0.45）均未检出稳健差异；匹配 4 位患者（B/C/D/F）从单克隆至超扩增克隆，早期样占比由 19.0% → 19.9% → 9.5%，杀伤由 53.0% 升至 74.9%，支持早期样 CD8 偏居低扩增细胞库的假说。",
        "精确 Kitagawa 分解（B）：跨区共享克隆在不稳定区表现出较低的 GZMK 表达——细胞加权 5/5 患者下降（配对 t P = 0.0032，5 人双侧符号翻转理论下限 P = 0.0625；51 个严格共享克隆 31 降 / 8 平 / 12 升；等克隆权 4/5 降），而 Early4 两区未检出稳健差异（-0.012，P=0.64）。注：属多患者同向观察，暂不推论定向分化。",
    ], y=6.10, font_size=9.3)
    set_notes(s16,
        "按核查意见的投影展示建议，我们将方案三拆成两页大字号图分别汇报。本页专讲方案三 A（5 对同患者稳定 vs 不稳定颈动脉斑块配对 TCR）："
        "左图用 1,000 次等细胞数抽样彻底纠正了患者 C 的捕获失衡，扩增率与丰富度在两区未检出稳健差异；而在克隆规模梯度里，早期样占比随扩增规模增大明显回落（匹配 4 人 19.0% → 19.9% → 9.5%），支持早期样 CD8 偏居低扩增细胞库的假说。"
        "右图精确 Kitagawa 分解是方案三最值得汇报的新观察：跨区共享克隆在不稳定区表现出较低的 GZMK 表达（细胞加权 5/5 下降，配对 t P=0.0032，5 人穷举双侧符号翻转理论下限 P=0.0625；51 个共享克隆 31 降 / 8 平 / 12 升；等克隆权 4/5 降）。我们克制地将其定位为多患者同向观察，不超前推论细胞被诱导转化。")

    # =========================================================================
    # Slide 17: Dedicated Big-Font Slide for Direction 3B + NEW GSE190570 40-Patient CAD CITE-seq!
    # =========================================================================
    s17 = prs.slides.add_slide(blank)
    add_header_clean(s17, "方案三（B）与新增临床验证：症状队列排雷及 40 例 CAD 外周血 CITE-seq", 17, subtitle="4 临床队列整合核查")
    add_picture_fit(s17, assets["s17_v2"], 0.38, 0.84, 12.57, 5.16)
    add_bottom_facts(s17, [
        "颈动脉症状排雷与冠脉次级线索（A–B）：识别常规 log2(CPM+1) 均值受文库深度污染（r=0.43–0.96）后，改用通路总和及二项期望对齐敏感性分析（200×），在两套独立颈动脉症状队列（GSE309462 12 人 + GSE253903 7 人 [143 候选 vs 467 参照]）中均未检出稳健差异；冠脉 25 例 C2 内 edgeR 显示心衰组 STAT5 相关转录程序偏低（-0.083，基因集置换 P=0.0046；供体 LVEF 57–75% vs 心衰 7–40% 范围不重叠，LVEF 关联与组间差难区分）。",
        "新增 40 例冠脉造影分级 CAD 外周血 CITE-seq（C，GSE190570，22 高 vs 18 低 Gensini，13,666 纯 CD8）：暴露未控板 CD127+ 下降（P=0.003）实为 Plate1&2(全高) vs Plate3&4(全低) 染色批次假象，控板及减同人背景后循环早期 CD8 表面 CD127 未见差异（板内置换 P=0.265）；血中 CD69+CD95+ 早期态仅 0.22%（30/13,666，对比冠脉壁 4.41%），蛋白级佐证 C2b 偏居组织；表面 TSCM（CCR7+RA+CD95+）仅见非显著正向趋势（+1.94%，置换 P=0.141）。",
    ], y=6.06, font_size=9.0)
    set_notes(s17,
        "这一页把全部临床队列的排雷与新增验证集中讲透："
        "图 A 展示两套独立颈动脉症状队列（12 人 + 7 人）在改用通路总和及二项期望对齐敏感性分析后，均未检出稳健的早期比例或 IL-7 信号差异；"
        "图 B 展示冠脉 25 例 C2 内心衰组 STAT5 相关转录程序偏低（-0.083，基因集置换 P=0.0046），与第 10 页 CD127 蛋白下降同向，但也明确标出供体 LVEF 57–75% 与心衰 7–40% 范围不重叠，LVEF 关联与组间差异难以区分。"
        "图 C 是我们最新按预设定假说验证的 40 例冠脉造影分级 CAD 患者外周血 CITE-seq（GSE190570，51 种表面蛋白）："
        "第一，我们抓住了 Plate1&2（全高 DM）vs Plate3&4（全低 DM）的板间染色批次假阳性，控板并减去同人单核/B 细胞阴性背景后，重度与轻度 CAD 的循环早期 CD8 CD127 蛋白无差（板内置换 P=0.265）；"
        "第二，极有生物学意义的是，冠脉壁占 4.41% 的 CD69+CD95+ 早期态，在 40 例 CAD 外周血 13,666 个纯 CD8 中仅 30 个（0.22%），直接从蛋白水平印证 C2b 偏居血管组织；"
        "第三，经典循环表面 TSCM（CCR7+CD45RA+CD95+）在重度 CAD 呈微弱正向趋势但未达显著（+1.94%，置换 P=0.141），严格如实报阴性，绝不硬凑。")

    # =========================================================================
    # Slide 18: Full-Chain Evidence Reconciliation Ledger
    # =========================================================================
    s18 = prs.slides.add_slide(blank)
    add_header_clean(s18, "阶段证据总账：已核实观察、已排雷项与诚实边界", 18)
    rows_s18 = [
        ["研究维度", "核心量化观察", "复核状态与稳健性", "诚实边界与待补验证"],
        ["① 冠脉多模态表型\n（最扎实基石）",
         "26 例人冠脉纯 CD8（15,973）按 GMM CLR 阈值拆出 C2b（704）；独立记忆蛋白 CD45RO 20/21 更高；6 例颈动脉独立蛋白部分呼应 CD127↑/CD26↑/CCR5↓（6/6）",
         "★核查确认稳健\n纯 RNA 认 C2b 命中仅 24.1%；新增 40 例 CAD 血蛋白证血中 CD69+CD95+ 仅 0.22%",
         "C2b 为本项目新增蛋白细分；6 抗组合（AUC 0.938）属待实测流式验证候选"],
        ["② 冠脉单细胞空间\n（重点探索观察）",
         "重度冠脉横断面 3 盲法五区：外膜 ELS 早期样 CD8 占 40%–49% vs 非聚集外膜/斑块 15%–23%；全部 UltraClean CD8 密度约 14×；质控后邻近 B（19.1 µm）与 62 个 IL7 候选（93.1 µm，P=0.0005）",
         "★多口径稳健\n匹配深度 + 中心距 >12 µm + 仅看 TCF7|IL7R + 三项前置质控敏感性（P=0.0232）全通过",
         "单供体（n=1）RNA 切片、CD4/CD8 共享微环境；双 ELS 属同供体；亟需多供体含外膜蛋白切片验证"],
        ["③ 配对血 vs 斑块\n与跨区克隆状态",
         "8 位可评患者斑块侧 SELL 均较低（合并 q=0.022）；5 例配对斑块跨区共享克隆在不稳定区表现出较低的 GZMK 表达（加权 5/5 降，t P=0.0032 / 翻转 P=0.0625；51 克隆 31↓/8平/12↑）",
         "★去偏复核通过\n1,000 次等细胞数抽样消捕获偏倚；精确 Kitagawa 分解验证",
         "当前纯 RNA 悬液尚不足以单证局部诱导 C2b；克隆观察 n=5，暂不推论定向转化；偏居低扩增库属假说"],
        ["④ 临床关联与\n系统排雷收口",
         "蛋白纯化 C2（P=0.949）/ C2b（P=0.471）比例无组间差；6 Bulk 表达评分、2 套颈动脉症状（12+7 人）及新增 40 例 CAD 血 CD127（控板 P=0.265）均未检出稳健差异；保留冠脉 C2b 表面 CD127 下降线索（P=0.00090，有效 n=23）",
         "★完成系统排雷\n暴露文库深度（r=0.965）与板间批次假阳性，如实保留全部阴性结果",
         "CD127 有效对照仅 4 位供体且外周血未复现，说明临床差异更可能在组织定位/病理特征或细胞功能反应而非单纯比例"],
    ]
    tbl_s18 = s18.shapes.add_table(5, 4, Inches(0.55), Inches(0.86), Inches(12.23), Inches(6.02)).table
    style_table(tbl_s18, rows_s18, [2.05, 4.30, 2.70, 3.18], font_size=9.1, header_size=9.9, pad_v=0.035)
    set_notes(s18,
        "江老师，这一页把全部工作压成四条清晰总账：最值得推进的是冠脉多模态蛋白表型、单供体外膜聚集区局部空间富集、以及患者内共享克隆的 GZMK 表达差异；"
        "同时我们把包括今天新增 40 例 CAD 外周血 CITE-seq 在内的全部临床队列系统排雷完毕——结果非常清楚：纯靠公开数据找‘细胞比例与临床轻重的关系’已经给出明确阴性答案，"
        "真正能补上临床意义的突破口，就在下一页向您请示的实体临床标本验证。")

    # =========================================================================
    # Slide 19: Next-Step Clinical Validation Proposal for Prof. Jiang (AUDIT ITEM 7 FIXED!)
    # =========================================================================
    s19 = prs.slides.add_slide(blank)
    add_header_clean(s19, "下一步向老师请示：按可获临床材料分轨推进独立验证", 19)
    add_text(s19, 0.55, 0.82, 12.23, 1.00,
             "【汇报结论与请示核心】目前已有扎实的冠脉蛋白异质性、单供体外膜聚集区空间富集与患者内共享克隆观察，以及冠脉 C2b 表面 CD127 下降线索（有效对照仅 4 例供体）；但尚不能推出疾病预测或保护作用。\n"
             "【向老师请示】组内或合作临床目前更易获得“保留外膜、带独立病理资料的多患者冠脉切片”，还是“配对临床血样/新鲜组织”？按材料条件分轨启动预验证，同步整理现有已验证结果文稿。",
             size=10.1, color=INK, line_spacing=1.28)

    dir_rows = [
        ["验证路径（按优先级）", "预先规定的比较设计与实施要点", "明确回答的问题与推论边界"],
        ["第一优先（首选，需血管切片）：\n多供体【含外膜】冠脉切片\n空间定位与病理关联预验证",
         "• 材料：争取保留【外膜 + 中膜 + 斑块】且带独立病理评分的多患者冠脉切片（初步计划 5–8 例预实验，后续规模按可用 CD8 细胞数与患者间变异评估）。\n"
         "• 比较与读数：每例患者内比较聚集外膜 vs 非聚集外膜 vs 斑块，同时记录【单位面积目标细胞数】与【占总 CD8 比例】，归到患者层面统计并关联独立病理特征。\n"
         "• 染色设计：CD8 + TCF7 + CD20 + CD69 + CD95（CD45RO 继续作独立检测读数，不并入原定义门；可选辅盘补 IL-7 / CD127）。",
         "直接回答：① 多供体是否稳定复现外膜 ELS 早期样 CD8 局部富集；② 外膜 ELS 驻留者蛋白表型是否与 C2b 一致；③ 局部富集是否关联斑块炎症/纤维帽等独立病理特征。\n"
         "明确边界：横断面染色先回答定位与蛋白表型，不直接证明自我更新、IL-7 驱动、克隆转换或既往队列取材差异。"],
        ["第二优先（若可获新鲜细胞/血）：\n临床样本 IL-7 反应功能验证\n或 ACS 配对动态随访",
         "• 功能路线：围绕冠脉 CD127 下降线索，比较患者与对照及同患者【未刺激 vs IL-7 刺激】配对反应（独立读数：pSTAT5、细胞存活或增殖；先完成候选 6 抗组合的实际流式纯度与回收率验证）。\n"
         "• 血液随访路线（若主获血样）：固定早期样 CD8 定义，设计 ACS 急性期 vs 恢复期配对（稳定冠心病参照），预先控制采血时间、年龄与用药。",
         "将“受体蛋白差异”推进到“细胞功能反应差异”（即使比例不变亦可形成临床意义），或获得时间动态证据。\n"
         "明确边界：不能用 CD127 低直接代替功能差，不能把外周血表型直接叫作组织 C2b，也不单凭刺激实验认定自我更新。"],
        ["同步推进（立即可行）：\n整理现有结果阶段文稿",
         "以已验证的“冠脉多模态蛋白异质性 + 单供体空间观察 + 患者内共享克隆 GZMK 差异 + 全链路阴性排雷”搭建论文主干，完整保留全部阴性结果与统计口径记录。",
         "不依赖新标本即可形成高质量学位论文核心章与严谨初稿；是否及何时冲刺更高目标期刊，待独立验证数据落地后客观评估。"],
    ]
    tbl_s19 = s19.shapes.add_table(4, 3, Inches(0.55), Inches(1.94), Inches(12.23), Inches(5.02)).table
    style_table(tbl_s19, dir_rows, [2.55, 5.25, 4.43], font_size=9.1, header_size=10.0, pad_v=0.032)
    set_notes(s19,
        "江老师，最后一页是我们梳理后的分轨请示方案，没有夸大承诺，也没有盲目等显著性才来汇报："
        "第一优先最贴合我们现在最强的空间和蛋白线索——如果组里或合作临床能拿到保留外膜、带独立病理评分的多患者冠脉切片，我们先做 5 到 8 例预实验（后续规模按实测可用 CD8 数与患者间变异评估），"
        "在同一位患者内同时定量单位面积细胞数和占总 CD8 比例，并把定位结果对接独立病理特征；同时清楚界定，一次染色先解决定位和蛋白表型，不代替功能或克隆转化机制。"
        "如果现阶段临床更容易拿到新鲜血样或细胞，我们可以走第二条路：先实测验证候选表面组合的流式表现，再围绕 CD127 线索做未刺激 vs IL-7 刺激的 pSTAT5/存活配对功能检验，或做 ACS 急性期与恢复期配对随访。"
        "请老师帮忙把关，看看我们最适合先从哪类临床标本切入！谢谢老师！")

    prs.save(str(OUT_PPTX))
    print(f"[PPTX 20261203] SAVED: {OUT_PPTX} ({OUT_PPTX.stat().st_size:,} bytes, {len(prs.slides)} slides)")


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
    print(f"[DOCX 20261203] SAVED: {OUT_DOCX} ({OUT_DOCX.stat().st_size:,} bytes)")


if __name__ == "__main__":
    build_ppt()
    build_docx_from_md()
