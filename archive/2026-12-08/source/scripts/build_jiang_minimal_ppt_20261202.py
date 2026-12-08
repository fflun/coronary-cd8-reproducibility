# -*- coding: utf-8 -*-
"""生成面向江老师的极简学术风格（去 AI 味）16:9 空间主线与全链定稿版汇报 PPT（18 页）及配套 Word 讲稿。

沿用 2026-11-29 经验证的极简学术视觉规范（纯白底、深海蓝 #1E406B 细线点缀、无 KPI 卡片/彩色胶囊、
图占主画面 75%~85%、底部 2 条凝练事实、每页完整口语演讲备注），升级为 2026-12-02 最终共识主线：
  “冠脉多模态发现 C2a/C2b 异质性（26 例）→ 配对血/斑块摸清纯 RNA 边界 → 冠脉 GeoMx 线索到
   单细胞 CosMx 锁定外膜 B 细胞聚集区（ELS）与 IL7+ 基质落脚点（单供体突破）→ 方案三配对斑块
   TCR 控细胞数分解（共享克隆 GZMK 5/5 降 + 低扩增细胞库假说）与两套颈动脉症状队列 IL-7 排雷
   → 向江老师请示启动多供体含外膜冠脉切片 mIF 验证”。

严格写入全新独立目录：
  C:\\Users\\CYZ20\\Documents\\单细胞测序\\reports\\江老师汇报_20261202_空间主线与全链定稿版\\
不触碰、不覆盖任何历史封存目录。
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
OUT_DIR = ROOT / "reports" / "江老师汇报_20261202_空间主线与全链定稿版"
ASSETS = OUT_DIR / "slides_assets"
OUT_PPTX = OUT_DIR / "冠脉早期记忆样CD8空间定位与全链进展_20261202.pptx"
OUT_MD = OUT_DIR / "01_课题全流程通俗复盘与逐页讲稿_20261202.md"
OUT_DOCX = OUT_DIR / "01_课题全流程通俗复盘与逐页讲稿_20261202.docx"

# Verified source figures (read-only)
SRC_NEW01 = ROOT / "results/figures/冠脉大类与T细胞状态_20261127_v2/01_冠脉全组织与全量T细胞状态.png"
SRC_NEW02 = ROOT / "results/figures/冠脉大类与T细胞状态_20261127_v2/02_全量T细胞UMAP_C2单色高亮.png"
SRC_NEW03 = ROOT / "results/figures/冠脉大类与T细胞状态_20261127_v2/03_CD8内部六种状态.png"
SRC_FIG01 = ROOT / "results/figures/LUO_DISCOVERY_REFINEMENT_v1/Fig01_Module1_DualModality_Purification_C2a_C2b_and_4Stage_Trajectory.png"
SRC_FIG10 = ROOT / "reports/给老师检查的阶段汇报_20261124/figures_ppt_clean/Fig10_v2_RNA_Surrogate_Benchmark_and_Carotid_Independent_Protein.png"
SRC_FIG03 = ROOT / "reports/给老师检查的阶段汇报_20261124/figures_ppt_clean/Fig03_clean_layout_for_PPT.png"
SRC_FIG02 = ROOT / "results/figures/LUO_DISCOVERY_REFINEMENT_v1/Fig02_LiveCell_Surface_Surrogate_CD26_CD49f_LODO_and_Carotid_Validation.png"
SRC_FIG07 = ROOT / "reports/给老师检查的阶段汇报_20261124/figures_ppt_clean/Fig07_clean_layout_for_PPT.png"
SRC_FIG05 = ROOT / "results/figures/LUO_CLOSURE_ERRATA_v4/Fig05_v4_Observational_OXPHOS_Transcriptional_Score_CD127_and_Clean_KEGG.png"
SRC_V3_GEOMX = ROOT / "results/PLAQUE_BULK_AND_SPATIAL_REVISED_20261128_v3/figures/Fig2_Coronary_GeoMx_Revised_v3.png"
SRC_S16_PAIRED = ROOT / "results/PAIRED_BLOOD_PLAQUE_DECONFOUNDED_20261129_v2/figures/Fig_Slide16_Paired_AuditProof_v2.png"
SRC_S17_DECONF = ROOT / "results/PAIRED_BLOOD_PLAQUE_DECONFOUNDED_20261129_v2/figures/Fig_Deconfounded_C2b_Audit_v2.png"

# New 2026-12-02 breakthrough figures (read-only, all independently verified)
SRC_COSMX_5ZONE = ROOT / "results/CORONARY_COSMX_SPATIAL_CD8_20261202_v1/figures/C1_Severe_S496626_Blind_5Zone_Verification.png"
SRC_COSMX_MAIN = ROOT / "results/CORONARY_COSMX_SPATIAL_CD8_20261202_v1/figures/Fig_Coronary_CosMx_ELS_Spatial_CD8_v1.png"
SRC_DIR3_MAIN = ROOT / "results/DIRECTION3_CLONE_AND_SYMPTOM_IL7R_20261202_v1/figures/Fig_Direction3_TCR_Rarefaction_And_IL7_Audit_v1.png"

ALL_SOURCES = [
    SRC_NEW01, SRC_NEW02, SRC_NEW03, SRC_FIG01, SRC_FIG10, SRC_FIG03,
    SRC_FIG02, SRC_FIG07, SRC_FIG05, SRC_V3_GEOMX, SRC_S16_PAIRED,
    SRC_S17_DECONF, SRC_COSMX_5ZONE, SRC_COSMX_MAIN, SRC_DIR3_MAIN,
]
for p in ALL_SOURCES:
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
SOFT_BG = RGBColor(0xF1, 0xF5, 0xF9)

TOTAL_SLIDES = 18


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
    out["fig05"] = crop_vertical(SRC_FIG05, ASSETS / "s10_Fig05_v4_clinical.png", 340, 3305, pad=12)
    out["s11_paired"] = crop_vertical(SRC_S16_PAIRED, ASSETS / "s11_Paired_Blood_Plaque_TCR.png", 0, 2760, pad=12)
    out["s12_deconf"] = crop_vertical(SRC_S17_DECONF, ASSETS / "s12_Deconfounded_C2b_v2.png", 255, 2040, pad=12)
    out["v3_geomx"] = crop_vertical(SRC_V3_GEOMX, ASSETS / "s13_v3_Coronary_GeoMx.png", 315, 3270, pad=12)
    # New 2026-12-02 figures (trim redundant figure suptitles, preserve 100% panel titles A/B/C/D)
    out["cosmx_5zone"] = crop_vertical(SRC_COSMX_5ZONE, ASSETS / "s14_CosMx_Blind_5Zone.png", 120, 1364, pad=12)
    out["cosmx_main"] = crop_vertical(SRC_COSMX_MAIN, ASSETS / "s15_CosMx_ELS_Spatial_Main.png", 272, 3180, pad=12)
    out["dir3_main"] = crop_vertical(SRC_DIR3_MAIN, ASSETS / "s16_Dir3_TCR_And_IL7_Audit.png", 272, 3180, pad=12)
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
    title_w = 10.2 if subtitle else 12.1
    add_text(slide, 0.55, 0.22, title_w, 0.46, title, size=18.5, color=BLACK, bold=True, valign=MSO_ANCHOR.MIDDLE)
    if subtitle:
        add_text(slide, 10.65, 0.26, 2.13, 0.36, subtitle, size=9.6, color=MUTED,
                 align=PP_ALIGN.RIGHT, valign=MSO_ANCHOR.MIDDLE)
    add_line(slide, 0.55, 0.72, 12.23, 0.014, RULE)
    add_text(slide, 11.6, 7.12, 1.18, 0.24, f"{page_num} / {TOTAL_SLIDES}",
             size=9.5, color=MUTED, align=PP_ALIGN.RIGHT)


def add_bottom_facts(slide, lines, y=6.20, font_size=9.9):
    add_line(slide, 0.55, y - 0.07, 12.23, 0.010, RULE)
    tb = slide.shapes.add_textbox(Inches(0.55), Inches(y), Inches(12.23), Inches(0.92))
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


def style_table(tbl, rows, col_widths, font_size=9.5, header_size=10.2, pad_v=0.04):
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
    add_line(s1, 0.85, 1.58, 0.07, 2.75, ACCENT)
    add_text(s1, 1.18, 1.54, 11.2, 1.65,
             "人冠状动脉早期记忆样 CD8 T 细胞：\n多模态表型异质性、外膜空间定位与全链验证",
             size=30, color=BLACK, bold=True, line_spacing=1.22)
    add_text(s1, 1.18, 3.38, 11.0, 0.72,
             "课题空间主线重构与阶段定稿汇报（含冠脉单细胞空间 CosMx、配对 TCR 分解与症状队列审计）",
             size=15.0, color=MUTED)
    add_line(s1, 1.18, 4.62, 10.9, 0.012, RULE)
    add_text(s1, 1.18, 4.82, 11.2, 1.95,
             "核心主线：冠脉多模态发现早期记忆样 CD8（C2a/C2b）→ 配对血/斑块摸清纯 RNA 天花板 → 单细胞空间锁定外膜 ELS 与 IL7+ 基质\n"
             "          → 控细胞数 TCR 揭示跨区共享克隆状态变化 → 两大颈动脉症状队列完成 IL-7 排雷 → 请示启动多供体 mIF 验证\n"
             "主队列与外部验证：GSE314596（26 份冠脉蛋白+RNA）、4 冠脉 + 2 颈动脉、2 套同人血/斑块配对与 TCR（GSE196943 / GSE330825）\n"
             "空间与临床审计：冠脉 GeoMx（GSE277170）→ 连续切片 CosMx（GSE277441，22,724 细胞）、6 套 Bulk、2 套颈动脉症状队列\n"
             "汇报日期：2026 年 12 月 2 日",
             size=10.6, color=MUTED, line_spacing=1.42)
    set_notes(s1,
        "江老师您好，今天向您汇报人冠脉早期记忆样 CD8 T 细胞课题升级后的完整定稿进展。"
        "上次汇报后，我们借鉴了您推荐的陆瑶老师几篇血管免疫论文的提问思路——把原来的 C2a/C2b 放回‘细胞表型描述’的位置，"
        "把整个课题主线升级为一个独立的血管解剖与病变问题：这群早期记忆样 CD8 在人冠脉血管壁的什么具体位置落脚？到了不同病变区域，同一个克隆的状态有没有变化？"
        "沿着这条新主线，我们在单细胞分辨率的人冠脉 CosMx 空间切片、配对斑块 TCR 和两套独立颈动脉症状队列上都拿到了非常清晰的新结果，"
        "并且全部经过了多轮交叉复核，今天特意来向您汇报全链进展，并请示下一步最核心的切片验证实验。")

    # =========================================================================
    # Slide 2: Strategic Pivot & 6-Category Data Overview Table
    # =========================================================================
    s2 = prs.slides.add_slide(blank)
    add_header_clean(s2, "课题主线升级（对标陆瑶团队思路）与六类公开数据总览", 2)
    add_text(s2, 0.55, 0.82, 12.23, 0.86,
             "思路升级：借鉴陆瑶团队（2023 ATVB 血管免疫结构定位、2025 Circulation 跨时间通路、2026 Circulation 血管解剖定位→机制验证），"
             "为课题建立独立于细胞分组的血管空间与病变对照——追问① 早期记忆样 CD8 落在冠脉血管壁哪一层？② 跨稳/不稳斑块共享克隆状态是否变化？③ 临床症状与 IL-7 线索能否成立？",
             size=10.5, color=INK, line_spacing=1.26)
    rows_s2 = [
        ["数据模块与取材部位", "样本与细胞 / 区域规模", "测序模态", "核心产出与已核清边界"],
        ["1. 冠脉主队列\nGSE314596（含外膜）", "26 份（5 供体 / 9 非缺血 / 12 缺血心衰）\n全组织 150,339；纯 CD8 15,973（含 188 ISG）",
         "scRNA +\n200+ 蛋白", "核心基石：识别 C2、CD69/CD95 划 C2b（704）、独立 CD45RO（20/21 更高）及微环境/STAT5 线索"],
        ["2. 外部单细胞对照\n4 冠脉 + 2 颈动脉", "4 冠脉 3,029 纯 CD8；颈动脉 GSE253902（6 例蛋白）+\nGSE159677（3 例斑块核心 vs 邻近壁）",
         "scRNA /\n表面蛋白", "4 套冠脉复现低杀伤早期簇；6 例颈动脉独立蛋白复现 CD127↑/CD26↑/CCR5↓（6/6）"],
        ["3. 同人血 vs 斑块 & TCR\nGSE196943 & GSE330825", "冠脉 3 对血/斑块（8,020 CD8）；颈动脉 6 对血/斑块\n（含 5 对稳/不稳区 + 2,337 严格配对 TCR）",
         "配对 scRNA\n+ scTCR", "最稳部位差 SELL 8/8↓；控深度状态摸清纯 RNA 边界；等量抽样分解见共享克隆 GZMK 5/5 降"],
        ["4. ★冠脉空间突破\nGeoMx → CosMx 连续切片", "GeoMx GSE277170（2 例外膜 20 vs 斑块 13 区）→\n同课题连续切片 CosMx GSE277441（重度 22,724 细胞）",
         "GeoMx WTA +\nCosMx 单细胞", "单细胞盲法五区锁定早期样 CD8 富集于外膜 B 细胞聚集区（ELS）并邻近 IL7+ 基质（单供体突破）"],
        ["5. 斑块 Bulk 与症状排雷\n6 Bulk + 2 症状单细胞", "6 套 Bulk（含 126 例术后随访）+ 2 套独立颈动脉症状\n单细胞（GSE309462 6v6 + GSE253903 3v4）",
         "Bulk / scRNA\n去偏审计", "消除深度零膨胀偏倚后，两套颈动脉症状队列（12 人 + 7 人）均未检出早期比例或 IL-7 稳健差异"],
        ["6. 预查排除 / 降级项\nVisium & Xenium", "Visium 4 切片（冠脉仅 7–9 个 CD8 信号点）；\nXenium GSE294466（两套探针缺 TCF7/CD69/CCR7）",
         "空间预查\n主动排雷", "提前排除分辨率不足与缺核心基因探针数据，聚焦高分辨率 CosMx 与配对验证"],
    ]
    tbl_s2 = s2.shapes.add_table(7, 4, Inches(0.55), Inches(1.74), Inches(12.23), Inches(5.26)).table
    style_table(tbl_s2, rows_s2, [2.35, 3.85, 1.32, 4.71], font_size=9.1, header_size=10.0, pad_v=0.03)
    set_notes(s2,
        "这一页总览我们升级后的主线和动用的全部六类公开数据。最核心的变化是把‘表型拆分’和‘空间/病变问题’解耦了："
        "即便未来学界认为 C2a 和 C2b 之间存在连续过渡，只要‘早期记忆样 CD8 特异性落脚在冠脉外膜淋巴聚集区’和‘跨区共享克隆在不稳定区下调 GZMK’这两条独立轴成立，整个课题依然立得住。"
        "表格第 4 行和第 5 行就是本轮新增的核心突破和彻底排雷。")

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
        "先快速回顾主队列基石：GSE314596 采集了 26 份包含外膜在内的人冠脉全层血管壁，15 万细胞分成八大类。右图无下采样画了 4 万多个 T 细胞，红色目标群 C2 占 5.3%（2,153 个）。"
        "这里顺便埋一个重要伏笔：这套冠脉数据保留了外膜层，后面单细胞空间会告诉我们为什么这一点至关重要。")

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
        "右图（B）：经 CD4/CD8 表面蛋白剔除隐匿 CD4 后保留 15,973 个纯 CD8（六态含 188 ISG），C2 完整聚于左上角，按 CD69/CD95 蛋白拆为 C2a（1,449）与 C2b（704）。",
    ])
    set_notes(s4,
        "左图在全 T 图中单独高亮 C2；右图用 CD4/CD8 表面蛋白做二次安检，去掉隐匿 CD4 混杂后得到 15,973 个纯 CD8，C2 整齐聚在左上角。"
        "注意浅粉 C2a 和深红 C2b 在 RNA 坐标里相互穿插，说明纯 RNA 很难区分二者，必须靠表面蛋白。")

    # =========================================================================
    # Slide 5: Core Discovery 1 — C2b Protein Subtyping & CD45RO 20/21
    # =========================================================================
    s5 = prs.slides.add_slide(blank)
    add_header_clean(s5, "核心发现（一）：C2 内 CD69+CD95+ 亚群（C2b）与独立蛋白 CD45RO 验证", 5, subtitle="GSE314596")
    add_picture_fit(s5, assets["fig01"], 0.45, 0.82, 12.43, 5.24)
    add_bottom_facts(s5, [
        "蛋白纯化剔除 684 个隐匿 CD4 后保留 15,973 纯 CD8（C2 = 2,153，26/26 样本均有）；C2 内按 CD69、CD95 双阳（约 2 SD 谷底）划出 C2b（704），余 1,449 为 C2a 对照。",
        "最扎实独立读数：完全未参与分组的记忆蛋白 CD45RO 在 20 / 21 份可配对冠脉中均为 C2b 更高；拟时序呈 C2a < C2b < GZMK+ < PRF1+ 连续演化梯度。",
    ])
    set_notes(s5,
        "这是我们第一块最扎实的表型基石：在 2,153 个冠脉早期 CD8（C2）里，按 CD69 和 CD95 表面蛋白双阳切出 704 个 C2b。"
        "关键检验在于，完全没用来分组的独立记忆蛋白 CD45RO，在 21 份可配对冠脉里有 20 份都是 C2b 明显更高，说明 C2b 是冠脉壁里真实存在的、经历过抗原刺激的早期记忆态。")

    # =========================================================================
    # Slide 6: 41-Gene RNA Benchmark & 6-Carotid Independent Protein Check
    # =========================================================================
    s6 = prs.slides.add_slide(blank)
    add_header_clean(s6, "纯 RNA 识别边界与 6 例颈动脉独立蛋白呼应", 6, subtitle="冠脉 + 颈动脉")
    add_picture_fit(s6, assets["fig10"], 0.45, 0.82, 12.43, 5.24)
    add_bottom_facts(s6, [
        "冠脉留一供者实测（A–B）：41 基因纯 RNA 识别 C2 大群命中 82.1%、找回 80.7%；但抠取 C2b 命中率降至 24.1%（472/1,956），证实蛋白分型不可替代。",
        "6 例颈动脉独立蛋白检验（C–D）：冻结不含 IL7R/DPP4/CCR5 的 R6 模型取前 10%（136 细胞），6/6 患者全部复现 CD127↑（P=2.2e-4）、CD26↑（P=0.0027）、CCR5↓（P=0.0051）。",
    ])
    set_notes(s6,
        "这一页说明为什么我们一直强调蛋白模态的价值：单靠 41 基因纯 RNA 认 C2 大群很准（命中 82.1%），但抠 C2b 命中率掉到 24.1%。"
        "在 6 例独立人颈动脉 CITE-seq 中，去掉对应基因后排前 10%，6 位患者全部重复 CD127 升、CD26 升、CCR5 降；因为颈动脉 CD69 蛋白检出稀疏（非零 23.3%），我们如实只报早期记忆蛋白呼应。")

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
        "除了主队列，另外 4 套公开纯冠脉单细胞整合后都能稳定贡献到低杀伤早期簇 RPCA_C6，说明这群细胞不是单个队列的偶然现象。"
        "但纯 RNA 在不同算法下边界存在一定浮动，因此它定位为跨队列存在性辅证。")

    # =========================================================================
    # Slide 8: Live-Cell 6-Antibody Surface Panel (Phase-2 Tool)
    # =========================================================================
    s8 = prs.slides.add_slide(blank)
    add_header_clean(s8, "面向二期活细胞分选的纯表面 6 抗组合面板", 8, subtitle="活选工具储备")
    add_picture_fit(s8, assets["fig02"], 0.45, 0.82, 12.43, 5.24)
    add_bottom_facts(s8, [
        "因核内因子 TCF7 破膜染色无法保活，从 200+ 抗体中筛出 6 抗纯表面组合（CD127+ CD26+ CD49f+ CD62L+ CCR5- PD-1-），留一识别 C2 的 AUC = 0.938。",
        "在 C2 内部区分 C2b：仅凭该 6 个非定义抗体留一 AUROC = 0.789（AUPRC = 0.620）；加回表面定义门 CD69、CD95 后达 0.970，可直接服务二期功能分选。",
    ])
    set_notes(s8,
        "为了给后续活细胞功能实验提前铺路，我们从 200 多个表面抗体里筛出了一套不用破膜的纯表面 6 抗组合，留一识别 C2 的 AUC 达到 0.938，加上 CD69/CD95 就能直接分选活的 C2b 做体外功能验证。")

    # =========================================================================
    # Slide 9: Whole-Coronary Microenvironment Niche -> Leads into Spatial!
    # =========================================================================
    s9 = prs.slides.add_slide(blank)
    add_header_clean(s9, "全冠脉 15 万细胞微环境线索：IL7 / CCL21 输入与 cDC1 互作", 9, subtitle="GSE314596")
    add_picture_fit(s9, assets["fig07"], 0.45, 0.82, 12.43, 5.24)
    add_bottom_facts(s9, [
        "微环境输入线索（图 C）：淋巴管内皮与成纤维细胞高表达 IL7、CCL21、CXCL12，精准配对 C2b 受体（20–26/26 例冠脉检出），提示其可能偏居富含基质与淋巴管的外膜层。",
        "微环境输出分化（图 D、F）：C2b 偏好表达 XCL1、FLT3L、CD40LG 指向 cDC1，而杀伤态转向 IFNG、CCL5 指向斑块巨噬细胞——直接引出下文空间定位验证。",
    ])
    set_notes(s9,
        "这张全冠脉 15 万细胞配受体图是我们转向空间主线的关键桥梁：给 C2b 输送 IL7、CCL21、CXCL12 信号的正是成纤维细胞和淋巴管内皮——这两种细胞在解剖上主要位于血管外膜；"
        "而杀伤 CD8 对接的则是斑块巨噬细胞。这就自然提出一个可检验的空间假说：早期记忆样 CD8 是不是主要住在冠脉外膜？")

    # =========================================================================
    # Slide 10: Clinical Groups (26 Coronaries) + 6 Bulk Summary -> Why Pivot!
    # =========================================================================
    s10 = prs.slides.add_slide(blank)
    add_header_clean(s10, "冠脉临床分组与 6 套 Bulk 摸底：为何“整段血管比轻重”看不出比例差", 10, subtitle="GSE314596 + 6 Bulk")
    add_picture_fit(s10, assets["fig05"], 0.45, 0.82, 12.43, 5.24)
    add_bottom_facts(s10, [
        "冠脉 26 例按病因（供体 5 / 非缺血 9 / 缺血心衰 12，C2 中位 11.8% / 14.4% / 10.7%，P=0.921）或病变有无（17 vs 9，P=0.92）比比例均无差，但 C2b 表面 CD127 蛋白随心衰显著下调（P=0.0009）。",
        "另查 6 套斑块 Bulk（含 126 例术后随访 GSE21545，P=0.936）均无稳定比例偏移——提示整块血管匀浆会平均掉局部信号，必须切换到‘同人部位对比’与‘血管空间分区’。",
    ])
    set_notes(s10,
        "再看临床分组摸底：在 26 例冠脉里，无论按心衰病因还是按有无病变分组，C2/C2b 占比都是平的；但注意 C2b 细胞表面的 CD127 蛋白在心衰组明显下降（P=0.0009），这个细节后面第 16 页还会和 STAT5 转录程序呼应。"
        "此外我们查完的 6 套斑块 Bulk（包括 126 例术后随访）也没有比例差。结论很明确：把整块血管打碎比轻重行不通，必须切到同人配对和空间定位。")

    # =========================================================================
    # Slide 11: Paired Blood vs Plaque (9 Patients)
    # =========================================================================
    s11 = prs.slides.add_slide(blank)
    add_header_clean(s11, "同患者“斑块 vs 外周血”配对对比：跨血管最稳部位差（SELL 8/8 降）", 11, subtitle="冠脉 3 对 + 颈动脉 6 对")
    add_picture_fit(s11, assets["s11_paired"], 0.42, 0.80, 12.49, 5.26)
    add_bottom_facts(s11, [
        "跨冠脉 + 颈动脉最稳部位差（A、C）：同患者斑块侧早期 CD8 的循环归巢基因 SELL 在 8/8 可比患者中全部降低（1.094→0.361，q=0.022）；全 CD8 中 41 基因早期占比 8 降 1 平（P=0.0078）。",
        "组织间异质性（B、D）：冠脉 3/3 例 C2 内 CD69 RNA 即使按 1,500 UMI 均等抽样也由 9.3%→70.1%（P=0.014），颈动脉未见同趋势；原始 TCR 捕获量受采样失衡影响（见第 16 页等量重抽）。",
    ])
    set_notes(s11,
        "我们先切到同一个病人的‘斑块 vs 外周血’配对单细胞（冠脉 3 对 + 颈动脉 6 对）。"
        "跨两种血管最一致的发现是：细胞进了斑块后，循环归巢标志 SELL 在 8 位可比较患者中全部显著下调（q=0.022），全 CD8 的早期占比也 8 降 1 平。"
        "但这里也暴露了一个关键技术坑：右下角颈动脉稳/不稳区 TCR 如果不控细胞数，直接算会受捕获量严重干扰，第 16 页我们用等量重抽彻底解决了这个问题。")

    # =========================================================================
    # Slide 12: Independent Audit Deconfounding (Depth + State)
    # =========================================================================
    s12 = prs.slides.add_slide(blank)
    add_header_clean(s12, "同人配对去混杂核查：摸清公开纯 RNA 数据的真实天花板", 12, subtitle="去混杂复核 v2")
    add_picture_fit(s12, assets["s12_deconf"], 0.42, 0.84, 12.49, 5.18)
    add_bottom_facts(s12, [
        "评分拆解与深度混杂（A–B）：C2b 相对 C2a 原始净升中约 63% 来自初始侧减弱、37% 来自 C2b_30；9/9 例血液测序深度高于斑块，仅控深度时 C2b_30 为 7/8 升（P=0.012）。",
        "同时控初始/记忆状态与深度后（B–C）：合并结果降至 4 升 4 降（P=0.61）——颈动脉归零，冠脉 3/3 仍升但邻近非 C2 CD8 同幅度升高（+0.13~+0.21）；故纯 RNA 无法单证斑块特异诱导 C2b。",
    ])
    set_notes(s12,
        "这一页是我们主动给配对数据做的‘去混杂压力测试’：把初始/记忆成熟度和测序深度同时拉平后，两队列合并 C2b_30 变成 4 升 4 降（P=0.61）；"
        "冠脉 3 例虽仍升高，但旁边的非 C2 记忆和杀伤细胞也升了同样幅度。这让我们彻底明白：在纯 RNA 悬液里已经挖到头了，真正的破局点一定在保留血管壁解剖结构的空间数据里。")

    # =========================================================================
    # Slide 13: Spatial Pivot Step 1 — Coronary GeoMx Clue (With Honest Caveat)
    # =========================================================================
    s13 = prs.slides.add_slide(blank)
    add_header_clean(s13, "空间转向（铺垫）：人冠脉 GeoMx 提示外膜早期信号与 CCL21 线索", 13, subtitle="GSE277170")
    add_picture_fit(s13, assets["v3_geomx"], 0.45, 0.82, 12.43, 5.24)
    add_bottom_facts(s13, [
        "2 例同供体双层冠脉（外膜 20 vs 斑块 13 微区）：外膜早期相对效应评分均高于斑块（调供体/分段/T 表达/深度后 +0.397，P=0.0179），外膜 CCL21 显著更高（FDR=0.035），淋巴结构基因评分与之正相关（r=0.741）。",
        "诚实边界与升级动因：外膜 20 区中有 17 区属 CD4 富集分段，且按基因分排序第 9 区早期评分反为最高（1.315），故 GeoMx 无法区分具体 CD8 细胞或病理确认聚集区——由此直奔同课题单细胞 CosMx 连续切片。",
    ])
    set_notes(s13,
        "转向空间第一步，我们查了 2 例同供体双层取材的人冠脉 GeoMx：外膜早期评分和 CCL21 都显著高于斑块，而且外膜 20 个微区里 B 细胞/淋巴结构基因与早期记忆评分相关性高达 r=0.741。"
        "但经严格核查我们非常诚实地把边界划清楚：GeoMx 是微区混合信号，外膜 20 区里 17 区是 CD4 阳性分段，而且纯按基因分硬切前 8 名并不能替代病理定位（排第 9 的区域评分反而是最高的 1.315）。"
        "好在原论文正好公开了同课题的连续切片单细胞空间 CosMx（GSE277441）——下一页就是我们这轮最核心的空间突破！")

    # =========================================================================
    # Slide 14: Core Breakthrough 2A — CosMx Blind 5-Zone Reconstruction
    # =========================================================================
    s14 = prs.slides.add_slide(blank)
    add_header_clean(s14, "★核心突破（二）：人重度冠脉单细胞 CosMx 零循环盲法五区重建", 14, subtitle="GSE277441 · S496626")
    add_picture_fit(s14, assets["cosmx_5zone"], 0.45, 0.80, 12.43, 3.82)

    # Compact verified 5-zone quantification table right below the panoramic map
    rows_s14 = [
        ["CD8 筛选口径（横断面 3 盲法五区：平滑肌环 + 100 µm B 细胞邻域，零用 TCF7/CD8）",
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
    tbl_s14 = s14.shapes.add_table(4, 6, Inches(0.55), Inches(4.70), Inches(12.23), Inches(1.36)).table
    style_table(tbl_s14, rows_s14, [4.28, 1.65, 1.50, 1.60, 1.55, 1.65], font_size=8.7, header_size=8.6, pad_v=0.025)

    add_bottom_facts(s14, [
        "零循环盲法分区：在重度冠脉单细胞空间切片横断面 3（22,724 细胞，54 FOV，并集 11.965 mm²）上，仅凭平滑肌环与 100 µm 邻域 B 细胞数（≥8 / 2–7 / 0–1）盲划五区，自然识别出两团真实外膜聚集区（ELS-1 贴壁 + ELS-2 外侧）。",
        "跨口径高度一致：三种 CD8 筛选口径下，早期样 CD8（TCF7/CCR7/SELL/IL7R 任一阳性且无杀伤基因）占比均在外膜 ELS 跃升至 40%–49%，而同层非聚集外膜与斑块内部齐平（15%–23%，两区无差 P>0.85）。",
    ], y=6.18, font_size=9.7)
    set_notes(s14,
        "这是本轮最令人振奋的单细胞空间突破！在重度冠脉 CosMx 切片的 22,724 个细胞上，我们严格执行‘零循环论证’：划分血管五个区域时完全不碰任何 T 细胞或早期记忆基因，"
        "只用平滑肌细胞（ACTA2/MYH11/TAGLN）圈出中膜环，再按外膜每个细胞半径 100 微米内 B 细胞数量（≥8 个定为聚集区 ELS，2–7 个为过渡区，0–1 个为非聚集外膜）自动成图。"
        "大家看上面三张全景图，外膜自然浮现出两团界限清楚的 B 细胞聚集区（贴壁 ELS-1 和外侧 ELS-2），而青色亮点（早期样 CD8）高度扎堆在这两团聚集区里！"
        "看下面的定量表，不论用严口径 Strict（48.6% vs 20.7% vs 22.8%）、最严去混杂 UltraClean（40.0% vs 17.6% vs 21.9%）还是宽入口（44.0% vs 14.9% vs 16.6%），三种口径完全同向——"
        "真正拉开差距的不是‘外膜 vs 斑块’的粗略分层，而是‘外膜 B 细胞聚集区（ELS）vs 其他所有无聚集区域’！")

    # =========================================================================
    # Slide 15: Core Breakthrough 2B — ELS Density, Anti-Spillover, IL7+ Niche & QC
    # =========================================================================
    s15 = prs.slides.add_slide(blank)
    add_header_clean(s15, "★核心突破（三）：外膜 ELS 富集、六层防串扰与 B / IL7+ 基质微生态位", 15, subtitle="GSE277441 深度核查")
    add_picture_fit(s15, assets["cosmx_main"], 0.45, 0.80, 12.43, 5.26)
    add_bottom_facts(s15, [
        "硬核稳健性与防串扰（A–C）：UltraClean CD8 密度跃升约 14 倍（87.0 vs 6.0 / mm²）；匹配 UMI（Strict 48.1% vs 18.5%，P=0.042）、距 B 与 CD4 均 >12 µm 防串扰（41.7% vs 14.4%，P=0.00025）、剔除 CCR7/SELL 仅看 TCF7|IL7R（24.7% vs 5.3%，P=5e-5）、反向杀伤下降（8.0% vs 20.2%，P=0.0093）、ELS-1/2 双团复现及三项前置质控敏感性分析（15,942 细胞，Strict 47.9% vs 22.2%，P=0.0232）均稳健成立。",
        "微生态位与外膜取材假说（D）：视野内条件置换（2,000 次）证早期样 CD8 显著紧邻 B 细胞（全片 26 vs 90 µm，同 FOV P<0.001；质控后 19.1 vs 66.1 µm）与基质生态位（质控拆分后 IL7+ 基质 93.1 vs 152.6 µm，P=0.0005；CCL21+ P=0.058）；提示罗论文图 3.12 未见早期群或与漏掉外膜 ELS 有关（边界：单供体 RNA、CD4/CD8 共享微环境，待多供体蛋白验证）。",
    ], y=6.14, font_size=9.4)
    set_notes(s15,
        "为了防止单细胞空间里最常见的‘细胞边界串扰’（比如 B 细胞表达 CCR7、CD4 表达 IL7R 蹭进 CD8 里）和测序深度假象，我们直接上了六层防串扰和敏感性核查："
        "第一，把距离 B 细胞和 CD4 细胞都在 12 微米以外、完全零接触的孤立 CD8 单独拎出来算，早期样占比照样 41.7% 对 14.4%（P=0.00025）；"
        "第二，把可能受 B 细胞干扰的 CCR7 和 SELL 全部踢掉，只看 TCF7 或 IL7R，照样 24.7% 对 5.3%（P=0.00005），并且高 CD8 表达细胞（CD8≥2）里也是 25.0% 对 0%（P=0.0028）；"
        "第三，反向检验杀伤细胞，在 ELS 里反而是明显下降的（8.0% vs 20.2%），而且 ELS-1 和 ELS-2 两团独立结构全部复现；"
        "第四，按三项前置质控敏感性分析（UMI≥20、FOV 均值≥35、阴性探针≤2，保留 70.2% 细胞）重跑，Strict 口径 47.9% 对 22.2%（P=0.0232），宽入口 44.4% 对 14.3%（P<0.0001），而整块视野平均比较之所以减弱，我们也核清了是因为非聚集视野对照里混进了 50% 的 ELS 和过渡区细胞；"
        "第五，看图 D 视野内距离置换：早期样 CD8 不只紧贴 B 细胞（全片 26 vs 90 µm，质控后 19.1 vs 66.1 µm，P=0.0005），质控拆分后还显著贴近那 62 个高表达 IL7 的基质细胞（93.1 vs 152.6 µm，P=0.0005）——精准呼应了第 9 页全冠脉配受体图！"
        "这也顺理成章提出了一个可检验的‘外膜取材假说’：罗论文图 3.12 冠脉斑块数据没看到早期 CD8，而含外膜的 GSE314596 稳定检出，很可能正因为这群细胞集中在外膜 ELS 里！同时我们严格守住边界：这是单例重度冠脉供体、CD4（65.2%）与 CD8 共享生态位、且为空间 RNA 而非蛋白 C2b，所以必须靠下一步多供体切片验证。")

    # =========================================================================
    # Slide 16: Direction 3 (A + B) — Rarefied TCR & Multi-Cohort Symptom/IL-7 Audit
    # =========================================================================
    s16 = prs.slides.add_slide(blank)
    add_header_clean(s16, "方案三（A+B）：配对斑块控深度 TCR 分解与颈动脉症状队列 IL-7 排雷", 16, subtitle="GSE330825 + 3 临床队列")
    add_picture_fit(s16, assets["dir3_main"], 0.45, 0.80, 12.43, 5.26)
    add_bottom_facts(s16, [
        "方案 3A 斑块 TCR（A–B）：1,000 次等量抽样消除患者 C 捕获失衡（85.0%→47.4%，总扩增 36.6% vs 40.4%，P=0.73）；精确 Kitagawa 分解见跨区共享克隆在不稳定区表现出较低的 GZMK 表达（细胞加权 5/5 降，配对 t P=0.0032 / 5 人精确符号检验 P=0.0625；51 克隆 31↓/8平/12↑；等权 4/5 降）；克隆大小分布（19.0%→19.9%→9.5%）支持早期样 CD8 偏居低扩增细胞库的假说。",
        "方案 3B 症状与 IL-7 审计（C–D）：识别常规 log2(CPM+1) 严重文库深度偏倚（r=0.965），改用通路总和与 200 次二项稀疏去偏后，在两套独立颈动脉症状队列（12 人 + 7 人）中均未检出稳健差异；冠脉 25 例 C2 内 edgeR 显示心衰组 STAT5 相关转录程序偏低（-0.083，基因集置换 P=0.0046，与供体/心衰 LVEF 分离重叠，呼应 CD127 蛋白下降）。",
    ], y=6.14, font_size=9.4)
    set_notes(s16,
        "这一页汇报方案三的两大收口结果。先看左边 3A（5 例同患者稳定 vs 不稳定颈动脉斑块 TCR）："
        "第一，通过 1,000 次等量重抽解决了患者 C 稳定区仅 21 个细胞、不稳定区 915 个细胞的巨大采样失衡，纠正后患者 C 扩增率从虚高的 85.0% 回到 47.4%，整体扩增率和丰富度两区齐平；"
        "第二，用精确 Kitagawa 分解拆出‘同一克隆在不同区域的表现’：跨区共享克隆在不稳定区表现出较低的 GZMK 表达——按细胞加权 5/5 位患者一致下降（配对 t P=0.0032，5 人精确双侧符号检验 P=0.0625；51 个严格共享克隆里 31 降、8 平、12 升；等克隆加权 4/5 降），而 Early4 保持平稳。我们克制地只说‘跨区共享克隆在不稳定区 GZMK 较低’，不超前推论细胞被诱导转化；"
        "第三，在匹配 4 位患者的克隆大小梯度里，单克隆/小克隆到≥5 扩增克隆，早期样比例从 19.0% 降到 9.5%，杀伤比例从 53.0% 升至 74.9%，支持早期样 CD8 偏居低扩增细胞库的假说。"
        "再看右边 3B（多队列临床症状与 IL-7 排雷）：我们意外捉到了常规单细胞伪混合均值里高达 r=0.965 的测序深度零膨胀假阳性！改用无偏的通路总和与 200 次二项稀疏重抽后，"
        "在两套独立颈动脉症状队列——GSE309462（6 对 6 共 12 人，早期占比 20.9% vs 19.0%，P=0.563）和 GSE253903（3 对 4 共 7 人，143 候选 vs 467 参照）——中均未检出稳健差异，彻底排除把 IL-7 或早期占比夸大成颈动脉症状标志物的风险；"
        "只有冠脉主队列 25 例在 C2 内部显示心衰组 STAT5 相关转录程序偏低（-0.083，基因集置换 P=0.0046，注与供体 LVEF 57–75% vs 心衰 7–40% 重叠），正好和第 10 页 C2b 表面 CD127 蛋白下降（P=0.0009）形成次级呼应线索。")

    # =========================================================================
    # Slide 17: Full-Chain Evidence Reconciliation Ledger
    # =========================================================================
    s17 = prs.slides.add_slide(blank)
    add_header_clean(s17, "三大方向全链复核总账：最硬证据、已排雷项与诚实边界", 17)
    rows_s17 = [
        ["研究维度", "最核心量化发现", "复核状态与稳健性", "诚实边界与科学定位"],
        ["① 冠脉多模态表型\n（主线基石）",
         "26 例人冠脉纯 CD8（15,973）拆出 C2b（704）；独立记忆蛋白 CD45RO 20/21 更高；6 例颈动脉独立蛋白复现 CD127↑/CD26↑/CCR5↓（6/6）",
         "★极稳健\n双模态验证；纯 RNA 认 C2b 命中仅 24.1%，证蛋白不可替代",
         "C2a/C2b 边界连续性不否定表型异质性；已备纯表面 6 抗面板（AUC 0.938）"],
        ["② 冠脉单细胞空间\n（核心新突破）",
         "重度冠脉 CosMx 盲法五区：外膜 ELS 早期样 CD8 密度 ~14×、占比 Strict 48.6% vs 20.7% vs 22.8%；紧邻 B（19.1 µm）与 IL7+ 基质（93.1 µm，P=0.0005）",
         "★跨口径稳健\n6 层防串扰 + 双 ELS 团 + 三项前置质控敏感性（P=0.0232）全通过",
         "单供体（n=1）RNA 切片、CD4/CD8 共享微环境；尚非蛋白 C2b，需多供体 mIF 验证"],
        ["③ 配对血 vs 斑块\n与冠脉外膜取材",
         "9 例同人配对：斑块侧 SELL 8/8 降（q=0.022）；结合空间结果提出‘外膜 ELS 取材假说’解释罗论文图 3.12 与 GSE314596 差异",
         "★去混杂收口\n控状态+深度后纯 RNA C2b_30 降至 4↑/4↓（P=0.61），边界清晰",
         "公开纯 RNA 悬液已达上限，无法独立证斑块诱导 C2b 蛋白"],
        ["④ 配对斑块 TCR\n（方案 3A）",
         "5 例稳/不稳区共享克隆：不稳定区表现出较低的 GZMK 表达（细胞加权 5/5 降，t P=0.0032 / 符号 P=0.0625；51 克隆 31↓/8平/12↑）；早期样 19.0%→9.5%",
         "★去偏复核通过\n1,000 次等量抽样消除捕获偏倚；精确 Kitagawa 分解验证",
         "多患者同向但样本 n=5，暂不推论定向分化；支持偏居低扩增细胞库假说"],
        ["⑤ 临床症状与 IL-7\n（方案 3B 排雷）",
         "两套独立颈动脉症状队列（12 人 + 7 人）及 6 套 Bulk（含 126 例随访）均未检出稳健差异；冠脉 25 例 C2 内 STAT5 相关转录程序心衰偏低（-0.083）",
         "★完成彻底排雷\n捉出 r=0.965 深度偏倚；Pathway-Sum + 二项稀疏双无偏确认",
         "不夸大为症状/事件预测指标；冠脉 STAT5 与 CD127 蛋白下降列为次级线索"],
    ]
    tbl_s17 = s17.shapes.add_table(6, 4, Inches(0.55), Inches(0.86), Inches(12.23), Inches(6.02)).table
    style_table(tbl_s17, rows_s17, [2.10, 4.18, 2.75, 3.20], font_size=9.1, header_size=10.0, pad_v=0.035)
    set_notes(s17,
        "江老师，这一页把我们全部三大方向、十余套公开数据的复核总账浓缩成五条红线："
        "第一行和第 二行是我们最硬的两大支柱——多模态蛋白拆出的 C2b（CD45RO 20/21）加上单细胞空间锁定的外膜 ELS 及 IL7+ 基质落脚点；"
        "第三行和第四行补齐了血液与斑块部位差异、外膜取材假说和配对斑块 TCR 共享克隆 GZMK 同向下调；"
        "第五行则是主动排雷，证明在两套颈动脉症状队列和 6 套 Bulk 里均未见稳健比例或 IL-7 偏移，避免未来投稿在临床结论上踩坑。")

    # =========================================================================
    # Slide 18: Actionable Wet-Lab Proposal & Decision Requests for Prof. Jiang
    # =========================================================================
    s18 = prs.slides.add_slide(blank)
    add_header_clean(s18, "下一步向老师请示：多供体含外膜冠脉 mIF 验证方案与推进节奏", 18)
    add_text(s18, 0.55, 0.84, 12.23, 1.06,
             "【课题新定位】全套生信主线已由“单纯表型描述”升级为“人冠脉早期记忆样 CD8 的外膜 ELS 空间定位 + 跨区克隆状态重塑 + 多模态蛋白表型”，公开生信资源已系统挖透并完成独立排雷。\n"
             "【核心瓶颈与最值一刀】目前唯一尚未跨越的瓶颈，是把单供体（n=1）空间 RNA 发现升级为“多供体（n≥5–8）蛋白级冠脉外膜 ELS 定位”——只需一组常规石蜡/冰冻切片多色免疫荧光（mIF）即可打通全链闭环。",
             size=10.3, color=INK, line_spacing=1.30)

    dir_rows = [
        ["推进阶段与请示项", "具体实验设计 / 实施要点", "直接回答的核心问题与文章预期"],
        ["1. ★核心请示（一期首选）：\n多供体【含外膜】人冠脉切片\n多色免疫荧光（mIF）",
         "标本：收集 ≥5–8 例完整保留【外膜 + 中膜 + 斑块】的人冠脉横切片（优先含重度病变伴外膜淋巴聚集区）。\n"
         "主 Panel（6 色）：CD8 + TCF7 + CD20（锚定外膜 ELS）+ CD69 + CD95 + CD45RO（直接蛋白级识别 C2b）。\n"
         "辅 Panel（可选）：CD8 + TCF7 + CD127 + IL-7 + α-SMA / CD20，同步核验 IL-7+ 基质微生态位与外膜取材假说。",
         "一举攻克三大终极审稿问题：\n① 多供体独立验证外膜 ELS 早期样 CD8 富集；\n② 蛋白水平确认外膜 ELS 驻留的是否就是 CD69+CD95+CD45RO+ 的 C2b；\n③ 解释含/不含外膜冠脉样本的细胞回收差，大幅提升目标期刊档次。"],
        ["2. 同步推进（无需等标本）：\n空间主线全链论文初稿整理",
         "按“多模态表型（26 例）→ 空间定位突破（GeoMx+CosMx）→ 配对血/斑块与控深度 TCR（共享克隆 GZMK）→ 症状队列排雷”四段式成稿，提前预留 Figure 5 多供体 mIF 验证版面。",
         "先稳固完整学位论文核心章与投稿框架，待 mIF 结果一出来即可无缝回填并投稿心血管主流期刊（如 ATVB / Cardiovasc Res 梯队）。"],
        ["3. 二期深化（视一期与标本）：\n活细胞分选或配对流式功能",
         "若临床可获新鲜冠脉/颈动脉斑块及同人外周血：用已筛出的纯表面 6 抗面板（AUC 0.938）+ CD69/CD95 做配对流式蛋白验证及体外 IL-7 维持/低扩增记忆功能验证。",
         "进一步补充功能因果与蛋白级血-斑块对照，冲击更高档次期刊；周期与标本要求高，待一期 mIF 落地后由老师定夺。"],
    ]
    tbl_s18 = s18.shapes.add_table(4, 3, Inches(0.55), Inches(2.02), Inches(12.23), Inches(4.92)).table
    style_table(tbl_s18, dir_rows, [2.62, 5.28, 4.33], font_size=9.6, header_size=10.4, pad_v=0.04)
    set_notes(s18,
        "江老师，最后这一页是今天最想向您请示的落地决定。"
        "经过这一轮空间和方案三全链攻关，我觉得我们最大的收获是终于找到了一个清晰、具体、而且投入产出比极高的湿实验抓手——不再是大海捞针，而是精准打一枪："
        "请示组里或合作临床能不能拿到 5 到 8 例完整保留外膜、中膜和斑块的人冠脉石蜡或冰冻切片，做一组 6 色免疫荧光（CD8、TCF7、CD20 锚定外膜 ELS，再加 CD69、CD95、CD45RO 直接定位蛋白级 C2b；有条件再补一套 IL-7/CD127 看微生态位）。"
        "只要这组多供体 mIF 落了地，单供体 RNA 线索就立刻升级成了多供体蛋白实证，整个故事从表型、空间落脚点到微生态位和跨区克隆变化就彻底闭环了！同时在等切片期间我们可以先按这条新主线把初稿架子搭好。请老师把关指导，谢谢！")

    prs.save(str(OUT_PPTX))
    print(f"[PPTX 20261202] SAVED: {OUT_PPTX} ({OUT_PPTX.stat().st_size:,} bytes, {len(prs.slides)} slides)")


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
