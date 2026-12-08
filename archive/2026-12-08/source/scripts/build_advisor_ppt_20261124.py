# -*- coding: utf-8 -*-
"""生成面向导师的纯人话终版 16:9 汇报 PPT（13 页：纳入无泄漏 RNA 代理基准与去 IL7R 颈动脉验证，并同步落实 GPT 全部逻辑与口径修正）。"""

from pathlib import Path
from PIL import Image
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.oxml import parse_xml
from pptx.oxml.ns import nsdecls
from pptx.util import Inches, Pt

ROOT = Path(r"C:\Users\CYZ20\Documents\单细胞测序")
OUT_DIR = ROOT / "reports" / "给老师检查的阶段汇报_20261124"
OUT_PPTX = OUT_DIR / "导师汇报_人冠脉TCF7高表达CD8细胞阶段进展_20261124_可汇报终版.pptx"

# Figures (including clean layout Fig03/Fig07 and revised Fig10_v2!)
FIG_OVERVIEW = ROOT / "reports/收官勘误独立复核_20261124_v1/给老师的一张图.png"
FIG_LUO_C2 = ROOT / "results/figures/LUO_PURE_ENTRY_v1/02_罗论文图3_11同款核心证据套图.png"
FIG_01 = ROOT / "results/figures/LUO_DISCOVERY_REFINEMENT_v1/Fig01_Module1_DualModality_Purification_C2a_C2b_and_4Stage_Trajectory.png"
FIG_10 = OUT_DIR / "figures_ppt_clean/Fig10_v2_RNA_Surrogate_Benchmark_and_Carotid_Independent_Protein.png"
FIG_03 = OUT_DIR / "figures_ppt_clean/Fig03_clean_layout_for_PPT.png"
FIG_04 = ROOT / "results/figures/LUO_CLOSURE_ERRATA_v3/Fig04_v3_SingleCell_TCR_Clonal_Sharing_737_Official_STARTRAC_and_Paired_Plaque.png"
FIG_02 = ROOT / "results/figures/LUO_DISCOVERY_REFINEMENT_v1/Fig02_LiveCell_Surface_Surrogate_CD26_CD49f_LODO_and_Carotid_Validation.png"
FIG_07 = OUT_DIR / "figures_ppt_clean/Fig07_clean_layout_for_PPT.png"
FIG_08 = ROOT / "results/figures/LUO_CLOSURE_ERRATA_v3/Fig08_v3_MultiCohort_DoRothEA_Decoupler_TF_Regulon_Network.png"
FIG_05 = ROOT / "results/figures/LUO_CLOSURE_ERRATA_v4/Fig05_v4_Observational_OXPHOS_Transcriptional_Score_CD127_and_Clean_KEGG.png"

for f in [FIG_OVERVIEW, FIG_LUO_C2, FIG_01, FIG_10, FIG_03, FIG_04, FIG_02, FIG_07, FIG_08, FIG_05]:
    assert f.exists(), f"Missing figure: {f}"

# Theme palette
FONT = "Microsoft YaHei"
NAVY = RGBColor(0x10, 0x2A, 0x43)
NAVY_MID = RGBColor(0x1E, 0x3A, 0x5F)
TEAL = RGBColor(0x0D, 0x73, 0x77)
TEAL_BG = RGBColor(0xEC, 0xFD, 0xF5)
TEAL_BORDER = RGBColor(0x99, 0xF6, 0xE4)
BLUE_SOFT = RGBColor(0xF0, 0xF9, 0xFF)
BLUE_BORDER = RGBColor(0xBA, 0xE6, 0xFD)
AMBER = RGBColor(0xB4, 0x53, 0x09)
AMBER_BG = RGBColor(0xFF, 0xFB, 0xEB)
AMBER_BORDER = RGBColor(0xFD, 0xE6, 0x8A)
INK = RGBColor(0x1F, 0x29, 0x37)
MUTED = RGBColor(0x64, 0x74, 0x8B)
BG = RGBColor(0xF8, 0xFA, 0xFC)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
BORDER = RGBColor(0xDC, 0xE3, 0xEC)

TOTAL_SLIDES = 13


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


def set_slide_bg(slide, color):
    fill = slide.background.fill
    fill.solid()
    fill.fore_color.rgb = color


def add_rect(slide, x, y, w, h, fill_color, border_color=None, border_pt=0.75, rounded=False):
    shape_type = MSO_SHAPE.ROUNDED_RECTANGLE if rounded else MSO_SHAPE.RECTANGLE
    shp = slide.shapes.add_shape(shape_type, Inches(x), Inches(y), Inches(w), Inches(h))
    if rounded:
        shp.adjustments[0] = 0.035
    if fill_color is None:
        shp.fill.background()
    else:
        shp.fill.solid()
        shp.fill.fore_color.rgb = fill_color
    if border_color is None:
        shp.line.fill.background()
    else:
        shp.line.color.rgb = border_color
        shp.line.width = Pt(border_pt)
    disable_shadow(shp)
    return shp


def add_text(slide, x, y, w, h, text, size=14, color=INK, bold=False, align=PP_ALIGN.LEFT,
             valign=MSO_ANCHOR.TOP, line_spacing=1.22):
    tb = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.vertical_anchor = valign
    tf.margin_left = Inches(0.04)
    tf.margin_right = Inches(0.04)
    tf.margin_top = Inches(0.02)
    tf.margin_bottom = Inches(0.02)
    lines = text.split("\n")
    for idx, line in enumerate(lines):
        p = tf.paragraphs[0] if idx == 0 else tf.add_paragraph()
        p.alignment = align
        p.line_spacing = line_spacing
        if idx < len(lines) - 1:
            p.space_after = Pt(3)
        enable_cjk_kinsoku(p)
        style_run(p.add_run(), line, size=size, color=color, bold=bold)
    return tb


def add_bullets(slide, x, y, w, h, items, size=12.0, color=INK, space_after=6.5, line_spacing=1.22):
    tb = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = Inches(0.04)
    tf.margin_right = Inches(0.04)
    tf.margin_top = Inches(0.02)
    tf.margin_bottom = Inches(0.02)
    for idx, item in enumerate(items):
        p = tf.paragraphs[0] if idx == 0 else tf.add_paragraph()
        p.space_after = Pt(space_after)
        p.line_spacing = line_spacing
        enable_cjk_kinsoku(p)
        style_run(p.add_run(), "▪ ", size=size, color=TEAL, bold=True)
        if isinstance(item, tuple):
            lead, rest = item
            style_run(p.add_run(), lead, size=size, color=NAVY, bold=True)
            style_run(p.add_run(), rest, size=size, color=color, bold=False)
        else:
            style_run(p.add_run(), item, size=size, color=color, bold=False)
    return tb


def add_callout(slide, x, y, w, h, title, body, bg=AMBER_BG, border=AMBER_BORDER,
                accent=AMBER, title_size=11.8, body_size=10.6):
    add_rect(slide, x, y, w, h, bg, border_color=border, border_pt=1.0, rounded=True)
    add_rect(slide, x + 0.02, y + 0.08, 0.06, h - 0.16, accent, border_color=None, rounded=False)
    tb = slide.shapes.add_textbox(Inches(x + 0.16), Inches(y + 0.08), Inches(w - 0.24), Inches(h - 0.14))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = Inches(0.02)
    p1 = tf.paragraphs[0]
    p1.space_after = Pt(3.5)
    p1.line_spacing = 1.15
    enable_cjk_kinsoku(p1)
    style_run(p1.add_run(), title, size=title_size, color=accent, bold=True)
    for line in body.split("\n"):
        p2 = tf.add_paragraph()
        p2.space_after = Pt(2)
        p2.line_spacing = 1.20
        enable_cjk_kinsoku(p2)
        style_run(p2.add_run(), line, size=body_size, color=INK, bold=False)


def add_picture_fit(slide, img_path, x, y, w, h, pad=0.09, frame=True):
    if frame:
        add_rect(slide, x, y, w, h, WHITE, border_color=BORDER, border_pt=1.0, rounded=True)
    with Image.open(img_path) as im:
        iw, ih = im.size
    avail_w = w - 2 * pad
    avail_h = h - 2 * pad
    scale = min(avail_w / iw, avail_h / ih)
    pw = iw * scale
    ph = ih * scale
    px = x + (w - pw) / 2
    py = y + (h - ph) / 2
    slide.shapes.add_picture(str(img_path), Inches(px), Inches(py), width=Inches(pw), height=Inches(ph))


def add_header(slide, tag, title, page_num, tag_bg=TEAL_BG, tag_border=TEAL_BORDER, tag_color=TEAL):
    set_slide_bg(slide, BG)
    add_rect(slide, 0, 0, 13.333, 0.08, TEAL)
    add_rect(slide, 0, 0.08, 13.333, 0.84, WHITE)
    add_rect(slide, 0, 0.92, 13.333, 0.015, BORDER)
    pill_w = max(1.10, len(tag) * 0.16 + 0.30)
    pill = add_rect(slide, 0.45, 0.25, pill_w, 0.34, tag_bg, border_color=tag_border, border_pt=0.85, rounded=True)
    pill.adjustments[0] = 0.25
    add_text(slide, 0.45, 0.25, pill_w, 0.34, tag, size=10.5, color=tag_color, bold=True,
             align=PP_ALIGN.CENTER, valign=MSO_ANCHOR.MIDDLE)
    add_text(slide, 0.45 + pill_w + 0.18, 0.20, 12.6 - pill_w, 0.54, title,
             size=19.2, color=NAVY, bold=True, valign=MSO_ANCHOR.MIDDLE)
    add_rect(slide, 0.45, 7.08, 12.433, 0.012, BORDER)
    add_text(slide, 0.45, 7.13, 9.6, 0.28,
             "课题阶段进展汇报 · 人冠状动脉早期记忆样 CD8 T 细胞表型异质性与跨队列验证（2026-11-24）",
             size=9.5, color=MUTED)
    add_text(slide, 11.4, 7.13, 1.48, 0.28, f"{page_num} / {TOTAL_SLIDES}",
             size=9.5, color=MUTED, bold=True, align=PP_ALIGN.RIGHT)


def set_notes(slide, text):
    slide.notes_slide.notes_text_frame.text = text


def build():
    prs = Presentation()
    prs.slide_width = Inches(13.333)
    prs.slide_height = Inches(7.5)
    blank = prs.slide_layouts[6]

    # =========================================================================
    # Slide 1: Cover
    # =========================================================================
    s1 = prs.slides.add_slide(blank)
    set_slide_bg(s1, NAVY)
    add_rect(s1, 9.15, 0, 4.183, 7.5, NAVY_MID)
    add_rect(s1, 0, 0, 0.16, 7.5, TEAL)
    add_rect(s1, 0.85, 1.40, 1.2, 0.08, TEAL)
    add_text(s1, 0.85, 1.66, 7.9, 1.75,
             "人冠状动脉早期记忆样\nCD8 T 细胞的表型异质性研究",
             size=34, color=WHITE, bold=True, line_spacing=1.22)
    add_text(s1, 0.85, 3.60, 7.8, 1.05,
             "课题阶段进展汇报（独立复算通过、可汇报终版）\n聚焦冠脉 C2/C2b 可重复蛋白表型、本 41 基因 RNA 代理实测表现，以及跨血管与临床的严谨边界",
             size=14.8, color=RGBColor(0xCB, 0xD5, 0xE1), line_spacing=1.42)

    add_rect(s1, 0.85, 5.45, 7.5, 0.015, RGBColor(0x33, 0x4E, 0x68))
    add_text(s1, 0.85, 5.66, 7.6, 1.10,
             "主队列：人冠状动脉血管壁 GSE314596（26 份样本，150,339 细胞，含 200+ 表面蛋白）\n"
             "跨队列对照：另 4 套纯冠脉壁/斑块 + 2 套人颈动脉 + 1 例主动脉夹层 TCR\n"
             "汇报日期：2026 年 11 月 24 日",
             size=12, color=RGBColor(0x94, 0xA3, 0xB8), line_spacing=1.38)

    stats = [
        ("2,440", "冠脉 C2 早期记忆样 CD8", "26 / 26 份样本稳定检出\nTCF7 检出率 65.5%，11 簇第一"),
        ("20 / 21", "独立蛋白 CD45RO 验证", "C2 内 CD69+CD95+ 双阳 C2b (704)\n未参与分组的 CD45RO 一致更高"),
        ("6 / 6", "颈动脉独立蛋白相对差异", "复用冠脉权重各患者内取前 10%\nCD127↑、CD26↑、CCR5↓ 均 6/6 同向"),
    ]
    for i, (num, label, desc) in enumerate(stats):
        cy = 1.15 + i * 1.85
        add_rect(s1, 9.65, cy, 3.15, 1.55, RGBColor(0x16, 0x32, 0x4F),
                 border_color=RGBColor(0x2D, 0x55, 0x7A), border_pt=1.0, rounded=True)
        add_rect(s1, 9.65, cy + 0.16, 0.07, 1.23, TEAL)
        add_text(s1, 9.88, cy + 0.12, 2.75, 0.48, num, size=26, color=RGBColor(0x5E, 0xEA, 0xD4), bold=True)
        add_text(s1, 9.88, cy + 0.62, 2.75, 0.28, label, size=13, color=WHITE, bold=True)
        add_text(s1, 9.88, cy + 0.92, 2.75, 0.56, desc, size=10.5, color=RGBColor(0xCB, 0xD5, 0xE1), line_spacing=1.22)

    set_notes(s1,
        "老师好，一句话向您汇报本阶段核心结论：我们参照罗论文，在人冠脉找到了跨供者可重复的早期记忆样 CD8 群（C2）；"
        "群内还能用表面蛋白分出一支 RNA 较难精确识别的亚群（C2b），它在没参与分组的 CD45RO 上 20/21 份样本更高。"
        "其他血管重复了部分早期记忆特征，完整亚群及其功能仍需进一步验证。")

    # =========================================================================
    # Slide 2: Questions & Datasets
    # =========================================================================
    s2 = prs.slides.add_slide(blank)
    add_header(s2, "背景与数据", "这阶段主要想回答什么问题？各套公开数据分别用来干嘛？", 2)

    qcards = [
        ("问题 1 · 冠脉里找不找得到？",
         "罗论文在人颈动脉图 3.11 按 TCF7/CCR7/SELL/CD44 认出候选群，但在人冠脉图 3.12 报告未见明显群。在 26 份冠脉血管壁数据里能不能稳妥找到？"),
        ("问题 2 · 蛋白细分与 RNA 代理表现？",
         "在目标群里用表面蛋白 CD69/CD95 切出的双阳亚群（C2b），有没有独立的记忆蛋白支持？如果没有表面蛋白、用本项目 RNA 规则或模型能认回多少？"),
        ("问题 3 · 跨血管与临床能说多强？",
         "在颈动脉、其他冠脉和主动脉数据里，哪些特征能跨队列重复，哪些不能？在心衰与心梗病人里有哪些线索、又有哪些统计限制？"),
    ]
    for i, (qt, qb) in enumerate(qcards):
        cx = 0.45 + i * 4.22
        add_rect(s2, cx, 1.15, 4.0, 1.85, WHITE, border_color=BORDER, border_pt=1.0, rounded=True)
        add_rect(s2, cx, 1.15, 4.0, 0.06, TEAL)
        add_text(s2, cx + 0.16, 1.28, 3.68, 0.32, qt, size=13.0, color=TEAL, bold=True, valign=MSO_ANCHOR.MIDDLE)
        add_text(s2, cx + 0.16, 1.66, 3.68, 1.24, qb, size=11.5, color=INK, line_spacing=1.28)

    add_text(s2, 0.45, 3.18, 12.4, 0.34, "用到的四类人源血管单细胞数据（明确各自取材背景与能回答的范围）",
             size=14, color=NAVY, bold=True)

    rows_data = [
        ["数据来源与取材", "样本与细胞规模", "数据类型", "在本研究里的明确角色"],
        ["主队列 · 人冠脉血管壁\nGSE314596（含外膜）", "26 份人冠脉（5 供体 + 9 非缺血 + 12 缺血心衰）\n全组织 150,339 细胞；纯 CD8 16,657（蛋白质控后 15,973）",
         "单细胞 RNA +\n200+ 表面蛋白", "识别 C2、蛋白细分 C2b、评估 RNA 代理实测表现、筛表面抗体、全组织微环境与探索性临床分析"],
        ["另 4 套纯冠脉壁/斑块\nGSE198750 / 184073 /\n131778 / 317680", "4 套独立人冠脉来源合并\n纯 CD8 T 细胞共 3,029 个",
         "单细胞 RNA", "外部冠脉 RNA 表型验证，并定量比较跨平台整合方法对成员归属的影响"],
        ["2 套人颈动脉斑块\nGSE159677 / GSE253902", "GSE159677（罗图 3.11 已用）：3 人斑块核心 vs 邻近血管\nGSE253902：6 人斑块手术标本（1,326 纯 CD8）",
         "RNA 分区配对 +\n表面蛋白（6 例）", "前者做原队列分区再分析；后者做去同源基因后的患者内独立蛋白比较与抗体检出分布核查"],
        ["1 例升主动脉夹层病变\nGSE222318（非斑块）", "来自主动脉夹层研究的单份病变组织（N=1）\n带完整配对双链 TCR 的纯 CD8 共 737 个",
         "单细胞 RNA +\n配对双链 TCR", "观察同一克隆内是否同时出现早期记忆与杀伤状态（不用于推断粥样硬化斑块分化方向）"],
    ]

    tbl_shape = s2.shapes.add_table(5, 4, Inches(0.45), Inches(3.60), Inches(12.43), Inches(3.32))
    tbl = tbl_shape.table
    for ci, cw in enumerate([2.50, 3.85, 1.78, 4.30]):
        tbl.columns[ci].width = Inches(cw)

    for ri, row in enumerate(rows_data):
        for ci, val in enumerate(row):
            cell = tbl.cell(ri, ci)
            cell.vertical_anchor = MSO_ANCHOR.MIDDLE
            cell.margin_left = Inches(0.10)
            cell.margin_right = Inches(0.10)
            cell.margin_top = Inches(0.05)
            cell.margin_bottom = Inches(0.05)
            cell.fill.solid()
            if ri == 0:
                cell.fill.fore_color.rgb = NAVY
            elif ri % 2 == 1:
                cell.fill.fore_color.rgb = WHITE
            else:
                cell.fill.fore_color.rgb = RGBColor(0xF1, 0xF5, 0xF9)
            tf = cell.text_frame
            tf.word_wrap = True
            for li, line in enumerate(val.split("\n")):
                p = tf.paragraphs[0] if li == 0 else tf.add_paragraph()
                p.line_spacing = 1.16
                enable_cjk_kinsoku(p)
                style_run(p.add_run(), line,
                          size=11.4 if ri == 0 else 10.5,
                          color=WHITE if ri == 0 else (NAVY if ci == 0 else INK),
                          bold=(ri == 0 or ci == 0))

    set_notes(s2,
        "这一页先把问题和每套数据的取材背景交代清楚。特别说明两点：主冠脉数据取自保留外膜的冠脉血管壁；"
        "GSE159677 三人颈动脉是罗论文图 3.11 已经用过的数据，我们做的是斑块核心和邻近血管的分区再分析；"
        "GSE222318 来自主动脉夹层研究，不是动脉粥样硬化斑块，我们只拿它看同一克隆跨态共享现象，绝不跨病种外推。")

    # =========================================================================
    # Slide 3: One-page Overview Figure
    # =========================================================================
    s3 = prs.slides.add_slide(blank)
    add_header(s3, "核心总览", "一页看懂：冠脉 C2 识别、颈动脉分区再分析与主动脉跨态克隆观察", 3)

    add_picture_fit(s3, FIG_OVERVIEW, 0.45, 1.12, 12.43, 5.15, pad=0.10, frame=True)

    add_rect(s3, 0.45, 6.38, 12.43, 0.58, TEAL_BG, border_color=TEAL_BORDER, border_pt=1.0, rounded=True)
    add_text(s3, 0.62, 6.41, 12.1, 0.52,
             "主线说明：最扎实的新发现在冠脉主队列（C2 26/26 检出，C2b 独立蛋白 CD45RO 20/21 更高，且跨队列去 IL7R 稳定重复 CD127/CD26/CCR5）；"
             "颈动脉配对与主动脉夹层 TCR 分别回答更窄范围的问题。",
             size=11.6, color=NAVY, bold=True, valign=MSO_ANCHOR.MIDDLE)

    set_notes(s3,
        "先看一张核心总览图。左边是 26 份人冠脉里找到的 C2 及其 4 个核心标记；"
        "中间是 3 位颈动脉患者斑块核心对比邻近血管的分区再分析，3 人都是斑块核心 TCF7 检出率更高；"
        "右边是主动脉夹层单病变 737 个 TCR 细胞里观察到的跨态共享克隆。下面把每块证据的强弱和边界逐一展开。")

    # =========================================================================
    # Slide 4: Finding 1 - Finding C2 in Coronary + UMAP response
    # =========================================================================
    s4 = prs.slides.add_slide(blank)
    add_header(s4, "结果一", "参照罗论文颈动脉簇级逻辑，在 26 份人冠脉里全部找到目标群（C2）", 4)

    add_rect(s4, 0.45, 1.12, 4.45, 3.85, WHITE, border_color=BORDER, border_pt=1.0, rounded=True)
    add_text(s4, 0.62, 1.24, 4.1, 0.34, "人冠脉纯 CD8 T 细胞的识别结果", size=14, color=NAVY, bold=True)
    add_bullets(s4, 0.60, 1.66, 4.15, 3.2, [
        ("背景先清干净：", "剔除 NK 与表达 CD4 的细胞后，在 16,657 个纯 CD8 中分成 11 簇。"),
        ("目标群 C2 稳定复现：", "共 2,440 个细胞（占 14.65%），26 份样本全部检出（25 份 ≥ 10 个细胞）。"),
        ("吻合罗图 3.11 簇级特征：", "TCF7 检出率 65.5% 居 11 簇首位，共表达 CCR7（64.5%）、SELL（66.0%）和 CD44（72.2%）。"),
        ("低杀伤、早期记忆特征：", "罗表 2.10 干性转录评分最高，颗粒酶与穿孔素等杀伤基因极低。"),
    ], size=11.6, space_after=7.5, line_spacing=1.22)

    add_callout(s4, 0.45, 5.12, 4.45, 1.82,
                "关于取材位置与原 UMAP 边界紧密的说明",
                "主队列取自保留外膜的冠脉血管壁，C2 究竟位于斑块、外膜还是管腔需组织切片定位。"
                "另外原 UMAP 上 C2 与邻近群边界紧密，主因（状态连续过渡 vs 整合算法）暂未拆分，但多标记与 26 份样本的一致重复已足以支持往下研究其表型。",
                bg=AMBER_BG, border=AMBER_BORDER, accent=AMBER, title_size=11.6, body_size=10.5)

    add_picture_fit(s4, FIG_LUO_C2, 5.10, 1.12, 7.78, 5.82, pad=0.08, frame=True)

    set_notes(s4,
        "罗论文在人颈动脉图 3.11 用 TCF7、CCR7、SELL、CD44 认出候选群，但在人冠脉图 3.12 报告没有看到明显群。"
        "我们在 26 份冠脉主队列里清干净 CD4 和 NK 后，在 16,657 个纯 CD8 中稳定找到了 C2，2,440 个细胞，26 份样本全都有，TCF7 65.5% 排第一。"
        "需要注意的是，主队列包含外膜，具体解剖位置要靠组织切片看；UMAP 贴得紧的原因没做专门拆解，但不影响我们继续查它的独立表型。")

    # =========================================================================
    # Slide 5: Finding 2 - C2b Surface Protein Subtyping
    # =========================================================================
    s5 = prs.slides.add_slide(blank)
    add_header(s5, "结果二", "C2 内部蛋白异质性：CD69+CD95+ 双阳亚群（C2b）具独立记忆蛋白特征", 5)

    add_picture_fit(s5, FIG_01, 0.45, 1.12, 8.15, 5.82, pad=0.08, frame=True)

    add_rect(s5, 8.80, 1.12, 4.08, 4.18, WHITE, border_color=BORDER, border_pt=1.0, rounded=True)
    add_text(s5, 8.96, 1.24, 3.76, 0.34, "目前最站得住的正文核心发现", size=14, color=NAVY, bold=True)
    add_bullets(s5, 8.94, 1.66, 3.80, 3.55, [
        ("蛋白进一步质控：", "剔除 684 个隐匿 CD4 蛋白混杂，留 15,973 纯 CD8，其中 C2 为 2,153 个细胞。"),
        ("划出双阳 C2b（704 个）：", "按 CD69 与 CD95 表面蛋白双高切出 704 个 C2b（26/26 样本全有）；其余 1,449 个非双阳对照（C2a）含 750 双低 + 699 单阳。"),
        ("未参与分组的独立验证：", "完全没参与切分的记忆蛋白 CD45RO，在 21 份可配对样本中有 20 份都是 C2b 更高。"),
        ("拟时序单调居中：", "供者内严格呈 C2a < C2b (22/23) < GZMK+ (23/23) < PRF1+ (20/20)。"),
    ], size=11.4, space_after=6.5, line_spacing=1.20)

    add_callout(s5, 8.80, 5.44, 4.08, 1.50,
                "严谨定名：叫“记忆及驻留相关表型”，不急扣“干性最强”",
                "C2b 是本项目新增的蛋白细分（非罗原文定义），其 TCF7 RNA 检出率（60.1%）略低于非双阳 C2a（67.2%）。"
                "因此称之为“更具记忆及驻留相关蛋白表型的一支”最稳，真正长期驻留与自我更新待实验证实。",
                bg=AMBER_BG, border=AMBER_BORDER, accent=AMBER, title_size=11.4, body_size=10.3)

    set_notes(s5,
        "这一页是目前文章最硬的亮点。在蛋白质控后的 2,153 个 C2 里，我们用 CD69 和 CD95 双高分出 704 个 C2b，其余 1,449 个是 750 双低加 699 单阳。"
        "最关键的是，完全没参与分组的记忆蛋白 CD45RO，在 21 份可配对样本里有 20 份都是 C2b 明显更高，说明这不是画靶子打靶子，而是冠脉里真实可重复的蛋白异质性。"
        "不过我们也诚实说明，C2b 的 TCF7 检出率 60.1% 略低于 C2a 的 67.2%，所以不吹成干性最强，定性为记忆及驻留相关表型最严谨。")

    # =========================================================================
    # Slide 6: NEW! Finding 3 - Zero-Leakage RNA Surrogate Benchmark + Carotid Protein Check (v2)
    # =========================================================================
    s6 = prs.slides.add_slide(blank)
    add_header(s6, "新增补证 ★", "冠脉 41 基因 RNA 代理实测表现与颈动脉各患者独立蛋白相对差异", 6,
               tag_bg=RGBColor(0xFE, 0xF2, 0xF2), tag_border=RGBColor(0xFC, 0xA5, 0xA5), tag_color=RGBColor(0xB9, 0x1C, 0x1C))

    add_picture_fit(s6, FIG_10, 0.45, 1.12, 8.15, 5.82, pad=0.07, frame=True)

    add_rect(s6, 8.80, 1.12, 4.08, 4.30, WHITE, border_color=BORDER, border_pt=1.0, rounded=True)
    add_text(s6, 8.96, 1.24, 3.76, 0.34, "经独立复算核验的三项核心结果", size=13.8, color=NAVY, bold=True)
    add_bullets(s6, 8.94, 1.64, 3.80, 3.70, [
        ("冠脉全 CD8 实测（图 A–B）：", "26 折留一供者验证下，本 41 基因纯正交模型（不含 IL7R/CD69/FAS）认 C2 命中率 82.1%、找回 80.7%；认 C2b 在训练折 F1 阈值下命中 24.1%（472/1,956，较 4.4% 基线富集 5.5 倍）、找回 67.0%，所选细胞中 54.1% 为同簇 C2a。已知属 C2 后区分 C2b/C2a 折外 AUC = 0.701，说明增加蛋白测量有明确价值（未测定所有 RNA 方法的理论上限）。"),
        ("颈动脉检出分布（图 C）：", "CD69 原始计数非零仅 23.3%（5/6 患者中位=0）；CD95 (99.4%) 与 CD45RO (90.7%) 检出率高（原始中位–P95 为 12–59 / 9–105，非仪器饱和），成因未定。"),
        ("颈动脉组间相对差异（图 D）：", "复用冠脉权重，在各患者内重新标准化取前 10%（136 细胞，未用颈动脉蛋白训练），6/6 患者均呈 CD127↑、CD26↑、CCR5↓（对应基因均未入模）。"),
    ], size=10.5, space_after=5.0, line_spacing=1.16)

    add_callout(s6, 8.80, 5.54, 4.08, 1.40,
                "严格范围说明",
                "颈动脉结果反映各患者 RNA 高分组与其余 CD8 的组间相对差异（支持部分早期记忆表型呼应，最小患者高分组仅 3 细胞）；CD69/CD95/CD45RO 未达显著，完整颈动脉 C2b 身份与比例待验证。",
                bg=TEAL_BG, border=TEAL_BORDER, accent=TEAL, title_size=11.4, body_size=10.1)

    set_notes(s6,
        "这一页是本轮经第三方完全独立复算通过的跨队列补证。在冠脉 26 位供者的全 CD8 里，我们用不含 IL7R、CD69、FAS 的 41 基因模型留一测试："
        "认回大簇 C2 命中率 82.1%、找回 80.7%；认 C2b 蛋白亚群在本模型与 F1 阈值下命中 24.1%、找回 67.0%（较 4.4% 起点富集 5.5 倍），最易混进同簇 C2a，已知属于 C2 后折外 AUC 是 0.701，说明 RNA 仍有一定信息，但加上蛋白测量有明显增益。"
        "在 6 例颈动脉里，复用冠脉权重在每位患者内重新标准化取前 10%，6/6 患者一致呈现 CD127 更高、CD26 更高、CCR5 更低，且对应基因都没入模；而颈动脉 CD69 仅 23.3% 非零、5/6 患者中位是 0，现有数据无法判定颈动脉完整双阳 C2b 身份。")

    # =========================================================================
    # Slide 7: Finding 4 - 4 Pure Coronary Plaque Cohorts
    # =========================================================================
    s7 = prs.slides.add_slide(blank)
    add_header(s7, "结果四", "另 4 套纯冠脉壁/斑块 RNA 整合：四队列均有信号，成员归属受方法影响", 7)

    add_picture_fit(s7, FIG_03, 0.45, 1.12, 8.15, 5.82, pad=0.08, frame=True)

    add_rect(s7, 8.80, 1.12, 4.08, 4.18, WHITE, border_color=BORDER, border_pt=1.0, rounded=True)
    add_text(s7, 8.96, 1.24, 3.76, 0.34, "外部冠脉 RNA 表型证据与方法敏感性", size=13.6, color=NAVY, bold=True)
    add_bullets(s7, 8.94, 1.66, 3.80, 3.55, [
        ("合并 4 套独立冠脉数据：", "GSE198750、184073、131778、317680，共 3,029 个纯 CD8（图 A/C 图例已修净零遮挡）。"),
        ("跨平台整合改进（图 A–C）：", "直接套 Harmony 致平台割裂（混合熵 0.07）；改用 Seurat RPCA 后混合熵升至 0.51，4 套队列共同贡献至 RPCA_C6（197 个细胞，依次 76/51/45/25 个，GZMB 仅 5%）。"),
        ("如实报告方法敏感性：", "同一批 197 个细胞用罗方法迁移版回查，76 个仍归早期记忆样、89 个归 GZMK+ 过渡态、32 个归杀伤态——说明 4 队列都有信号，但具体边界受方法影响。"),
    ], size=11.3, space_after=6.5, line_spacing=1.20)

    add_callout(s7, 8.80, 5.44, 4.08, 1.50,
                "混池与定义边界",
                "这 197 个细胞属于外部冠脉 RNA 表型证据，不能直接等同于蛋白定义的 C2b；"
                "图 F 中 GSE184073 急性（ACS）与稳定（SAP）斑块每组仅 1 个混池，仅作描述，不作人群推断。",
                bg=AMBER_BG, border=AMBER_BORDER, accent=AMBER, title_size=11.6, body_size=10.5)

    set_notes(s7,
        "另外 4 套纯冠脉壁和斑块数据合并后共 3,029 个纯 CD8 细胞，改用 RPCA 整合后 4 套来源共同聚出了 197 个低毒性早期记忆样细胞 RPCA_C6。"
        "同时我们诚实核对了跨方法一致性：同样这 197 个细胞在罗方法迁移版里有 76 个仍归早期记忆样、89 个归 GZMK 过渡态，所以把它定位成外部冠脉 RNA 表型证据，不和 C2b 混为一谈。")

    # =========================================================================
    # Slide 8: Finding 5 - Carotid Paired Re-analysis & Aortic Dissection TCR
    # =========================================================================
    s8 = prs.slides.add_slide(blank)
    add_header(s8, "结果五", "较窄范围的跨血管旁证：颈动脉原队列分区配对 & 主动脉夹层 TCR 共享", 8)

    add_picture_fit(s8, FIG_04, 0.45, 1.12, 8.15, 5.82, pad=0.08, frame=True)

    add_rect(s8, 8.80, 1.12, 4.08, 3.60, WHITE, border_color=BORDER, border_pt=1.0, rounded=True)
    add_text(s8, 8.96, 1.24, 3.76, 0.34, "两项观察各自能证明什么？", size=14, color=NAVY, bold=True)
    add_bullets(s8, 8.94, 1.64, 3.80, 3.00, [
        ("颈动脉分区再分析（图 D–E）：", "GSE159677（罗图 3.11 已用队列）3 名患者同体配对显示，钙化斑块核心 CD8 的 TCF7 检出率均高于自身邻近血管（7.0% vs 3.3%、9.3% vs 8.6%、15.6% vs 11.2%）。"),
        ("主动脉夹层单病变 TCR（图 A–C）：", "GSE222318（主动脉夹层研究，N=1）737 个配对 TCR 纯 CD8 中，56 个含早期记忆态的扩增克隆有 47 个同时检出杀伤细胞（严格 TCF7+ 非杀伤为 25/29；官方 STARTRAC = 0.311）。"),
    ], size=11.3, space_after=6.5, line_spacing=1.20)

    add_callout(s8, 8.80, 4.86, 4.08, 2.08,
                "严格收紧的三条边界（绝不过度外推）",
                "① 保留克隆大小、打乱状态 10,000 次，期望共享 53.75 > 实测 47（富集 P=0.967），仅说明“观察到共享”，不能说“特别富集”或“持续分化补充杀伤”；\n"
                "② 该样本来自主动脉夹层研究，不能写成动脉粥样硬化斑块内分化；\n"
                "③ 颈动脉单看 TCF7 不能换算成 C2b 增多（冠脉 TCF7+ 中仅 8.2% 为 C2b）。",
                bg=AMBER_BG, border=AMBER_BORDER, accent=AMBER, title_size=11.4, body_size=10.2)

    set_notes(s8,
        "这一页的两项旁证我们把口径收得非常紧。左下 3 位颈动脉患者来自罗图 3.11 已用的 GSE159677，我们做了同体斑块核心对邻近血管的分区再分析，3 人都是斑块核心 TCF7 更高，但不能换算成 C2b 增多。"
        "上面主动脉数据来自主动脉夹层研究（不是粥样硬化斑块），实测 47/56 个扩增克隆跨态共享，但打乱状态置换期望是 53.75，富集 P 等于 0.967，所以只报观察到了跨态共享，不下分化方向和富集结论。")

    # =========================================================================
    # Slide 9: Finding 6 - Live-Cell FACS Surface Panel (0.789 independent vs 0.970 gate)
    # =========================================================================
    s9 = prs.slides.add_slide(blank)
    add_header(s9, "结果六", "面向湿实验的活细胞表面抗体组合（明确拆分独立区分力与原门重建）", 9)

    add_picture_fit(s9, FIG_02, 0.45, 1.12, 8.15, 5.82, pad=0.08, frame=True)

    add_rect(s9, 8.80, 1.12, 4.08, 4.22, WHITE, border_color=BORDER, border_pt=1.0, rounded=True)
    add_text(s9, 8.96, 1.24, 3.76, 0.34, "不破膜染 TCF7 的表面蛋白候选组合", size=13.8, color=NAVY, bold=True)
    add_bullets(s9, 8.94, 1.66, 3.80, 3.55, [
        ("核心 6 抗组合（不含 CD69/CD95）：", "正选 CD127+、CD26+、CD49f+、CD62L+，负排 CCR5-、PD-1-。"),
        ("冠脉全 CD8 挑 C2：", "26 折留一供者验证 AUC = 0.938，跨供者稳定（图 A–B）。"),
        ("C2 内区分 C2b（严防自证）：", "仅用不参与定义的 6 个表面蛋白，C2 内区分 C2b 与其余 C2 的留一 AUROC = 0.789（AUPRC = 0.620）；把原定义蛋白 CD69+CD95 加回去才升至 0.970（属于重建原蛋白门）。"),
        ("颈动脉外部测试：", "结合第 6 页去 IL7R 独立验证，CD127+/CD26+/CCR5- 跨血管最稳。"),
    ], size=11.3, space_after=6.5, line_spacing=1.20)

    add_callout(s9, 8.80, 5.48, 4.08, 1.46,
                "下一步流式验证原则",
                "论文若要证明 C2b 具备独立功能，应以不含 CD69/CD95 的独立读数（AUC 0.789）和独立实验为据，并在新供者上单独报告分选纯度、回收率与供者间波动。",
                bg=TEAL_BG, border=TEAL_BORDER, accent=TEAL, title_size=11.6, body_size=10.4)

    set_notes(s9,
        "为了以后做活细胞流式分选，我们测试了不破膜的表面抗体组合。这里特别把两个数字分清楚讲："
        "在整个 CD8 里用 6 个表面抗体挑 C2，留一供者 AUC 是 0.938；在 C2 内部区分 C2b 和其余 C2，不用 CD69 和 CD95 时独立 AUC 是 0.789，把定义 C2b 的 CD69、CD95 加回去才会到 0.970。"
        "后者说明能重建原门，而真正有说服力的是前面 0.789 的独立区分力和下一步真实样本流式验证。")

    # =========================================================================
    # Slide 10: Finding 7 - Whole-Coronary Niche Interactions (CLEAN Fig07!)
    # =========================================================================
    s10 = prs.slides.add_slide(blank)
    add_header(s10, "结果七", "全冠脉 15 万细胞（28 类）微环境互作候选线索（图 7A 遮挡已修净）", 10)

    add_picture_fit(s10, FIG_07, 0.45, 1.12, 8.20, 5.82, pad=0.08, frame=True)

    add_rect(s10, 8.85, 1.12, 4.03, 4.22, WHITE, border_color=BORDER, border_pt=1.0, rounded=True)
    add_text(s10, 9.01, 1.24, 3.72, 0.34, "全冠脉 28 类细胞的候选通讯线索", size=13.8, color=NAVY, bold=True)
    add_bullets(s10, 8.99, 1.66, 3.76, 3.55, [
        ("全组织精确闭环（图 A–B）：", "26 份冠脉 28 类细胞严丝合缝合计 150,339 个（含补齐的 188 个 ISG+ CD8）；图 A 图例已移至右侧外部，平滑肌、内皮与成纤维完全露清。"),
        ("基质向 C2b 的候选信号（图 C）：", "淋巴管内皮、成纤维和血管内皮表达 IL-7、CCL21、CXCL12 及层粘连蛋白，与 C2b 受体配对。"),
        ("C2b 与杀伤态输出分化（图 D）：", "C2b 倾向发出 FLT3L、CD40LG、XCL1 等信号指向 cDC1；杀伤态 CD8 转向释放 IFNG、CCL5 指向巨噬细胞。"),
    ], size=11.3, space_after=6.5, line_spacing=1.20)

    add_callout(s10, 8.85, 5.48, 4.03, 1.46,
                "边界提示",
                "配受体分析经 1,000 次供体内分层置换并在多份动脉中复核，仅用于提出优先验证的候选信号轴，尚不能提供空间接触或功能因果的直接证据。",
                bg=AMBER_BG, border=AMBER_BORDER, accent=AMBER, title_size=11.6, body_size=10.5)

    set_notes(s10,
        "这一页把 C2b 放回 150,339 个全冠脉细胞里看微环境。图 A 已经把图例挪到画框外面，所有平滑肌、内皮、成纤维、巨噬和 T 细胞群都清清楚楚。"
        "候选通讯提示淋巴管和成纤维细胞可能通过 IL-7、CCL21、CXCL12 维持 C2b，而 C2b 输出信号偏向树突状细胞 cDC1，杀伤态才转向刺激巨噬细胞。这些作为下一步空间染色或共培养验证的候选轴。")

    # =========================================================================
    # Slide 11: Finding 8 - Upstream TF Regulons
    # =========================================================================
    s11 = prs.slides.add_slide(blank)
    add_header(s11, "结果八", "跨血管队列的上游转录因子候选趋势：存活记忆程序向促炎杀伤切换", 11)

    add_picture_fit(s11, FIG_08, 0.45, 1.12, 8.15, 5.82, pad=0.08, frame=True)

    add_rect(s11, 8.80, 1.12, 4.08, 4.22, WHITE, border_color=BORDER, border_pt=1.0, rounded=True)
    add_text(s11, 8.96, 1.24, 3.76, 0.34, "上游转录因子活性推算结果", size=14, color=NAVY, bold=True)
    add_bullets(s11, 8.94, 1.66, 3.80, 3.55, [
        ("冠脉 6 态完整趋势（图 A–C）：", "沿 C2a → C2b → GZMK+ 过渡 → 终末杀伤轴线，FOXO1、MYC、LEF1、RUNX3 等存活记忆调控子逐步下降，IRF1、TBX21、PRDM1 等促炎杀伤调控子逐步上升。"),
        ("另 4 套纯冠脉方向一致（图 E）：", "在 3,029 纯冠脉细胞的 RPCA_C6 中，TCF7、LEF1、FOXO1 等调控子同样高于斑块效应群。"),
        ("颈动脉 6 例配对验证（图 F）：", "大方向多数一致，经 271 项严格多重校正后仅 RUNX3 达到显著（FDR = 0.018）。"),
    ], size=11.3, space_after=6.5, line_spacing=1.20)

    add_callout(s11, 8.80, 5.48, 4.08, 1.46,
                "透明披露",
                "ULM 评分 266/266 项完整无缺失；AUCell 另有 25 个抑制型转录因子原样留空未填补。转录因子活性为基因靶标推算，不代表已证实因果调控开关。",
                bg=AMBER_BG, border=AMBER_BORDER, accent=AMBER, title_size=11.6, body_size=10.5)

    set_notes(s11,
        "这一页是跨三套血管数据的上游转录因子推算。沿着记忆样向杀伤态过渡，FOXO1、MYC、LEF1、RUNX3 下降，IRF1、TBX21、PRDM1 上升。"
        "在 6 例颈动脉斑块中严格多重校正后只有 RUNX3 过了 0.05。同样，转录因子活性属于生信推算的候选线索，尚未证明调控因果。")

    # =========================================================================
    # Slide 12: Finding 9 - Clinical Exploratory Clues
    # =========================================================================
    s12 = prs.slides.add_slide(blank)
    add_header(s12, "结果九", "探索性临床线索：未检出三组比例差异，代谢与 CD127 线索待扩样核实", 12)

    add_picture_fit(s12, FIG_05, 0.45, 1.12, 8.05, 5.82, pad=0.08, frame=True)

    add_rect(s12, 8.70, 1.12, 4.18, 3.35, WHITE, border_color=BORDER, border_pt=1.0, rounded=True)
    add_text(s12, 8.86, 1.24, 3.86, 0.34, "目前看到的探索性临床现象", size=14, color=NAVY, bold=True)
    add_bullets(s12, 8.84, 1.64, 3.90, 2.75, [
        ("细胞比例未检出差异：", "供体、非缺血心衰、缺血心衰三组 C2 中位比例为 11.8%、14.4%、10.7%（P = 0.921），当前样本未检出组间差异（不等于证明无差异）。"),
        ("CD127 呈横断面差异：", "心衰（19 例）C2b 表面 CD127 低于供体（仅 4 例，三组 P = 0.010），但心衰内部与射血分数相关系数仅 0.062（P = 0.802）。"),
        ("氧化磷酸化评分方向向下：", "在全部心衰中，有心梗史的患者评分偏低（C2a 同样偏低，尚缺供者内状态特异性检验）。"),
    ], size=11.1, space_after=6, line_spacing=1.18)

    add_callout(s12, 8.70, 4.60, 4.18, 2.34,
                "为什么只能写成探索性临床线索？",
                "① 公开临床附表中有 4 份心衰样本（sample19/26/37/47）无法唯一匹配病人（含 3 份心梗史）。仅保留唯一匹配心衰后，C2（n=16）与 C2b（n=15）各仅余 4 名既往心梗患者，校正 P = 0.0561 / 0.1601；方向仍为负向，但样本太少、估计精度有限。\n"
                "② 缺血性心衰与局部冠脉斑块病理分级是不同终点，须避免把组间关联写成心梗导致代谢崩塌。",
                bg=AMBER_BG, border=AMBER_BORDER, accent=AMBER, title_size=11.4, body_size=10.2)

    set_notes(s12,
        "临床分析我们明确定位为探索性线索。三组 C2 比例检验 P 等于 0.921，只能说当前样本没检出差异。"
        "既往心梗和氧化磷酸化评分在全心衰里偏低，但剔除 4 份无法唯一匹配的样本后，两组各只剩 4 名心梗患者，方向虽然还是向下，但 P 值掉到了 0.056 和 0.160，估计精度不够，而且 C2a 也向下。"
        "CD127 在心衰和供体间有差异，但供体只有 4 个人，心衰内部和射血分数几乎不相关。所以这部分只放探索线索，不作为文章硬结论。")

    # =========================================================================
    # Slide 13: Summary & Paper Positioning + Advisor Decisions
    # =========================================================================
    s13 = prs.slides.add_slide(blank)
    add_header(s13, "总结与请示", "阶段小结与文章主线建议：从冠脉可重复蛋白表型出发", 13)

    add_rect(s13, 0.45, 1.15, 6.08, 3.65, WHITE, border_color=TEAL_BORDER, border_pt=1.2, rounded=True)
    add_rect(s13, 0.45, 1.15, 6.08, 0.46, TEAL)
    add_text(s13, 0.62, 1.18, 5.75, 0.40, "目前最站得住的论文主线与已验证结果",
             size=13.5, color=WHITE, bold=True, valign=MSO_ANCHOR.MIDDLE)
    add_bullets(s13, 0.60, 1.72, 5.80, 2.98, [
        ("核心主线（冠脉表型异质性）：", "26 份人冠脉全检出符合罗图 3.11 特征的早期记忆样 C2（2,440）；群内 CD69+CD95+ 双阳 C2b（704）在独立蛋白 CD45RO 上 20/21 样本更高。"),
        ("RNA 代理实测表现：", "全 CD8 入口下，本 41 基因模型留一认 C2 命中 82.1%，认 C2b 命中 24.1%（富集 5.5 倍、找回 67.0%），C2 内折外 AUC = 0.701，说明增加蛋白测量有明确价值。"),
        ("颈动脉部分早期记忆呼应：", "复用冠脉权重在 6 位颈动脉患者内按 RNA 排名前 10%，6/6 呈 CD127↑、CD26↑、CCR5↓（对应基因未入模）；CD69 检出稀疏（23.3%），完整颈动脉 C2b 身份待验证。"),
        ("边界彻底澄清：", "临床、主动脉夹层 TCR、微环境与调控因子各回归各自严谨范围，不夸大因果。"),
    ], size=11.1, space_after=6.0, line_spacing=1.18)

    add_rect(s13, 6.80, 1.15, 6.08, 3.65, WHITE, border_color=AMBER_BORDER, border_pt=1.2, rounded=True)
    add_rect(s13, 6.80, 1.15, 6.08, 0.46, AMBER)
    add_text(s13, 6.97, 1.18, 5.75, 0.40, "明确留作待验证的问题（测序本身证明不了）",
             size=13.5, color=WHITE, bold=True, valign=MSO_ANCHOR.MIDDLE)
    add_bullets(s13, 6.95, 1.72, 5.80, 2.98, [
        ("解剖位置定位：", "主冠脉队列含外膜，C2/C2b 究竟位于斑块核心、外膜还是管腔，需独立冠脉切片染色定位。"),
        ("干性与驻留功能：", "长期组织驻留、持续自我更新及生成效应后代的能力，需新供者流式分选做功能实验验证。"),
        ("临床终点精度：", "4 份无法唯一匹配的样本核实及更大独立患者队列，方能判断代谢/CD127 线索是否特异且成立。"),
        ("克隆方向与微环境因果：", "单份主动脉夹层 TCR 与配受体/调控子推算均不能直接证明斑块内分化方向或调控因果。"),
    ], size=11.3, space_after=6.5, line_spacing=1.20)

    add_text(s13, 0.45, 4.98, 12.4, 0.34, "下一步希望请老师帮忙定夺的三件事", size=14, color=NAVY, bold=True)
    decisions = [
        ("1 · 敲定文章定位",
         "按现有最扎实的结果组织一篇“人冠脉 CD8 早期记忆表型异质性与跨队列代理基准”研究，还是等补完组织定位/功能实验再往更高定位冲？"),
        ("2 · 优先验证切入点",
         "湿实验优先做独立冠脉切片染色定位（斑块 vs 外膜 vs 管腔），还是用筛出的表面抗体（CD127/CD26/CD49f/CD69/CD95）先摸新供者流式分选？"),
        ("3 · 临床线索取舍",
         "是否发邮件向 GSE314596 原作者核实 4 份不唯一匹配的临床样本（sample19/26/37/47），还是先将临床部分收口为探索性讨论？"),
    ]
    for i, (dt, db) in enumerate(decisions):
        dx = 0.45 + i * 4.22
        add_rect(s13, dx, 5.38, 4.0, 1.54, BLUE_SOFT, border_color=BLUE_BORDER, border_pt=1.0, rounded=True)
        add_text(s13, dx + 0.14, 5.45, 3.72, 0.32, dt, size=12.4, color=NAVY, bold=True)
        add_text(s13, dx + 0.14, 5.80, 3.72, 1.06, db, size=10.8, color=INK, line_spacing=1.24)

    set_notes(s13,
        "最后用一句话收束今天的汇报：我们参照罗论文，在人冠脉找到了跨供者可重复的早期记忆样 CD8 群；"
        "群内还能用蛋白分出一支 RNA 较难精确识别的亚群；其他血管重复了部分记忆特征，完整亚群及其功能仍需验证。"
        "下面三件事想请您帮忙把关定夺：文章定位、湿实验优先级、以及那 4 份临床样本要不要联系原作者核实。谢谢老师！")

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    prs.save(str(OUT_PPTX))
    print(f"SAVED FINAL PPTX: {OUT_PPTX} ({OUT_PPTX.stat().st_size:,} bytes, {len(prs.slides)} slides)")


if __name__ == "__main__":
    build()
