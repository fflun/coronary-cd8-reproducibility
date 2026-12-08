# -*- coding: utf-8 -*-
"""生成面向江老师的【8 页极简 C2 核心主讲版】纯 PPTX（正讲 8 页 + Backup 目录 + Backup 1–12）。

结构彻底收束为一条直主线（无任何分叉）：
  1/8: 封面（C2 识别 · 外膜位置线索 · 心衰 CD127 变化 · 位置与功能验证）
  2/8: 人冠脉全组织图谱与 CD8 Stem-like 候选群 C2（GSE314596, n=26）
  3/8: 表面蛋白纯化后的 15,973 个冠脉 CD8 T 细胞状态（GSE314596）
  4/8: C2 符合罗论文人源 TCF7hi Stem-like CD8 的簇级定义（6-marker 柱图 + C2b 简述）
  5/8: 优先验证位置线索：重度冠脉动脉横切见早期样 CD8 富集于外膜 B 细胞聚集区（CosMx, 单供体）
  6/8: 外膜聚集区富集经深度与防串扰校验，且邻近 B 细胞与 IL7 检出候选细胞（CosMx, 单供体）
  7/8: 心衰冠脉完整 C2 的表面 CD127（IL-7Rα）蛋白偏低，C2b 内更显著（5 vs 20 P=0.0423; 4 vs 19 P=0.00090）
  8/8: 总结与下一步验证计划（一条直接的 C2 证据 + 一条待验证的外膜位置线索 → 切片定位与 IL-7 功能）
  第 9 页: Backup 目录
  Backup 1–12: C2b 六联详图（B1）、颈动脉共享克隆 GZMK 观察（B2，收紧措辞）及全部对照与阴性队列核查（B3–B12）

只输出单一纯 PPTX，不生成多余 PDF/Word。
"""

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
PREV_ASSETS = ROOT / "reports" / "江老师汇报_20261205_门控模型修复与全同步版" / "slides_assets"
NEW_ASSETS = Path(r"C:\Users\CYZ20\.gemini\antigravity\brain\e976cc05-6184-4749-9a40-a49c05dc7bd9\scratch\merged_assets")
OUT_DIR = ROOT / "reports" / "江老师汇报_20261205_9页精简主讲版_含备用页"
OUT_PPTX = OUT_DIR / "冠脉Stemlike_CD8_8页核心主讲版_20261205.pptx"

ASSETS = {
    "new01": PREV_ASSETS / "s03_coronary_8major_fullT.png",
    "new02": PREV_ASSETS / "s04a_fullT_C2_highlight.png",
    "new03": PREV_ASSETS / "s04b_pureCD8_6states.png",
    "s04_c2": NEW_ASSETS / "Fig_S04_C2_Luo6Markers.png",
    "s05_v2": PREV_ASSETS / "s05_Fig01_LabelSynced_v2.png",
    "fig10": PREV_ASSETS / "s06_Fig10_v2_RNA_carotid.png",
    "fig03": PREV_ASSETS / "s07_Fig03_4coronary_RPCA.png",
    "s08_v2": PREV_ASSETS / "s08_Fig02_LabelSynced_v2.png",
    "fig07": PREV_ASSETS / "s09_Fig07_niche_BCDF.png",
    "s08_cd127": NEW_ASSETS / "Fig_S08_C2_and_C2b_CD127_Clean.png",
    "s10_v3": PREV_ASSETS / "s10_Purified26_Clinical_v3.png",
    "s11_paired": PREV_ASSETS / "s11_Paired_Blood_Plaque_TCR.png",
    "s12_deconf": PREV_ASSETS / "s12_Deconfounded_C2b_v2.png",
    "v3_geomx": PREV_ASSETS / "s13_v3_Coronary_GeoMx.png",
    "cosmx_5zone": PREV_ASSETS / "s14_CosMx_Blind_5Zone.png",
    "s15_v2": PREV_ASSETS / "s15_CosMx_ELS_SplitIL7_v2.png",
    "s16_v2": PREV_ASSETS / "s16_Dir3A_TCR_BigFont_v2.png",
    "s17_v3": PREV_ASSETS / "s17_Dir3B_Clinical_GSE190570_v3.png",
}
for k, p in ASSETS.items():
    assert p.exists(), f"Missing asset {k}: {p}"

FONT = "Microsoft YaHei"
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
BLACK = RGBColor(0x11, 0x18, 0x27)
INK = RGBColor(0x27, 0x33, 0x44)
MUTED = RGBColor(0x64, 0x74, 0x8B)
ACCENT = RGBColor(0x1B, 0x3B, 0x6F)
TEAL = RGBColor(0x0F, 0x6B, 0x66)
RULE = RGBColor(0xE2, 0xE8, 0xF0)
ROW_ALT = RGBColor(0xF8, 0xFA, 0xFC)
TBL_HDR = RGBColor(0x1B, 0x3B, 0x6F)
CARD_BG = RGBColor(0xF6, 0xF8, 0xFB)
CARD_BORDER = RGBColor(0xD8, 0xE1, 0xEC)


def disable_shadow(shape):
    shape.shadow.inherit = False
    spPr = shape._element.spPr
    for child in list(spPr):
        if child.tag.endswith("effectLst"):
            spPr.remove(child)
    spPr.append(parse_xml(f"<a:effectLst {nsdecls('a')}/>"))


def enable_cjk_kinsoku(paragraph):
    pPr = paragraph._p.get_or_add_pPr()
    pPr.set("eaLnBrk", "1"); pPr.set("hangingPunct", "1"); pPr.set("latinLnBrk", "0")


def style_run(run, text, size, color, bold=False):
    run.text = text; run.font.name = FONT; run.font.size = Pt(size); run.font.bold = bold; run.font.color.rgb = color
    rPr = run._r.get_or_add_rPr(); rPr.set("lang", "zh-CN"); rPr.set("altLang", "en-US")
    for tag in ("ea", "latin"):
        for child in list(rPr):
            if child.tag.endswith(f"}}{tag}"):
                rPr.remove(child)
        rPr.append(parse_xml(f'<a:{tag} {nsdecls("a")} typeface="{FONT}"/>'))


def set_white_bg(slide):
    slide.background.fill.solid(); slide.background.fill.fore_color.rgb = WHITE


def add_line(slide, x, y, w, h=0.012, color=RULE):
    shp = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(x), Inches(y), Inches(w), Inches(h))
    shp.fill.solid(); shp.fill.fore_color.rgb = color; shp.line.fill.background(); disable_shadow(shp)
    return shp


def add_card(slide, x, y, w, h, fill_color=CARD_BG, border_color=CARD_BORDER):
    shp = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(x), Inches(y), Inches(w), Inches(h))
    shp.adjustments[0] = 0.03
    shp.fill.solid(); shp.fill.fore_color.rgb = fill_color
    if border_color:
        shp.line.color.rgb = border_color; shp.line.width = Pt(0.85)
    else:
        shp.line.fill.background()
    disable_shadow(shp)
    return shp


def add_text(slide, x, y, w, h, text, size=12, color=INK, bold=False, align=PP_ALIGN.LEFT, valign=MSO_ANCHOR.TOP, line_spacing=1.25):
    tb = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = tb.text_frame; tf.word_wrap = True; tf.vertical_anchor = valign
    tf.margin_left = tf.margin_right = Inches(0.02); tf.margin_top = tf.margin_bottom = Inches(0.01)
    lines = text.split("\n")
    for i, line in enumerate(lines):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.alignment = align; p.line_spacing = line_spacing
        if i < len(lines) - 1:
            p.space_after = Pt(3.5)
        enable_cjk_kinsoku(p); style_run(p.add_run(), line, size=size, color=color, bold=bold)
    return tb


def add_header(slide, title, footer_label, tag=None, is_backup=False):
    set_white_bg(slide)
    t_col = MUTED if is_backup else BLACK
    add_text(slide, 0.55, 0.22, 9.75 if tag else 12.23, 0.46, title, size=18.0, color=t_col, bold=True, valign=MSO_ANCHOR.MIDDLE)
    if tag:
        add_text(slide, 10.35, 0.26, 2.43, 0.36, tag, size=9.6, color=MUTED, align=PP_ALIGN.RIGHT, valign=MSO_ANCHOR.MIDDLE)
    add_line(slide, 0.55, 0.72, 12.23, 0.014, RULE)
    add_text(slide, 11.15, 7.12, 1.63, 0.24, footer_label, size=9.4, color=MUTED, align=PP_ALIGN.RIGHT)


def add_bullets(slide, items, y=6.14, font_size=9.9, bold_prefix=True):
    add_line(slide, 0.55, y - 0.08, 12.23, 0.010, RULE)
    tb = slide.shapes.add_textbox(Inches(0.55), Inches(y), Inches(12.23), Inches(0.96))
    tf = tb.text_frame; tf.word_wrap = True
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = Inches(0.01)
    for i, item in enumerate(items):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.line_spacing = 1.22; p.space_after = Pt(2.6)
        enable_cjk_kinsoku(p)
        style_run(p.add_run(), "• ", size=font_size, color=ACCENT, bold=True)
        if isinstance(item, tuple):
            lead, body = item
            style_run(p.add_run(), lead, size=font_size, color=BLACK, bold=bold_prefix)
            style_run(p.add_run(), body, size=font_size, color=INK, bold=False)
        else:
            style_run(p.add_run(), item, size=font_size, color=INK, bold=False)


def add_picture_fit(slide, img_path: Path, x, y, w, h):
    with Image.open(img_path) as im:
        iw, ih = im.size
    scale = min(w / iw, h / ih)
    pw, ph = iw * scale, ih * scale
    slide.shapes.add_picture(str(img_path), Inches(x + (w - pw) / 2), Inches(y + (h - ph) / 2), width=Inches(pw), height=Inches(ph))


def set_notes(slide, text):
    slide.notes_slide.notes_text_frame.text = text


def style_table(tbl, rows, col_widths, font_size=9.0, header_size=9.5, pad_v=0.026):
    for ci, cw in enumerate(col_widths):
        tbl.columns[ci].width = Inches(cw)
    for ri, row in enumerate(rows):
        for ci, val in enumerate(row):
            cell = tbl.cell(ri, ci); cell.vertical_anchor = MSO_ANCHOR.MIDDLE
            cell.margin_left = cell.margin_right = Inches(0.08)
            cell.margin_top = cell.margin_bottom = Inches(pad_v)
            cell.fill.solid()
            cell.fill.fore_color.rgb = TBL_HDR if ri == 0 else (WHITE if ri % 2 == 1 else ROW_ALT)
            tf = cell.text_frame; tf.word_wrap = True
            for li, line in enumerate(val.split("\n")):
                p = tf.paragraphs[0] if li == 0 else tf.add_paragraph()
                p.line_spacing = 1.14; enable_cjk_kinsoku(p)
                style_run(p.add_run(), line, size=header_size if ri == 0 else font_size,
                          color=WHITE if ri == 0 else (BLACK if ci == 0 else INK), bold=(ri == 0 or ci == 0))


def build_ppt():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    prs = Presentation()
    prs.slide_width = Inches(13.333); prs.slide_height = Inches(7.5)
    blank = prs.slide_layouts[6]

    # =========================================================================
    # 主讲 8 页（一条直接的 C2 证据 + 一条待验证的外膜位置线索 → 验证位置与 IL-7 功能）
    # =========================================================================

    # Slide 1 / 8: Cover
    s1 = prs.slides.add_slide(blank); set_white_bg(s1)
    add_line(s1, 0.90, 1.56, 0.08, 2.52, ACCENT)
    add_text(s1, 1.24, 1.50, 11.2, 1.62,
             "人冠状动脉 Stem-like CD8 T 细胞：\n以 C2 为核心的表型、外膜线索与验证计划",
             size=30.5, color=BLACK, bold=True, line_spacing=1.22)
    add_text(s1, 1.24, 3.36, 10.8, 0.52,
             "C2 定义、心衰 CD127 蛋白变化、动脉横切位置线索与后续实验请示",
             size=14.8, color=MUTED)
    add_line(s1, 1.24, 4.64, 10.85, 0.012, RULE)

    agenda = [
        ("01  C2 定义", "参照罗人源簇级逻辑（n = 2,153）"),
        ("02  位置线索", "动脉横切外膜 B 细胞聚集区"),
        ("03  心衰变化", "完整 C2 表面 CD127 蛋白偏低"),
        ("04  验证计划", "多供体切片定位与 IL-7 功能"),
    ]
    for idx, (num_t, sub_t) in enumerate(agenda):
        ax = 1.24 + idx * 2.78
        add_text(s1, ax, 4.90, 2.58, 0.34, num_t, size=11.5, color=ACCENT, bold=True)
        add_text(s1, ax, 5.24, 2.58, 0.42, sub_t, size=10.2, color=INK)

    add_text(s1, 1.24, 6.46, 10.85, 0.36,
             "2026 年 12 月 5 日   ·   正讲 8 页（附 Backup 数据备查）",
             size=10.2, color=MUTED)
    set_notes(s1,
        "江老师好，今天汇报精简为 8 页，大约 6 分钟，只聚焦一个核心对象：冠脉里的 Stem-like CD8（完整 C2）。"
        "主线非常集中：先定 C2 是谁，再看动脉横切给出的外膜优先验证位置线索，再看心衰冠脉里 C2 表面 CD127（IL-7 受体）蛋白偏低，最后请老师拍板多供体切片和 IL-7 功能验证。"
        "其余颈动脉克隆、C2b 详图和阴性队列核查都在 Backup 里。")

    # Slide 2 / 8
    s2 = prs.slides.add_slide(blank)
    add_header(s2, "人冠脉全组织图谱与 CD8 Stem-like 候选群 C2", "2 / 8", tag="GSE314596 · n=26")
    add_picture_fit(s2, ASSETS["new01"], 0.45, 0.82, 12.43, 5.18)
    add_bullets(s2, [
        ("冠脉全组织（A）：", "26 份含外膜人冠脉壁共 150,339 个细胞，归并 8 大谱系，其中 T 细胞 41,110 个。"),
        ("定位目标群 C2（B）：", "40,655 个 T 细胞全量绘入 RNA UMAP，参照罗论文人源定义识别的 C2 占全 T 细胞的 5.3%（2,153 个）。"),
    ])
    set_notes(s2,
        "主队列是 26 份含外膜的人冠脉壁（15 万细胞，4.1 万 T 细胞）。右图无下采样画出全部 T 细胞，参照罗论文人源定义识别的 C2 占 5.3%（2,153 个）。")

    # Slide 3 / 8
    s3 = prs.slides.add_slide(blank)
    add_header(s3, "表面蛋白纯化后的 15,973 个冠脉 CD8 T 细胞状态", "3 / 8", tag="GSE314596")
    add_text(s3, 0.55, 0.80, 5.90, 0.30, "A. 全量 T 细胞 RNA 图中 C2 位置（40,655 个）", size=11.4, color=ACCENT, bold=True)
    add_text(s3, 6.80, 0.80, 5.98, 0.30, "B. 表面蛋白纯化后 15,973 个纯 CD8 六态", size=11.4, color=ACCENT, bold=True)
    add_picture_fit(s3, ASSETS["new02"], 0.48, 1.14, 6.02, 4.86)
    add_line(s3, 6.64, 1.02, 0.010, 4.94, RULE)
    add_picture_fit(s3, ASSETS["new03"], 6.78, 1.14, 6.06, 4.86)
    add_bullets(s3, [
        ("严格蛋白纯化（A）：", "结合 CD4/CD8 表面蛋白剔除 684 个隐匿 CD4 混杂，保留 15,973 个纯 CD8，C2 内 CD8A/B RNA 100% 阳性。"),
        ("以完整 C2 为主体（B）：", "纯 CD8 分为 6 态，完整 C2（2,153）聚于左上角；其内部可按 CD69/CD95 蛋白进一步拆出 C2b（704）与其余 C2a（1,449）。"),
    ])
    set_notes(s3,
        "用表面蛋白剔掉 684 个隐匿 CD4 后，得到 15,973 个纯 CD8。完整 C2（2,153 个）聚在左上角，我们以完整 C2 为主体，C2b 作为内部蛋白细分补充。")

    # Slide 4 / 8
    s4 = prs.slides.add_slide(blank)
    add_header(s4, "C2 符合罗论文人源 TCF7hi Stem-like CD8 的簇级定义", "4 / 8", tag="C2 = 2,153 · 26/26 例")
    add_card(s4, 0.55, 0.96, 4.55, 4.96, fill_color=CARD_BG, border_color=CARD_BORDER)
    add_text(s4, 0.78, 1.14, 4.10, 0.34, "参照罗论文人颈动脉簇级逻辑", size=12.4, color=ACCENT, bold=True)
    add_text(s4, 0.78, 1.50, 4.10, 0.28, "（正文第 32–33 页，图 3.11）", size=9.4, color=MUTED)
    tb_m = s4.shapes.add_textbox(Inches(0.78), Inches(1.92), Inches(4.10), Inches(2.25))
    tf_m = tb_m.text_frame; tf_m.word_wrap = True
    tf_m.margin_left = tf_m.margin_right = tf_m.margin_top = tf_m.margin_bottom = Inches(0.01)
    m_pts = [
        "从 CD8 相关细胞亚群重聚类，按整簇特征注释（非单细胞四阳硬门）；",
        "识别 TCF7 检出最突出、同时表达 CCR7 / SELL / CD44 的类群；",
        "相对 GZMK+ 等效应簇，GZMB / PRF1 等杀伤基因明显偏低；",
        "迁移至本项目人冠脉主队列：26 / 26 份样本均稳定检出完整 C2。",
    ]
    for i, txt in enumerate(m_pts):
        p = tf_m.paragraphs[0] if i == 0 else tf_m.add_paragraph()
        p.line_spacing = 1.28; p.space_after = Pt(6.5); enable_cjk_kinsoku(p)
        style_run(p.add_run(), f"{i+1}. ", size=10.2, color=ACCENT, bold=True)
        style_run(p.add_run(), txt, size=10.2, color=INK, bold=False)

    add_line(s4, 0.78, 4.46, 4.08, 0.012, CARD_BORDER)
    add_text(s4, 0.78, 4.62, 4.10, 0.30, "内部蛋白细分补充（详图见 Backup 1）", size=10.6, color=TEAL, bold=True)
    add_text(s4, 0.78, 4.96, 4.10, 0.85,
             "C2 内按表面 CD69+ CD95+ 新增细分 C2b（704 细胞），未参与分组的记忆蛋白 CD45RO 在 20/21 例配对冠脉中高于 C2a（q=0.002），支持其记忆样表型。",
             size=9.6, color=INK, line_spacing=1.26)
    add_picture_fit(s4, ASSETS["s04_c2"], 5.28, 0.90, 7.50, 5.06)
    add_bullets(s4, [
        ("统一命名与对照：", "命名为 TCF7hi stem-like CD8 T 细胞（参照罗论文人源转录组定义）；右图见 C2 在 TCF7 / CCR7 / SELL 显著高于 GZMK+ 参照，GZMB / PRF1 明显偏低。"),
        ("解释边界：", "上述 marker 支持转录组状态注释，细胞是否具有自我更新或分化供给能力仍需功能验证；罗原图 3.12 冠脉未见明显 TCF7 群，此处为颈动脉逻辑向冠脉迁移。"),
    ], y=6.12, font_size=9.6)
    set_notes(s4,
        "参照罗论文人颈动脉图 3.11 的簇级逻辑，我们 26/26 例冠脉都能稳定检出完整 C2，TCF7/CCR7/SELL 约 65%–67%，杀伤基因 GZMB 仅 2.6%、PRF1 19.8%，和 GZMK+ 效应参照拉开清晰差距。内部 C2b 细分详图见 Backup 1。")

    # Slide 5 / 8: 动脉横切空间线索（一）— 提出优先验证位置（收紧措辞，不叫“锁定靶位”）
    s5 = prs.slides.add_slide(blank)
    add_header(s5, "优先验证位置线索：冠脉动脉横切见早期样 CD8 富集于外膜聚集区", "5 / 8", tag="CosMx · 单供体线索")
    add_picture_fit(s5, ASSETS["cosmx_5zone"], 0.45, 0.80, 12.43, 3.74)
    rows_s5 = [
        ["CD8 筛选口径（重度横断面 3，按平滑肌环 + 100 µm B 细胞盲划五区）",
         "外膜 B 细胞聚集区\n(ELS, 0.46 mm²)", "外膜过渡区\n(1.23 mm²)", "同层非聚集外膜\n(2.83 mm²)", "中膜平滑肌环\n(3.49 mm²)", "内膜 / 斑块\n(4.82 mm²)"],
        ["Strict CD8（CD3+CD8+ 且 CD4=0）", "35 / 72 (48.6%)", "8 / 23 (34.8%)", "6 / 29 (20.7%)", "3 / 20 (15.0%)", "18 / 79 (22.8%)"],
        ["UltraClean CD8（再除疑似 B/髓系）", "16 / 40 (40.0%)", "6 / 19 (31.6%)", "3 / 17 (17.6%)", "2 / 14 (14.3%)", "7 / 32 (21.9%)"],
        ["Broad Clean CD8（允许 CD3 漏检）", "66 / 150 (44.0%)", "13 / 67 (19.4%)", "14 / 94 (14.9%)", "19 / 130 (14.6%)", "25 / 151 (16.6%)"],
    ]
    tbl_s5 = s5.shapes.add_table(4, 6, Inches(0.55), Inches(4.60), Inches(12.23), Inches(1.38)).table
    style_table(tbl_s5, rows_s5, [4.35, 1.63, 1.48, 1.60, 1.54, 1.63], font_size=8.8, header_size=8.7, pad_v=0.025)
    add_bullets(s5, [
        ("提出优先验证位置：", "重度冠脉横断面 3（22,724 细胞）仅按平滑肌与 B 细胞盲划五区，三种口径下外膜 B 细胞聚集区早期样 CD8 均占 40%–49%（非聚集外膜与斑块 15%–23%），两处聚集区各自富集（36.5%、53.8%）。"),
        ("明确待验证边界：", "目前仅 1 位重度供体（另两例 CD8 仅 54 / 15 个）；且 970 靶向探针重聚类受壁细胞信号与深度主导，尚不能将空间早期样直接等同为冠脉 C2，需多供体蛋白切片确认。"),
    ], y=6.10, font_size=9.7)
    set_notes(s5,
        "主队列是细胞悬液、看不到位置，所以我们借外部重度冠脉动脉横切（CosMx）做了前期空间勘察。最右边横断面 3 盲划五区：红是斑块、橙是中膜、绿是普通外膜、深蓝是外膜 B 细胞聚集区。"
        "三种 CD8 口径下，早期样 CD8 在外膜聚集区都占 40%–49%，远高于普通外膜和斑块（15%–23%）。目前仅 1 例重度供体，且 970 探针重聚类尚不能直接等同冠脉 C2，但它提出了下一步优先验证的解剖位置——保留外膜、重点查外膜 B 细胞聚集区。")

    # Slide 6 / 8: 动脉横切空间线索（二）— 防串扰与 B / IL7 候选微环境
    s6 = prs.slides.add_slide(blank)
    add_header(s6, "外膜聚集区富集经深度与防串扰校验，且邻近 B 细胞与 IL7 检出候选", "6 / 8", tag="CosMx · 单供体线索")
    add_picture_fit(s6, ASSETS["s15_v2"], 0.38, 0.82, 12.57, 5.14)
    add_bullets(s6, [
        ("深度与防串扰（A–B）：", "聚集区 CD8 密度约 14 倍（87.0 vs 6.0 / mm²）；匹配深度（48.1% vs 18.5%）、前置质控（47.9% vs 22.2%）、距 B/CD4 >12 µm（41.7% vs 14.4%）及仅看 TCF7|IL7R（24.7% vs 5.3%）均同向，杀伤型偏低（8.0% vs 20.2%）；最严分支 P=0.13–0.33。"),
        ("微环境邻近线索（C）：", "外膜同视野置换见早期样 CD8 更靠近 B 细胞（19.1 vs 66.0 µm）及 62 个 IL7 检出基质/内皮候选（93.1 vs 152.6 µm，其中 53 个仅 1 转录本；P=0.0005；细胞级 P 值偏乐观），为外膜 IL-7 维持微环境提供待验证线索。"),
    ], y=6.08, font_size=9.5)
    set_notes(s6,
        "图 A 和图 B 排除测序深度差和 12 微米邻居信号串扰后，外膜聚集区的富集方向依然稳定，杀伤型反而更少。"
        "图 C 纵轴是物理距离、柱子越矮越近：早期样 CD8 更靠近 B 细胞（19 vs 66 µm）和检出 IL7 的基质/内皮候选（93 vs 153 µm）。这自然引出下一个问题：回到我们的冠脉主队列，C2 接收 IL-7 的受体有没有变化？")

    # Slide 7 / 8: 回到 26 例主队列 — 心衰完整 C2 的表面 CD127（IL-7 受体）蛋白偏低
    s7 = prs.slides.add_slide(blank)
    add_header(s7, "心衰冠脉完整 C2 的表面 CD127（IL-7Rα）蛋白偏低，C2b 内更显著", "7 / 8", tag="GSE314596 · n=25/23")
    add_picture_fit(s7, ASSETS["s08_cd127"], 0.42, 0.86, 12.49, 5.12)
    add_bullets(s7, [
        ("表面蛋白线索：", "心衰组完整 C2 表面 CD127（IL-7 受体亚基）蛋白偏低（左图：5 供体 vs 20 心衰，中位 1.79 vs 1.25，精确 P=0.0423），内部 C2b 细分差异更明显（右图：4 供体 vs 19 心衰，中位 2.25 vs 1.36，精确 P=0.00090）；C2（P=0.949）与 C2b（P=0.471）占比无明显组间差。"),
        ("转录与功能边界：", "同版蛋白纯化 C2 的 IL7R RNA 未见同步下降（P=0.056，FDR=0.383；C2b 内 P=0.688），6 套 Bulk 评分未见关联；表面受体蛋白偏低尚不能直接推出 IL-7 功能受损，需功能实验验证。"),
    ], y=6.08, font_size=9.55)
    set_notes(s7,
        "回到我们 26 例冠脉主队列：IL-7 是帮助 T 细胞维持生存的信号，CD127 是细胞表面接收 IL-7 的受体亚基。左图完整 C2 里，5 位非心衰供体对比 20 位心衰患者，心衰组 CD127 蛋白偏低（中位 1.79 vs 1.25，双侧精确 P=0.0423）；右图内部 C2b 细分差异更明显（4 vs 19，P=0.00090）。"
        "同时 C2 总占比没有组间差，同版纯化 C2 的 IL7R RNA 也没有同步下降（P=0.056），所以目前只是探索性蛋白线索，需要直接做 IL-7 刺激实验看细胞维持能力变没变。")

    # Slide 8 / 8: 总结与下一步验证计划（极度聚焦：一条直接的 C2 证据 + 一条待验证的位置线索）
    s8 = prs.slides.add_slide(blank)
    add_header(s8, "总结与下一步验证计划", "8 / 8")

    add_card(s8, 0.55, 0.86, 12.23, 1.48, fill_color=CARD_BG, border_color=CARD_BORDER)
    add_text(s8, 0.76, 0.96, 11.80, 0.28, "阶段小结：一条直接的 C2 证据 + 一条待验证的外膜位置线索", size=11.4, color=ACCENT, bold=True)
    tb_sum = s8.shapes.add_textbox(Inches(0.76), Inches(1.28), Inches(11.80), Inches(1.00))
    tf_s = tb_sum.text_frame; tf_s.word_wrap = True
    tf_s.margin_left = tf_s.margin_right = tf_s.margin_top = tf_s.margin_bottom = Inches(0.01)
    sum_items = [
        ("直接 C2 证据：", "26 例冠脉稳定识别符合罗人源定义的完整 C2（2,153）；心衰组表面 CD127 蛋白偏低（5 vs 20，P=0.0423；C2b 内 P=0.00090），RNA 未同步下降。"),
        ("待验证位置线索：", "重度冠脉动脉横切提示早期样 CD8 富集于外膜 B 细胞聚集区并邻近 IL7 检出候选（目前仅 1 例供体，尚未确认等同 C2）。"),
        ("核心待答问题：", "完整 C2 在多供体血管壁中是否确实定位于外膜聚集区？表面 CD127 蛋白减少是否伴随对 IL-7 维持信号的功能反应改变？"),
    ]
    for i, (ld, bd) in enumerate(sum_items):
        p = tf_s.paragraphs[0] if i == 0 else tf_s.add_paragraph()
        p.line_spacing = 1.24; p.space_after = Pt(2.8); enable_cjk_kinsoku(p)
        style_run(p.add_run(), f"{i+1}. {ld}", size=10.1, color=BLACK, bold=True)
        style_run(p.add_run(), bd, size=10.1, color=INK, bold=False)

    # Left Card: Track 1 (Primary)
    add_card(s8, 0.55, 2.56, 5.98, 4.02, fill_color=WHITE, border_color=ACCENT)
    add_line(s8, 0.55, 2.56, 5.98, 0.08, ACCENT)
    add_text(s8, 0.78, 2.78, 5.52, 0.36, "方向一（优先）：多供体含外膜血管切片空间与身份验证", size=12.4, color=ACCENT, bold=True)
    tb_l = s8.shapes.add_textbox(Inches(0.78), Inches(3.26), Inches(5.52), Inches(3.16))
    tf_l = tb_l.text_frame; tf_l.word_wrap = True
    tf_l.margin_left = tf_l.margin_right = tf_l.margin_top = tf_l.margin_bottom = Inches(0.01)
    l_items = [
        ("样本需求：", "保留外膜、中膜与斑块的冠脉/动脉切片（先做 5–8 例预实验，附病理评分）。"),
        ("染色方案：", "CD8 + TCF7 + CD20 + CD69 + CD95（CD45RO 作独立读数，视通道补 IL-7/CD127）。"),
        ("定量比较：", "同患者内配对比较聚集外膜、非聚集外膜与斑块的细胞密度及占比，关联病理特征。"),
        ("核心目标：", "把单供体动脉横切的位置线索，升级为多供体蛋白共定位证据，确认 C2 真实身份与住址。"),
    ]
    for i, (ld, bd) in enumerate(l_items):
        p = tf_l.paragraphs[0] if i == 0 else tf_l.add_paragraph()
        p.line_spacing = 1.28; p.space_after = Pt(9.0); enable_cjk_kinsoku(p)
        style_run(p.add_run(), "• ", size=10.5, color=ACCENT, bold=True)
        style_run(p.add_run(), ld, size=10.5, color=BLACK, bold=True)
        style_run(p.add_run(), bd, size=10.5, color=INK, bold=False)

    # Right Card: Track 2 (Parallel / Alternative)
    add_card(s8, 6.80, 2.56, 5.98, 4.02, fill_color=WHITE, border_color=TEAL)
    add_line(s8, 6.80, 2.56, 5.98, 0.08, TEAL)
    add_text(s8, 7.03, 2.78, 5.52, 0.36, "方向二（并行/备选）：C2 对 IL-7 维持信号的功能验证", size=12.4, color=TEAL, bold=True)
    tb_r = s8.shapes.add_textbox(Inches(7.03), Inches(3.26), Inches(5.52), Inches(3.16))
    tf_r = tb_r.text_frame; tf_r.word_wrap = True
    tf_r.margin_left = tf_r.margin_right = tf_r.margin_top = tf_r.margin_bottom = Inches(0.01)
    r_items = [
        ("核心问题：", "心衰冠脉完整 C2（及 C2b）表面 CD127 蛋白偏低而 RNA 未同步下降，需实测功能反应。"),
        ("实验设计：", "取患者与对照细胞做未刺激 vs IL-7 刺激配对，测 pSTAT5 激活与细胞存活/增殖。"),
        ("前置准备：", "用真实流式样本验证前期筛选的 6 抗候选分选组合，确认实测纯度与回收率。"),
        ("核心目标：", "把表面受体蛋白变化推进到细胞维持功能层面；若血样更易获，亦可并行 ACS 配对。"),
    ]
    for i, (ld, bd) in enumerate(r_items):
        p = tf_r.paragraphs[0] if i == 0 else tf_r.add_paragraph()
        p.line_spacing = 1.28; p.space_after = Pt(9.0); enable_cjk_kinsoku(p)
        style_run(p.add_run(), "• ", size=10.5, color=TEAL, bold=True)
        style_run(p.add_run(), ld, size=10.5, color=BLACK, bold=True)
        style_run(p.add_run(), bd, size=10.5, color=INK, bold=False)

    add_text(s8, 0.55, 6.72, 12.23, 0.30,
             "注：C2b 细分详图、颈动脉共享克隆 GZMK 观察、40 例 CAD 外周血（GSE190570）及两套症状队列核查均附于 Backup 供讨论。",
             size=9.2, color=MUTED)
    set_notes(s8,
        "总结就是一句话：我们手上有完整 C2 的身份与心衰 CD127 蛋白下降线索，加上动脉横切提出的外膜聚集区优先验证位置。"
        "下一步主要请老师拍板两个方向：优先看能否获得 5–8 例保留外膜的血管切片，把 C2 的真实位置和身份验证扎实；同时如果新鲜细胞或血样方便，推进未刺激 vs IL-7 刺激的 pSTAT5 与存活功能验证。其他颈动脉克隆和阴性队列核查都在 Backup 里，随时翻看。")

    # =========================================================================
    # DIVIDER (Slide 9): Backup Directory
    # =========================================================================
    s9 = prs.slides.add_slide(blank); set_white_bg(s9)
    add_header(s9, "Backup 目录：C2b 细分、颈动脉克隆观察与对照核查", "Backup 目录")
    b_rows = [
        ["编号", "内容", "主要结论"],
        ["B1", "C2 内部蛋白细分 C2b（六联详图）", "按表面 CD69+CD95+ 细分 C2b（704），独立 CD45RO 在 20/21 例高于 C2a"],
        ["B2", "颈动脉配对斑块共享克隆 GZMK 观察", "5 例配对斑块不稳定区共享克隆 CD8 的 GZMK 偏低（5/5 降，尚未限定为 C2）"],
        ["B3", "全部六类公开数据总览", "涵盖冠脉、颈动脉、空间及外周血队列与排雷清单"],
        ["B4", "纯 RNA 识别边界与 6 例颈动脉蛋白", "纯 RNA 认 C2 82.1%、认 C2b 仅 24.1%；颈动脉部分呼应 CD127/CD26/CCR5"],
        ["B5", "另 4 套外部冠脉 RNA 整合（3,029 CD8）", "共同聚出低杀伤早期簇 RPCA_C6（197 细胞），作为外部存在性辅证"],
        ["B6", "6 抗候选活细胞分选组合", "CITE-seq 数据内预测 AUC=0.938，待真实流式验证纯度与回收率"],
        ["B7", "冠脉 15 万细胞配受体线索", "淋巴管内皮与成纤维高表达 IL7 / CCL21，引出外膜微环境假说"],
        ["B8", "冠脉 26 例比例、OXPHOS 与 6 套 Bulk", "C2/C2b 总占比及 6 套 Bulk 评分均无稳健组间差"],
        ["B9", "同患者斑块 vs 外周血配对与去混杂核查", "斑块侧 SELL 8/8 偏低；控深度与状态后纯 RNA 悬液降至 4 升 4 降（P=0.61）"],
        ["B10", "2 例冠脉 GeoMx 空间铺垫", "外膜早期评分（+0.397）与 CCL21（FDR=0.035）偏高，但无法归因 CD8"],
        ["B11", "2 套症状队列、STAT5 与 40 例 CAD 外周血", "修复门控（Seurat margin=1）与 12,544 置换均无稳健关联；血三蛋白门不等同 C2b"],
        ["B12", "全课题四维证据汇总表", "完整 C2 与 C2b 核心数字、空间重算现状与方法边界一览"],
    ]
    tbl_b = s9.shapes.add_table(13, 3, Inches(0.55), Inches(0.88), Inches(12.23), Inches(6.08)).table
    style_table(tbl_b, b_rows, [0.85, 4.45, 6.93], font_size=8.8, header_size=9.4, pad_v=0.018)
    set_notes(s9, "Backup 目录：含 C2b 六联详图（B1）、颈动脉共享克隆 GZMK 观察（B2）及全部阴性队列核查。")

    # =========================================================================
    # BACKUP SLIDES B1–B12
    # =========================================================================

    # B1: C2b 六联详图
    b1 = prs.slides.add_slide(blank)
    add_header(b1, "C2 内部新增蛋白细分 C2b（CD69+CD95+）与独立 CD45RO 验证", "Backup 1 / 12", tag="GSE314596 · n=26", is_backup=True)
    add_picture_fit(b1, ASSETS["s05_v2"], 0.45, 0.80, 12.43, 5.18)
    add_bullets(b1, [
        ("内部蛋白细分：", "在完整 C2（2,153）内按表面 CD69（≥2.06）与 CD95（≥1.95）GMM 阈值划出 C2b（704），其余 1,449 个 C2a 含双低与单阳。"),
        ("记忆样支持：", "未参与分组的 CD45RO 蛋白在 20/21 例配对冠脉中 C2b 高于 C2a（q=0.002；与杀伤 CD8 比不更高，P=0.074），拟时序 C2a < C2b < GZMK+ < PRF1+。"),
    ], y=6.12, font_size=9.7)
    set_notes(b1, "Backup 1：C2 内部 C2b 蛋白细分与 CD45RO 独立核验。")

    # B2: 颈动脉配对斑块共享克隆 GZMK（已按最新审校严格收紧措辞！）
    b2 = prs.slides.add_slide(blank)
    add_header(b2, "外部配对斑块 TCR：共享克隆 CD8 在不稳定区 GZMK 表达偏低", "Backup 2 / 12", tag="GSE330825 · n=5", is_backup=True)
    add_picture_fit(b2, ASSETS["s16_v2"], 0.42, 0.84, 12.49, 5.14)
    add_bullets(b2, [
        ("区域内同克隆差异（图 B）：", "5 例颈动脉斑块稳定 vs 不稳定区经等细胞数抽样去偏后，Kitagawa 分解见同克隆成员在不稳定区 GZMK 偏低：细胞加权 5/5 降（t P=0.0032，符号下限 P=0.0625，控深度 5/5 降 P=0.088；51 克隆 31↓/8平/12↑；等权 4/5 降）。"),
        ("严格定位边界：", "该观察来自全部跨区共享 CD8，尚未限定为 C2；未追踪迁入过程，不推论环境因果重塑或杀伤强弱，图 A 克隆规模梯度亦不直接认证 stem-like 储备库。"),
    ], y=6.08, font_size=9.55)
    set_notes(b2, "Backup 2：5 例配对颈动脉共享克隆 GZMK 观察，作为另一项 CD8 状态辅助结果保留，不替代 C2 主线结论。")

    # B3: 全部六类公开数据总览
    b3 = prs.slides.add_slide(blank)
    add_header(b3, "全部六类公开数据总览", "Backup 3 / 12", tag="数据清单", is_backup=True)
    rows_b3 = [
        ["数据模块", "样本与规模", "模态", "主要结果与边界"],
        ["冠脉主队列\nGSE314596（含外膜）", "26 份（5 供体 / 9 NICM / 12 ICM）\n全组织 150,339；纯 CD8 15,973",
         "scRNA +\n200+ 蛋白", "完整 C2（2,153）及细分 C2b（704）；心衰完整 C2 CD127 蛋白偏低（P=0.0423），C2b 更明显（P=0.00090）；纯化 IL7R RNA 未同步下降"],
        ["外部单细胞对照\n4 冠脉 + 2 颈动脉", "4 冠脉 3,029 纯 CD8；\n颈动脉 GSE253902（6 例蛋白）+ GSE159677",
         "scRNA /\n表面蛋白", "4 套冠脉复现低杀伤早期簇；6 例颈动脉部分呼应 CD127↑/CD26↑/CCR5↓（6/6），不等同冠脉 C2/C2b"],
        ["配对血/斑块与 TCR\nGSE196943 & GSE330825", "冠脉 3 对；颈动脉 6 对\n（含 5 对稳/不稳区 + 2,337 严格 TCR）",
         "配对 scRNA\n+ scTCR", "斑块侧 SELL 8/8 偏低；共享克隆不稳定区 GZMK 偏低（加权 5/5 降，尚未限定为 C2，放 Backup 2）"],
        ["冠脉空间数据\nGeoMx → CosMx", "GeoMx GSE277170（2 例，20 vs 13 区）\nCosMx GSE277441（重度横断面 3：22,724）",
         "GeoMx +\nCosMx", "单供体盲法五区见外膜聚集区早期样 CD8 富集（47.9% vs 22.2%）；970 探针重聚类暂不能等同 C2，提出优先验证位置"],
        ["临床队列核查\nBulk + 症状 + CAD 外周血", "6 Bulk + 2 颈动脉症状（12+7 人）+\nGSE190570（40 男性 CAD，13,271 CD8）",
         "Bulk / scRNA\n+ 49 蛋白", "Seurat 默认 margin=1 CLR + 2-GMM/阴性对照 + 12,544 置换，各队列均未检出稳健关联"],
        ["预查排除项\nVisium & Xenium", "Visium 4 切片（冠脉仅 7–9 个 CD8 点）；\nXenium GSE294466（缺 TCF7/CD69/CCR7）",
         "空间预查", "排除低密度及缺关键探针数据；Lai 2025 TLS 数据存于 CNGBdb 需申请"],
    ]
    tbl_b3 = b3.shapes.add_table(7, 4, Inches(0.55), Inches(0.96), Inches(12.23), Inches(5.96)).table
    style_table(tbl_b3, rows_b3, [2.25, 3.65, 1.25, 5.08], font_size=8.9, header_size=9.7, pad_v=0.030)
    set_notes(b3, "Backup 3：全部六类公开数据来源与核查结果。")

    # B4
    b4 = prs.slides.add_slide(blank)
    add_header(b4, "纯 RNA 识别边界与 6 例颈动脉独立蛋白呼应", "Backup 4 / 12", tag="冠脉 + 颈动脉", is_backup=True)
    add_picture_fit(b4, ASSETS["fig10"], 0.45, 0.82, 12.43, 5.18)
    add_bullets(b4, [
        ("纯 RNA 边界（A–B）：", "冠脉留一供者实测 41 基因认 C2 命中 82.1%，但认 C2b 仅 24.1%，单靠转录组难以替代蛋白分型。"),
        ("颈动脉独立蛋白（C–D）：", "6/6 例复现 CD127↑（P=2.2e-4）、CD26↑（P=0.0027）、CCR5↓（P=0.0051）；CD69 非零仅 23.3%，属部分呼应。"),
    ], y=6.12, font_size=9.7)
    set_notes(b4, "Backup 4：纯 RNA 识别边界与颈动脉独立蛋白呼应。")

    # B5
    b5 = prs.slides.add_slide(blank)
    add_header(b5, "另 4 套外部冠脉壁 / 斑块 RNA 整合验证（3,029 纯 CD8）", "Backup 5 / 12", tag="4 套外部冠脉", is_backup=True)
    add_picture_fit(b5, ASSETS["fig03"], 0.45, 0.82, 12.43, 5.18)
    add_bullets(b5, [
        ("跨队列存在性：", "4 套外部冠脉 RPCA 整合后均贡献至低杀伤早期簇 RPCA_C6（197 细胞：76/51/45/25，GZMB 仅 5%）。"),
        ("方法边界：", "按罗论文迁移回查时 197 细胞中 76 归早期记忆样、89 归 GZMK+、32 归杀伤态，比例受取材与算法影响。"),
    ], y=6.12, font_size=9.7)
    set_notes(b5, "Backup 5：另 4 套外部冠脉整合辅证。")

    # B6
    b6 = prs.slides.add_slide(blank)
    add_header(b6, "待流式实测验证的 6 抗候选分选组合", "Backup 6 / 12", tag="数据内模拟", is_backup=True)
    add_picture_fit(b6, ASSETS["s08_v2"], 0.45, 0.80, 12.43, 5.18)
    add_bullets(b6, [
        ("数据内预测：", "不含 CD69/CD95 的 6 抗组合（CD127+ CD26+ CD49f+ CD62L+ CCR5- PD-1-）留供者识别 C2 的 AUC=0.938；加回 CD69/CD95 后的 0.970 及图 C 属数据内模拟。"),
        ("实验前置：", "尚未在真实流式上机验证，分选前需配合基础谱系（CD3/CD8/CD4-）与活细胞门控实测纯度和回收率。"),
    ], y=6.12, font_size=9.7)
    set_notes(b6, "Backup 6：6 抗候选组合来自 CITE-seq 模型模拟。")

    # B7
    b7 = prs.slides.add_slide(blank)
    add_header(b7, "全冠脉 15 万细胞配受体分析：IL7 / CCL21 与 cDC1 线索", "Backup 7 / 12", tag="GSE314596", is_backup=True)
    add_picture_fit(b7, ASSETS["fig07"], 0.45, 0.82, 12.43, 5.18)
    add_bullets(b7, [
        ("输入信号（C）：", "淋巴管内皮与成纤维高表达 IL7、CCL21、CXCL12 并与 C2b 受体配对（20–26/26 例检出），引出外膜微环境假说。"),
        ("输出分化（D、F）：", "C2b 偏好 XCL1 / FLT3L / CD40LG 指向 cDC1，杀伤态转向 IFNG / CCL5 指向巨噬细胞（纯转录推断，待空间核验）。"),
    ], y=6.12, font_size=9.7)
    set_notes(b7, "Backup 7：全冠脉配受体线索。")

    # B8
    b8 = prs.slides.add_slide(blank)
    add_header(b8, "冠脉 26 例 C2/C2b 占比、OXPHOS 与 6 套 Bulk 评分核查", "Backup 8 / 12", tag="GSE314596 + 6 Bulk", is_backup=True)
    add_picture_fit(b8, ASSETS["s10_v3"], 0.42, 0.84, 12.49, 5.14)
    add_bullets(b8, [
        ("总占比无差（图 A）：", "蛋白纯化口径下 26 例冠脉三组 C2（P=0.949）与 C2b（P=0.471）占比均未检出显著组间差。"),
        ("OXPHOS 与 Bulk（图 C）：", "C2b OXPHOS 评分三组 P=0.0104（心衰内 MI 仅 n=4，P=0.160）；6 套 Bulk 表达评分（含 GSE21545 log-rank P=0.936）均未建立稳健关联。"),
    ], y=6.12, font_size=9.7)
    set_notes(b8, "Backup 8：26 例冠脉比例与 6 套 Bulk 核查。")

    # B9
    b9 = prs.slides.add_slide(blank)
    add_header(b9, "同患者斑块 vs 外周血配对对比与去混杂核查", "Backup 9 / 12", tag="冠脉 3 + 颈动脉 6 对", is_backup=True)
    add_text(b9, 0.55, 0.80, 5.95, 0.28, "A. 同人配对部位差异（SELL 8/8 偏低）", size=11.0, color=ACCENT, bold=True)
    add_text(b9, 6.75, 0.80, 6.00, 0.28, "B. 同时控深度与状态后的纯 RNA 悬液局限", size=11.0, color=ACCENT, bold=True)
    add_picture_fit(b9, ASSETS["s11_paired"], 0.45, 1.12, 6.05, 4.88)
    add_line(b9, 6.62, 1.02, 0.010, 4.96, RULE)
    add_picture_fit(b9, ASSETS["s12_deconf"], 6.72, 1.12, 6.08, 4.88)
    add_bullets(b9, [
        ("部位差异（A）：", "8 位可评患者斑块侧早期 CD8 的 SELL 均较低（q=0.022；去混杂表 q=0.014），属组织浸润常见表型，作辅助证据。"),
        ("去混杂局限（B）：", "9/9 例外周血深度高于斑块；同时拉平初始/记忆状态与测序深度后合并降至 4 升 4 降（P=0.61），说明纯 RNA 悬液难以独立证明局部诱导。"),
    ], y=6.10, font_size=9.5)
    set_notes(b9, "Backup 9：同人配对血 vs 斑块核查与去混杂结论。")

    # B10
    b10 = prs.slides.add_slide(blank)
    add_header(b10, "空间铺垫：2 例冠脉 GeoMx 提示外膜早期信号与 CCL21 偏高", "Backup 10 / 12", tag="GSE277170 · n=2", is_backup=True)
    add_picture_fit(b10, ASSETS["v3_geomx"], 0.45, 0.82, 12.43, 5.18)
    add_bullets(b10, [
        ("层间差异：", "2 例双层冠脉（外膜 20 vs 斑块 13 区）中外膜早期相对评分（+0.397，P=0.0179）与 CCL21（FDR=0.035）均偏高。"),
        ("升级动因：", "外膜 17/20 区属 CD4 富集分段且按基因分排第 9 区评分最高（1.315），无法归因给具体 CD8，由此升级至单细胞 CosMx。"),
    ], y=6.12, font_size=9.7)
    set_notes(b10, "Backup 10：GeoMx 空间铺垫与局限。")

    # B11
    b11 = prs.slides.add_slide(blank)
    add_header(b11, "临床阴性队列核查：2 套症状队列、STAT5 基因集与 40 例 CAD 外周血", "Backup 11 / 12", tag="已完成 · 无稳健关联", is_backup=True)
    add_picture_fit(b11, ASSETS["s17_v3"], 0.38, 0.84, 12.57, 5.10)
    add_bullets(b11, [
        ("症状队列与冠脉转录（A–B）：", "2 套颈动脉症状队列（12+7 人）均未见稳健差异；冠脉 C2 内心衰组 HALLMARK_IL2_STAT5 通用基因集偏低（-0.083，P=0.0046，非 IL-7 特异；同版纯化 C2 的 IL7R RNA 未同步下降，P=0.056）。"),
        ("40 例 CAD 外周血（C，GSE190570）：", "Seurat 默认 margin=1 逐蛋白自然对数 CLR + 2-GMM/阴性对照门控；可比混合板 24 例在全嵌套模型与 12,544 精确置换下，早期 CD127（置换 P=0.630）与 TSCM 样表型（220 细胞，置换 P=0.108，M4 P=0.080）均未见稳健关联；血液三蛋白门（52 例，59.6% 含杀伤）不等同冠脉 C2b。"),
    ], y=6.04, font_size=8.9)
    set_notes(b11, "Backup 11：40 例 CAD 外周血与两套症状队列核查。")

    # B12
    b12 = prs.slides.add_slide(blank)
    add_header(b12, "全课题四维证据汇总表", "Backup 12 / 12", tag="核查总账", is_backup=True)
    rows_b12 = [
        ["维度", "核心量化结果", "边界与待补验证"],
        ["1. 冠脉主队列 C2\n（直接主体）",
         "26 例纯 CD8（15,973）参照罗人源定义锁定完整 C2（2,153，TCF7/CCR7/SELL ~65%–67%，GZMB 2.6%）；内部细分 C2b（704）独立 CD45RO 20/21 例高于 C2a（q=0.002）",
         "转录组定义支持状态注释，自我更新与分化供给待功能验证；6 抗组合（AUC 0.938）待实测流式"],
        ["2. 冠脉动脉横切\n（优先验证位置线索）",
         "重度横断面 3 盲法五区：外膜聚集区早期样 CD8 占 40%–49%（质控后 47.9% vs 22.2% / 23.4%）；两处聚集区各自富集（36.5% / 53.8%）；邻近 B 与 62 个 IL7 候选（53 个仅 1 转录本）",
         "仅 1 位重度供体；970 靶向探针重聚类受平滑肌背景与深度主导，尚未确认等同冠脉 C2；首要补多供体切片"],
        ["3. 冠脉 CD127 与\n临床阴性队列",
         "心衰冠脉完整 C2 表面 CD127 蛋白偏低（5 vs 20，精确 P=0.0423），C2b 细分更明显（4 vs 19，精确 P=0.00090）；同版纯化 IL7R RNA 未同步下降（P=0.056）；比例、6 Bulk、2 症状及 GSE190570（margin=1）均无稳健关联",
         "对照仅 5/4 位供体且蛋白/RNA 不同步，尚不能推出 IL-7 功能受损，需 IL-7 刺激 pSTAT5 功能验证"],
        ["4. 颈动脉配对克隆\n（辅助观察，Backup 2）",
         "5 例配对斑块跨区共享克隆在不稳定区 GZMK 偏低：细胞加权 5/5 降（t P=0.0032，符号下限 P=0.0625，控深度 5/5 降 P=0.088；51 克隆 31↓/8平/12↑；等权 4/5 降）",
         "尚未限定为 C2；未追踪迁入，不推论环境因果重塑或杀伤强弱，作为辅助结果保留"],
    ]
    tbl_b12 = b12.shapes.add_table(5, 3, Inches(0.55), Inches(0.96), Inches(12.23), Inches(5.96)).table
    style_table(tbl_b12, rows_b12, [2.15, 5.45, 4.63], font_size=8.95, header_size=9.7, pad_v=0.030)
    set_notes(b12, "Backup 12：全课题四维证据汇总表。")

    prs.save(str(OUT_PPTX))
    print(f"[PPTX 8-SLIDE C2 CORE] SAVED: {OUT_PPTX} ({OUT_PPTX.stat().st_size:,} bytes, {len(prs.slides)} slides)")


if __name__ == "__main__":
    build_ppt()
