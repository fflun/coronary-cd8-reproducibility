# -*- coding: utf-8 -*-
"""生成面向江老师的【C2 主线合体终稿】纯 PPTX（正讲 9 页 + Backup 目录 + Backup 1–11）。

合并两大版本最优部分：
  1. 全篇主线统一锚定完整 C2（2,153 个细胞，参照罗论文人源 TCF7hi stem-like CD8 簇级定义），C2b 作为内部蛋白细分补充（完整六联图置 Backup 1）。
  2. 第 4 页升级为“罗人源 6-marker 簇级定义对比图（C2 vs GZMK+ CD8）”，一眼交代定义依据。
  3. 第 5–6 页更新最新空间重算边界（单供体且 970 靶向探针重聚类受壁细胞信号与深度主导，暂不能等同冠脉 C2），同时保留精准复算的 47.9% vs 22.2% 五区富集与防串扰校验。
  4. 第 7 页保留 5 例配对颈动脉共享克隆 GZMK 偏低，写清尚未限定为 C2、GZMK 非杀伤力刻度。
  5. 第 8 页升级为“左主图完整 C2（5 供体 vs 20 心衰，精确 P=0.0423）+ 右副图内部细分 C2b（4 vs 19，精确 P=0.00090）”，并修正同版纯化 C2 的 IL7R RNA 口径为“未见同步下降（P=0.056，FDR=0.383）”。
  6. 第 9 页保留最新、干脆利落的两条落地实验方案（方向一优先：多供体含外膜切片共定位验证；方向二并行/备选：IL-7 刺激 pSTAT5/存活功能验证），删去过期的“先重算空间 C2”计划。
  7. 只生成单一纯 PPTX，不生成多余 PDF/Word。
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
OUT_PPTX = OUT_DIR / "冠脉Stemlike_CD8_C2主线汇报终稿_20261205.pptx"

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


def style_table(tbl, rows, col_widths, font_size=9.1, header_size=9.6, pad_v=0.030):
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
                p.line_spacing = 1.15; enable_cjk_kinsoku(p)
                style_run(p.add_run(), line, size=header_size if ri == 0 else font_size,
                          color=WHITE if ri == 0 else (BLACK if ci == 0 else INK), bold=(ri == 0 or ci == 0))


def build_ppt():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    prs = Presentation()
    prs.slide_width = Inches(13.333); prs.slide_height = Inches(7.5)
    blank = prs.slide_layouts[6]

    # =========================================================================
    # 主讲 9 页（以完整 C2 为主体，逻辑干净克制，直指落地验证）
    # =========================================================================

    # Slide 1: Cover
    s1 = prs.slides.add_slide(blank); set_white_bg(s1)
    add_line(s1, 0.90, 1.56, 0.08, 2.52, ACCENT)
    add_text(s1, 1.24, 1.50, 11.2, 1.62,
             "人冠状动脉 Stem-like CD8 T 细胞：\n以 C2 为核心的表型、空间线索与验证计划",
             size=30.5, color=BLACK, bold=True, line_spacing=1.22)
    add_text(s1, 1.24, 3.36, 10.8, 0.52,
             "参照罗论文人源 TCF7hi 识别逻辑，连接临床蛋白变化与多供体验证",
             size=15.0, color=MUTED)
    add_line(s1, 1.24, 4.64, 10.85, 0.012, RULE)

    agenda = [
        ("01  C2 识别", "人源簇级定义（n = 2,153）"),
        ("02  空间线索", "外膜 B 细胞聚集区定位"),
        ("03  病变变化", "配对克隆 GZMK 与心衰 CD127"),
        ("04  验证计划", "多供体切片与 IL-7 功能"),
    ]
    for idx, (num_t, sub_t) in enumerate(agenda):
        ax = 1.24 + idx * 2.78
        add_text(s1, ax, 4.90, 2.58, 0.34, num_t, size=11.5, color=ACCENT, bold=True)
        add_text(s1, ax, 5.24, 2.58, 0.42, sub_t, size=10.2, color=INK)

    add_text(s1, 1.24, 6.46, 10.85, 0.36,
             "2026 年 12 月 5 日   ·   正讲 9 页（附 Backup 数据备查）",
             size=10.2, color=MUTED)
    set_notes(s1,
        "江老师好，今天汇报大约 8 分钟，只讲核心 9 页。整条主线围绕我们冠脉主队列里参照罗论文人源定义识别出的 Stem-like CD8（即完整 C2，2,153 个细胞）展开："
        "先交代 C2 的定位与定义，再看外部空间和病变区克隆/心衰蛋白线索，最后请老师定下一步多供体切片与功能验证方向。其余细分与阴性核查都附在后面 Backup 里。")

    # Slide 2: 全组织与全量 T 细胞中 C2 定位
    s2 = prs.slides.add_slide(blank)
    add_header(s2, "人冠脉全组织图谱与 CD8 Stem-like 候选群 C2", "2 / 9", tag="GSE314596 · n=26")
    add_picture_fit(s2, ASSETS["new01"], 0.45, 0.82, 12.43, 5.18)
    add_bullets(s2, [
        ("冠脉全组织（A）：", "26 份含外膜人冠脉壁共 150,339 个细胞，归并 8 大谱系，其中 T 细胞 41,110 个。"),
        ("定位目标群 C2（B）：", "40,655 个 T 细胞全量绘入 RNA UMAP，参照罗论文人源定义识别的 C2 占全 T 细胞的 5.3%（2,153 个）。"),
    ])
    set_notes(s2,
        "主队列是 26 份含外膜的人冠脉壁，共 15 万细胞、4.1 万 T 细胞。右图无下采样画了全部 T 细胞，参照罗论文人源定义识别出的目标群 C2 占 5.3%（2,153 个）。")

    # Slide 3: 蛋白纯化后 15,973 纯 CD8 六态
    s3 = prs.slides.add_slide(blank)
    add_header(s3, "表面蛋白纯化后的 15,973 个冠脉 CD8 T 细胞状态", "3 / 9", tag="GSE314596")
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
        "结合表面蛋白把隐匿的 CD4 剔干净后，保留 15,973 个纯 CD8。右图里完整 C2（2,153 个）聚在左上角，我们以完整 C2 作为研究主体，内部的 C2a/C2b 作为蛋白细分补充。")

    # Slide 4: UPGRADED — C2 核心 6-marker 定义对照（左逻辑 + 右高分柱图）
    s4 = prs.slides.add_slide(blank)
    add_header(s4, "C2 符合罗论文人源 TCF7hi Stem-like CD8 的簇级定义", "4 / 9", tag="C2 = 2,153 · 26/26 例")

    # Left structured card: Reference logic + internal C2b note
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

    # Right high-DPI bar chart
    add_picture_fit(s4, ASSETS["s04_c2"], 5.28, 0.90, 7.50, 5.06)

    add_bullets(s4, [
        ("统一命名与对照：", "命名为 TCF7hi stem-like CD8 T 细胞（参照罗论文人源转录组定义）；右图显示 C2 在 TCF7 / CCR7 / SELL 显著高于 GZMK+ 参照，GZMB / PRF1 明显偏低。"),
        ("解释边界：", "上述 marker 支持转录组状态注释，细胞是否具有自我更新或分化供给能力仍需功能实验验证；罗原图 3.12 冠脉未见明显 TCF7 群，此处为颈动脉逻辑向冠脉迁移。"),
    ], y=6.12, font_size=9.6)
    set_notes(s4,
        "这一页直接交代 C2 的定义依据：参照罗论文人颈动脉图 3.11 的簇级逻辑，不是要求每个细胞四个基因全阳，而是找整簇里 TCF7 最突出、共表达 CCR7/SELL/CD44 且杀伤基因明显偏低的群。"
        "右图对比非常清楚，我们的冠脉 C2 在 26/26 例样本中都稳定检出，TCF7/CCR7/SELL 约 65%–67%，而 GZMB 仅 2.7%、PRF1 19.8%，和 GZMK+ 效应参照拉开清晰差距。"
        "内部按 CD69/CD95 细分的 C2b（独立 CD45RO 20/21 例更高）作为补充，完整六联图放在 Backup 1。")

    # Slide 5: 外部空间线索（一）— 盲法五区 + 同步最新重算身份边界
    s5 = prs.slides.add_slide(blank)
    add_header(s5, "外部空间线索：重度冠脉早期样 CD8 富集于外膜 B 细胞聚集区", "5 / 9", tag="CosMx · 单供体线索")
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
        ("外膜聚集区富集稳定：", "重度横断面 3（22,724 细胞）盲划五区后，三种口径下外膜聚集区早期样 CD8 均占 40%–49%（非聚集外膜与斑块 15%–23%），且同切片两处聚集区各自富集（36.5%、53.8%）。"),
        ("身份与样本量边界：", "目前仅 1 位重度供体（另两例 CD8 仅 54 / 15 个）；且 970 靶向探针重聚类受壁细胞信号与深度主导，尚不能将空间早期样直接等同为冠脉 C2，需多供体蛋白切片确认。"),
    ], y=6.10, font_size=9.7)
    set_notes(s5,
        "接着看空间定位线索：在重度冠脉单细胞 CosMx 横断面 3 中，完全不用 TCF7 和 CD8、只按平滑肌和 B 细胞盲划五区，外膜 B 细胞聚集区的早期样 CD8 占 40%–49%，明显高于同层非聚集外膜和斑块（15%–23%）。"
        "这里要特别说明两点边界：一是另两例中轻度切片 CD8 太少算不了，目前只有 1 例供体；二是我们专门试过在这 369 个严格 CD8 里照罗论文思路重聚类，但 970 基因靶向面板的方差主要被平滑肌串扰和深度占掉了，暂时不能直接等同冠脉 C2——所以这一页作为前期定位线索，直接指导下一步多供体蛋白切片取材。")

    # Slide 6: 外部空间线索（二）— 防串扰与 B / IL7 候选邻近
    s6 = prs.slides.add_slide(blank)
    add_header(s6, "外膜聚集区富集经深度与防串扰校验，且邻近 B 细胞与 IL7+ 候选细胞", "6 / 9", tag="CosMx · 单供体线索")
    add_picture_fit(s6, ASSETS["s15_v2"], 0.38, 0.82, 12.57, 5.14)
    add_bullets(s6, [
        ("深度与防串扰（A–B）：", "聚集区 CD8 密度约 14 倍（87.0 vs 6.0 / mm²）；匹配深度（48.1% vs 18.5%）、前置质控（47.9% vs 22.2%）、距 B/CD4 >12 µm（41.7% vs 14.4%）及仅看 TCF7|IL7R（24.7% vs 5.3%）均同向，杀伤型偏低（8.0% vs 20.2%）；最严小样本分支 P=0.13–0.33。"),
        ("微环境邻近（C）：", "外膜同视野置换见早期样 CD8 更靠近 B 细胞（19.1 vs 66.0 µm）与 62 个 IL7 检出基质/内皮候选（93.1 vs 152.6 µm，53 个仅 1 转录本；P=0.0005；细胞级 P 值偏乐观），为 C2 外膜微环境假说提供前期线索。"),
    ], y=6.08, font_size=9.5)
    set_notes(s6,
        "深度匹配、前置质控和排除距 B/CD4 中心 12 微米内细胞后，外膜聚集区富集方向均一致，且杀伤型反而更少。"
        "图 C 柱子越矮代表物理距离越近：早期样 CD8 更靠近 B 细胞（19 vs 66 µm）和检出 IL7 的基质/内皮候选（93 vs 153 µm），呼应外膜微环境可能参与细胞维持，仍需多供体蛋白染色验证。")

    # Slide 7: 颈动脉斑块配对 TCR — 共享克隆不稳定区 GZMK 偏低
    s7 = prs.slides.add_slide(blank)
    add_header(s7, "外部配对斑块 TCR：共享克隆 CD8 在不稳定区 GZMK 表达偏低", "7 / 9", tag="GSE330825 · n=5")
    add_picture_fit(s7, ASSETS["s16_v2"], 0.42, 0.84, 12.49, 5.14)
    add_bullets(s7, [
        ("同克隆跨区变化（图 B）：", "5 例颈动脉斑块稳定 vs 不稳定区经等细胞数抽样去偏后，Kitagawa 分解显示共享克隆在不稳定区 GZMK 偏低：细胞加权 5/5 例下降（t P=0.0032，符号下限 P=0.0625，控深度 5/5 降 P=0.088；51 克隆 31↓/8平/12↑；等权 4/5 降）。"),
        ("对象与解释边界：", "结果来自共享克隆 CD8，尚未限定为 C2；GZMB 未一致升高，GZMK 偏低说明同克隆在不同病变区呈现分子状态差异，不能直接等同于杀伤力减弱或 stem-like 分化。"),
    ], y=6.08, font_size=9.7)
    set_notes(s7,
        "重点看右边 B 图：在 5 位颈动脉患者中，比较同一病人稳定区和不稳定区里、属于同一 TCR 克隆的 CD8。"
        "经等细胞数抽样去偏后，5/5 位患者都呈现不稳定区共享克隆 GZMK 偏低（t P=0.0032，控深度仍 5/5 降 P=0.088）。"
        "这里说明同克隆在不同病变区呈现不同分子状态，但尚未限定为 C2，且 GZMK 低不等于杀伤力弱。")

    # Slide 8: UPGRADED — 完整 C2 (主图) + C2b (副图) 的 CD127 蛋白变化，并同步修正 IL7R RNA 口径！
    s8 = prs.slides.add_slide(blank)
    add_header(s8, "心衰冠脉完整 C2 的表面 CD127（IL-7Rα）蛋白偏低，C2b 内更显著", "8 / 9", tag="GSE314596 · n=25/23")
    add_picture_fit(s8, ASSETS["s08_cd127"], 0.42, 0.86, 12.49, 5.12)
    add_bullets(s8, [
        ("表面蛋白变化：", "心衰组完整 C2 表面 CD127（IL-7 受体亚基）蛋白低于供体（左图：5 供体 vs 20 心衰，中位 1.79 vs 1.25，精确 P=0.0423），内部 C2b 细分差异更明显（右图：4 供体 vs 19 心衰，中位 2.25 vs 1.36，精确 P=0.00090）；C2（P=0.949）与 C2b（P=0.471）总占比无明显组间差。"),
        ("转录与功能边界：", "同版蛋白纯化 C2 的 IL7R RNA 未见同步下降（P=0.056，FDR=0.383；C2b 内 P=0.688），6 套 Bulk 评分亦未见关联；表面受体减少是否影响细胞存活或维持能力，需功能实验直接验证。"),
    ], y=6.08, font_size=9.55)
    set_notes(s8,
        "冠脉临床蛋白结果这一页直接以完整 C2 为主图（左图）：5 位非心衰供体对比 20 位心衰患者，完整 C2 表面的 CD127（IL-7 受体亚基）蛋白偏低（中位 1.79 vs 1.25，双侧精确 P=0.0423）；"
        "右图看内部的 C2b 细分，差异更明显（4 位供体 vs 19 位心衰，P=0.00090）。"
        "顺带交代两点：一是 C2 和 C2b 的细胞总占比没有组间差；二是同版蛋白纯化 C2 的 IL7R RNA 未见同步下降（P=0.056），所以目前只测到表面接收部件减少，尚未直接测出存活受损，正需要功能实验检验。")

    # Slide 9: 总结与下一步验证计划（最新状态，无过时重算承诺）
    s9 = prs.slides.add_slide(blank)
    add_header(s9, "总结与下一步验证计划", "9 / 9")

    add_card(s9, 0.55, 0.86, 12.23, 1.50, fill_color=CARD_BG, border_color=CARD_BORDER)
    add_text(s9, 0.76, 0.96, 11.80, 0.28, "阶段小结（以完整 C2 为主体；以下线索仍相互独立，尚未构成完整机制）", size=11.3, color=ACCENT, bold=True)
    tb_sum = s9.shapes.add_textbox(Inches(0.76), Inches(1.28), Inches(11.80), Inches(1.02))
    tf_s = tb_sum.text_frame; tf_s.word_wrap = True
    tf_s.margin_left = tf_s.margin_right = tf_s.margin_top = tf_s.margin_bottom = Inches(0.01)
    sum_items = [
        ("C2 细胞身份：", "26 例冠脉纯 CD8 中完整 C2（2,153）稳定符合罗人源 TCF7hi 簇级定义；内部 CD69+CD95+ 细分 C2b 呈记忆样表型。"),
        ("冠脉临床蛋白：", "心衰组完整 C2 表面 CD127 蛋白偏低（5 vs 20，P=0.0423），C2b 内更明显（P=0.00090）；同版纯化 IL7R RNA 未同步下降。"),
        ("外部空间与克隆：", "重度冠脉外膜聚集区早期样 CD8 偏高（47.9% vs 22.2%，单供体且 970 探针暂难等同 C2）；颈动脉共享克隆不稳定区 GZMK 偏低（5/5 降，未限定 C2）。"),
    ]
    for i, (ld, bd) in enumerate(sum_items):
        p = tf_s.paragraphs[0] if i == 0 else tf_s.add_paragraph()
        p.line_spacing = 1.24; p.space_after = Pt(2.8); enable_cjk_kinsoku(p)
        style_run(p.add_run(), f"{i+1}. {ld}", size=10.0, color=BLACK, bold=True)
        style_run(p.add_run(), bd, size=10.0, color=INK, bold=False)

    # Left Card: Track 1 (Primary)
    add_card(s9, 0.55, 2.58, 5.98, 4.00, fill_color=WHITE, border_color=ACCENT)
    add_line(s9, 0.55, 2.58, 5.98, 0.08, ACCENT)
    add_text(s9, 0.78, 2.80, 5.52, 0.36, "方向一（优先）：多供体含外膜血管切片空间与身份验证", size=12.4, color=ACCENT, bold=True)
    tb_l = s9.shapes.add_textbox(Inches(0.78), Inches(3.28), Inches(5.52), Inches(3.14))
    tf_l = tb_l.text_frame; tf_l.word_wrap = True
    tf_l.margin_left = tf_l.margin_right = tf_l.margin_top = tf_l.margin_bottom = Inches(0.01)
    l_items = [
        ("样本需求：", "保留外膜、中膜与斑块的冠脉/动脉切片（先做 5–8 例预实验，附病理评分）。"),
        ("染色方案：", "CD8 + TCF7 + CD20 + CD69 + CD95（CD45RO 作独立读数，视通道补 IL-7/CD127）。"),
        ("定量比较：", "同患者内配对比较聚集外膜、非聚集外膜与斑块的细胞密度及占比，关联病理特征。"),
        ("核心目标：", "一次补齐公开空间“单供体 + 970 探针难定 C2 身份”两大瓶颈，落实多供体蛋白定位。"),
    ]
    for i, (ld, bd) in enumerate(l_items):
        p = tf_l.paragraphs[0] if i == 0 else tf_l.add_paragraph()
        p.line_spacing = 1.28; p.space_after = Pt(9.0); enable_cjk_kinsoku(p)
        style_run(p.add_run(), "• ", size=10.5, color=ACCENT, bold=True)
        style_run(p.add_run(), ld, size=10.5, color=BLACK, bold=True)
        style_run(p.add_run(), bd, size=10.5, color=INK, bold=False)

    # Right Card: Track 2 (Parallel / Alternative)
    add_card(s9, 6.80, 2.58, 5.98, 4.00, fill_color=WHITE, border_color=TEAL)
    add_line(s9, 6.80, 2.58, 5.98, 0.08, TEAL)
    add_text(s9, 7.03, 2.80, 5.52, 0.36, "方向二（并行/备选）：C2 对 IL-7 维持信号的功能验证", size=12.4, color=TEAL, bold=True)
    tb_r = s9.shapes.add_textbox(Inches(7.03), Inches(3.28), Inches(5.52), Inches(3.14))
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

    add_text(s9, 0.55, 6.72, 12.23, 0.30,
             "注：C2b 细分详图、40 例 CAD 外周血（GSE190570）、2 套症状队列、6 套 Bulk、GeoMx 及去混杂核查均附于 Backup 供讨论。",
             size=9.2, color=MUTED)
    set_notes(s9,
        "总结下来，我们主队列把完整 C2 的身份和心衰 CD127 蛋白下降立住了，外部空间和配对斑块给出了很清晰的外膜聚集区定位和不稳定区 GZMK 偏低线索，但受公开空间 970 探针单供体限制，外部线索暂不能直接画等号成 C2。"
        "因此下一步最优先请老师支持方向一：争取 5–8 例保留外膜的血管切片做蛋白共定位，一次性解决多供体和身份确认两个问题；如果现阶段新鲜血或活细胞更方便，也可以并行推进右边这条 IL-7 刺激的功能验证。")

    # =========================================================================
    # DIVIDER (Slide 10): Backup Directory
    # =========================================================================
    s10 = prs.slides.add_slide(blank); set_white_bg(s10)
    add_header(s10, "Backup 目录：C2b 细分详图、对照队列与方法核查", "Backup 目录")
    b_rows = [
        ["编号", "内容", "主要结论"],
        ["B1", "C2 内部蛋白细分 C2b（六联详图）", "按表面 CD69+CD95+ 细分 C2b（704），独立 CD45RO 在 20/21 例高于 C2a"],
        ["B2", "全部六类公开数据总览", "涵盖冠脉、颈动脉、空间及外周血队列与排雷清单"],
        ["B3", "纯 RNA 识别边界与 6 例颈动脉蛋白", "纯 RNA 认 C2 82.1%、认 C2b 仅 24.1%；颈动脉部分呼应 CD127/CD26/CCR5"],
        ["B4", "另 4 套外部冠脉 RNA 整合（3,029 CD8）", "共同聚出低杀伤早期簇 RPCA_C6（197 细胞），作为外部存在性辅证"],
        ["B5", "6 抗候选活细胞分选组合", "CITE-seq 数据内预测 AUC=0.938，待真实流式验证纯度与回收率"],
        ["B6", "冠脉 15 万细胞配受体线索", "淋巴管内皮与成纤维高表达 IL7 / CCL21，引出外膜微环境假说"],
        ["B7", "冠脉 26 例比例、C2b CD127 与 6 套 Bulk", "C2/C2b 总占比及 6 套 Bulk 评分均无稳健组间差"],
        ["B8", "同患者斑块 vs 外周血配对与去混杂核查", "斑块侧 SELL 8/8 偏低；控深度与状态后纯 RNA 悬液降至 4 升 4 降（P=0.61）"],
        ["B9", "2 例冠脉 GeoMx 空间铺垫", "外膜早期评分（+0.397）与 CCL21（FDR=0.035）偏高，但无法归因 CD8"],
        ["B10", "2 套症状队列、STAT5 与 40 例 CAD 外周血", "修复门控（Seurat margin=1）与 12,544 置换均无稳健关联；血三蛋白门不等同 C2b"],
        ["B11", "全课题四维证据汇总表", "完整 C2 与 C2b 核心数字、空间重算现状与方法边界一览"],
    ]
    tbl_b = s10.shapes.add_table(12, 3, Inches(0.55), Inches(0.92), Inches(12.23), Inches(6.02)).table
    style_table(tbl_b, b_rows, [0.90, 4.45, 6.88], font_size=9.0, header_size=9.6, pad_v=0.022)
    set_notes(s10, "Backup 目录：涵盖 C2b 六联详图（B1）以及所有阴性队列与方法核查。")

    # =========================================================================
    # BACKUP SLIDES B1–B11
    # =========================================================================

    # B1: C2b 六联详图
    b1 = prs.slides.add_slide(blank)
    add_header(b1, "C2 内部新增蛋白细分 C2b（CD69+CD95+）与独立 CD45RO 验证", "Backup 1 / 11", tag="GSE314596 · n=26", is_backup=True)
    add_picture_fit(b1, ASSETS["s05_v2"], 0.45, 0.80, 12.43, 5.18)
    add_bullets(b1, [
        ("内部蛋白细分：", "在完整 C2（2,153）内按表面 CD69（≥2.06）与 CD95（≥1.95）GMM 阈值划出 C2b（704），其余 1,449 个 C2a 含双低与单阳。"),
        ("记忆样支持：", "未参与分组的 CD45RO 蛋白在 20/21 例配对冠脉中 C2b 高于 C2a（q=0.002；与杀伤 CD8 比不更高，P=0.074），拟时序 C2a < C2b < GZMK+ < PRF1+。"),
    ], y=6.12, font_size=9.7)
    set_notes(b1, "Backup 1：完整展示 C2 内部如何按 CD69/CD95 细分为 C2b，以及未参与分群的 CD45RO 独立验证。")

    # B2: 全部六类公开数据总览
    b2 = prs.slides.add_slide(blank)
    add_header(b2, "全部六类公开数据总览", "Backup 2 / 11", tag="数据清单", is_backup=True)
    rows_b2 = [
        ["数据模块", "样本与规模", "模态", "主要结果与边界"],
        ["冠脉主队列\nGSE314596（含外膜）", "26 份（5 供体 / 9 NICM / 12 ICM）\n全组织 150,339；纯 CD8 15,973",
         "scRNA +\n200+ 蛋白", "完整 C2（2,153）及细分 C2b（704）；心衰完整 C2 CD127 蛋白偏低（P=0.0423），C2b 更明显（P=0.00090）；纯化 IL7R RNA 未同步下降"],
        ["外部单细胞对照\n4 冠脉 + 2 颈动脉", "4 冠脉 3,029 纯 CD8；\n颈动脉 GSE253902（6 例蛋白）+ GSE159677",
         "scRNA /\n表面蛋白", "4 套冠脉复现低杀伤早期簇；6 例颈动脉部分呼应 CD127↑/CD26↑/CCR5↓（6/6），不等同冠脉 C2/C2b"],
        ["配对血/斑块与 TCR\nGSE196943 & GSE330825", "冠脉 3 对；颈动脉 6 对\n（含 5 对稳/不稳区 + 2,337 严格 TCR）",
         "配对 scRNA\n+ scTCR", "斑块侧 SELL 8/8 偏低；共享克隆不稳定区 GZMK 偏低（加权 5/5 降，控深度 P=0.088，尚未限定为 C2）"],
        ["冠脉空间数据\nGeoMx → CosMx", "GeoMx GSE277170（2 例，20 vs 13 区）\nCosMx GSE277441（重度横断面 3：22,724）",
         "GeoMx +\nCosMx", "单供体盲法五区见外膜聚集区早期样 CD8 富集（47.9% vs 22.2%）；970 探针重聚类暂不能等同 C2，待多供体切片验证"],
        ["临床队列核查\nBulk + 症状 + CAD 外周血", "6 Bulk + 2 颈动脉症状（12+7 人）+\nGSE190570（40 男性 CAD，13,271 CD8）",
         "Bulk / scRNA\n+ 49 蛋白", "Seurat 默认 margin=1 CLR + 2-GMM/阴性对照 + 12,544 置换，各队列均未检出稳健关联"],
        ["预查排除项\nVisium & Xenium", "Visium 4 切片（冠脉仅 7–9 个 CD8 点）；\nXenium GSE294466（缺 TCF7/CD69/CCR7）",
         "空间预查", "排除低密度及缺关键探针数据；Lai 2025 TLS 数据存于 CNGBdb 需申请"],
    ]
    tbl_b2 = b2.shapes.add_table(7, 4, Inches(0.55), Inches(0.96), Inches(12.23), Inches(5.96)).table
    style_table(tbl_b2, rows_b2, [2.25, 3.65, 1.25, 5.08], font_size=8.9, header_size=9.7, pad_v=0.030)
    set_notes(b2, "Backup 2：全部六类公开数据来源与核查结果。")

    # B3: 纯 RNA 边界与 6 例颈动脉
    b3 = prs.slides.add_slide(blank)
    add_header(b3, "纯 RNA 识别边界与 6 例颈动脉独立蛋白呼应", "Backup 3 / 11", tag="冠脉 + 颈动脉", is_backup=True)
    add_picture_fit(b3, ASSETS["fig10"], 0.45, 0.82, 12.43, 5.18)
    add_bullets(b3, [
        ("纯 RNA 边界（A–B）：", "冠脉留一供者实测 41 基因认 C2 命中 82.1%，但认 C2b 仅 24.1%，单靠转录组难以替代蛋白分型。"),
        ("颈动脉独立蛋白（C–D）：", "6/6 例复现 CD127↑（P=2.2e-4）、CD26↑（P=0.0027）、CCR5↓（P=0.0051）；CD69 非零仅 23.3%，属部分呼应。"),
    ], y=6.12, font_size=9.7)
    set_notes(b3, "Backup 3：纯 RNA 认 C2 较稳（82.1%），认 C2b 命中率低（24.1%）。")

    # B4: 另 4 套外部冠脉 RNA 整合
    b4 = prs.slides.add_slide(blank)
    add_header(b4, "另 4 套外部冠脉壁 / 斑块 RNA 整合验证（3,029 纯 CD8）", "Backup 4 / 11", tag="4 套外部冠脉", is_backup=True)
    add_picture_fit(b4, ASSETS["fig03"], 0.45, 0.82, 12.43, 5.18)
    add_bullets(b4, [
        ("跨队列存在性：", "4 套外部冠脉 RPCA 整合后均贡献至低杀伤早期簇 RPCA_C6（197 细胞：76/51/45/25，GZMB 仅 5%）。"),
        ("方法边界：", "按罗论文迁移回查时 197 细胞中 76 归早期记忆样、89 归 GZMK+、32 归杀伤态，比例受取材与算法影响。"),
    ], y=6.12, font_size=9.7)
    set_notes(b4, "Backup 4：另 4 套外部冠脉 RNA 整合辅证。")

    # B5: 6 抗候选流式组合
    b5 = prs.slides.add_slide(blank)
    add_header(b5, "待流式实测验证的 6 抗候选分选组合", "Backup 5 / 11", tag="数据内模拟", is_backup=True)
    add_picture_fit(b5, ASSETS["s08_v2"], 0.45, 0.80, 12.43, 5.18)
    add_bullets(b5, [
        ("数据内预测：", "不含 CD69/CD95 的 6 抗组合（CD127+ CD26+ CD49f+ CD62L+ CCR5- PD-1-）留供者识别 C2 的 AUC=0.938；加回 CD69/CD95 后的 0.970 及图 C 属数据内模拟。"),
        ("实验前置：", "尚未在真实流式上机验证，分选前需配合基础谱系（CD3/CD8/CD4-）与活细胞门控实测纯度和回收率。"),
    ], y=6.12, font_size=9.7)
    set_notes(b5, "Backup 5：6 抗候选组合来自 CITE-seq 模拟，用于指导功能实验前的真实流式验证。")

    # B6: 配受体线索
    b6 = prs.slides.add_slide(blank)
    add_header(b6, "全冠脉 15 万细胞配受体分析：IL7 / CCL21 与 cDC1 线索", "Backup 6 / 11", tag="GSE314596", is_backup=True)
    add_picture_fit(b6, ASSETS["fig07"], 0.45, 0.82, 12.43, 5.18)
    add_bullets(b6, [
        ("输入信号（C）：", "淋巴管内皮与成纤维高表达 IL7、CCL21、CXCL12 并与 C2b 受体配对（20–26/26 例检出），引出外膜基质微环境假说。"),
        ("输出分化（D、F）：", "C2b 偏好 XCL1 / FLT3L / CD40LG 指向 cDC1，杀伤态转向 IFNG / CCL5 指向巨噬细胞（纯转录推断，待空间核验）。"),
    ], y=6.12, font_size=9.7)
    set_notes(b6, "Backup 6：全冠脉配受体线索指向外膜淋巴管内皮和成纤维的 IL7 / CCL21 信号。")

    # B7: 冠脉 26 例比例、C2b OXPHOS 与 6 套 Bulk 评分
    b7 = prs.slides.add_slide(blank)
    add_header(b7, "冠脉 26 例 C2/C2b 占比、OXPHOS 与 6 套 Bulk 评分核查", "Backup 7 / 11", tag="GSE314596 + 6 Bulk", is_backup=True)
    add_picture_fit(b7, ASSETS["s10_v3"], 0.42, 0.84, 12.49, 5.14)
    add_bullets(b7, [
        ("总占比无差（图 A）：", "蛋白纯化口径下 26 例冠脉三组 C2（P=0.949）与 C2b（P=0.471）占比均未检出显著组间差。"),
        ("OXPHOS 与 Bulk（图 C）：", "C2b OXPHOS 评分三组 P=0.0104（心衰内 MI 仅 n=4，P=0.160）；6 套 Bulk 表达评分（含 GSE21545 log-rank P=0.936）均未建立稳健关联。"),
    ], y=6.12, font_size=9.7)
    set_notes(b7, "Backup 7：展示 26 例冠脉比例无差及 6 套 Bulk 表达评分核查。")

    # B8: 同患者斑块 vs 外周血配对与去混杂核查（合并成清晰对比页，保留两张图的关键）
    b8 = prs.slides.add_slide(blank)
    add_header(b8, "同患者斑块 vs 外周血配对对比与去混杂核查", "Backup 8 / 11", tag="冠脉 3 + 颈动脉 6 对", is_backup=True)
    add_text(b8, 0.55, 0.80, 5.95, 0.28, "A. 同人配对部位差异（SELL 8/8 偏低）", size=11.0, color=ACCENT, bold=True)
    add_text(b8, 6.75, 0.80, 6.00, 0.28, "B. 同时控深度与状态后的纯 RNA 悬液局限", size=11.0, color=ACCENT, bold=True)
    add_picture_fit(b8, ASSETS["s11_paired"], 0.45, 1.12, 6.05, 4.88)
    add_line(b8, 6.62, 1.02, 0.010, 4.96, RULE)
    add_picture_fit(b8, ASSETS["s12_deconf"], 6.72, 1.12, 6.08, 4.88)
    add_bullets(b8, [
        ("部位差异（A）：", "8 位可评患者斑块侧早期 CD8 的 SELL 均较低（q=0.022；去混杂表 q=0.014），属组织浸润常见表型，作辅助证据。"),
        ("去混杂局限（B）：", "9/9 例外周血深度高于斑块；同时拉平初始/记忆状态与测序深度后合并降至 4 升 4 降（P=0.61），说明纯 RNA 悬液难以独立证明局部诱导，由此转向空间切片。"),
    ], y=6.10, font_size=9.5)
    set_notes(b8, "Backup 8：同人配对血 vs 斑块核查与去混杂结论。")

    # B9: 2 例 GeoMx 空间铺垫
    b9 = prs.slides.add_slide(blank)
    add_header(b9, "空间铺垫：2 例冠脉 GeoMx 提示外膜早期信号与 CCL21 偏高", "Backup 9 / 11", tag="GSE277170 · n=2", is_backup=True)
    add_picture_fit(b9, ASSETS["v3_geomx"], 0.45, 0.82, 12.43, 5.18)
    add_bullets(b9, [
        ("层间差异：", "2 例双层冠脉（外膜 20 vs 斑块 13 区）中外膜早期相对评分（+0.397，P=0.0179）与 CCL21（FDR=0.035）均偏高。"),
        ("升级动因：", "外膜 17/20 区属 CD4 富集分段且按基因分排第 9 区评分最高（1.315），无法归因给具体 CD8，由此升级至单细胞 CosMx。"),
    ], y=6.12, font_size=9.7)
    set_notes(b9, "Backup 9：GeoMx 空间线索与局限。")

    # B10: 临床阴性队列核查（症状 + STAT5 + 40 例 CAD 外周血，同步 IL7R RNA P=0.056 & margin=1）
    b10 = prs.slides.add_slide(blank)
    add_header(b10, "临床阴性队列核查：2 套症状队列、STAT5 基因集与 40 例 CAD 外周血", "Backup 10 / 11", tag="已完成 · 无稳健关联", is_backup=True)
    add_picture_fit(b10, ASSETS["s17_v3"], 0.38, 0.84, 12.57, 5.10)
    add_bullets(b10, [
        ("症状队列与冠脉转录（A–B）：", "2 套颈动脉症状队列（12+7 人）均未见稳健差异；冠脉 C2 内心衰组 HALLMARK_IL2_STAT5 通用基因集偏低（-0.083，P=0.0046，非 IL-7 特异；同版纯化 C2 的 IL7R RNA 未同步下降，P=0.056）。"),
        ("40 例 CAD 外周血（C，GSE190570）：", "Seurat 默认 margin=1 逐蛋白自然对数 CLR + 2-GMM/阴性对照门控；可比混合板 24 例在全嵌套模型与 12,544 精确置换下，早期 CD127（置换 P=0.630）与 TSCM 样表型（220 细胞，置换 P=0.108，M4 P=0.080）均未见稳健关联；血液三蛋白门（52 例，59.6% 含杀伤）不等同冠脉 C2b。"),
    ], y=6.04, font_size=8.9)
    set_notes(b10, "Backup 10：全部阴性临床队列核查均已完成并严谨归档。")

    # B11: 全课题四维证据汇总表
    b11 = prs.slides.add_slide(blank)
    add_header(b11, "全课题四维证据汇总表", "Backup 11 / 11", tag="核查总账", is_backup=True)
    rows_b11 = [
        ["维度", "核心量化结果", "边界与待补验证"],
        ["1. 冠脉主队列 C2\n（及细分 C2b）",
         "26 例纯 CD8（15,973）参照罗人源定义锁定完整 C2（2,153，TCF7/CCR7/SELL ~65%–67%，GZMB 2.7%）；新增蛋白细分 C2b（704），独立 CD45RO 20/21 例高于 C2a（q=0.002）",
         "转录组定义支持状态注释，自我更新与分化供给待功能验证；6 抗组合（AUC 0.938）待实测流式"],
        ["2. 冠脉单细胞空间\n（CosMx）",
         "重度横断面 3 盲法五区：外膜聚集区早期样 CD8 占 40%–49%（质控后 47.9% vs 22.2% / 23.4%）；两处聚集区各自富集（36.5% / 53.8%）；邻近 B 与 62 个 IL7+ 候选（53 个仅 1 转录本）",
         "仅 1 位重度供体；970 靶向探针重聚类受平滑肌背景与深度主导，尚不能等同冠脉 C2；首要补多供体蛋白切片"],
        ["3. 颈动脉配对克隆\n（TCR 分解）",
         "5 例配对斑块跨区共享克隆在不稳定区 GZMK 偏低：细胞加权 5/5 降（t P=0.0032，符号下限 P=0.0625，控深度 5/5 降 P=0.088；51 克隆 31↓/8平/12↑；等权 4/5 降）",
         "尚未限定为 C2；GZMB 未一致上升；GZMK 为状态标志而非杀伤力刻度"],
        ["4. 冠脉 CD127 与\n临床阴性队列",
         "心衰冠脉完整 C2 表面 CD127 蛋白偏低（5 vs 20，精确 P=0.0423），C2b 细分更明显（4 vs 19，精确 P=0.00090）；同版纯化 IL7R RNA 未同步下降（P=0.056）；比例、6 Bulk、2 症状及 GSE190570（margin=1）均无稳健关联",
         "对照仅 5/4 位供体且蛋白/RNA 不同步，尚未实测存活变化，需 IL-7 刺激 pSTAT5 功能验证"],
    ]
    tbl_b11 = b11.shapes.add_table(5, 3, Inches(0.55), Inches(0.96), Inches(12.23), Inches(5.96)).table
    style_table(tbl_b11, rows_b11, [2.15, 5.45, 4.63], font_size=9.0, header_size=9.8, pad_v=0.032)
    set_notes(b11, "Backup 11：全课题四维证据与最新核查边界一览。")

    prs.save(str(OUT_PPTX))
    print(f"[PPTX MERGED C2 FINAL] SAVED: {OUT_PPTX} ({OUT_PPTX.stat().st_size:,} bytes, {len(prs.slides)} slides)")


if __name__ == "__main__":
    build_ppt()
