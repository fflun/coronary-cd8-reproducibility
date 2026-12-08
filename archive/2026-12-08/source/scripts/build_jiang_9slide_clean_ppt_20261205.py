# -*- coding: utf-8 -*-
"""生成面向江老师的去 AI 化、极简精炼汇报 PPTX（9 页主讲 + 1 页目录 + 10 页 Backup）。

设计原则：
  1. 只输出 PPTX，不生成多余 PDF/Word/Markdown。
  2. 彻底去掉 AI 套话、防御性免责长段落、【】/★/▶ 符号、原页码痕迹（如“原第 14 页”）。
  3. 标题直接给科学结论，底部每页最多 2 条精炼短句（字号放大至 10–10.5 pt），留白克制，像成熟科研人员做组会汇报。
  4. 严格保留所有已核实的精确数字与科学边界（含第 5 页修正后的五区源表、第 7 页 GZMK 控深度 P=0.088、第 8 页 IL7R RNA 反向、Backup 9 的 Seurat margin=1）。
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
OUT_DIR = ROOT / "reports" / "江老师汇报_20261205_9页精简主讲版_含备用页"
OUT_PPTX = OUT_DIR / "冠脉早期记忆样CD8_汇报精简版_20261205.pptx"

ASSETS = {
    "new01": PREV_ASSETS / "s03_coronary_8major_fullT.png",
    "new02": PREV_ASSETS / "s04a_fullT_C2_highlight.png",
    "new03": PREV_ASSETS / "s04b_pureCD8_6states.png",
    "s05_v2": PREV_ASSETS / "s05_Fig01_LabelSynced_v2.png",
    "fig10": PREV_ASSETS / "s06_Fig10_v2_RNA_carotid.png",
    "fig03": PREV_ASSETS / "s07_Fig03_4coronary_RPCA.png",
    "s08_v2": PREV_ASSETS / "s08_Fig02_LabelSynced_v2.png",
    "fig07": PREV_ASSETS / "s09_Fig07_niche_BCDF.png",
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
    add_text(slide, 11.20, 7.12, 1.58, 0.24, footer_label, size=9.4, color=MUTED, align=PP_ALIGN.RIGHT)


def add_bullets(slide, items, y=6.14, font_size=10.0, bold_prefix=True):
    """items: list of (lead, body) tuples or plain strings."""
    add_line(slide, 0.55, y - 0.08, 12.23, 0.010, RULE)
    tb = slide.shapes.add_textbox(Inches(0.55), Inches(y), Inches(12.23), Inches(0.96))
    tf = tb.text_frame; tf.word_wrap = True
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = Inches(0.01)
    for i, item in enumerate(items):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.line_spacing = 1.22; p.space_after = Pt(2.8)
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


def style_table(tbl, rows, col_widths, font_size=9.2, header_size=9.6, pad_v=0.032):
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
    # 主讲 9 页（极简科研汇报风格：标题给结论，正文极克制，口头展开）
    # =========================================================================

    # Slide 1: Cover — clean academic minimalism
    s1 = prs.slides.add_slide(blank); set_white_bg(s1)
    add_line(s1, 0.90, 1.58, 0.08, 2.52, ACCENT)
    add_text(s1, 1.24, 1.52, 11.2, 1.62,
             "人冠状动脉早期记忆样 CD8 T 细胞：\n亚群细分、空间定位与病变相关特征",
             size=31, color=BLACK, bold=True, line_spacing=1.22)
    add_text(s1, 1.24, 3.38, 10.8, 0.52,
             "阶段工作汇报与后续验证计划",
             size=15.5, color=MUTED)

    add_line(s1, 1.24, 4.66, 10.85, 0.012, RULE)

    # Clean 4-part horizontal agenda strip (no essay boxes!)
    agenda = [
        ("01  细胞亚群", "冠脉 C2 与蛋白细分 C2b"),
        ("02  空间定位", "外膜 B 细胞聚集区富集"),
        ("03  病变变化", "配对克隆 GZMK 与心衰 CD127"),
        ("04  验证计划", "多供体切片与功能实验"),
    ]
    for idx, (num_t, sub_t) in enumerate(agenda):
        ax = 1.24 + idx * 2.78
        add_text(s1, ax, 4.92, 2.58, 0.34, num_t, size=11.5, color=ACCENT, bold=True)
        add_text(s1, ax, 5.26, 2.58, 0.42, sub_t, size=10.2, color=INK)

    add_text(s1, 1.24, 6.46, 10.85, 0.36,
             "2026 年 12 月 5 日   ·   正讲 9 页（附 Backup 数据备查）",
             size=10.2, color=MUTED)
    set_notes(s1,
        "江老师好，今天汇报大约 8 分钟，只讲最核心的 9 页：先定细胞亚群（C2 和 C2b），再看它在冠脉壁的空间位置，然后看病变和心衰时的表型变化，最后请老师定下一步验证方向。"
        "其余阴性队列和对照核查都放在后面的 Backup 里，随时可以翻。")

    # Slide 2: 全组织与全量 T 细胞中 C2 定位
    s2 = prs.slides.add_slide(blank)
    add_header(s2, "人冠脉全组织图谱与 CD8 早期记忆样候选群 C2", "2 / 9", tag="GSE314596 · n=26")
    add_picture_fit(s2, ASSETS["new01"], 0.45, 0.82, 12.43, 5.18)
    add_bullets(s2, [
        ("冠脉全组织（A）：", "26 份含外膜人冠脉壁共 150,339 个细胞，归并 8 大谱系，其中 T 细胞 41,110 个。"),
        ("定位目标群 C2（B）：", "40,655 个 T 细胞全量绘入 RNA UMAP，参照罗论文定义识别的 stem-like 候选群 C2 占 5.3%（2,153 个）。"),
    ])
    set_notes(s2,
        "先交代研究对象：主队列是 26 份含外膜的人冠脉壁（15 万细胞，4.1 万 T 细胞）。"
        "右图无下采样画了全部 T 细胞，参照罗论文定义，目标群 C2 占全 T 细胞的 5.3%（2,153 个）。")

    # Slide 3: 蛋白纯化后 15,973 纯 CD8 六态
    s3 = prs.slides.add_slide(blank)
    add_header(s3, "表面蛋白纯化后的 15,973 个冠脉 CD8 T 细胞状态", "3 / 9", tag="GSE314596")
    add_text(s3, 0.55, 0.80, 5.90, 0.30, "A. 全量 T 细胞 RNA 图中 C2 位置（40,655 个）", size=11.4, color=ACCENT, bold=True)
    add_text(s3, 6.80, 0.80, 5.98, 0.30, "B. 表面蛋白纯化后 15,973 个纯 CD8 六态", size=11.4, color=ACCENT, bold=True)
    add_picture_fit(s3, ASSETS["new02"], 0.48, 1.14, 6.02, 4.86)
    add_line(s3, 6.64, 1.02, 0.010, 4.94, RULE)
    add_picture_fit(s3, ASSETS["new03"], 6.78, 1.14, 6.06, 4.86)
    add_bullets(s3, [
        ("严格纯化（A）：", "结合 CD4/CD8 表面蛋白剔除 684 个隐匿 CD4 混杂，保留 15,973 个纯 CD8，C2 内 CD8A/B RNA 100% 阳性。"),
        ("RNA 难以单拆（B）：", "纯 CD8 分为 6 态，C2 聚于左上角，但内部蛋白亚群 C2a 与 C2b 在 RNA 坐标内高度穿插，需靠表面蛋白区分。"),
    ])
    set_notes(s3,
        "结合表面蛋白把隐匿的 CD4 剔掉后，剩下 15,973 个纯 CD8。右图可以看到 C2 聚在左上角，但里面两个蛋白亚群在纯 RNA 图上混在一起，单靠转录组不好拆。")

    # Slide 4: CD69/CD95 蛋白细分 C2b 与 CD45RO 验证
    s4 = prs.slides.add_slide(blank)
    add_header(s4, "CD69 / CD95 表面蛋白将 C2 细分为记忆样亚群 C2b", "4 / 9", tag="GSE314596 · n=26")
    add_picture_fit(s4, ASSETS["s05_v2"], 0.45, 0.80, 12.43, 5.18)
    add_bullets(s4, [
        ("新增蛋白细分：", "C2（2,153，26/26 例检出）参照罗论文定义；本项目按表面 CD69（≥2.06）与 CD95（≥1.95）GMM 阈值进一步分出 C2b（704），其余 1,449 个 C2a 含双低与单阳。"),
        ("记忆样表型支持：", "未参与分组的 CD45RO 蛋白在 20/21 例配对冠脉中 C2b 高于 C2a（q=0.002；与杀伤 CD8 比不更高，P=0.074），提示 C2b 为经历过抗原的记忆样状态。"),
    ], y=6.12, font_size=9.8)
    set_notes(s4,
        "C2 是参照罗论文定义的，里面的 C2b（704 个）是我们新增用 CD69 和 CD95 两个蛋白切出来的细分。"
        "未参与分群的记忆蛋白 CD45RO 在 20/21 例患者中都是 C2b 高于 C2a，说明它不是初始细胞，而是记忆样状态；不过它和普通杀伤 CD8 比不更高，所以定位为记忆样细分，不叫新细胞群。")

    # Slide 5: CosMx 盲法五区 — 早期样 CD8 富集于外膜 B 细胞聚集区
    s5 = prs.slides.add_slide(blank)
    add_header(s5, "重度冠脉单细胞空间切片：早期样 CD8 富集于外膜 B 细胞聚集区", "5 / 9", tag="CosMx · 单供体")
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
        ("局部富集一致：", "重度横断面 3（22,724 细胞）盲划五区后，三种口径下外膜聚集区早期样 CD8 均占 40%–49%，非聚集外膜与斑块仅 15%–23%；同切片两处聚集区各自富集（36.5%、53.8%）。"),
        ("样本量局限：", "另两例中轻度切片严格 CD8 仅 54 / 15 个无法统计，目前为 1 例重度供体的单细胞 RNA 观察，亟需多供体切片验证。"),
    ], y=6.10, font_size=9.8)
    set_notes(s5,
        "接着看它待在血管壁哪里。我们在重度冠脉单细胞空间切片里，完全不用 TCF7 或 CD8，只用平滑肌环和 B 细胞密度盲划五区。"
        "不管用哪种 CD8 筛选口径，早期样 CD8 在外膜聚集区都占 40%–49%，而在非聚集外膜和斑块里只有 15%–23%，同一张切片里的两处聚集区各自都成立。"
        "但另两例中轻度切片 CD8 太少算不了，所以现在就是 1 例供体，这也是最需要补切片验证的地方。")

    # Slide 6: 质控防串扰与周边微环境
    s6 = prs.slides.add_slide(blank)
    add_header(s6, "外膜聚集区富集通过深度与防串扰校验，且邻近 B 细胞与 IL7+ 候选细胞", "6 / 9", tag="CosMx · 单供体")
    add_picture_fit(s6, ASSETS["s15_v2"], 0.38, 0.82, 12.57, 5.14)
    add_bullets(s6, [
        ("深度与防串扰（A–B）：", "聚集区 CD8 密度约 14 倍（87.0 vs 6.0 / mm²）；匹配深度（48.1% vs 18.5%）、前置质控（47.9% vs 22.2%）、距 B/CD4 >12 µm（41.7% vs 14.4%）及仅看 TCF7|IL7R（24.7% vs 5.3%）均同向，杀伤型反向偏低（8.0% vs 20.2%）；最严小样本分支 P=0.13–0.33。"),
        ("微环境邻近（C）：", "外膜同视野置换提示早期样 CD8 更靠近 B 细胞（19.1 vs 66.0 µm）与 62 个 IL7 检出基质/内皮候选（93.1 vs 152.6 µm，其中 53 个仅 1 转录本；P=0.0005；单切片细胞级检验 P 值偏乐观）。"),
    ], y=6.08, font_size=9.5)
    set_notes(s6,
        "排除测序深度差、细胞间串扰（剔除距 B 和 CD4 12 微米内的细胞）以及只看 TCF7/IL7R 后，外膜聚集区的富集方向都一致，杀伤型反而更低。"
        "右图看周围伙伴：早期样 CD8 更靠近 B 细胞和检出 IL7 的基质/内皮候选，呼应外膜微环境可能参与细胞维持，但单切片细胞级 P 值受空间相关性影响偏乐观，还需多供体蛋白切片验证。")

    # Slide 7: 颈动脉配对 TCR — 共享克隆不稳定区 GZMK 偏低
    s7 = prs.slides.add_slide(blank)
    add_header(s7, "颈动脉斑块配对 TCR：同一克隆在不稳定区 GZMK 表达偏低", "7 / 9", tag="GSE330825 · n=5")
    add_picture_fit(s7, ASSETS["s16_v2"], 0.42, 0.84, 12.49, 5.14)
    add_bullets(s7, [
        ("共享克隆状态变化（图 B）：", "5 例患者斑块稳定 vs 不稳定区经等细胞数抽样去偏后，Kitagawa 分解见跨区共享克隆在不稳定区 GZMK 偏低：细胞加权 5/5 例下降（t P=0.0032，符号下限 P=0.0625，控深度 5/5 降 P=0.088；51 克隆 31↓/8平/12↑；等权 4/5 降）。"),
        ("解释边界：", "说明同一 TCR 克隆在不同病变区域呈现分子状态差异；但未确认等同冠脉 C2/C2b，GZMB 未一致升高，GZMK 偏低不能等同于杀伤力减弱。"),
    ], y=6.08, font_size=9.7)
    set_notes(s7,
        "再看病变区域里的变化，这一页重点看右边 B 图。在 5 位颈动脉患者中，我们比较同一病人稳定区和不稳定区里、属于同一个 TCR 克隆的 CD8。"
        "抽样纠正捕获失衡后，5/5 位患者都呈现不稳定区共享克隆 GZMK 偏低（细胞加权 t P=0.0032，符号检验下限 0.0625，控深度后仍 5/5 下降、P=0.088）。"
        "这里只说它证明了同克隆在不同病变区有状态差异，不把它等同成冠脉 C2/C2b，也不把 GZMK 下降说成杀伤力变弱。")

    # Slide 8: 心衰冠脉 C2b 表面 CD127 蛋白偏低
    s8 = prs.slides.add_slide(blank)
    add_header(s8, "心衰冠脉 C2b 表面 CD127（IL-7Rα）蛋白偏低，总占比无明显差异", "8 / 9", tag="GSE314596 · n=23")
    add_picture_fit(s8, ASSETS["s10_v3"], 0.42, 0.84, 12.49, 5.14)
    add_bullets(s8, [
        ("表面蛋白变化（图 B）：", "23 例可评冠脉中，心衰组 C2b 表面 CD127 蛋白低于供体（4 供体 vs 19 心衰，精确 P=0.00090，三组 P=0.0136；全 C2 亦偏低 P=0.042；限 C2b≥20 细胞对照 3 人 P=0.048）。"),
        ("占比与转录差异（图 A、C）：", "C2（P=0.949）与 C2b（P=0.471）占比无组间差，6 套 Bulk 评分未见关联；同期 C2 内 IL7R RNA 在心衰组反而略高（P=0.034），受体减少是否影响存活待功能实验验证。"),
    ], y=6.08, font_size=9.7)
    set_notes(s8,
        "冠脉临床层面重点看中间 B 图：CD127 是 IL-7 受体亚基，23 例可评冠脉里（4 位供体 vs 19 位心衰），心衰组 C2b 表面 CD127 蛋白明显偏低（精确 P=0.00090）。"
        "顺带说明两点：一是左图 C2 和 C2b 总占比各组间没差异；二是同期 C2 内 IL7R 的 RNA 在心衰组反而略高（P=0.034），可能涉及受体内吞或代偿，所以不能直接推存活变差，需要直接测功能。")

    # Slide 9: 总结与下一步验证计划 — clean, senior, decisive (2 side-by-side proposal cards!)
    s9 = prs.slides.add_slide(blank)
    add_header(s9, "总结与下一步验证计划", "9 / 9")

    # Top concise 3-point summary box (no 【】 or robotic hedging!)
    add_card(s9, 0.55, 0.86, 12.23, 1.48, fill_color=CARD_BG, border_color=CARD_BORDER)
    add_text(s9, 0.76, 0.96, 11.80, 0.28, "阶段小结（三条独立线索，尚未构成完整机制）", size=11.4, color=ACCENT, bold=True)
    tb_sum = s9.shapes.add_textbox(Inches(0.76), Inches(1.28), Inches(11.80), Inches(1.00))
    tf_s = tb_sum.text_frame; tf_s.word_wrap = True
    tf_s.margin_left = tf_s.margin_right = tf_s.margin_top = tf_s.margin_bottom = Inches(0.01)
    sum_items = [
        ("细胞定义：", "26 例冠脉纯 CD8 中按 CD69+ CD95+ 新增细分 C2b，独立记忆蛋白 CD45RO（20/21 例更高）支持其记忆样表型。"),
        ("空间位置：", "重度冠脉 CosMx 见早期样 CD8 富集于外膜 B 细胞聚集区（40%–49% vs 15%–23%）并邻近 B / IL7+ 候选基质（目前 1 例供体）。"),
        ("病变特征：", "5 例颈动脉配对共享克隆不稳定区 GZMK 偏低（5/5 降）；心衰冠脉 C2b 表面 CD127 蛋白偏低（4 供体 vs 19 心衰，RNA 略高）。"),
    ]
    for i, (ld, bd) in enumerate(sum_items):
        p = tf_s.paragraphs[0] if i == 0 else tf_s.add_paragraph()
        p.line_spacing = 1.24; p.space_after = Pt(3.0); enable_cjk_kinsoku(p)
        style_run(p.add_run(), f"{i+1}. {ld}", size=10.2, color=BLACK, bold=True)
        style_run(p.add_run(), bd, size=10.2, color=INK, bold=False)

    # Bottom two crisp, actionable experimental proposal cards side by side
    # Left Card: Track 1 (Primary)
    add_card(s9, 0.55, 2.56, 5.98, 4.02, fill_color=WHITE, border_color=ACCENT)
    add_line(s9, 0.55, 2.56, 5.98, 0.08, ACCENT)
    add_text(s9, 0.78, 2.78, 5.52, 0.36, "方向一（优先）：多供体含外膜血管切片空间验证", size=12.6, color=ACCENT, bold=True)
    tb_l = s9.shapes.add_textbox(Inches(0.78), Inches(3.26), Inches(5.52), Inches(3.16))
    tf_l = tb_l.text_frame; tf_l.word_wrap = True
    tf_l.margin_left = tf_l.margin_right = tf_l.margin_top = tf_l.margin_bottom = Inches(0.01)
    l_items = [
        ("样本需求：", "含外膜、中膜与斑块的冠脉/动脉切片（先做 5–8 例预实验，附病理评分）。"),
        ("染色方案：", "CD8 + TCF7 + CD20 + CD69 + CD95（CD45RO 作独立读数，视通道补 IL-7/CD127）。"),
        ("定量比较：", "同患者内配对比较聚集外膜、非聚集外膜与斑块的细胞密度及占比，关联病理特征。"),
        ("核心目标：", "把单供体空间观察落实为多供体蛋白证据，明确外膜定位与斑块病变的关联。"),
    ]
    for i, (ld, bd) in enumerate(l_items):
        p = tf_l.paragraphs[0] if i == 0 else tf_l.add_paragraph()
        p.line_spacing = 1.30; p.space_after = Pt(9.5); enable_cjk_kinsoku(p)
        style_run(p.add_run(), "• ", size=10.6, color=ACCENT, bold=True)
        style_run(p.add_run(), ld, size=10.6, color=BLACK, bold=True)
        style_run(p.add_run(), bd, size=10.6, color=INK, bold=False)

    # Right Card: Track 2 (Parallel / Alternative)
    add_card(s9, 6.80, 2.56, 5.98, 4.02, fill_color=WHITE, border_color=TEAL)
    add_line(s9, 6.80, 2.56, 5.98, 0.08, TEAL)
    add_text(s9, 7.03, 2.78, 5.52, 0.36, "方向二（并行/备选）：IL-7 维持信号功能验证", size=12.6, color=TEAL, bold=True)
    tb_r = s9.shapes.add_textbox(Inches(7.03), Inches(3.26), Inches(5.52), Inches(3.16))
    tf_r = tb_r.text_frame; tf_r.word_wrap = True
    tf_r.margin_left = tf_r.margin_right = tf_r.margin_top = tf_r.margin_bottom = Inches(0.01)
    r_items = [
        ("核心问题：", "心衰冠脉 C2b 表面 CD127 蛋白偏低而 RNA 略高，需实测细胞对 IL-7 的反应变化。"),
        ("实验设计：", "取患者与对照细胞做未刺激 vs IL-7 刺激配对，测 pSTAT5 激活与细胞存活/增殖。"),
        ("前置准备：", "用真实流式样本验证前期筛选的 6 抗候选分选组合，确认实测纯度与回收率。"),
        ("核心目标：", "把表面受体变化推进到细胞维持功能层面；若血样更易获，亦可并行 ACS 配对随访。"),
    ]
    for i, (ld, bd) in enumerate(r_items):
        p = tf_r.paragraphs[0] if i == 0 else tf_r.add_paragraph()
        p.line_spacing = 1.30; p.space_after = Pt(9.5); enable_cjk_kinsoku(p)
        style_run(p.add_run(), "• ", size=10.6, color=TEAL, bold=True)
        style_run(p.add_run(), ld, size=10.6, color=BLACK, bold=True)
        style_run(p.add_run(), bd, size=10.6, color=INK, bold=False)

    add_text(s9, 0.55, 6.72, 12.23, 0.30,
             "注：已完成的外周血 40 例 CAD 队列（GSE190570）、2 套症状队列、6 套 Bulk、GeoMx 及去混杂核查均未见稳健组间差，附于 Backup 供讨论。",
             size=9.2, color=MUTED)
    set_notes(s9,
        "总结就是三条独立线索：C2b 记忆样表型、外膜聚集区定位、以及不稳定区 GZMK 和心衰 CD127 变化，还没连成证实机制。"
        "下一步主要想请老师定资源方向：优先看能不能拿到 5–8 例保留外膜的血管切片，把空间发现从 1 例供体验证扎实；如果新鲜血或活细胞更方便，也可以先做 6 抗流式实测和 IL-7 刺激的 pSTAT5/存活实验。")

    # =========================================================================
    # DIVIDER (Slide 10): Backup Index — clean & uncluttered
    # =========================================================================
    s10 = prs.slides.add_slide(blank); set_white_bg(s10)
    add_header(s10, "Backup 目录：已完成对照、阴性队列与方法核查", "Backup 目录", is_backup=False)
    b_rows = [
        ["编号", "内容", "主要结论"],
        ["B1", "全部六类公开数据总览", "涵盖冠脉、颈动脉、空间及外周血队列与排雷清单"],
        ["B2", "纯 RNA 识别边界与 6 例颈动脉蛋白", "纯 RNA 认 C2 82.1%、认 C2b 仅 24.1%；颈动脉部分呼应 CD127/CD26/CCR5"],
        ["B3", "另 4 套外部冠脉 RNA 整合（3,029 CD8）", "共同聚出低杀伤早期簇 RPCA_C6（197 细胞），作为外部存在性辅证"],
        ["B4", "6 抗候选活细胞分选组合", "CITE-seq 数据内预测 AUC=0.938，待真实流式验证纯度与回收率"],
        ["B5", "冠脉 15 万细胞配受体线索", "淋巴管内皮与成纤维高表达 IL7 / CCL21，引出外膜微环境假说"],
        ["B6", "同患者斑块 vs 外周血配对", "8/8 例斑块侧早期 CD8 的 SELL 较低（q=0.022），属组织常见变化"],
        ["B7", "同人配对去混杂核查", "控深度与状态后纯 RNA 悬液降至 4 升 4 降（P=0.61），由此转向空间"],
        ["B8", "2 例冠脉 GeoMx 空间铺垫", "外膜早期评分（+0.397）与 CCL21（FDR=0.035）偏高，但无法归因 CD8"],
        ["B9", "2 套症状队列、STAT5 与 40 例 CAD 外周血", "修复门控与 12,544 置换后均未检出稳健关联；血液三蛋白门不等同 C2b"],
        ["B10", "全课题四维证据汇总表", "主要数字、统计区间与方法边界一览"],
    ]
    tbl_b = s10.shapes.add_table(11, 3, Inches(0.55), Inches(0.96), Inches(12.23), Inches(5.92)).table
    style_table(tbl_b, b_rows, [0.95, 4.35, 6.93], font_size=9.3, header_size=9.8, pad_v=0.028)
    set_notes(s10, "Backup 目录：老师追问具体对照、外周血、症状队列或流式方案时直接跳对应页。")

    # =========================================================================
    # BACKUP SLIDES B1–B10 (clean, concise, consistent)
    # =========================================================================

    # B1
    b1 = prs.slides.add_slide(blank)
    add_header(b1, "全部六类公开数据总览", "Backup 1 / 10", tag="数据清单", is_backup=True)
    rows_b1 = [
        ["数据模块", "样本与规模", "模态", "主要结果与边界"],
        ["冠脉主队列\nGSE314596（含外膜）", "26 份（5 供体 / 9 NICM / 12 ICM）\n全组织 150,339；纯 CD8 15,973",
         "scRNA +\n200+ 蛋白", "C2 与新增 C2b（704），CD45RO 20/21 更高；心衰 C2b CD127 蛋白偏低（n=23，4 供体；RNA 略高）"],
        ["外部单细胞对照\n4 冠脉 + 2 颈动脉", "4 冠脉 3,029 纯 CD8；\n颈动脉 GSE253902（6 例蛋白）+ GSE159677",
         "scRNA /\n表面蛋白", "4 套冠脉复现低杀伤早期簇；6 例颈动脉部分呼应 CD127↑/CD26↑/CCR5↓（6/6），不等同冠脉 C2b"],
        ["配对血/斑块与 TCR\nGSE196943 & GSE330825", "冠脉 3 对；颈动脉 6 对\n（含 5 对稳/不稳区 + 2,337 严格 TCR）",
         "配对 scRNA\n+ scTCR", "斑块侧 SELL 8/8 偏低；等细胞数抽样见共享克隆不稳定区 GZMK 偏低（加权 5/5 降，控深度 P=0.088）"],
        ["冠脉空间数据\nGeoMx → CosMx", "GeoMx GSE277170（2 例，20 vs 13 区）\nCosMx GSE277441（重度横断面 3：22,724）",
         "GeoMx +\nCosMx", "单供体盲法五区见外膜 B 细胞聚集区早期样 CD8 富集并邻近 B 与 IL7+ 候选（待多供体切片验证）"],
        ["临床队列核查\nBulk + 症状 + CAD 外周血", "6 Bulk + 2 颈动脉症状（12+7 人）+\nGSE190570（40 男性 CAD，13,271 CD8）",
         "Bulk / scRNA\n+ 49 蛋白", "Seurat 默认 margin=1 CLR + 2-GMM/阴性对照 + 12,544 置换，各队列均未检出稳健关联"],
        ["预查排除项\nVisium & Xenium", "Visium 4 切片（冠脉仅 7–9 个 CD8 点）；\nXenium GSE294466（缺 TCF7/CD69/CCR7）",
         "空间预查", "排除低密度及缺关键探针数据；Lai 2025 TLS 数据存于 CNGBdb 需申请"],
    ]
    tbl_b1 = b1.shapes.add_table(7, 4, Inches(0.55), Inches(0.96), Inches(12.23), Inches(5.96)).table
    style_table(tbl_b1, rows_b1, [2.25, 3.65, 1.25, 5.08], font_size=9.0, header_size=9.8, pad_v=0.032)
    set_notes(b1, "Backup 1：全部公开数据来源与规模汇总。")

    # B2
    b2 = prs.slides.add_slide(blank)
    add_header(b2, "纯 RNA 识别边界与 6 例颈动脉独立蛋白呼应", "Backup 2 / 10", tag="冠脉 + 颈动脉", is_backup=True)
    add_picture_fit(b2, ASSETS["fig10"], 0.45, 0.82, 12.43, 5.18)
    add_bullets(b2, [
        ("纯 RNA 边界（A–B）：", "冠脉留一供者实测 41 基因认 C2 命中 82.1%，但认 C2b 仅 24.1%，单靠转录组难以替代蛋白分型。"),
        ("颈动脉独立蛋白（C–D）：", "6/6 例复现 CD127↑（P=2.2e-4）、CD26↑（P=0.0027）、CCR5↓（P=0.0051）；CD69 非零仅 23.3%，属部分呼应。"),
    ], y=6.12, font_size=9.8)
    set_notes(b2, "Backup 2：纯 RNA 认 C2b 命中率低（24.1%），且 6 例颈动脉蛋白仅部分呼应。")

    # B3
    b3 = prs.slides.add_slide(blank)
    add_header(b3, "另 4 套外部冠脉壁 / 斑块 RNA 整合验证（3,029 纯 CD8）", "Backup 3 / 10", tag="4 套外部冠脉", is_backup=True)
    add_picture_fit(b3, ASSETS["fig03"], 0.45, 0.82, 12.43, 5.18)
    add_bullets(b3, [
        ("跨队列存在性：", "4 套外部冠脉 RPCA 整合后均贡献至低杀伤早期簇 RPCA_C6（197 细胞：76/51/45/25，GZMB 仅 5%）。"),
        ("方法边界：", "按罗论文迁移回查时 197 细胞中 76 归早期记忆样、89 归 GZMK+、32 归杀伤态，比例受取材与算法影响。"),
    ], y=6.12, font_size=9.8)
    set_notes(b3, "Backup 3：4 套外部冠脉整合作为低杀伤早期 CD8 的外部存在性辅证。")

    # B4
    b4 = prs.slides.add_slide(blank)
    add_header(b4, "待流式实测验证的 6 抗候选分选组合", "Backup 4 / 10", tag="数据内模拟", is_backup=True)
    add_picture_fit(b4, ASSETS["s08_v2"], 0.45, 0.80, 12.43, 5.18)
    add_bullets(b4, [
        ("数据内预测：", "不含 CD69/CD95 的 6 抗组合（CD127+ CD26+ CD49f+ CD62L+ CCR5- PD-1-）留供者识别 C2 的 AUC=0.938；加回 CD69/CD95 后的 0.970 及图 C 属数据内模拟。"),
        ("实验前置：", "尚未在真实流式上机验证，分选前需配合基础谱系（CD3/CD8/CD4-）与活细胞门控实测纯度和回收率。"),
    ], y=6.12, font_size=9.8)
    set_notes(b4, "Backup 4：候选 6 抗面板来自 CITE-seq 模型模拟，做功能实验前需先上机实测。")

    # B5
    b5 = prs.slides.add_slide(blank)
    add_header(b5, "全冠脉 15 万细胞配受体分析：IL7 / CCL21 与 cDC1 线索", "Backup 5 / 10", tag="GSE314596", is_backup=True)
    add_picture_fit(b5, ASSETS["fig07"], 0.45, 0.82, 12.43, 5.18)
    add_bullets(b5, [
        ("输入信号（C）：", "淋巴管内皮与成纤维高表达 IL7、CCL21、CXCL12 并与 C2b 受体配对（20–26/26 例检出），提示外膜基质微环境。"),
        ("输出分化（D、F）：", "C2b 偏好 XCL1 / FLT3L / CD40LG 指向 cDC1，杀伤态转向 IFNG / CCL5 指向巨噬细胞（纯转录推断，待空间核验）。"),
    ], y=6.12, font_size=9.8)
    set_notes(b5, "Backup 5：配受体分析提示外膜淋巴管内皮和成纤维提供 IL7 / CCL21 信号。")

    # B6
    b6 = prs.slides.add_slide(blank)
    add_header(b6, "同患者斑块 vs 外周血配对对比", "Backup 6 / 10", tag="冠脉 3 + 颈动脉 6 对", is_backup=True)
    add_picture_fit(b6, ASSETS["s11_paired"], 0.42, 0.80, 12.49, 5.18)
    add_bullets(b6, [
        ("部位差异（A、C）：", "8 位可评患者均为斑块侧早期 CD8 的循环归巢基因 SELL 较低（q=0.022；去混杂表 q=0.014），属组织浸润常见表型。"),
        ("抽样校正（B、D）：", "冠脉 3/3 例 C2 内 CD69 RNA 经 1,500 UMI 均等抽样仍升高（9.3%→70.1%，P=0.014）；颈动脉未见同趋势。"),
    ], y=6.12, font_size=9.8)
    set_notes(b6, "Backup 6：同人配对血与斑块对照，SELL 下降方向稳定但属组织常见表型，作辅助证据。")

    # B7
    b7 = prs.slides.add_slide(blank)
    add_header(b7, "同人配对去混杂核查：纯 RNA 悬液模型的识别局限", "Backup 7 / 10", tag="去混杂复核", is_backup=True)
    add_picture_fit(b7, ASSETS["s12_deconf"], 0.42, 0.84, 12.49, 5.14)
    add_bullets(b7, [
        ("混杂拆解（A–B）：", "9/9 例外周血测序深度高于斑块；仅控深度时 C2b_30 评分 7/8 升（P=0.012）。"),
        ("拉平状态与深度后（B–C）：", "合并降至 4 升 4 降（P=0.61），说明纯 RNA 悬液难以独立证明局部诱导 C2b，由此转向空间切片。"),
    ], y=6.12, font_size=9.8)
    set_notes(b7, "Backup 7：拉平测序深度和细胞状态后纯 RNA 悬液差异消失，促使我们转向空间数据。")

    # B8
    b8 = prs.slides.add_slide(blank)
    add_header(b8, "空间铺垫：2 例冠脉 GeoMx 提示外膜早期信号与 CCL21 偏高", "Backup 8 / 10", tag="GSE277170 · n=2", is_backup=True)
    add_picture_fit(b8, ASSETS["v3_geomx"], 0.45, 0.82, 12.43, 5.18)
    add_bullets(b8, [
        ("层间差异：", "2 例双层冠脉（外膜 20 vs 斑块 13 区）中外膜早期相对评分（+0.397，P=0.0179）与 CCL21（FDR=0.035）均偏高。"),
        ("升级动因：", "外膜 17/20 区属 CD4 富集分段且按基因分排第 9 区评分最高（1.315），无法归因给具体 CD8，由此升级至单细胞 CosMx。"),
    ], y=6.12, font_size=9.8)
    set_notes(b8, "Backup 8：GeoMx 给出了外膜线索，但微区混合了 CD4，因此转向单细胞 CosMx。")

    # B9
    b9 = prs.slides.add_slide(blank)
    add_header(b9, "临床阴性队列核查：2 套症状队列、STAT5 基因集与 40 例 CAD 外周血", "Backup 9 / 10", tag="已完成 · 无稳健关联", is_backup=True)
    add_picture_fit(b9, ASSETS["s17_v3"], 0.38, 0.84, 12.57, 5.10)
    add_bullets(b9, [
        ("颈动脉症状与冠脉转录（A–B）：", "2 套症状队列（12+7 人）均未见稳健差异；冠脉 C2 内心衰组 HALLMARK_IL2_STAT5 通用基因集偏低（-0.083，P=0.0046，非 IL-7 特异；同期 IL7R RNA 略高 P=0.034）。"),
        ("40 例 CAD 外周血（C，GSE190570）：", "Seurat 默认 margin=1 逐蛋白自然对数 CLR + 2-GMM/阴性对照门控；可比混合板 24 例（含 1 例 DM）在全嵌套模型与 12,544 精确置换下，早期 CD127（置换 P=0.630）与 TSCM 样表型（220 细胞，置换 P=0.108，M4 P=0.080）均未见稳健关联；血液三蛋白门（52 例，59.6% 含杀伤）不等同冠脉 C2b。"),
    ], y=6.04, font_size=8.9)
    set_notes(b9, "Backup 9：40 例 CAD 外周血与两套症状队列均已完成严格门控与全模型核查，未见稳健关联。")

    # B10
    b10 = prs.slides.add_slide(blank)
    add_header(b10, "全课题四维证据汇总表", "Backup 10 / 10", tag="核查总账", is_backup=True)
    rows_b10 = [
        ["维度", "核心量化结果", "边界与待补验证"],
        ["1. 冠脉多模态表型\n（C2 / C2b）",
         "26 例纯 CD8（15,973）参照罗论文定 C2（2,153），新增蛋白细分 C2b（704）；未参与分组蛋白 CD45RO 20/21 例高于 C2a（q=0.002，与杀伤 CD8 比 P=0.074）",
         "支持 C2b 为记忆样细分而非初始态，不单独称新细胞群；6 抗组合（AUC 0.938）待实测流式"],
        ["2. 冠脉单细胞空间\n（CosMx）",
         "重度横断面 3 盲法五区：外膜 ELS 早期样 CD8 占 40%–49% vs 非聚集外膜/斑块 15%–23%；两处聚集区各自富集（36.5% / 53.8%）；邻近 B 与 62 个 IL7+ 候选（53 个仅 1 转录本）",
         "另两例 CD8 过少，目前仅 1 位供体；最严分支 P=0.13–0.33；细胞级 P 值偏乐观；首要补多供体切片"],
        ["3. 颈动脉配对克隆\n（TCR 分解）",
         "5 例配对斑块跨区共享克隆在不稳定区 GZMK 偏低：细胞加权 5/5 降（t P=0.0032，符号下限 P=0.0625，控深度 5/5 降 P=0.088；51 克隆 31↓/8平/12↑；等权 4/5 降）",
         "未确认等同冠脉 C2/C2b；GZMB 未一致上升；GZMK 为状态标志而非杀伤力刻度"],
        ["4. 冠脉 CD127 与\n临床阴性队列",
         "心衰冠脉 C2b CD127 蛋白偏低（4 供体 vs 19 心衰，精确 P=0.00090；全 C2 P=0.042；但 IL7R RNA 略高 P=0.034）；比例、6 Bulk、2 症状及 GSE190570（margin=1）均无稳健关联",
         "对照仅 4 位供体且蛋白/RNA 不同步，尚未实测存活变化，需 IL-7 刺激 pSTAT5 功能验证"],
    ]
    tbl_b10 = b10.shapes.add_table(5, 3, Inches(0.55), Inches(0.96), Inches(12.23), Inches(5.96)).table
    style_table(tbl_b10, rows_b10, [2.15, 5.45, 4.63], font_size=9.1, header_size=9.8, pad_v=0.034)
    set_notes(b10, "Backup 10：全课题四维证据与边界一览。")

    prs.save(str(OUT_PPTX))
    print(f"[PPTX CLEAN FINAL] SAVED: {OUT_PPTX} ({OUT_PPTX.stat().st_size:,} bytes, {len(prs.slides)} slides)")


if __name__ == "__main__":
    build_ppt()
