# -*- coding: utf-8 -*-
"""生成面向江老师的【9 页精简主讲版 + 10 页备用核查附录】16:9 汇报 PPT、PDF 预览与 8 分钟口播讲稿（2026-12-05）。

主讲结构严格按“找到什么细胞 → 它待在哪里 → 病变/心衰时有什么变化 → 请老师拍板下一步”展开：
  主讲 1/9: 封面与 3 步汇报主线（原第 1 页）
  主讲 2/9: 找到什么细胞（一）— 26 例冠脉全组织与全 T 中 C2 定位（原第 3 页）
  主讲 3/9: 找到什么细胞（二）— 全 T 中 C2 与蛋白纯化 15,973 纯 CD8 六态（原第 4 页）
  主讲 4/9: 找到什么细胞（三）— C2 内新增 CD69+CD95+ 蛋白细分（C2b）与 CD45RO 记忆样表型（原第 5 页）
  主讲 5/9: 它待在哪里（一）— 单供体重度冠脉 CosMx 盲法五区锁定外膜聚集区富集（原第 14 页）
  主讲 6/9: 它待在哪里（二）— 防串扰核查与 B / IL7 候选微环境（原第 15 页）
  主讲 7/9: 病变时有什么变化（一）— 5 例配对颈动脉共享克隆在不稳定区 GZMK 偏低（原第 16 页，重点图 B）
  主讲 8/9: 病变时有什么变化（二）— 心衰冠脉 C2b 表面 CD127(IL-7Rα) 蛋白偏低与 RNA 不同步提示（原第 10 页，重点图 B）
  主讲 9/9: 总结与下一步请示 — 优先补多供体含外膜切片，再验维持信号与功能（原第 19 页）
  第 10 页: 备用附录分隔与索引目录（已完成但未见明确组间差、方法过渡与全量核查）
  备用 B1–B10: 原第 2, 6, 7, 8, 9, 11, 12, 13, 17, 18 页（同步更新 margin=1、IL7R RNA 反向、GZMK 控深度 P=0.088 等全部核查细节）

严格写入全新独立目录：
  C:\\Users\\CYZ20\\Documents\\单细胞测序\\reports\\江老师汇报_20261205_9页精简主讲版_含备用页\\
不改动任何既有目录。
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
import docx
from docx.shared import Pt as DocxPt, RGBColor as DocxRGB, Inches as DocxInches

ROOT = Path(r"C:\Users\CYZ20\Documents\单细胞测序")
PREV_ASSETS = ROOT / "reports" / "江老师汇报_20261205_门控模型修复与全同步版" / "slides_assets"
OUT_DIR = ROOT / "reports" / "江老师汇报_20261205_9页精简主讲版_含备用页"
OUT_PPTX = OUT_DIR / "冠脉早期记忆样CD8_9页精简主讲版_含备用页_20261205.pptx"
OUT_MD = OUT_DIR / "01_9页主讲版_8分钟大白话口播稿与问答速查_20261205.md"
OUT_DOCX = OUT_DIR / "01_9页主讲版_8分钟大白话口播稿与问答速查_20261205.docx"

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
    assert p.exists(), f"Missing prepared asset {k}: {p}"

FONT = "Microsoft YaHei"
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
BLACK = RGBColor(0x11, 0x18, 0x27)
INK = RGBColor(0x2D, 0x37, 0x48)
MUTED = RGBColor(0x64, 0x74, 0x8B)
ACCENT = RGBColor(0x1E, 0x40, 0x6B)
TEAL = RGBColor(0x0F, 0x76, 0x6E)
AMBER = RGBColor(0xB4, 0x53, 0x09)
RULE = RGBColor(0xE2, 0xE8, 0xF0)
ROW_ALT = RGBColor(0xF8, 0xFA, 0xFC)
TBL_HDR = RGBColor(0x1E, 0x3A, 0x5F)
SOFT_BG = RGBColor(0xF1, 0xF5, 0xF9)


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


def add_rect(slide, x, y, w, h, fill_color=SOFT_BG, border_color=None):
    shp = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(x), Inches(y), Inches(w), Inches(h))
    shp.adjustments[0] = 0.04
    shp.fill.solid(); shp.fill.fore_color.rgb = fill_color
    if border_color:
        shp.line.color.rgb = border_color; shp.line.width = Pt(0.8)
    else:
        shp.line.fill.background()
    disable_shadow(shp)
    return shp


def add_text(slide, x, y, w, h, text, size=13, color=INK, bold=False, align=PP_ALIGN.LEFT, valign=MSO_ANCHOR.TOP, line_spacing=1.24):
    tb = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = tb.text_frame; tf.word_wrap = True; tf.vertical_anchor = valign
    tf.margin_left = tf.margin_right = Inches(0.02); tf.margin_top = tf.margin_bottom = Inches(0.01)
    lines = text.split("\n")
    for i, line in enumerate(lines):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.alignment = align; p.line_spacing = line_spacing
        if i < len(lines) - 1:
            p.space_after = Pt(3)
        enable_cjk_kinsoku(p); style_run(p.add_run(), line, size=size, color=color, bold=bold)
    return tb


def add_header(slide, title, footer_label, subtitle=None, is_backup=False):
    set_white_bg(slide)
    title_color = MUTED if is_backup else BLACK
    add_text(slide, 0.55, 0.22, 9.65 if subtitle else 12.15, 0.46, title, size=17.8, color=title_color, bold=True, valign=MSO_ANCHOR.MIDDLE)
    if subtitle:
        sub_col = AMBER if ("重点看" in subtitle) else (MUTED if is_backup else TEAL)
        add_text(slide, 10.22, 0.26, 2.56, 0.36, subtitle, size=9.6, color=sub_col, bold=("重点看" in subtitle), align=PP_ALIGN.RIGHT, valign=MSO_ANCHOR.MIDDLE)
    add_line(slide, 0.55, 0.72, 12.23, 0.014, RULE)
    add_text(slide, 10.65, 7.12, 2.13, 0.24, footer_label, size=9.4, color=MUTED, align=PP_ALIGN.RIGHT)


def add_bottom_facts(slide, lines, y=6.12, font_size=9.5, bullet_color=ACCENT):
    add_line(slide, 0.55, y - 0.07, 12.23, 0.010, RULE)
    tb = slide.shapes.add_textbox(Inches(0.55), Inches(y), Inches(12.23), Inches(0.98))
    tf = tb.text_frame; tf.word_wrap = True
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = Inches(0.01)
    for i, line in enumerate(lines):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.line_spacing = 1.18; p.space_after = Pt(2.0)
        enable_cjk_kinsoku(p)
        style_run(p.add_run(), "• ", size=font_size, color=bullet_color, bold=True)
        style_run(p.add_run(), line, size=font_size, color=INK, bold=False)


def add_picture_fit(slide, img_path: Path, x, y, w, h):
    with Image.open(img_path) as im:
        iw, ih = im.size
    scale = min(w / iw, h / ih)
    pw, ph = iw * scale, ih * scale
    slide.shapes.add_picture(str(img_path), Inches(x + (w - pw) / 2), Inches(y + (h - ph) / 2), width=Inches(pw), height=Inches(ph))


def set_notes(slide, text):
    slide.notes_slide.notes_text_frame.text = text


def style_table(tbl, rows, col_widths, font_size=9.0, header_size=9.8, pad_v=0.032):
    for ci, cw in enumerate(col_widths):
        tbl.columns[ci].width = Inches(cw)
    for ri, row in enumerate(rows):
        for ci, val in enumerate(row):
            cell = tbl.cell(ri, ci); cell.vertical_anchor = MSO_ANCHOR.MIDDLE
            cell.margin_left = cell.margin_right = Inches(0.07)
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
    # PART 1: CORE 9 SLIDES (主讲 1/9 .. 9/9) — 8–10 分钟讲透核心发现与下一步请示
    # =========================================================================

    # Core 1 / 9: Cover + 3-step storyline
    s1 = prs.slides.add_slide(blank); set_white_bg(s1)
    add_line(s1, 0.72, 1.02, 0.07, 2.25, ACCENT)
    add_text(s1, 1.02, 0.96, 11.4, 1.48,
             "人冠状动脉早期记忆样 CD8 T 细胞：\n表型定位、病变变化与下一步验证请示",
             size=29, color=BLACK, bold=True, line_spacing=1.20)
    add_text(s1, 1.02, 2.58, 11.4, 0.56,
             "精简主讲版（共 9 页主汇报，约 8 分钟；已完成对照、阴性检验与方法核查置备用页 B1–B10）",
             size=13.5, color=TEAL, bold=True)

    # 3 clean storyline cards
    cards = [
        ("① 找到什么细胞（第 2–4 页）",
         "26 例人冠脉壁（15 万细胞）定位 C2（stem-like 候选群）；按 CD69+ CD95+ 蛋白新增细分 C2b（704 细胞），记忆蛋白 CD45RO（20/21 人高于 C2a）支持其记忆样状态。"),
        ("② 它待在哪里（第 5–6 页）",
         "1 例重度冠脉单细胞空间切片（CosMx）盲法五区：外膜 B 细胞聚集区早期样 CD8 占比 40%–49%（非聚集外膜/斑块 15%–23%），显著邻近 B 细胞与 IL7 检出候选。"),
        ("③ 病变 / 心衰有何变化（第 7–8 页）",
         "5 例颈动脉配对斑块：同克隆 CD8 在不稳定区 GZMK 偏低（5/5 降）；23 例可评冠脉：心衰组 C2b 表面 CD127（IL-7Rα）蛋白偏低（4 供体 vs 19 心衰，P=0.00090）。"),
    ]
    for ci, (ctitle, cbody) in enumerate(cards):
        cx = 0.72 + ci * 4.02
        add_rect(s1, cx, 3.55, 3.84, 2.22, fill_color=SOFT_BG, border_color=RULE)
        add_text(s1, cx + 0.16, 3.70, 3.52, 0.40, ctitle, size=12.0, color=ACCENT, bold=True)
        add_text(s1, cx + 0.16, 4.14, 3.52, 1.50, cbody, size=10.2, color=INK, line_spacing=1.26)

    add_line(s1, 0.72, 6.08, 11.88, 0.012, RULE)
    add_text(s1, 0.72, 6.22, 11.88, 0.85,
             "核心定位：以上是三个值得继续追的独立线索（尚未连成已证实的作用机制），借鉴综述“找到细胞 → 找到微环境 → 验证维持信号与功能”逻辑。\n"
             "本次请示重点（第 9 页）：请老师决定能否优先补 5–8 例【保留外膜】的多供体冠脉切片，把空间发现先验证扎实。  |  汇报日期：2026-12-05",
             size=10.2, color=MUTED, line_spacing=1.34)
    set_notes(s1,
        "江老师您好，这次我把全部工作浓缩成了 9 页主讲内容，大约 8 分钟，只讲最关键的三块发现和下一步请示；"
        "所有已经完成的阴性队列检验、外周血 40 例队列和去混杂核查都放在第 10 页之后的备用附录里，您随时追问我随时翻。"
        "今天按‘找到什么细胞 → 它待在哪里 → 病变和心衰时有什么变化 → 请老师拍板下一步’四步汇报。"
        "先说明边界：这三块是目前值得继续追的观察，还没有连成一条已经证实的作用机制，最需要您拍板的是能不能补多位供体的含外膜血管切片。")

    # Core 2 / 9 (Orig 3): 全冠脉组织与全量 T 细胞中 C2 定位
    s2 = prs.slides.add_slide(blank)
    add_header(s2, "找到什么细胞（一）：26 例人冠脉全组织与全 T 细胞中 C2 定位", "主讲 2 / 9（原第 3 页）", subtitle="GSE314596")
    add_picture_fit(s2, ASSETS["new01"], 0.45, 0.82, 12.43, 5.20)
    add_bottom_facts(s2, [
        "研究对象与取材（图 A）：主队列 GSE314596 共 26 份含外膜的人冠状动脉壁（150,339 个细胞，归并 8 大谱系），其中 T 细胞 41,110 个，谱系边界清晰。",
        "锁定目标大群 C2（图 B）：40,655 / 41,110（98.9%）个 T 细胞无下采样绘入独立 RNA 坐标，参照罗论文相关定义定位的 stem-like 候选群 C2 占全 T 细胞的 5.3%（2,153 个）。",
    ])
    set_notes(s2,
        "第一步先交代研究对象：这是 26 份含外膜的人冠脉壁单细胞+蛋白数据（15 万细胞）。"
        "右图把 4 万多个 T 细胞全部画出来，参照罗论文的定义，我们锁定了这群 stem-like 表型候选群 C2，占全部 T 细胞的 5.3%，共 2,153 个细胞。")

    # Core 3 / 9 (Orig 4): 全 T 图中 C2 与蛋白纯化 15,973 纯 CD8 六态
    s3 = prs.slides.add_slide(blank)
    add_header(s3, "找到什么细胞（二）：全 T 图中 C2 位置与蛋白纯化后 15,973 纯 CD8 六态", "主讲 3 / 9（原第 4 页）", subtitle="GSE314596")
    add_text(s3, 0.55, 0.80, 5.90, 0.30, "A. 全量 T 细胞 RNA 图中 C2 的位置（40,655 点）", size=11.6, color=ACCENT, bold=True)
    add_text(s3, 6.80, 0.80, 5.98, 0.30, "B. 表面蛋白纯化后 15,973 个纯 CD8 的六种状态", size=11.6, color=ACCENT, bold=True)
    add_picture_fit(s3, ASSETS["new02"], 0.48, 1.14, 6.02, 4.88)
    add_line(s3, 6.64, 1.02, 0.010, 4.96, RULE)
    add_picture_fit(s3, ASSETS["new03"], 6.78, 1.14, 6.06, 4.88)
    add_bottom_facts(s3, [
        "排除 CD4 混杂（图 A）：C2（2,153 个）逐细胞核验 CD8A/B RNA 100% 阳性、CD4 为 0%；再结合 CD4/CD8 表面蛋白剔除 684 个隐匿 CD4，得到 15,973 个纯 CD8。",
        "为什么需要蛋白细分（图 B）：纯 CD8 分为六种状态，C2 独立聚于左上角；但在纯 RNA 坐标内，后续蛋白分出的 C2b 与其余 C2a 相互穿插，说明单靠转录组难以稳定拆开。",
    ])
    set_notes(s3,
        "我们用表面蛋白把隐匿的 CD4 剔干净后，得到 15,973 个纯 CD8 T 细胞。"
        "在右图六种状态里，C2 聚在左上角，但内部两个蛋白亚群在纯 RNA 图上混在一起，所以必须靠表面蛋白来细分。")

    # Core 4 / 9 (Orig 5): C2 内新增 CD69+CD95+ 蛋白细分（C2b）与独立 CD45RO 支持
    s4 = prs.slides.add_slide(blank)
    add_header(s4, "找到什么细胞（三）：C2 内新增 CD69+CD95+ 蛋白细分（C2b）与记忆样表型", "主讲 4 / 9（原第 5 页）", subtitle="本项目新增细分")
    add_picture_fit(s4, ASSETS["s05_v2"], 0.45, 0.80, 12.43, 5.20)
    add_bottom_facts(s4, [
        "定义归属清晰：C2（2,153，26/26 例均有）参照罗论文定义；C2b（704）是本项目按 CD69（≥2.06）与 CD95（FAS ≥1.95）蛋白 GMM 阈值新增的细分（其余 1,449 个 C2a 含 750 双低与 699 单阳，非全为初始态）。",
        "其他蛋白独立支持记忆样状态：未参与分组的记忆蛋白 CD45RO 在 20 / 21 例可配对冠脉中均为 C2b 高于 C2a（q = 0.002；与普通杀伤 CD8 相比不更高，8/22 人，P = 0.074），提示 C2b 属经历过抗原的记忆样表型（拟时序 C2a < C2b < GZMK+ < PRF1+）。",
    ], y=6.10, font_size=9.3)
    set_notes(s4,
        "这一页交代核心细胞定义：C2 是参照罗论文定义的 stem-like 候选群；而里面的 C2b（704 个细胞）是我们自己用 CD69 和 CD95 两个表面蛋白进一步切出来的细分。"
        "完全没参与分组的记忆蛋白 CD45RO 在 20/21 例患者里都是 C2b 高于 C2a，说明 C2b 不是初始细胞，而是经历过抗原的记忆样状态；"
        "严谨地说，CD95 本身也带记忆属性，且 C2b 的 CD45RO 并不高于普通杀伤 CD8，所以我们把它定位为‘记忆样细分状态’，不夸大成已经证明的新细胞群。")

    # Core 5 / 9 (Orig 14): 它待在哪里（一）— 单供体 CosMx 盲法五区
    s5 = prs.slides.add_slide(blank)
    add_header(s5, "它待在哪里（一）：重度冠脉单细胞 CosMx 盲法五区锁定外膜聚集区富集", "主讲 5 / 9（原第 14 页）", subtitle="单供体空间主线")
    add_picture_fit(s5, ASSETS["cosmx_5zone"], 0.45, 0.80, 12.43, 3.78)
    rows_s5 = [
        ["CD8 筛选口径（重度横断面 3 盲法五区：平滑肌环 + 100 µm B 细胞邻域，零用 TCF7/CD8）",
         "外膜 B 细胞聚集区\n(ELS，0.46 mm²)", "外膜过渡区\n(1.23 mm²)", "同层非聚集外膜\n(2.83 mm²)", "中膜平滑肌环\n(3.49 mm²)", "内膜/斑块内部\n(4.82 mm²)"],
        ["Strict CD8（检出 CD3+CD8 且 CD4=0）", "35 / 72（48.6%）", "8 / 23（34.8%）", "6 / 29（20.7%）", "3 / 20（15.0%）", "18 / 79（22.8%）"],
        ["UltraClean CD8（再排除疑似 B/髓系混入）", "16 / 40（40.0%）", "6 / 19（31.6%）", "3 / 17（17.6%）", "2 / 14（14.3%）", "7 / 32（21.9%）"],
        ["Broad Clean CD8（允许 CD3 漏检宽入口）", "66 / 150（44.0%）", "13 / 67（19.4%）", "14 / 94（14.9%）", "19 / 130（14.6%）", "25 / 151（16.6%）"],
    ]
    tbl_s5 = s5.shapes.add_table(4, 6, Inches(0.55), Inches(4.64), Inches(12.23), Inches(1.36)).table
    style_table(tbl_s5, rows_s5, [4.32, 1.63, 1.50, 1.60, 1.53, 1.65], font_size=8.6, header_size=8.5, pad_v=0.025)
    add_bottom_facts(s5, [
        "盲法分区发现局部富集：在重度冠脉单细胞 CosMx（22,724 细胞，Campos 2025 已报道类 ATLO 结构）仅用平滑肌与 B 细胞盲划五区，早期样 CD8（TCF7/CCR7/SELL/IL7R 任一阳性且无杀伤基因）在外膜聚集区三种口径均占 40%–49%，显著高于非聚集外膜与斑块内部（15%–23%），且同切片两处聚集区各自独立富集（36.5% 与 53.8%）。",
        "坦诚当前边界：另两例中/轻度标本严格 CD8 仅 54 / 15 个无法统计，因此目前是【1 位重度供体的单细胞 RNA 观察】，最急需补多供体切片验证。",
    ], y=6.10, font_size=9.2)
    set_notes(s5,
        "第二步回答‘这群细胞待在血管壁什么地方’。在重度冠脉单细胞空间切片里，我们完全不用 TCF7 或 CD8，只靠平滑肌环和 B 细胞密度盲划五区。"
        "结果不管用严、中、宽哪种 CD8 口径，早期样 CD8 在外膜 B 细胞聚集区都占 40%–49%，而在同层非聚集外膜和斑块内部只有 15%–23%，而且同一切片里的两处聚集区（ELS-1 和 ELS-2）各自都富集。"
        "但必须说明白：另两例中轻度切片 CD8 太少算不了，所以现在只有这 1 位重度供体，这是我们今天最想请老师支持补多供体切片的原因。")

    # Core 6 / 9 (Orig 15): 它待在哪里（二）— 防串扰与周边微环境
    s6 = prs.slides.add_slide(blank)
    add_header(s6, "它待在哪里（二）：外膜聚集区防串扰核查与周边 B / IL7 候选微环境", "主讲 6 / 9（原第 15 页）", subtitle="单供体 · 微环境线索")
    add_picture_fit(s6, ASSETS["s15_v2"], 0.38, 0.82, 12.57, 5.18)
    add_bottom_facts(s6, [
        "多项质控与防串扰同向（图 A–B）：外膜聚集区全部 UltraClean CD8 网格面积密度约 14 倍（87.0 vs 6.0 / mm²）；匹配测序深度（48.1% vs 18.5%）、前置质控（47.9% vs 22.2%）、距 B/CD4 中心均 >12 µm 防串扰（41.7% vs 14.4%）、仅看 TCF7|IL7R（24.7% vs 5.3%）及杀伤型反向下降（8.0% vs 20.2%）均同向（注：最严小样本分支 P=0.13–0.33，且单切片细胞级检验 P 值易受空间相关性影响偏小）。",
        "微环境邻近线索（图 C，外膜同视野 2,000 次条件置换）：早期样 CD8 显著邻近 B 细胞（19.1 vs 66.0 µm）及 62 个 IL7 检出基质/内皮候选（93.1 vs 152.6 µm，其中 53 个仅 1 条转录本；P=0.0005）——呼应综述“微环境如何维持这群细胞”的核心逻辑，但真实蛋白与维持功能待实验核验。",
    ], y=6.08, font_size=9.0)
    set_notes(s6,
        "为了确认这不是信号串扰或深度差带来的假象，我们做了深度匹配、前置质控、排除距 B 和 CD4 中心 12 微米内的细胞，以及只看 TCF7 或 IL7R，全部同向成立，而且杀伤型 CD8 在聚集区反而更少。"
        "右图看它周围有什么细胞：在同视野置换下，早期样 CD8 更靠近 B 细胞和检出 IL7 的基质/内皮候选（其中 53/62 个只检出 1 条转录本，属于线索）。"
        "也如实说明：单张切片里的细胞级 P 值会因为空间相关性显得偏小，所以仍然必须靠多供体组织切片蛋白染色来坐实。")

    # Core 7 / 9 (Orig 16, focus Panel B): 病变时有什么变化（一）— 5 位患者配对颈动脉共享克隆 GZMK
    s7 = prs.slides.add_slide(blank)
    add_header(s7, "病变时有什么变化（一）：5 例配对颈动脉共享克隆在不稳定区 GZMK 偏低", "主讲 7 / 9（原第 16 页）", subtitle="重点看图 B · GSE330825")
    add_picture_fit(s7, ASSETS["s16_v2"], 0.42, 0.84, 12.49, 5.14)
    add_bottom_facts(s7, [
        "重点看图 B（同患者、同一 TCR 克隆跨区变化）：在 5 位患者颈动脉稳定区 vs 不稳定区，经 1,000 次等细胞数抽样纠正捕获失衡后（图 A），精确 Kitagawa 分解显示跨区共享克隆在不稳定区整体偏向较低 GZMK 表达——细胞加权 5/5 人下降（配对 t P=0.0032；5 人精确符号翻转下限 P=0.0625；控测序深度后仍 5/5 降，P=0.088；51 个共享克隆 31↓/8平/12↑；等克隆权 4/5 降）。",
        "准确结论与边界：说明【同一个克隆的 CD8 处于不同病变区域时表现出不同的分子状态】；但此处未确认这些细胞等同冠脉 C2/C2b，且 GZMB/杀伤评分未一致上升——GZMK 仅反映细胞状态，不能当作“杀伤力刻度”，不直接推论杀伤减弱或定向分化。",
    ], y=6.06, font_size=9.15)
    set_notes(s7,
        "第三步看病变时有什么变化，这页重点看右边的 B 图。"
        "我们在 5 位颈动脉斑块患者里，比较同一位病人稳定区和不稳定区中、属于同一个 TCR 克隆的 CD8 T 细胞。"
        "用等细胞数抽样消掉捕获量不平衡后，按患者汇总，5/5 位患者都出现‘不稳定区共享克隆 GZMK 偏低’的一致方向（细胞加权配对 t P=0.0032，按 5 人符号检验下限 P=0.0625，控测序深度后仍 5/5 下降、P=0.088，按克隆等权 4/5 下降）。"
        "这里要说准确：它说明同一克隆在不同病变区域确实呈现出不同的分子状态，但我们没有确认这群颈动脉克隆就是冠脉的 C2/C2b，而且 GZMK 只是状态指标，不等于杀伤力一定减弱，也没证明它们转化成了杀伤细胞。")

    # Core 8 / 9 (Orig 10, focus Panel B): 病变时有什么变化（二）— 心衰冠脉 C2b 表面 CD127 蛋白偏低
    s8 = prs.slides.add_slide(blank)
    add_header(s8, "病变时有什么变化（二）：心衰冠脉 C2b 表面 CD127（IL-7Rα）蛋白偏低", "主讲 8 / 9（原第 10 页）", subtitle="重点看图 B · GSE314596")
    add_picture_fit(s8, ASSETS["s10_v3"], 0.42, 0.84, 12.49, 5.14)
    add_bottom_facts(s8, [
        "重点看图 B（心衰相关蛋白变化）：23 例可评冠脉中，心衰组 C2b 表面 CD127（IL-7 受体亚基，接收细胞存活维持信号的部件）蛋白明显偏低（4 位非心衰供体 vs 19 位心衰，精确 MW P = 0.00090，三组 KW P = 0.0136；全 C2 亦偏低 P = 0.042；限定 C2b ≥ 20 细胞时对照 3 人 P = 0.048）。",
        "顺带说明比例与关键边界（图 A、C）：C2（P = 0.949）与 C2b（P = 0.471）总比例未检出明确组间差，6 套 Bulk 评分亦未见稳健关联；且同期 C2 内 IL7R RNA 在心衰组反而略高（P = 0.034），提示可能存在表面受体内吞/下调或转录代偿——目前仅测到“接收部件减少”，尚未直接测出存活或功能下降，正需功能实验验证。",
    ], y=6.06, font_size=9.15)
    set_notes(s8,
        "再看冠脉里的心衰相关变化，这页重点看中间的 B 图。"
        "CD127 是 IL-7 受体的重要组成部分，IL-7 是帮助 T 细胞维持生存的信号。在 23 例可评冠脉里（4 位非心衰供体对比 19 位心衰患者），心衰组 C2b 表面的 CD127 蛋白明显偏低（精确检验 P=0.00090）。"
        "顺带交代两件事：第一，左图显示 C2 和 C2b 的总比例在各组间没有检出明确差异；第二，我们复核发现同一批 C2 细胞里 IL7R 的 RNA 在心衰组反而略高（P=0.034），和表面蛋白方向相反，可能提示受体内吞或转录代偿。"
        "所以严谨的结论是：我们测到了‘维持信号接收部件减少’，值得进一步查细胞维持能力变没变，但目前还没直接测出存活变差，更不能推成杀伤力下降。")

    # Core 9 / 9 (Orig 19): 总结与下一步请示
    s9 = prs.slides.add_slide(blank)
    add_header(s9, "汇报总结与下一步请示：先补多供体切片验证空间，再验维持信号与功能", "主讲 9 / 9（原第 19 页）", subtitle="请老师拍板")
    add_rect(s9, 0.55, 0.82, 12.23, 1.12, fill_color=SOFT_BG, border_color=ACCENT)
    add_text(s9, 0.72, 0.90, 11.88, 0.96,
             "【今天汇报的核心定位】我们找到了值得研究的细胞表型（C2 / C2b），观察到了三个可以继续追的发现：① 局部位置差异（外膜聚集区富集）、② 病变区域克隆分子变化（不稳定区 GZMK 偏低）、③ 心衰相关表面蛋白变化（C2b CD127 偏低）；目前尚未连成已证实的作用机制。\n"
             "【借鉴综述逻辑】找到这群细胞 → 找到它周围的环境 → 检查环境能否帮助它存活、维持并产生后续功能细胞。前两步已有观察，亟需实验补齐多供体验证与功能闭环。",
             size=10.1, color=BLACK, line_spacing=1.28)
    dir_rows = [
        ["下一步路径（按优先级）", "具体比较设计与实施要点", "解决的核心问题与汇报请示点"],
        ["第一优先（请老师重点决定）：\n补多位供体【含外膜】血管切片\n把空间发现验证扎实",
         "• 材料：争取保留【外膜 + 中膜 + 斑块】、带独立病理评分的多患者冠脉/血管切片（先做 5–8 例预实验，再按可用 CD8 数和个体变异定样本量）。\n"
         "• 定量：每例患者内配对比较【聚集外膜 vs 非聚集外膜 vs 斑块】，同时记细胞密度与占 CD8 比例，并关联独立病理特征。\n"
         "• 染色：CD8 + TCF7 + CD20 + CD69 + CD95（CD45RO 作独立检测读数；可选加 IL-7 / CD127）。",
         "把单供体 RNA 空间观察升级为多供体蛋白定位实证，并建立与斑块病理特征的关联。\n"
         "▶ 请示江老师：组内或合作临床能否获得含外膜的冠脉/血管组织切片？"],
        ["第二优先（视新鲜样本条件）：\n验证 IL-7 维持信号与细胞功能\n（回答 CD127 下降的意义）",
         "• 围绕冠脉 C2b CD127 蛋白偏低且 RNA 反向的线索，比较患者与对照、同患者【未刺激 vs IL-7 刺激】配对反应。\n"
         "• 读数：pSTAT5 激活、细胞存活或增殖能力（上机前先实测验证备用页 B4 中的 6 抗候选流式组合纯度与回收率）。",
         "直接检验“接收部件减少”是否真的导致细胞对 IL-7 维持信号的反应变化。\n"
         "▶ 请示江老师：若新鲜血/组织细胞更易获，是否先启动流式验证 + IL-7 刺激？"],
        ["已完成对照与阶段整理：\n备用附录 B1–B10 随时备查",
         "• 40 例 CAD 外周血（GSE190570 v2 修复门控与 12,544 穷举置换）、2 套颈动脉症状队列、6 套 Bulk、同人血/斑块去混杂与 GeoMx 铺垫均已完成并诚实归档。\n"
         "• 同步按当前已验证结果整理阶段文稿，完整保留全部阴性检验与方法边界。",
         "说明并非“未做成”，而是已完成检验且未检出明确组间差；不耽误主线，供随时答疑与写作备用。"],
    ]
    tbl_s9 = s9.shapes.add_table(4, 3, Inches(0.55), Inches(2.08), Inches(12.23), Inches(4.88)).table
    style_table(tbl_s9, dir_rows, [2.65, 5.45, 4.13], font_size=9.15, header_size=10.0, pad_v=0.032)
    set_notes(s9,
        "江老师，总结就是一句话：我们找到了值得研究的细胞表型 C2/C2b，观察到了局部位置差异、病变区克隆 GZMK 变化和心衰 CD127 蛋白变化，这是三个可以继续追的线索，还没连成已经证实的机制。"
        "最想请老师重点拍板的是第一项：我们组里或合作临床能不能拿到 5–8 例保留外膜的血管/冠脉切片，先把空间富集和蛋白定位从 1 位供体验证扎实？"
        "如果新鲜血或细胞更方便，也可以同步推进 IL-7 刺激的 pSTAT5/存活功能验证。至于外周血、症状队列和流式模拟等全部已完成工作，我都整理在后面的备用页里，您有兴趣看哪一块我直接翻过去。谢谢老师！")

    # =========================================================================
    # DIVIDER SLIDE (Page 10): Backup Appendix Directory
    # =========================================================================
    s10 = prs.slides.add_slide(blank); set_white_bg(s10)
    add_line(s10, 0.55, 0.72, 12.23, 0.014, RULE)
    add_text(s10, 0.55, 0.22, 12.23, 0.46, "备用页 / 附录目录（B1–B10）：已完成对照、阴性检验与方法核查", size=18.2, color=ACCENT, bold=True, valign=MSO_ANCHOR.MIDDLE)
    add_text(s10, 0.55, 0.84, 12.23, 0.52,
             "以下 10 页均为已完成并经代码复算核查的工作（包含未检出明确组间差的临床队列、纯 RNA 局限核查与空间方法铺垫），汇报正讲不展开，供老师提问时按编号直接跳转：",
             size=10.5, color=INK)
    b_rows = [
        ["备用页编号", "原 19 页页码", "内容摘要与定位（已完成，随时备查）"],
        ["B1", "原第 2 页", "课题主线升级（对标陆瑶团队思路）与全部六类公开数据总览表"],
        ["B2", "原第 6 页", "纯 RNA 识别边界（C2 82.1% vs C2b 24.1%）与 6 例颈动脉独立蛋白部分呼应"],
        ["B3", "原第 7 页", "另 4 套纯冠脉壁 / 斑块 RNA 整合验证（3,029 纯 CD8，低杀伤早期簇外部存在性辅证）"],
        ["B4", "原第 8 页", "待流式实测验证的 6 抗候选表面组合筛选（CITE-seq 数据内预测 AUC=0.938 与模拟门控）"],
        ["B5", "原第 9 页", "全冠脉 15 万细胞配受体候选线索（淋巴管内皮/成纤维 IL7 / CCL21 与 cDC1 互作）"],
        ["B6", "原第 11 页", "同患者“斑块 vs 外周血”配对对比（8/8 斑块侧 SELL 较低，横断面部位差异辅证）"],
        ["B7", "原第 12 页", "同人配对去混杂核查（控深度与状态后纯 RNA 悬液降至 4 升 4 降，说明转向空间的动因）"],
        ["B8", "原第 13 页", "空间铺垫：2 例冠脉 GeoMx 提示外膜早期相对评分与 CCL21 线索（引出单细胞 CosMx）"],
        ["B9", "原第 17 页", "2 套颈动脉症状队列、冠脉 STAT5 基因集与 40 例 CAD 外周血 GSE190570 v2 核查（未检出稳健关联）"],
        ["B10", "原第 18 页", "全课题四维阶段证据总账表（含已核实数字、统计区间与全部方法边界）"],
    ]
    tbl_b = s10.shapes.add_table(11, 3, Inches(0.55), Inches(1.48), Inches(12.23), Inches(5.42)).table
    style_table(tbl_b, b_rows, [1.25, 1.55, 9.43], font_size=9.2, header_size=9.8, pad_v=0.024)
    add_text(s10, 10.65, 7.12, 2.13, 0.24, "备用目录（第 10 页）", size=9.4, color=MUTED, align=PP_ALIGN.RIGHT)
    set_notes(s10, "备用目录页：如果江老师问到外周血、症状队列、流式抗体、GeoMx 或全数据总账，可直接按 B1–B10 跳转。")

    # =========================================================================
    # PART 2: BACKUP SLIDES B1–B10 (同步保留全部核查细节，含 margin=1 等最新修正)
    # =========================================================================

    # B1 (Orig 2)
    b1 = prs.slides.add_slide(blank)
    add_header(b1, "[备用 B1] 课题主线升级与全部六类公开数据总览", "备用 B1 / 10（原第 2 页）", subtitle="备用参考", is_backup=True)
    add_text(b1, 0.55, 0.80, 12.23, 0.80,
             "思路升级：借鉴陆瑶团队（2023 ATVB、2025/2026 Circulation）及综述“细胞 → 微环境 → 维持功能”逻辑，建立独立于细胞分组的空间与病变对照，系统检验六类公开数据。",
             size=10.3, color=INK, line_spacing=1.24)
    rows_b1 = [
        ["数据模块与取材部位", "样本与细胞 / 区域规模", "测序模态", "核心产出与已核清边界"],
        ["1. 冠脉主队列\nGSE314596（含外膜）", "26 份（5 供体 / 9 NICM / 12 ICM）\n全组织 150,339；纯 CD8 15,973（含 188 ISG）",
         "scRNA +\n200+ 蛋白", "核心表型：识别 C2、新增蛋白细分 C2b（704）、CD45RO（20/21）；心衰 C2b CD127 蛋白偏低（n=23，4 供体；RNA 反向）"],
        ["2. 外部单细胞对照\n4 冠脉 + 2 颈动脉", "4 冠脉 3,029 纯 CD8；颈动脉 GSE253902（6 例蛋白）+\nGSE159677（3 例核心 vs 邻壁）",
         "scRNA /\n表面蛋白", "4 套冠脉复现低杀伤早期簇；6 例颈动脉独立蛋白部分呼应 CD127↑/CD26↑/CCR5↓（6/6），未直接等同冠脉 C2b"],
        ["3. 同人血 vs 斑块 & TCR\nGSE196943 & GSE330825", "冠脉 3 对血/斑块（8,020 CD8）；颈动脉 6 对血/斑块\n（含 5 对稳/不稳区 + 2,337 严格配对 TCR）",
         "配对 scRNA\n+ scTCR", "8 位可评患者斑块侧 SELL 均较低（q=0.022）；等量抽样见共享克隆不稳定区 GZMK 偏低（加权 5/5 降，控深度 P=0.088）"],
        ["4. 冠脉空间观察\nGeoMx → CosMx（单供体）", "GeoMx GSE277170（2 例外膜 20 vs 斑块 13 区）→\n连续切片 CosMx GSE277441（重度横断面 3：22,724 细胞）",
         "GeoMx WTA +\nCosMx 单细胞", "单供体空间观察：盲法五区锁定早期样 CD8 富集于外膜 B 细胞聚集区并邻近 B 与 IL7 候选（待多供体切片验证）"],
        ["5. 临床队列探索与核查\n6 Bulk + 2 症状 + CAD 血蛋白", "6 套 Bulk（表达评分）+ 2 套颈动脉症状（12 人 + 7 人）+\nGSE190570 v2（40 男性 CAD，13,271 CD16- CD8，Seurat margin=1）",
         "Bulk / scRNA\n+ 49 蛋白", "两套症状队列及 GSE190570 可比混合板（全模型+12,544 穷举置换）均未检出稳健关联（不作等效证明，亦不否定临床方向）"],
        ["6. 预查排除 / 降级项\nVisium & Xenium", "Visium 4 切片（冠脉仅 7–9 个 CD8 信号点）；\nXenium GSE294466（探针缺 TCF7/CD69/CCR7）",
         "空间预查\n主动排雷", "提前排除低密度与缺核心探针数据；2025 Lai 等 TLS 空间存在 CNGBdb 需申请，多患者定位须靠实体切片验证"],
    ]
    tbl_b1 = b1.shapes.add_table(7, 4, Inches(0.55), Inches(1.68), Inches(12.23), Inches(5.30)).table
    style_table(tbl_b1, rows_b1, [2.30, 3.82, 1.28, 4.83], font_size=8.85, header_size=9.8, pad_v=0.028)
    set_notes(b1, "备用 B1：六类公开数据全景汇总，第 5 行已同步标注 GSE190570 v2 使用 Seurat 默认 margin=1 CLR。")

    # B2 (Orig 6)
    b2 = prs.slides.add_slide(blank)
    add_header(b2, "[备用 B2] 纯 RNA 识别边界与 6 例颈动脉独立蛋白部分呼应", "备用 B2 / 10（原第 6 页）", subtitle="冠脉 + 颈动脉", is_backup=True)
    add_picture_fit(b2, ASSETS["fig10"], 0.45, 0.82, 12.43, 5.20)
    add_bottom_facts(b2, [
        "冠脉留一供者实测（A–B）：41 基因纯 RNA 识别 C2 大群命中 82.1%、找回 80.7%；但识别 C2b 命中率降至 24.1%（472/1,956），表明当前纯 RNA 模型难以替代蛋白分型。",
        "6 例颈动脉独立蛋白检验（C–D）：冻结不含 IL7R/DPP4/CCR5 的 R6 模型取前 10%（136 细胞），6/6 患者复现 CD127↑（P=2.2e-4）、CD26↑（P=0.0027）、CCR5↓（P=0.0051）；CD69 非零仅 23.3%，属早期记忆蛋白部分呼应，不直接等同冠脉 C2b。",
    ], y=6.12, font_size=9.4)
    set_notes(b2, "备用 B2：说明为什么纯 RNA 难以单靠转录组精准抓出 C2b（命中仅 24.1%），以及 6 例颈动脉独立蛋白的部分呼应。")

    # B3 (Orig 7)
    b3 = prs.slides.add_slide(blank)
    add_header(b3, "[备用 B3] 另 4 套纯冠脉壁 / 斑块 RNA 整合验证（3,029 纯 CD8）", "备用 B3 / 10（原第 7 页）", subtitle="4 套外部冠脉", is_backup=True)
    add_picture_fit(b3, ASSETS["fig03"], 0.45, 0.82, 12.43, 5.20)
    add_bottom_facts(b3, [
        "4 套独立外部冠脉共 3,029 纯 CD8：Seurat RPCA 整合后混合熵 0.07 → 0.51，共同聚出低杀伤早期簇 RPCA_C6（197 细胞：76/51/45/25，GZMB 仅 5%）。",
        "方法边界：197 细胞按罗论文迁移回查时 76 归早期记忆样、89 归 GZMK+、32 归杀伤态；提示不同冠脉队列均含低杀伤早期 CD8，但比例受取材与算法影响。",
    ])
    set_notes(b3, "备用 B3：另 4 套纯冠脉壁/斑块 RNA 整合均贡献至低杀伤早期簇 RPCA_C6，作为外部存在性辅证。")

    # B4 (Orig 8)
    b4 = prs.slides.add_slide(blank)
    add_header(b4, "[备用 B4] 待流式验证的活细胞候选表面抗体组合筛选", "备用 B4 / 10（原第 8 页）", subtitle="数据内模拟（非实测）", is_backup=True)
    add_picture_fit(b4, ASSETS["s08_v2"], 0.45, 0.80, 12.43, 5.20)
    add_bottom_facts(b4, [
        "CITE-seq 数据内预测与模拟（图内已同步标注）：不含 CD69/CD95 的 6 抗候选组合（CD127+ CD26+ CD49f+ CD62L+ CCR5- PD-1-）留供者识别 RNA 簇 C2 的 AUC = 0.938；C2 内区分 C2b 留一 AUROC = 0.789（加回 CD69/CD95 后的 0.970 及图 C Step4A 属重建原门模拟）。",
        "实验边界：上述指标均来自现有 CITE-seq 模型，尚未在真实流式分选中实测纯度、回收率与独立表型；上机须配合基础谱系（CD3/CD8/CD4-）与活细胞门控。",
    ], y=6.10, font_size=9.4)
    set_notes(b4, "备用 B4：若后续获新鲜细胞做 IL-7 刺激实验，可先基于本页 6 抗候选组合实测真实流式纯度与回收率。")

    # B5 (Orig 9)
    b5 = prs.slides.add_slide(blank)
    add_header(b5, "[备用 B5] 全冠脉 15 万细胞微环境候选线索：IL7 / CCL21 与 cDC1 互作", "备用 B5 / 10（原第 9 页）", subtitle="GSE314596", is_backup=True)
    add_picture_fit(b5, ASSETS["fig07"], 0.45, 0.82, 12.43, 5.20)
    add_bottom_facts(b5, [
        "微环境输入候选（图 C）：淋巴管内皮与成纤维细胞高表达 IL7、CCL21、CXCL12，与 C2b 受体配对（20–26/26 例检出），引出早期样 CD8 是否偏居外膜基质/淋巴结构的空间问题。",
        "微环境输出分化（图 D、F）：C2b 偏好表达 XCL1、FLT3L、CD40LG 指向 cDC1，而杀伤态转向 IFNG、CCL5 指向巨噬细胞（纯转录候选，真实空间邻近待切片验证）。",
    ])
    set_notes(b5, "备用 B5：解释最初为什么想到去外膜找这群细胞以及为什么关注 IL-7 / CCL21 微环境。")

    # B6 (Orig 11)
    b6 = prs.slides.add_slide(blank)
    add_header(b6, "[备用 B6] 同患者“斑块 vs 外周血”配对对比：跨血管部位差异辅证", "备用 B6 / 10（原第 11 页）", subtitle="冠脉 3 + 颈动脉 6 对", is_backup=True)
    add_picture_fit(b6, ASSETS["s11_paired"], 0.42, 0.80, 12.49, 5.20)
    add_bottom_facts(b6, [
        "跨冠脉 + 颈动脉部位观察（A、C）：8 位可评患者均为斑块侧早期 CD8 的循环归巢基因 SELL 较低（1.094 → 0.361，合并配对检验 q = 0.022；去混杂表同类对比 q = 0.014，组织中 SELL 下调属常见表型，作辅助证据）。",
        "组织间差异与采样提示（B、D）：冠脉 3/3 例 C2 内 CD69 RNA 经 1,500 UMI 均等抽样亦由 9.3% 升至 70.1%（P = 0.014），颈动脉未见同趋势；原始 TCR 捕获失衡已于主讲第 7 页经 1,000 次等细胞数抽样纠正。",
    ], y=6.12, font_size=9.3)
    set_notes(b6, "备用 B6：同人配对血 vs 斑块的 SELL 下调与冠脉 CD69 均等抽样核查。")

    # B7 (Orig 12)
    b7 = prs.slides.add_slide(blank)
    add_header(b7, "[备用 B7] 同人配对去混杂核查：当前纯 RNA 悬液模型的识别局限", "备用 B7 / 10（原第 12 页）", subtitle="去混杂复核 v2", is_backup=True)
    add_picture_fit(b7, ASSETS["s12_deconf"], 0.42, 0.84, 12.49, 5.16)
    add_bottom_facts(b7, [
        "评分拆解与深度混杂（A–B）：C2b 相对 C2a 原始净升中约 63% 来自初始侧减弱、37% 来自 C2b_30；9/9 例血液测序深度高于斑块，仅控深度时 C2b_30 为 7/8 升（P = 0.012）。",
        "同时控初始/记忆状态与深度后（B–C）：合并结果降至 4 升 4 降（P = 0.61）——表明当前纯 RNA 悬液尚不足以独立证明斑块特异诱导 C2b，由此推动课题转向保留解剖结构的空间数据。",
    ], y=6.12, font_size=9.4)
    set_notes(b7, "备用 B7：展示我们主动去混杂发现纯 RNA 悬液模型局限，从而转向空间定位的研究思路。")

    # B8 (Orig 13)
    b8 = prs.slides.add_slide(blank)
    add_header(b8, "[备用 B8] 空间铺垫：人冠脉 GeoMx 提示外膜早期信号与 CCL21 线索", "备用 B8 / 10（原第 13 页）", subtitle="GSE277170 · 2 例", is_backup=True)
    add_picture_fit(b8, ASSETS["v3_geomx"], 0.45, 0.82, 12.43, 5.20)
    add_bottom_facts(b8, [
        "2 例同供体双层冠脉（外膜 20 vs 斑块 13 微区）：外膜早期相对效应评分高于斑块（调供体/分段/T 表达/深度后 +0.397，P = 0.0179），外膜 CCL21 更高（FDR = 0.035），淋巴结构基因分与之正相关（r = 0.741）。",
        "升级动因：外膜 20 区中 17 区属 CD4 富集分段，且按基因分排第 9 区评分反为最高（1.315），GeoMx 无法归因给具体 CD8 细胞——由此升级至主讲第 5–6 页的连续切片单细胞 CosMx。",
    ], y=6.12, font_size=9.4)
    set_notes(b8, "备用 B8：GeoMx 给出了外膜线索与 CCL21 升高，但无法区分具体 CD8，从而引出单细胞 CosMx。")

    # B9 (Orig 17 — synced with margin=1 & IL7R RNA note!)
    b9 = prs.slides.add_slide(blank)
    add_header(b9, "[备用 B9] 临床队列阴性核查：2 套症状队列、冠脉 STAT5 与 40 例 CAD 外周血（v2）", "备用 B9 / 10（原第 17 页）", subtitle="已完成 · 未见稳健关联", is_backup=True)
    add_picture_fit(b9, ASSETS["s17_v3"], 0.38, 0.84, 12.57, 5.12)
    add_bottom_facts(b9, [
        "颈动脉症状核查与冠脉转录程序（A–B）：2 套独立颈动脉症状队列（12 人 + 7 人）未检出稳健差异；冠脉 25 例 C2 内心衰组 HALLMARK_IL2_STAT5 通用基因集偏低（-0.083，P=0.0046，非 IL-7 特异；同期 IL7R RNA 反而略高 P=0.034，且供体/心衰 LVEF 57–75% vs 7–40% 不重叠）。",
        "GSE190570 v2（C，40 男性 CAD 外周血，13,271 CD16- 纯 CD8，Seurat 默认 margin=1 逐蛋白自然对数 CLR + 2-GMM/IgD+初始B阴性对照独立构建）：纯组板与疾病共线；可比混合板 24 例（23 无 DM + 1 例 DM Pat_ID 18）在 M1–M4 及 12,544 精确置换下，早期 CD127（M1 P=0.631，置换 P=0.630）与严格 TSCM 样表型（220 细胞：M1 置换 P=0.108，M4 P=0.080，q=0.564）均未检出稳健关联；血液三蛋白候选（52 例，59.6% 含杀伤）不等同冠脉 C2b。",
    ], y=6.00, font_size=8.6)
    set_notes(b9,
        "备用 B9：若老师问到外周血和颈动脉症状队列，直接翻这一页。已完成严谨复算（Seurat 默认 margin=1 逐蛋白 CLR、2-GMM 加阴性对照门控、217 组嵌套模型及 12,544 精确置换），结论明确为未检出稳健关联（并非没做，也不构成总体排除）。")

    # B10 (Orig 18 — fully synced audit ledger)
    b10 = prs.slides.add_slide(blank)
    add_header(b10, "[备用 B10] 全课题四维阶段证据总账表（含统计区间与边界）", "备用 B10 / 10（原第 18 页）", subtitle="全量证据核查", is_backup=True)
    rows_b10 = [
        ["研究维度", "核心量化观察", "复核状态", "诚实边界与待补验证"],
        ["① 冠脉多模态表型\n（C2 与新增 C2b）",
         "26 例人冠脉纯 CD8（15,973）参照罗论文定 C2（2,153），新增蛋白细分 C2b（704）；未参与分组蛋白 CD45RO 20/21 例高于 C2a（q=0.002，与杀伤 CD8 比不更高 P=0.074）",
         "★多供体蛋白复核通过\n第 4 页图内标签与定义已完全同步",
         "说明 C2b 为记忆样细分而非初始态，不单凭此称新细胞群；6 抗组合（AUC 0.938）待实测流式"],
        ["② 冠脉单细胞空间\n（第一优先突破口）",
         "重度冠脉横断面 3 盲法五区：外膜 ELS 早期样 CD8 占 40%–49% vs 非聚集外膜/斑块 15%–23%；同切片两处聚集区各自富集（36.5% / 53.8%）；质控后邻近 B 与 62 个 IL7 候选（53 个仅 1 转录本）",
         "★多口径防串扰同向\n深度匹配、距 B/CD4 >12 µm、仅看 TCF7|IL7R 全同向",
         "另两例 CD8 过少，目前仅 1 位供体；最严分支 P=0.13–0.33；细胞级 P 值受空间相关性影响；亟需多供体切片"],
        ["③ 配对斑块共享克隆\n（同克隆状态变化）",
         "5 例配对颈动脉跨区共享克隆在不稳定区 GZMK 偏低：细胞加权 5/5 降（配对 t P=0.0032，符号翻转下限 P=0.0625，控深度 5/5 降 P=0.088；51 克隆 31↓/8平/12↑；等权 4/5 降）；配对血/斑块 SELL 8/8 降",
         "★等细胞数抽样去偏\n精确 Kitagawa 分解复核通过",
         "未确认等同冠脉 C2/C2b；GZMB 未一致上升；GZMK 为状态指标而非“杀伤力刻度”，不推论定向分化"],
        ["④ 冠脉 CD127 线索与\n临床阴性队列收口",
         "心衰冠脉 C2b CD127 蛋白偏低（4 供体 vs 19 心衰，精确 P=0.00090；全 C2 P=0.042；但 C2 内 IL7R RNA 反而略高 P=0.034）；比例（C2 P=0.949 / C2b P=0.471）、6 Bulk、2 症状及 GSE190570 v2（margin=1，CD127 置换 P=0.630，TSCM P=0.080–0.123）均未见稳健关联",
         "★全部 217 模型与\n12,544 穷举置换独立复算一致",
         "CD127 对照仅 4 位供体且蛋白/RNA 不同步，尚不能推存活或功能下降，正需 IL-7 刺激 pSTAT5 功能验证"],
    ]
    tbl_b10 = b10.shapes.add_table(5, 4, Inches(0.55), Inches(0.86), Inches(12.23), Inches(6.04)).table
    style_table(tbl_b10, rows_b10, [2.00, 4.45, 2.35, 3.43], font_size=8.75, header_size=9.7, pad_v=0.030)
    set_notes(b10, "备用 B10：四维总账表，已同步纳入全部两轮核查后的精准边界。")

    prs.save(str(OUT_PPTX))
    print(f"[PPTX 9-SLIDE FOCUSED] SAVED: {OUT_PPTX} ({OUT_PPTX.stat().st_size:,} bytes, {len(prs.slides)} slides)")


def build_docx_from_md():
    if not OUT_MD.exists():
        print("[DOCX] Markdown not found yet:", OUT_MD)
        return
    text = OUT_MD.read_text(encoding="utf-8")
    doc = docx.Document()
    for sec in doc.sections:
        sec.top_margin = sec.bottom_margin = DocxInches(0.85)
        sec.left_margin = sec.right_margin = DocxInches(0.90)
    normal = doc.styles["Normal"]
    normal.font.name = "Microsoft YaHei"; normal.font.size = DocxPt(10.5)

    lines = text.splitlines(); i = 0
    while i < len(lines):
        ln = lines[i].rstrip()
        if not ln.strip():
            i += 1; continue
        if ln.startswith("# "):
            p = doc.add_heading(ln[2:].strip(), level=1)
            for r in p.runs: r.font.name = "Microsoft YaHei"; r.font.color.rgb = DocxRGB(0x11, 0x18, 0x27)
        elif ln.startswith("## "):
            p = doc.add_heading(ln[3:].strip(), level=2)
            for r in p.runs: r.font.name = "Microsoft YaHei"; r.font.color.rgb = DocxRGB(0x1E, 0x40, 0x6B)
        elif ln.startswith("### "):
            p = doc.add_heading(ln[4:].strip(), level=3)
            for r in p.runs: r.font.name = "Microsoft YaHei"; r.font.color.rgb = DocxRGB(0x1E, 0x40, 0x6B)
        elif ln.startswith("|") and i + 1 < len(lines) and lines[i + 1].strip().startswith("|---"):
            tbl_lines = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                tbl_lines.append(lines[i].strip()); i += 1
            rows = [[c.strip().replace("<br>", "\n") for c in tl.strip("|").split("|")]
                    for tl in tbl_lines if set(tl.replace("|", "").replace("-", "").replace(":", "").strip()) != set()]
            if rows:
                t = doc.add_table(rows=len(rows), cols=len(rows[0])); t.style = "Table Grid"
                for ri, row in enumerate(rows):
                    for ci, val in enumerate(row):
                        cell = t.cell(ri, ci); cell.text = val.replace("**", "").replace("`", "")
                        for p in cell.paragraphs:
                            for r in p.runs:
                                r.font.name = "Microsoft YaHei"; r.font.size = DocxPt(9.5)
                                if ri == 0: r.bold = True
            continue
        elif ln.startswith("> "):
            p = doc.add_paragraph(); p.paragraph_format.left_indent = DocxInches(0.25)
            r = p.add_run(ln[2:].replace("**", "").replace("`", ""))
            r.font.name = "Microsoft YaHei"; r.font.size = DocxPt(10.0); r.font.color.rgb = DocxRGB(0x1E, 0x40, 0x6B)
        elif ln.startswith("---"):
            pass
        else:
            clean = ln.replace("**", "").replace("`", "")
            p = doc.add_paragraph(clean.lstrip()[2:], style="List Bullet") if clean.lstrip().startswith("- ") else doc.add_paragraph(clean)
            for r in p.runs: r.font.name = "Microsoft YaHei"; r.font.size = DocxPt(10.5)
        i += 1
    doc.save(str(OUT_DOCX))
    print(f"[DOCX 9-SLIDE FOCUSED] SAVED: {OUT_DOCX} ({OUT_DOCX.stat().st_size:,} bytes)")


if __name__ == "__main__":
    build_ppt()
    build_docx_from_md()
