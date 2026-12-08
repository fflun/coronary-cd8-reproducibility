# -*- coding: utf-8 -*-
"""生成面向江老师的【9 页核心主讲版 · 2026-12-08 最终同步版】纯 PPTX（主讲 9 页 + Backup 目录 + B1–B8）。

结构直线正叙、去 AI 味、零重复，同步截至 2026-12-08 的全部最新核验成果：
  1/9: 封面（身份与复现 · 外膜定位 · 心衰变化 · 收口规划）
  2/9: 主队列锁定完整 C2（纯化 15,973 CD8 中 2,153 个，占 13.5%，26/26 例冠脉检出，罗论文 6 marker 对照）
  3/9: 跨血管外部表型复现（独立 6 例颈动脉 GSE253902：4/4 患者 C2 表面 CD127 高于同人 GZMK，P=0.013）
  4/9: 空间定位线索（冠脉 CosMx 盲法映射：外膜 B 聚集区 6/71 vs 非聚集外膜 0/27 vs 斑块 0/77，P=0.011）
  5/9: 5 套人类动脉解剖取材对照（含外膜 13.5%/8.5% vs 仅内膜斑块 6.1%/5.2%/1.2%/0%，呼应外膜定位）
  6/9: 核心疾病发现（心衰同患者 C2−GZMK CD127 差值缩小 −0.435 CLR，P=0.023，置换 P=0.032，25/25 留一同向）
  7/9: 相伴转录重塑（记忆 CD8 刺激参考 6 臂 γc 双向重塑，25/25 留一稳健，IFN 反向 + STAT5 下调 q=0.0014）
  8/9: 公开数据排查与生信收口（GSE217494 重叠排雷、心肌单核、两套内膜斑块覆盖不足与外周血阴性）
  9/9: 总结与请老师拍板的两种路线（纯生信直接成文 vs 补 5–8 例含外膜切片染色/刺激验证提档）
  10: Backup 目录
  B1–B8: 全组织图谱、C2b 细分、绝对 CD127 与背景核查、总 CD8/连续相关、旧 CosMx 微环境、4 冠脉/流式、TCR、外周血阴性

只输出单一纯 PPTX，不生成多余 PDF/Word，不动任何历史目录。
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
OLD_MERGED = Path(r"C:\Users\CYZ20\.gemini\antigravity\brain\e976cc05-6184-4749-9a40-a49c05dc7bd9\scratch\merged_assets")
NEW_CHARTS = Path(r"C:\Users\CYZ20\.gemini\antigravity\brain\e976cc05-6184-4749-9a40-a49c05dc7bd9\scratch\ppt_20261208_assets")

OUT_DIR = ROOT / "reports" / "江老师汇报_20261208_最终同步版"
OUT_PPTX = OUT_DIR / "冠脉Stemlike_CD8_9页核心主讲版_20261208.pptx"

ASSETS = {
    "coronary_full": PREV_ASSETS / "s03_coronary_8major_fullT.png",
    "pure_cd8": PREV_ASSETS / "s04b_pureCD8_6states.png",
    "luo_6m": OLD_MERGED / "Fig_S04_C2_Luo6Markers.png",
    "carotid_cd127": ROOT / "results/figures/GSE253902_C2_CD127_20261208_v1/conditional_CD8/Fig01_C2_identity_and_patient_CD127.png",
    "cosmx_ref": ROOT / "results/figures/COSMX_REFERENCE_20261207_v1/conditional_CD8/Fig02_frozen_region_candidate_recount.png",
    "artery_5": NEW_CHARTS / "Fig_S05_Arterial_5Cohort_C2_Coverage.png",
    "cd127_main": NEW_CHARTS / "Fig_S06_CD127_WithinPatient_And_LOO.png",
    "gammac_stat5": NEW_CHARTS / "Fig_S07_GammaC_SixArm_And_STAT5.png",
    # Backup assets
    "c2b_6panel": PREV_ASSETS / "s05_Fig01_LabelSynced_v2.png",
    "cd127_abs": OLD_MERGED / "Fig_S08_C2_and_C2b_CD127_Clean.png",
    "stim_f1": ROOT / "results/figures/C2_STIMULUS_REFERENCE_20261208_v1/Fig01_CD127_and_IL7_patient_evidence.png",
    "stim_f3": ROOT / "results/figures/C2_STIMULUS_REFERENCE_20261208_v1/Fig03_patient_effects_and_reference_overlap.png",
    "cosmx_5z": PREV_ASSETS / "s14_CosMx_Blind_5Zone.png",
    "cosmx_il7": PREV_ASSETS / "s15_CosMx_ELS_SplitIL7_v2.png",
    "coronary_4": PREV_ASSETS / "s07_Fig03_4coronary_RPCA.png",
    "facs_6ab": PREV_ASSETS / "s08_Fig02_LabelSynced_v2.png",
    "tcr_gzmk": PREV_ASSETS / "s16_Dir3A_TCR_BigFont_v2.png",
    "neg_190570": PREV_ASSETS / "s17_Dir3B_Clinical_GSE190570_v3.png",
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
BRICK = RGBColor(0xB9, 0x38, 0x2C)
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
    slide.background.fill.solid()
    slide.background.fill.fore_color.rgb = WHITE


def add_line(slide, x, y, w, h=0.012, color=RULE):
    shp = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(x), Inches(y), Inches(w), Inches(h))
    shp.fill.solid()
    shp.fill.fore_color.rgb = color
    shp.line.fill.background()
    disable_shadow(shp)
    return shp


def add_card(slide, x, y, w, h, fill_color=CARD_BG, border_color=CARD_BORDER):
    shp = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(x), Inches(y), Inches(w), Inches(h))
    shp.adjustments[0] = 0.03
    shp.fill.solid()
    shp.fill.fore_color.rgb = fill_color
    if border_color:
        shp.line.color.rgb = border_color
        shp.line.width = Pt(0.85)
    else:
        shp.line.fill.background()
    disable_shadow(shp)
    return shp


def add_text(slide, x, y, w, h, text, size=12, color=INK, bold=False, align=PP_ALIGN.LEFT, valign=MSO_ANCHOR.TOP, line_spacing=1.24):
    tb = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.vertical_anchor = valign
    tf.margin_left = tf.margin_right = Inches(0.02)
    tf.margin_top = tf.margin_bottom = Inches(0.01)
    lines = text.split("\n")
    for i, line in enumerate(lines):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.alignment = align
        p.line_spacing = line_spacing
        if i < len(lines) - 1:
            p.space_after = Pt(3.2)
        enable_cjk_kinsoku(p)
        style_run(p.add_run(), line, size=size, color=color, bold=bold)
    return tb


def add_header(slide, title, footer_label, tag=None, is_backup=False):
    set_white_bg(slide)
    t_col = MUTED if is_backup else BLACK
    add_text(slide, 0.55, 0.20, 9.75 if tag else 12.23, 0.46, title, size=17.8, color=t_col, bold=True, valign=MSO_ANCHOR.MIDDLE)
    if tag:
        add_text(slide, 10.35, 0.24, 2.43, 0.36, tag, size=9.6, color=MUTED, align=PP_ALIGN.RIGHT, valign=MSO_ANCHOR.MIDDLE)
    add_line(slide, 0.55, 0.70, 12.23, 0.014, RULE)
    add_text(slide, 11.15, 7.12, 1.63, 0.24, footer_label, size=9.4, color=MUTED, align=PP_ALIGN.RIGHT)


def add_bullets(slide, items, y=6.12, font_size=9.7, bold_prefix=True):
    add_line(slide, 0.55, y - 0.08, 12.23, 0.010, RULE)
    tb = slide.shapes.add_textbox(Inches(0.55), Inches(y), Inches(12.23), Inches(0.96))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = Inches(0.01)
    for i, item in enumerate(items):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.line_spacing = 1.22
        p.space_after = Pt(2.6)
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


def style_table(tbl, rows, col_widths, font_size=9.0, header_size=9.5, pad_v=0.028):
    for ci, cw in enumerate(col_widths):
        tbl.columns[ci].width = Inches(cw)
    for ri, row in enumerate(rows):
        for ci, val in enumerate(row):
            cell = tbl.cell(ri, ci)
            cell.vertical_anchor = MSO_ANCHOR.MIDDLE
            cell.margin_left = cell.margin_right = Inches(0.08)
            cell.margin_top = cell.margin_bottom = Inches(pad_v)
            cell.fill.solid()
            cell.fill.fore_color.rgb = TBL_HDR if ri == 0 else (WHITE if ri % 2 == 1 else ROW_ALT)
            tf = cell.text_frame
            tf.word_wrap = True
            for li, line in enumerate(val.split("\n")):
                p = tf.paragraphs[0] if li == 0 else tf.add_paragraph()
                p.line_spacing = 1.15
                enable_cjk_kinsoku(p)
                style_run(p.add_run(), line, size=header_size if ri == 0 else font_size,
                          color=WHITE if ri == 0 else (BLACK if ci == 0 else INK), bold=(ri == 0 or ci == 0))


def build_ppt():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    prs = Presentation()
    prs.slide_width = Inches(13.333)
    prs.slide_height = Inches(7.5)
    blank = prs.slide_layouts[6]

    # =========================================================================
    # Slide 1 / 9: 封面
    # =========================================================================
    s1 = prs.slides.add_slide(blank)
    set_white_bg(s1)
    add_line(s1, 0.90, 1.52, 0.08, 2.52, ACCENT)
    add_text(s1, 1.24, 1.48, 11.2, 1.66,
             "人冠状动脉 Stem-like CD8 T 细胞：\n外膜定位、心衰 CD127 变化与转录重塑",
             size=30.0, color=BLACK, bold=True, line_spacing=1.22)
    add_text(s1, 1.24, 3.36, 10.8, 0.50,
             "冠脉全层单细胞蛋白、空间参考映射、细胞因子刺激比较与公开队列核查汇报",
             size=14.4, color=MUTED)
    add_line(s1, 1.24, 4.62, 10.85, 0.012, RULE)

    agenda = [
        ("01  身份与复现", "主队列锁定 C2 + 颈动脉高 CD127"),
        ("02  外膜定位", "冠脉空间映射 + 5 队列取材对照"),
        ("03  心衰变化", "CD127 蛋白下降 + 共同 γc 维持轴"),
        ("04  收口规划", "公开数据排查结论与下一步请示"),
    ]
    for idx, (num_t, sub_t) in enumerate(agenda):
        ax = 1.24 + idx * 2.78
        add_text(s1, ax, 4.88, 2.62, 0.34, num_t, size=11.4, color=ACCENT, bold=True)
        add_text(s1, ax, 5.22, 2.62, 0.44, sub_t, size=10.0, color=INK)

    add_text(s1, 1.24, 6.46, 10.85, 0.36,
             "2026 年 12 月 8 日   ·   正讲 9 页（附 Backup 数据备查）",
             size=10.2, color=MUTED)
    set_notes(s1,
        "江老师好，今天用 9 页把冠脉 Stem-like CD8（完整 C2）的完整进展汇报清楚，大约 5–6 分钟。"
        "主线非常直白：先确认 C2 身份并在独立颈动脉复现表型；再看它住在外膜 B 聚集区、以及为什么常规斑块数据难抓到它；"
        "再汇报心衰冠脉的 CD127 蛋白下降和最新的共同 γc 细胞因子维持轴双向重塑；最后汇报公开队列排查结果，请老师定调直接成文还是补组织染色。")

    # =========================================================================
    # Slide 2 / 9: 主队列锁定完整 C2
    # =========================================================================
    s2 = prs.slides.add_slide(blank)
    add_header(s2, "人冠脉主队列锁定 Stem-like CD8 细胞群 C2（26 / 26 例检出）", "2 / 9", tag="GSE314596 · n=26")
    add_text(s2, 0.55, 0.80, 5.55, 0.30, "A. 表面蛋白纯化后 15,973 个冠脉纯 CD8 六态", size=11.2, color=ACCENT, bold=True)
    add_text(s2, 6.32, 0.80, 6.45, 0.30, "B. 参照罗论文人源簇级逻辑的 6-marker 对照", size=11.2, color=ACCENT, bold=True)
    add_picture_fit(s2, ASSETS["pure_cd8"], 0.45, 1.12, 5.72, 4.88)
    add_line(s2, 6.20, 0.96, 0.010, 4.98, RULE)
    add_picture_fit(s2, ASSETS["luo_6m"], 6.32, 1.12, 6.46, 4.88)
    add_bullets(s2, [
        ("严格纯化定位 C2（A）：", "26 份含外膜全层人冠脉（150,339 细胞 → 41,110 T 细胞）经 CD4/CD8 蛋白门控剔除 684 个隐匿 CD4，锁定 15,973 个纯 CD8，完整 C2 共 2,153 个（占 13.5%，26/26 例均检出）。"),
        ("符合罗论文人源定义（B）：", "参照人颈动脉图 3.11 簇级逻辑，C2 突出表达 TCF7/CCR7/SELL/CD44（65%–71%），杀伤基因 GZMB（2.6%）与 PRF1（19.8%）明显偏低；内部可按 CD69+CD95+ 细分记忆亚态 C2b（704，见 B2）。"),
    ], y=6.10, font_size=9.5)
    set_notes(s2,
        "主队列是 26 份保留外膜的全层人冠脉（15 万细胞，全组织图谱见 Backup 1）。结合表面蛋白剔除隐匿 CD4 后，得到 15,973 个纯 CD8。"
        "左上角完整 C2 共 2,153 个（占 13.5%），26 例冠脉全部检出。右图可见其 TCF7、CCR7、SELL、CD44 突出，而杀伤基因 GZMB 仅 2.6%，符合罗论文人源转录组定义。")

    # =========================================================================
    # Slide 3 / 9: 外部颈动脉表型复现（GSE253902）
    # =========================================================================
    s3 = prs.slides.add_slide(blank)
    add_header(s3, "外部独立颈动脉复现：C2 对应群同样高表达表面 CD127 蛋白", "3 / 9", tag="GSE253902 · n=6")
    add_picture_fit(s3, ASSETS["carotid_cd127"], 0.45, 0.78, 12.43, 5.22)
    add_bullets(s3, [
        ("无循环外部对齐（A–B）：", "沿用冻结冠脉 C2 作为 RNA 参考，对独立 6 例人颈动脉 CITE-seq（1,326 个纯 CD8）做盲法参考映射（未动用 CD127 蛋白），识别 81 个 C2 对应细胞，4/4 可比患者一致呈 TCF7/CCR7/SELL/IL7R 高、GZMK/GZMB 低。"),
        ("患者级蛋白一致（C–D）：", "4 位可比患者的实测 C2 表面 CD127 蛋白均高于同患者 GZMK 群（平均 +1.18 CLR，95% CI [0.48, 1.89]，配对 t P = 0.013；4 人精确符号下限 P = 0.125）；支持跨血管细胞表型，不冒充心衰下降重复。"),
    ], y=6.10, font_size=9.5)
    set_notes(s3,
        "先回答第一个质疑：C2 高表达 CD127 是不是主队列单次聚类的巧合？我们把冠脉冻结 C2 的 RNA 作为参考，映射到独立 6 例颈动脉 CITE-seq 上（映射不看任何蛋白）。"
        "结果 4 位有足够细胞的患者，C2 对应群实测 CD127 蛋白 4/4 全部高于同人 GZMK 群（均值差 +1.18，配对 t P=0.013），证明这是跨血管可复现的细胞表型。")

    # =========================================================================
    # Slide 4 / 9: 空间盲法参考映射（CosMx 横切面红圈王炸图！）
    # =========================================================================
    s4 = prs.slides.add_slide(blank)
    add_header(s4, "它住在哪里？冠脉横切面盲法参考映射指向外膜 B 细胞聚集区", "4 / 9", tag="CosMx GSE277441 · n=1")
    add_picture_fit(s4, ASSETS["cosmx_ref"], 0.42, 0.84, 12.49, 5.10)
    add_bullets(s4, [
        ("盲法参考映射（A–B）：", "基于 757 共有基因（排除 18 个血管壁基质溢出基因）并匹配空间低测序深度，对重度冠脉横切面 219 个严格 CD8 盲法映射（留出供者低深度回测召回 75.3%、精确率 93.8%），主切片 8 个红圈 C2 候选全部落在外膜。"),
        ("定量分布与边界：", "外膜 B 细胞聚集区（ELS）占 6/71（8.5%，其中 5 个分数 ≥0.5），普通外膜 0/27、斑块内部 0/77（与斑块 Fisher P = 0.011；原宽口径早期样 34/71 另列不混称）；目前为单供体条件映射线索，待多供体切片实证。"),
    ], y=6.08, font_size=9.5)
    set_notes(s4,
        "主队列是细胞悬液、看不到位置，所以我们用冠脉 C2 参考做深度匹配、去除基质溢出基因后，盲法映射到重度冠脉空间横切面上。"
        "左图非常直观：灰点是遍布斑块和外膜的 219 个 CD8，而盲法映射出的 8 个红圈 C2 候选全部落在中膜以外的外膜侧，其中 6 个精准落进外膜 B 细胞聚集区（6/71 = 8.5%），斑块内部 0/77。"
        "这仍是单供体定位线索，但明确指出了优先检查的解剖靶位：动脉外膜。")

    # =========================================================================
    # Slide 5 / 9: 5 套人类动脉解剖取材对照（把两套颈动脉低覆盖变成亮点！）
    # =========================================================================
    s5 = prs.slides.add_slide(blank)
    add_header(s5, "为什么常规斑块数据难抓到 C2？5 套人类动脉数据的解剖对照", "5 / 9", tag="跨 5 套人动脉数据")
    add_picture_fit(s5, ASSETS["artery_5"], 0.42, 0.86, 12.49, 5.06)
    add_bullets(s5, [
        ("含外膜 vs 仅切内膜梯度清晰：", "全层含外膜冠脉 C2 占纯 CD8 的 13.5%（25/26 人充足），冠脉空间外膜 B 聚集区占 8.5%；而 3 套仅切内膜斑块的颈动脉内膜切除术（CEA）队列 C2 骤降至 1.2%–6.1%，冠脉空间斑块内部更低至 0%。"),
        ("方法学与生物学双向印证：", "两套 12 例独立颈动脉斑块（GSE253903 仅 2 vs 3 人达标、GSE309462 仅 1 vs 0 人达标，且深度/映射核查确认 GSE253903 15/16 典型细胞准确命中 C2），反过来印证了 C2 偏向外膜驻留、保留外膜取材至关重要。"),
    ], y=6.08, font_size=9.5)
    set_notes(s5,
        "把我们分析过的 5 套人类动脉数据排在一起看，出现了一条非常一致的解剖梯度：只有保留外膜的全层冠脉（13.5%）和空间外膜聚集区（8.5%）能稳定抓到较多 C2；"
        "而外科只切斑块不带外膜的 3 套颈动脉队列，C2 比例普遍掉到 1.2%–6.1%，多数个体只有 1–5 个细胞。这也解释了为什么既往只切内膜斑块的单细胞研究极难系统追踪 stem-like CD8。")

    # =========================================================================
    # Slide 6 / 9: 核心疾病发现 — 心衰冠脉 C2 表面 CD127 蛋白优势缩小
    # =========================================================================
    s6 = prs.slides.add_slide(blank)
    add_header(s6, "核心疾病发现：心衰冠脉 C2 的表面 CD127 蛋白优势显著缩小", "6 / 9", tag="GSE314596 · 5 供体 vs 20 心衰")
    add_picture_fit(s6, ASSETS["cd127_main"], 0.42, 0.84, 12.49, 5.10)
    add_bullets(s6, [
        ("患者内参照主结果（A）：", "以 25 位患者为统计单位（5 供体 vs 20 心衰），每人先计算 D = C2 平均 CD127 − 同患者 GZMK 平均 CD127（消除整批样本偏移）；心衰组优势显著缩小 −0.435 CLR（95% CI [−0.790, −0.080]，Welch P = 0.023，53,130 次穷举置换 P = 0.032）。"),
        ("稳健性与补充说明（B）：", "留一法 25/25 方向一致负向（−0.502 至 −0.313）、23/25 名义 P < 0.05；完整 C2 绝对蛋白精确秩和 P = 0.042（Welch P = 0.095），内部 C2b 亚群下降更明显（P = 0.0009，组成及背景核查见 B3）。"),
    ], y=6.08, font_size=9.5)
    set_notes(s6,
        "回到 25 例有完整配对的冠脉主队列（5 供体 vs 20 心衰）。为了排除样本整体抗体染色深浅的影响，每位患者先拿自己的 C2 减去自己的 GZMK 群做内部对照（GZMK 本身两组无差异，P=0.616）。"
        "结果心衰组 C2 的 CD127 优势显著缩小了 0.435（Welch P=0.023，53,130 次穷举置换 P=0.032）。右图留一法 25 次删人全部保持负向，23 次 P<0.05，不是由单一个体撑出来的。")

    # =========================================================================
    # Slide 7 / 9: 相伴转录重塑 — 共同 γc 细胞因子维持轴 6/6 双向减弱 + STAT5
    # =========================================================================
    s7 = prs.slides.add_slide(blank)
    add_header(s7, "相伴转录重塑：心衰 C2 呈现共同 γc 维持轴双向减弱与 STAT5 偏低", "7 / 9", tag="刺激参考 GSEA + STAT5")
    add_picture_fit(s7, ASSETS["gammac_stat5"], 0.38, 0.84, 12.57, 5.10)
    add_bullets(s7, [
        ("双向刺激参考验证（A）：", "基于患者 pseudobulk edgeR 排序与独立人 CD8 刺激字典（Human Cytokine Dictionary），记忆 CD8 参考下共同 γc 细胞因子（IL-15/IL-2/IL-7）诱导集全部偏低、抑制靶基因（PIK3IP1/TSC22D3/FBXO32/SESN3）反向升高，6/6 均 25/25 留一稳健；干扰素对照反向偏升。"),
        ("STAT5 呼应与解释边界（B）：", "同队列去定义基因 STAT5 程序亦显著偏低（Δ = −0.0334，P = 0.00048，BH q = 0.0014）；因总 CD8 的 IL-7 上调混有心衰升高的 ISG 且连续蛋白—RNA 尚未直线对应（见 B4），定位为“受体下调伴随共同 γc 维持轴重塑”，不夸大为单一 IL-7 因果缺失。"),
    ], y=6.06, font_size=9.35)
    set_notes(s7,
        "CD127 下降背后，C2 细胞里的转录程序变没变？我们把 25 例患者 C2 做 pseudobulk 排序，对接独立的人 CD8 细胞因子刺激字典（与 EHJ 2026 同类框架）。"
        "左图非常干净：在更符合组织记忆表型的记忆 CD8 参考下，IL-15、IL-2、IL-7 三条共同 γc 通路的诱导基因集体偏低，而被刺激抑制的静息负调控基因（PIK3IP1、TSC22D3、FBXO32、SESN3）集体反向升高，6 组全部 25/25 留一稳健；相反，干扰素对照偏升，排除了整体转录衰减。"
        "右图同步看到 STAT5 程序明显偏低（q=0.0014）。但因为三条 γc 共享靶基因多、且横断面蛋白和 RNA 未形成简单直线相关，我们严谨表述为受体改变伴随共同 γc 维持轴重塑。")

    # =========================================================================
    # Slide 8 / 9: 公开数据排查边界与生信收口
    # =========================================================================
    s8 = prs.slides.add_slide(blank)
    add_header(s8, "公开数据全面排查边界：为何生信探索建议到此收口", "8 / 9", tag="外部队列排雷总账")
    rows_s8 = [
        ["外部队列", "组织与样本设计", "实际核查结果", "对本课题的定位与决定"],
        ["GSE253902\n颈动脉 CITE-seq", "6 例颈动脉斑块\n（RNA + 蛋白）",
         "RNA 参考映射 81 个 C2；4/4 可比患者 C2 CD127 高于 GZMK（+1.18，P=0.013）",
         "已纳入主结果：独立跨血管细胞表型复现（不冒充心衰下降）"],
        ["GSE217494\n心肌 CITE-seq", "22 例左心室心衰/供体\n（同 WashU 团队）",
         "逐字段核对原临床附表：8 组强匹配 + 4 组高度疑似与主冠脉供体重叠",
         "坚决排除作“独立重复”，规避同源供体重用大雷"],
        ["GSE309462 &\nGSE253903", "两套独立颈动脉斑块\n各 12 例（6 有症状 vs 6 无症状）",
         "阶段 B 盲法映射：仅 47 与 141 个 C2；达标人数仅 1 vs 0 与 2 vs 3（未达 4 vs 4）",
         "按约定停止，不硬降门槛；保留覆盖表反证外膜取材必要性"],
        ["SCP1303 &\nGSE183852", "人心衰心肌图谱\n（Chaffin 42 例 / Koenig 45 例）",
         "SCP1303 为纯单核 snRNA；GSE183852 仅 7 例全细胞（2 对照）且同 WashU 中心",
         "免疫捕获受限或独立性未明，不作为当前验证队列"],
        ["GSE190570 &\nGSE289422", "外周血 PBMC 队列\n（40 例蛋白 / 44 例 CAD RNA）",
         "GSE190570 修复门控（margin=1）与 12,544 置换无稳健关联；外周血与冠脉壁隔层",
         "GSE190570 已收口入备用；不再盲目扩展外周血队列"],
    ]
    tbl_s8 = s8.shapes.add_table(6, 4, Inches(0.55), Inches(0.88), Inches(12.23), Inches(4.92)).table
    style_table(tbl_s8, rows_s8, [2.05, 2.55, 4.18, 3.45], font_size=9.1, header_size=9.7, pad_v=0.032)
    add_bullets(s8, [
        ("客观边界已摸清：", "目前公开数据库中，同时具备“保留外膜的全层人冠脉 + 心衰对照 + 表面蛋白”的队列仅主队列 GSE314596 一套；现有外部动脉斑块因不含外膜普遍 C2 稀疏，外周血则受组织稀释影响。"),
        ("核心判断：", "生信挖掘本身已做到患者级与防混杂上限，继续在边缘公开队列打转的边际收益极低，应转入定稿写作或针对性湿实验验证。"),
    ], y=6.04, font_size=9.6)
    set_notes(s8,
        "为了补齐独立疾病重复，我们把全球公开的心衰、冠脉、颈动脉和外周血队列全筛了一遍：排除了与主队列高度重叠的 GSE217494 心肌队列，确认了心肌单核图谱与外周血的局限，"
        "也在两套 12 例颈动脉斑块上跑完了盲法身份映射，客观确认不含外膜导致 C2 人数不足而按规止损。结论很清楚：公开数据的生信部分已经挖到天花板，应该收口了。")

    # =========================================================================
    # Slide 9 / 9: 总结与请老师拍板的两种路线
    # =========================================================================
    s9 = prs.slides.add_slide(blank)
    add_header(s9, "总结与下一步请示：两种推进路线", "9 / 9")

    add_card(s9, 0.55, 0.86, 12.23, 1.56, fill_color=CARD_BG, border_color=CARD_BORDER)
    add_text(s9, 0.76, 0.96, 11.80, 0.28, "已有四块核心成果（可直接构成完整论文骨架）", size=11.4, color=ACCENT, bold=True)
    tb_sum = s9.shapes.add_textbox(Inches(0.76), Inches(1.28), Inches(11.80), Inches(1.06))
    tf_s = tb_sum.text_frame
    tf_s.word_wrap = True
    tf_s.margin_left = tf_s.margin_right = tf_s.margin_top = tf_s.margin_bottom = Inches(0.01)
    sum_items = [
        ("身份与跨血管表型：", "26 例冠脉稳定锁定 C2（2,153，13.5%），独立 6 例颈动脉复现 C2 高 CD127 蛋白（4/4，P = 0.013）。"),
        ("外膜解剖定位线索：", "冠脉空间盲法映射指向外膜 B 聚集区（6/71 vs 斑块 0/77，P = 0.011），5 套动脉取材梯度互相印证。"),
        ("心衰蛋白与转录重塑：", "心衰组同患者 C2−GZMK 的 CD127 优势缩小（P = 0.023，25/25 同向），伴 STAT5 偏低（q = 0.0014）及共同 γc 维持轴 6 臂双向减弱。"),
    ]
    for i, (ld, bd) in enumerate(sum_items):
        p = tf_s.paragraphs[0] if i == 0 else tf_s.add_paragraph()
        p.line_spacing = 1.24
        p.space_after = Pt(2.6)
        enable_cjk_kinsoku(p)
        style_run(p.add_run(), f"{i+1}. {ld}", size=10.0, color=BLACK, bold=True)
        style_run(p.add_run(), bd, size=10.0, color=INK, bold=False)

    # Left Card: Option 1 (Pure Bioinfo Publication)
    add_card(s9, 0.55, 2.64, 5.98, 3.92, fill_color=WHITE, border_color=ACCENT)
    add_line(s9, 0.55, 2.64, 5.98, 0.08, ACCENT)
    add_text(s9, 0.78, 2.86, 5.52, 0.36, "路线一：纯生信直接收口，整理论文投稿", size=12.4, color=ACCENT, bold=True)
    tb_l = s9.shapes.add_textbox(Inches(0.78), Inches(3.34), Inches(5.52), Inches(3.06))
    tf_l = tb_l.text_frame
    tf_l.word_wrap = True
    tf_l.margin_left = tf_l.margin_right = tf_l.margin_top = tf_l.margin_bottom = Inches(0.01)
    l_items = [
        ("主图结构：", "图 1 身份与颈动脉表型 + 取材对比；图 2 空间外膜定位；图 3 心衰 CD127 蛋白；图 4 共同 γc 双向重塑与 STAT5。"),
        ("核心优势：", "全线患者级统计、去循环定义、供体去重与多队列排雷严密，故事完整聚焦，不再浪费时间在低收益数据上。"),
        ("边界写法：", "在局限部分坦诚说明单心衰冠脉队列、单供体空间及待功能实测，将发现定位为受体表型与维持程序重塑。"),
        ("请老师定调：", "确认适合瞄准的心血管 / 免疫专业期刊档位后即刻动笔。"),
    ]
    for i, (ld, bd) in enumerate(l_items):
        p = tf_l.paragraphs[0] if i == 0 else tf_l.add_paragraph()
        p.line_spacing = 1.26
        p.space_after = Pt(8.0)
        enable_cjk_kinsoku(p)
        style_run(p.add_run(), "• ", size=10.3, color=ACCENT, bold=True)
        style_run(p.add_run(), ld, size=10.3, color=BLACK, bold=True)
        style_run(p.add_run(), bd, size=10.3, color=INK, bold=False)

    # Right Card: Option 2 (Targeted Wet-lab Upgrade)
    add_card(s9, 6.80, 2.64, 5.98, 3.92, fill_color=WHITE, border_color=TEAL)
    add_line(s9, 6.80, 2.64, 5.98, 0.08, TEAL)
    add_text(s9, 7.03, 2.86, 5.52, 0.36, "路线二：补一小块精准组织染色 / 功能验证提档", size=12.4, color=TEAL, bold=True)
    tb_r = s9.shapes.add_textbox(Inches(7.03), Inches(3.34), Inches(5.52), Inches(3.06))
    tf_r = tb_r.text_frame
    tf_r.word_wrap = True
    tf_r.margin_left = tf_r.margin_right = tf_r.margin_top = tf_r.margin_bottom = Inches(0.01)
    r_items = [
        ("最值钱的一步：", "获取 5–8 例保留外膜的人冠脉 / 动脉切片，多色免疫荧光共染 CD8 + TCF7 + CD20 + CD127。"),
        ("直接解决两块短板：", "一次性把单供体空间候选和 25 例 CD127 蛋白变化，升级为多供体原位蛋白共定位实证。"),
        ("进阶功能选做：", "若能获取新鲜活细胞，按前期 6 抗候选组合（AUC = 0.938）验证流式分选，补做 IL-7 / IL-15 刺激 pSTAT5 与存活实验。"),
        ("请老师定调：", "视课题组切片样本与实验周期决定是否补此模块提档。"),
    ]
    for i, (ld, bd) in enumerate(r_items):
        p = tf_r.paragraphs[0] if i == 0 else tf_r.add_paragraph()
        p.line_spacing = 1.26
        p.space_after = Pt(8.0)
        enable_cjk_kinsoku(p)
        style_run(p.add_run(), "• ", size=10.3, color=TEAL, bold=True)
        style_run(p.add_run(), ld, size=10.3, color=BLACK, bold=True)
        style_run(p.add_run(), bd, size=10.3, color=INK, bold=False)

    add_text(s9, 0.55, 6.72, 12.23, 0.30,
             "注：全组织图谱、C2b 蛋白细分、绝对 CD127 与背景检查、总 CD8 刺激对照及外周血/共享克隆核查均附于 Backup 备查。",
             size=9.2, color=MUTED)
    set_notes(s9,
        "总结下来，我们现在手里有四块扎实的成果：冠脉身份加颈动脉表型复现、外膜定位加 5 队列取材对照、心衰 CD127 蛋白下降、以及共同 γc 维持轴双向重塑。"
        "公开生信数据已经摸清底了，接下来请江老师拍板方向：是按路线一纯生信直接收口定刊写稿，还是课题组方便补 5–8 张带外膜的人血管切片染色来冲更高档次期刊？")

    # =========================================================================
    # Slide 10: Backup 目录
    # =========================================================================
    s10 = prs.slides.add_slide(blank)
    set_white_bg(s10)
    add_header(s10, "Backup 目录：底层核验、敏感性分析与对照队列", "Backup 目录")
    b_rows = [
        ["编号", "内容", "主要结论"],
        ["B1", "人冠脉全组织 8 大类与全量 T 细胞图谱", "26 份含外膜冠脉共 150,339 细胞、41,110 T 细胞，C2 占全 T 5.3%"],
        ["B2", "C2 内部蛋白细分 C2b（六联详图）", "按 CD69+CD95+ 细分 C2b（704），独立记忆蛋白 CD45RO 20/21 例高于 C2a"],
        ["B3", "完整 C2 绝对蛋白、C2b 及组成/背景核查", "完整 C2 精确秩和 P=0.042，C2b P=0.0009；CD8 q95 背景调整 P=0.021"],
        ["B4", "总 CD8 刺激参考与连续蛋白—RNA 相关性", "总 CD8 IL-7 上调受 ISG 混杂（P=0.136）；横断面连续相关暂未直线对应"],
        ["B5", "CosMx 原宽口径五区盲划与邻近微环境", "早期样 47.9% vs 22.2%，经深度与 >12 µm 防串扰稳定，邻近 B 与 IL7 候选"],
        ["B6", "另 4 套外部冠脉整合与 6 抗候选分选组合", "4 套冠脉共聚早期簇 RPCA_C6；6 抗数据内识别 C2 AUC=0.938 待实测"],
        ["B7", "颈动脉配对斑块共享克隆 GZMK 观察", "5 例配对斑块不稳定区共享克隆 GZMK 偏低（5/5 降，未限定为 C2）"],
        ["B8", "40 例 CAD 外周血（GSE190570）与 6 套 Bulk", "修复门控（Seurat margin=1）与 12,544 置换均无稳健临床关联"],
    ]
    tbl_b = s10.shapes.add_table(9, 3, Inches(0.55), Inches(0.96), Inches(12.23), Inches(5.76)).table
    style_table(tbl_b, b_rows, [0.85, 4.55, 6.83], font_size=9.2, header_size=9.7, pad_v=0.028)
    set_notes(s10, "Backup 目录：涵盖底层图谱、C2b 细分、背景/组成检验、总 CD8 刺激对照和阴性队列核查。")

    # =========================================================================
    # Backup B1–B8
    # =========================================================================
    # B1
    b1 = prs.slides.add_slide(blank)
    add_header(b1, "人冠脉全组织 8 大类图谱与全量 T 细胞分布", "Backup 1 / 8", tag="GSE314596 · n=26", is_backup=True)
    add_picture_fit(b1, ASSETS["coronary_full"], 0.45, 0.80, 12.43, 5.18)
    add_bullets(b1, [
        ("全组织规模（A）：", "26 份含外膜全层人冠脉共 150,339 个细胞，归并 8 大谱系（T 细胞 41,110、平滑肌 26,501、髓系 25,111、成纤维 21,162、内皮 20,021 等）。"),
        ("全量 T 细胞（B）：", "40,655 个 T 细胞无下采样绘入 RNA UMAP，完整 C2（2,153 个）占全部 T 细胞的 5.3%。"),
    ], y=6.10, font_size=9.6)

    # B2
    b2 = prs.slides.add_slide(blank)
    add_header(b2, "C2 内部蛋白细分 C2b（CD69+CD95+）与独立 CD45RO 验证", "Backup 2 / 8", tag="GSE314596 · n=26", is_backup=True)
    add_picture_fit(b2, ASSETS["c2b_6panel"], 0.45, 0.80, 12.43, 5.18)
    add_bullets(b2, [
        ("内部蛋白细分：", "在完整 C2（2,153）内按表面 CD69（≥2.06）与 CD95（≥1.95）GMM 阈值划出 C2b（704），其余 1,449 个 C2a 含双低与单阳。"),
        ("记忆表型支持：", "未参与分组的 CD45RO 蛋白在 20/21 例配对冠脉中 C2b 高于 C2a（q = 0.002），拟时序呈 C2a < C2b < GZMK+ < PRF1+ 连续梯度。"),
    ], y=6.10, font_size=9.6)

    # B3: 完整 C2 绝对蛋白 + C2b + 组成与背景核查（避免旧 Fig04 空白 bug）
    b3 = prs.slides.add_slide(blank)
    add_header(b3, "完整 C2 绝对蛋白、C2b 亚群及组成与背景技术核查", "Backup 3 / 8", tag="GSE314596 · n=25/23", is_backup=True)
    add_picture_fit(b3, ASSETS["cd127_abs"], 0.40, 0.84, 8.35, 5.08)
    add_card(b3, 8.95, 0.90, 3.83, 4.98, fill_color=CARD_BG, border_color=CARD_BORDER)
    add_text(b3, 9.16, 1.06, 3.42, 0.34, "组成与技术背景核查摘要", size=11.4, color=ACCENT, bold=True)
    tb_b3 = b3.shapes.add_textbox(Inches(9.16), Inches(1.48), Inches(3.42), Inches(4.24))
    tf_b3 = tb_b3.text_frame
    tf_b3.word_wrap = True
    tf_b3.margin_left = tf_b3.margin_right = tf_b3.margin_top = tf_b3.margin_bottom = Inches(0.01)
    b3_pts = [
        ("绝对蛋白：", "完整 C2 精确秩和 P = 0.042（Welch P = 0.095）；内部 C2b 亚群 P = 0.00090（4 vs 19）。"),
        ("内部组成标准化：", "统一 C2a/C2b 比例后，完整 C2 绝对水平仍显著更低（Welch P = 0.021），主要来自 C2b 驱动；D 差值降至 −0.285（P = 0.167），提示存在组成贡献。"),
        ("背景与协变量：", "年龄+性别 P = 0.030、加来源 P = 0.046、ADT 深度 P = 0.020、CD8 同型 q95 P = 0.021；全来源同型中位数 23/25 为零（弱辅助 P = 0.098）。"),
        ("IL7R RNA：", "同版纯化 C2 的 IL7R RNA 未同步显著下降（P = 0.056，FDR = 0.383）。"),
    ]
    for i, (ld, bd) in enumerate(b3_pts):
        p = tf_b3.paragraphs[0] if i == 0 else tf_b3.add_paragraph()
        p.line_spacing = 1.24
        p.space_after = Pt(7.5)
        enable_cjk_kinsoku(p)
        style_run(p.add_run(), "• " + ld, size=9.4, color=BLACK, bold=True)
        style_run(p.add_run(), bd, size=9.4, color=INK, bold=False)
    add_bullets(b3, [
        ("补充定位：", "主讲采用抗批次的同患者内部参照 D = C2 − GZMK（P = 0.023）；绝对蛋白与 C2b 亚群趋势一致，组成与背景核查用于透明解释来源。"),
    ], y=6.12, font_size=9.6)

    # B4: 总 CD8 刺激参考与连续 CD127–RNA 核查
    b4 = prs.slides.add_slide(blank)
    add_header(b4, "总 CD8 刺激参考、ISG 混杂与连续 CD127–RNA 相关性核查", "Backup 4 / 8", tag="2026-12-08 复核", is_backup=True)
    add_picture_fit(b4, ASSETS["stim_f1"], 0.42, 0.82, 12.49, 2.52)
    add_picture_fit(b4, ASSETS["stim_f3"], 0.42, 3.42, 12.49, 2.52)
    add_bullets(b4, [
        ("为何总 CD8 IL-7 上调偏弱：", "总 CD8 IL-7 上调（77 基因，NES = −1.20，P = 0.136）混入 22 个在心衰显著上调的干扰素/应激基因（MT2A/SAMHD1/STAT1/GBP5），两端对冲拉平了 ES 与 ssGSEA 分数；而记忆 CD8 参考及零 ISG 污染的下调签名均清晰显著。"),
        ("连续相关边界：", "25 人横断面连续 CD127 蛋白与 ssGSEA IL-7 分数未见直线正相关（ρ = −0.23，P = 0.277），提示受体表型与稳态转录尚不能直接划等号。"),
    ], y=6.06, font_size=9.3)

    # B5: 旧 CosMx 五区与防串扰 / IL7 邻近微环境
    b5 = prs.slides.add_slide(blank)
    add_header(b5, "CosMx 原宽口径五区盲划与防串扰 / B 及 IL7 邻近线索", "Backup 5 / 8", tag="CosMx · 单供体", is_backup=True)
    add_picture_fit(b5, ASSETS["cosmx_5z"], 0.42, 0.82, 12.49, 2.48)
    add_picture_fit(b5, ASSETS["cosmx_il7"], 0.42, 3.38, 12.49, 2.56)
    add_bullets(b5, [
        ("宽口径早期样富集：", "按平滑肌环与 B 细胞盲划五区，早期样 CD8 在外膜聚集区占 47.9%（vs 非聚集外膜 22.2%、斑块 23.4%），经测序深度匹配与距 B/CD4 >12 µm 防串扰仍稳定。"),
        ("微环境邻近线索：", "同视野置换见早期样 CD8 更靠近 B 细胞（19.1 vs 66.0 µm）及 62 个 IL7 检出基质/内皮候选（93.1 vs 152.6 µm，53 个仅 1 转录本），与新版 C2 参考映射（6/71）方向一致但不互换口径。"),
    ], y=6.06, font_size=9.3)

    # B6: 另 4 套外部冠脉整合与 6 抗流式分选组合
    b6 = prs.slides.add_slide(blank)
    add_header(b6, "另 4 套外部冠脉 RNA 整合与 6 抗候选活细胞分选组合", "Backup 6 / 8", tag="辅证与实验准备", is_backup=True)
    add_text(b6, 0.55, 0.80, 5.95, 0.28, "A. 4 套外部冠脉 RPCA 整合（3,029 纯 CD8）", size=11.0, color=ACCENT, bold=True)
    add_text(b6, 6.75, 0.80, 6.00, 0.28, "B. 待真实流式验证的 6 抗分选组合（数据内模拟）", size=11.0, color=ACCENT, bold=True)
    add_picture_fit(b6, ASSETS["coronary_4"], 0.45, 1.12, 6.05, 4.86)
    add_line(b6, 6.62, 1.00, 0.010, 4.96, RULE)
    add_picture_fit(b6, ASSETS["facs_6ab"], 6.72, 1.12, 6.08, 4.86)
    add_bullets(b6, [
        ("外部存在性（A）：", "另 4 套外部冠脉 RPCA 整合均贡献至低杀伤早期簇 RPCA_C6（197 细胞：76/51/45/25，GZMB 仅 5%），作为跨队列存在性辅证。"),
        ("流式面板准备（B）：", "不含 CD69/CD95 的 6 抗组合（CD127+ CD26+ CD49f+ CD62L+ CCR5− PD-1−）留供者预测 C2 的 AUC = 0.938，需真机实测纯度与回收率。"),
    ], y=6.10, font_size=9.5)

    # B7: 颈动脉配对斑块共享克隆 GZMK 观察
    b7 = prs.slides.add_slide(blank)
    add_header(b7, "外部配对斑块 TCR：共享克隆 CD8 在不稳定区 GZMK 偏低", "Backup 7 / 8", tag="GSE330825 · n=5", is_backup=True)
    add_picture_fit(b7, ASSETS["tcr_gzmk"], 0.42, 0.84, 12.49, 5.10)
    add_bullets(b7, [
        ("区域内同克隆差异：", "5 例颈动脉斑块稳定 vs 不稳定区经等细胞数抽样去偏后，Kitagawa 分解见同克隆成员在不稳定区 GZMK 偏低：细胞加权 5/5 降（t P = 0.0032，控深度 P = 0.088；51 克隆 31↓/8平/12↑；等权 4/5 降）。"),
        ("严格边界：", "该观察来自全部跨区共享 CD8，尚未限定为 C2，未追踪迁入过程，不推论环境因果重塑，作为独立辅助结果保留。"),
    ], y=6.08, font_size=9.5)

    # B8: 40 例 CAD 外周血与症状队列阴性核查
    b8 = prs.slides.add_slide(blank)
    add_header(b8, "临床阴性队列核查：40 例 CAD 外周血（GSE190570）与 6 套 Bulk", "Backup 8 / 8", tag="已完成 · 无稳健关联", is_backup=True)
    add_picture_fit(b8, ASSETS["neg_190570"], 0.38, 0.84, 12.57, 5.08)
    add_bullets(b8, [
        ("40 例 CAD 外周血（C，GSE190570）：", "按 Seurat 默认 margin=1 逐蛋白自然对数 CLR + 2-GMM/阴性对照门控，可比混合板 24 例在全嵌套模型与 12,544 精确置换下，早期 CD127（P = 0.630）与 TSCM 样表型（P = 0.108）均无稳健关联；血液三蛋白门不等同冠脉 C2b。"),
        ("6 套 Bulk 核查：", "6 套公开 Bulk 动脉队列评分（含 GSE21545 log-rank P = 0.936）均未建立稳健关联，提示稀有外膜 C2 信号难以被混合组织 Bulk 或外周血替代。"),
    ], y=6.06, font_size=9.3)

    prs.save(str(OUT_PPTX))
    print(f"[PPTX 9-SLIDE FINAL 20261208] SAVED: {OUT_PPTX} ({OUT_PPTX.stat().st_size:,} bytes, {len(prs.slides)} slides)")


if __name__ == "__main__":
    build_ppt()
