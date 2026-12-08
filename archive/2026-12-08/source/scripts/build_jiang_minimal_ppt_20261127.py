# -*- coding: utf-8 -*-
"""生成面向江老师的极简学术风格（去 AI 味）16:9 汇报 PPT（13 页）。
特点：
1. 纯白底、无暗色 KPI 封面、无彩色胶囊标签、无 AI 总结/警告盒子，图占主画面 75%~85%。
2. 彻底替换旧 28 类 UMAP：用全量修正版八大类 + 40,655 全量 T + C2 高亮 + 15,973 纯 CD8 六态；
   微环境页裁剪掉旧 28 类 UMAP，仅保留 B/C/D/F 面板。
3. 所有原图仅复制裁剪至新目录 slides_assets/（去除冗余大标题避免双重标题与旧AI抬头），不动任何历史封存图件。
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

ROOT = Path(r"C:\Users\CYZ20\Documents\单细胞测序")
OUT_DIR = ROOT / "reports" / "江老师汇报_20261127_极简版"
ASSETS = OUT_DIR / "slides_assets"
OUT_PPTX = OUT_DIR / "冠脉早期记忆样CD8研究进展与方向请示_20261127.pptx"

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

for p in [SRC_NEW01, SRC_NEW02, SRC_NEW03, SRC_FIG01, SRC_FIG10, SRC_FIG03,
          SRC_FIG02, SRC_FIG04, SRC_FIG07, SRC_FIG08, SRC_FIG05]:
    assert p.exists(), f"Missing source image: {p}"

# Clean academic monochrome + subtle deep slate accent palette
FONT = "Microsoft YaHei"
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
BLACK = RGBColor(0x11, 0x18, 0x27)
INK = RGBColor(0x2D, 0x37, 0x48)
MUTED = RGBColor(0x64, 0x74, 0x8B)
ACCENT = RGBColor(0x1E, 0x40, 0x6B)
RULE = RGBColor(0xE2, 0xE8, 0xF0)
ROW_ALT = RGBColor(0xF8, 0xFA, 0xFC)
TBL_HDR = RGBColor(0x1E, 0x3A, 0x5F)

TOTAL_SLIDES = 13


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
    """Crop Fig07 Panels B (26-artery composition), C (incoming -> CD8),
    D (outgoing divergence), F (26-artery donor expression) into a clean 2x2 figure,
    completely dropping the legacy 28-cluster Panel A."""
    im = Image.open(src).convert("RGB")
    arr = np.asarray(im)
    h, w, _ = arr.shape

    # Top row y: 345..1765; Bottom row y: 1990..3420
    # Find exact white boundary between Panel D and Panel E in bottom row (around x=1900..2650)
    bot_slice = arr[1990:3420, :, :]
    col_density = (bot_slice < 245).any(axis=2).mean(axis=0)
    d_split_region = col_density[1950:2650]
    d_end = 1950 + int(np.argmin(d_split_region))
    # Verify Panel B, C, D, F bounds
    pB = tight_trim(im.crop((2850, 345, 4240, 1765)), pad=12)
    pC = tight_trim(im.crop((4250, 345, w, 1765)), pad=12)
    pD = tight_trim(im.crop((0, 1990, d_end, 3420)), pad=12)
    pF = tight_trim(im.crop((4540, 1990, w, 3420)), pad=12)

    # Normalize each row to equal height and assemble clean 2x2 grid
    gap_x = 90
    gap_y = 75

    def scale_to_h(panel: Image.Image, target_h: int) -> Image.Image:
        nw = int(round(panel.width * target_h / panel.height))
        return panel.resize((nw, target_h), Image.Resampling.LANCZOS)

    row_h = 1350
    pB_s = scale_to_h(pB, row_h)
    pC_s = scale_to_h(pC, row_h)
    pD_s = scale_to_h(pD, row_h)
    pF_s = scale_to_h(pF, row_h)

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
    # New full-T UMAP figures: crop off outer banner + bottom footnote rule (keep A/B subtitles & legends)
    out["new01"] = crop_vertical(SRC_NEW01, ASSETS / "s03_coronary_8major_fullT.png", 285, 2212, pad=10)
    out["new02"] = crop_vertical(SRC_NEW02, ASSETS / "s04a_fullT_C2_highlight.png", 435, 2085, pad=10)
    out["new03"] = crop_vertical(SRC_NEW03, ASSETS / "s04b_pureCD8_6states.png", 430, 1826, pad=10)

    # Existing verified result figures: trim ONLY the redundant super-title banner
    out["fig01"] = crop_vertical(SRC_FIG01, ASSETS / "s05_Fig01_C2a_C2b.png", 320, 3218, pad=12)
    out["fig10"] = crop_vertical(SRC_FIG10, ASSETS / "s06_Fig10_v2_RNA_carotid.png", 345, 3260, pad=12)
    out["fig03"] = crop_vertical(SRC_FIG03, ASSETS / "s07_Fig03_4coronary_RPCA.png", 295, 3280, pad=12)
    out["fig02"] = crop_vertical(SRC_FIG02, ASSETS / "s08_Fig02_surface_panel.png", 320, 3210, pad=12)
    out["fig04"] = crop_vertical(SRC_FIG04, ASSETS / "s09_Fig04_v3_TCR_paired.png", 340, 3255, pad=12)
    out["fig07"] = build_fig07_niche_no_old_umap(SRC_FIG07, ASSETS / "s10_Fig07_niche_BCDF.png")
    out["fig08"] = crop_vertical(SRC_FIG08, ASSETS / "s11_Fig08_v3_regulons.png", 310, 3315, pad=12)
    out["fig05"] = crop_vertical(SRC_FIG05, ASSETS / "s12_Fig05_v4_clinical.png", 340, 3305, pad=12)
    return out


# ---------------- PPT Helpers (Ultra-clean academic style) ----------------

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
    """Minimalist lab-meeting header: pure white canvas, single clean title, thin hairline."""
    set_white_bg(slide)
    add_text(slide, 0.55, 0.24, 11.4, 0.44, title, size=19.5, color=BLACK, bold=True, valign=MSO_ANCHOR.MIDDLE)
    if subtitle:
        add_text(slide, 11.1, 0.28, 1.68, 0.34, subtitle, size=10.0, color=MUTED,
                 align=PP_ALIGN.RIGHT, valign=MSO_ANCHOR.MIDDLE)
    add_line(slide, 0.55, 0.74, 12.23, 0.014, RULE)
    # Discreet page number at bottom right
    add_text(slide, 11.6, 7.12, 1.18, 0.24, f"{page_num} / {TOTAL_SLIDES}",
             size=9.5, color=MUTED, align=PP_ALIGN.RIGHT)


def add_bottom_facts(slide, lines, y=6.28):
    """Subtle bottom data strip: 2-3 ultra-short plain factual lines, zero boxes/commentary."""
    add_line(slide, 0.55, y - 0.08, 12.23, 0.010, RULE)
    tb = slide.shapes.add_textbox(Inches(0.55), Inches(y), Inches(12.23), Inches(0.84))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = Inches(0.01)
    for i, line in enumerate(lines):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.line_spacing = 1.22
        p.space_after = Pt(2.5)
        enable_cjk_kinsoku(p)
        style_run(p.add_run(), "• ", size=10.8, color=ACCENT, bold=True)
        style_run(p.add_run(), line, size=10.8, color=INK, bold=False)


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


def style_table(tbl, rows, col_widths, font_size=10.5, header_size=11.0):
    for ci, cw in enumerate(col_widths):
        tbl.columns[ci].width = Inches(cw)
    for ri, row in enumerate(rows):
        for ci, val in enumerate(row):
            cell = tbl.cell(ri, ci)
            cell.vertical_anchor = MSO_ANCHOR.MIDDLE
            cell.margin_left = Inches(0.10)
            cell.margin_right = Inches(0.10)
            cell.margin_top = Inches(0.06)
            cell.margin_bottom = Inches(0.06)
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
                p.line_spacing = 1.18
                enable_cjk_kinsoku(p)
                style_run(
                    p.add_run(),
                    line,
                    size=header_size if ri == 0 else font_size,
                    color=WHITE if ri == 0 else (BLACK if ci == 0 else INK),
                    bold=(ri == 0 or ci == 0),
                )


def build():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    assets = prepare_assets()

    prs = Presentation()
    prs.slide_width = Inches(13.333)
    prs.slide_height = Inches(7.5)
    blank = prs.slide_layouts[6]

    # =========================================================================
    # Slide 1: Minimalist Academic Cover (Pure white, zero KPI boxes)
    # =========================================================================
    s1 = prs.slides.add_slide(blank)
    set_white_bg(s1)
    add_line(s1, 0.85, 2.05, 0.07, 2.35, ACCENT)
    add_text(s1, 1.18, 2.00, 10.8, 1.55,
             "人冠状动脉早期记忆样 CD8 T 细胞的\n表型异质性与跨血管队列验证",
             size=33, color=BLACK, bold=True, line_spacing=1.22)
    add_text(s1, 1.18, 3.72, 9.8, 0.65,
             "课题阶段进展汇报与下一步研究方向请示",
             size=17, color=MUTED)
    add_line(s1, 1.18, 5.20, 10.6, 0.012, RULE)
    add_text(s1, 1.18, 5.42, 10.6, 0.95,
             "主队列：GSE314596 人冠状动脉血管壁（26 份样本，150,339 细胞，RNA + 表面蛋白）\n"
             "外部对照：另 4 套纯冠脉壁/斑块 RNA、2 套人颈动脉斑块、1 例主动脉夹层 TCR\n"
             "汇报日期：2026 年 11 月 27 日",
             size=12, color=MUTED, line_spacing=1.45)
    set_notes(s1,
        "江老师您好，今天向您汇报目前人冠状动脉早期记忆样 CD8 T 细胞这一阶段的进展，并在最后列出 4 个下一步可选方向，请您帮忙把关定夺。"
        "一句话先交代目前拿到的主要结果：我们参照罗论文的思路，在 26 份人冠脉样本里找到了跨供者稳定存在的早期记忆样 CD8 群（C2）；"
        "在群内用 CD69 和 CD95 表面蛋白分出了 RNA 较难精确识别的亚群（C2b）；外部颈动脉队列重复了部分早期记忆蛋白表型。")

    # =========================================================================
    # Slide 2: Background & Datasets
    # =========================================================================
    s2 = prs.slides.add_slide(blank)
    add_header_clean(s2, "研究背景与所用公开数据集", 2)

    add_text(s2, 0.55, 0.94, 12.23, 1.05,
             "背景问题：罗论文在人颈动脉斑块（图 3.11）按 TCF7/CCR7/SELL/CD44 识别出早期记忆样 CD8 候选群，但在人冠脉（图 3.12）未见明显对应群。\n"
             "本阶段围绕三个问题展开：① 26 份人冠脉数据中能否稳定找到该群（C2）；② C2 内部是否存在可重复的表面蛋白异质性（C2b）及 RNA 识别能力如何；"
             "③ 哪些特征能在其他冠脉、颈动脉及主动脉数据中重复。",
             size=12.2, color=INK, line_spacing=1.35)

    rows_data = [
        ["数据集与取材部位", "样本与纯 CD8 规模", "测序模态", "本研究用途"],
        ["GSE314596\n人冠脉血管壁（含外膜）", "26 份样本（5 供体 / 9 非缺血 / 12 缺血心衰）\n全组织 150,339；纯 CD8 15,973（蛋白质控后）",
         "scRNA-seq +\n200+ 表面蛋白", "全组织与 T 细胞分层图谱、识别 C2、蛋白细分 C2b、评估 41 基因 RNA 模型、筛选表面抗体、微环境与临床探索"],
        ["GSE198750 / 184073 /\n131778 / 317680（纯冠脉）", "4 套独立人冠脉壁/斑块合并\n纯 CD8 共 3,029 个细胞",
         "scRNA-seq", "外部冠脉跨平台整合（RPCA vs Harmony）与方法敏感性核查"],
        ["GSE159677 & GSE253902\n人颈动脉斑块", "GSE159677：3 例斑块核心 vs 邻近血管\nGSE253902：6 例颈动脉斑块（1,326 纯 CD8）",
         "scRNA-seq +\n表面蛋白（6 例）", "前者补做原队列分区配对；后者复用冠脉模型权重检验独立表面蛋白相对差异"],
        ["GSE222318\n升主动脉夹层（非斑块）", "单份病变组织（N=1）\n带配对双链 TCR 的纯 CD8 共 737 个",
         "scRNA-seq +\nscTCR-seq", "观察同一克隆内是否同时出现早期记忆态与杀伤态（不外推粥样硬化分化方向）"],
    ]
    tbl_s2 = s2.shapes.add_table(5, 4, Inches(0.55), Inches(2.15), Inches(12.23), Inches(4.55)).table
    style_table(tbl_s2, rows_data, [2.55, 3.65, 1.63, 4.40], font_size=10.8, header_size=11.5)

    set_notes(s2,
        "先交代背景和四类公开数据的取材与角色。主队列 GSE314596 是 26 份带外膜的人冠脉血管壁，同时测了 RNA 和 200 多种表面蛋白。"
        "外部对照包含另 4 套纯冠脉壁/斑块 RNA、2 套人颈动脉斑块（其中 GSE253902 有 6 例表面蛋白）和 1 例带双链 TCR 的升主动脉夹层样本。")

    # =========================================================================
    # Slide 3: NEW Layered UMAP — Whole Coronary 8 Major + Full 40,655 T States
    # =========================================================================
    s3 = prs.slides.add_slide(blank)
    add_header_clean(s3, "人冠脉全组织八大类与全量 T 细胞状态分布", 3, subtitle="GSE314596")
    add_picture_fit(s3, assets["new01"], 0.45, 0.84, 12.43, 5.26)
    add_bottom_facts(s3, [
        "左图（A）：150,339 个冠脉细胞归并为 8 个大类（WNN 坐标，分层绘出 41,285 点），T 细胞共 41,110 个，大类边界清楚。",
        "右图（B）：40,655 / 41,110（98.9%）个 T 细胞无下采样全量绘入（T 细胞独立 RNA Harmony 坐标），目标群 C2 占 5.3%（2,153 个），亚型未定 T 细胞占 6.2%（2,555 个）。",
    ])
    set_notes(s3,
        "按分层思路先看全组织大类，再看 T 细胞内部。左图把 15 万细胞归成 8 个大类，T 细胞 41,110 个单独成群。"
        "右图把可匹配的 40,655 个 T 细胞全量画出来不做抽样，避免比例失真：常规 CD4 占上半区，GZMK+ 过渡态 CD8 占下半区，红色目标群 C2 占 5.3%，主要落在右上缘。"
        "如果老师问‘红色 C2 怎么和蓝色 CD4 挨在一起’，直接解释：图 B 是纯 RNA 坐标，这些红点 100% 检出 CD8A/B、0% 检出 CD4，但早期记忆 CD8 和静息 CD4 共享 TCF7/LEF1/CCR7/IL7R 一整套记忆基因，纯 RNA 图上天然重叠——这正是下一页要先用蛋白纯化 CD8 的原因。")

    # =========================================================================
    # Slide 4: NEW Side-by-Side — C2 Highlight in Full T + Pure CD8 6 States
    # =========================================================================
    s4 = prs.slides.add_slide(blank)
    add_header_clean(s4, "全 T 图中 C2 分布与蛋白纯化后 CD8 六种状态", 4, subtitle="GSE314596")

    add_text(s4, 0.55, 0.84, 5.90, 0.30, "A. 全量 T 细胞 RNA 图中 C2 的位置（40,655 点）", size=12.0, color=ACCENT, bold=True)
    add_text(s4, 6.80, 0.84, 5.98, 0.30, "B. 蛋白质控后 15,973 个纯 CD8 的六种状态", size=12.0, color=ACCENT, bold=True)

    add_picture_fit(s4, assets["new02"], 0.48, 1.18, 6.02, 4.92)
    add_line(s4, 6.64, 1.05, 0.010, 5.00, RULE)
    add_picture_fit(s4, assets["new03"], 6.78, 1.18, 6.06, 4.92)

    add_bottom_facts(s4, [
        "左图（A）：C2（2,153 个）80.9% 位于全 T 地图上半区，因与静息 CD4 共享 TCF7/LEF1/CCR7/IL7R 转录程序而在纯 RNA 图中重叠（红点 CD8A/B RNA 100% 阳性、CD4 0%）。",
        "右图（B）：结合 CD4/CD8 蛋白纯化为 15,973 个纯 CD8 后，C2 完整聚于左上角，进一步按 CD69、CD95 表面蛋白拆为 C2a（1,449）与 C2b（704）。",
    ])
    set_notes(s4,
        "这一页把从全 T 到纯 CD8 的过渡交代清楚。左边把其余 3.85 万个 T 细胞压灰，能看清 C2 集中在右上缘；"
        "右边剥离 CD4 后，15,973 个纯 CD8 单独画 RNA UMAP，C2 清楚聚在左上角。同时肉眼能看到浅粉 C2a 和深红 C2b 在 RNA 坐标里相互穿插，因为它们是靠 CD69 和 CD95 表面蛋白区分的。")

    # =========================================================================
    # Slide 5: C2 Protein Subtyping (C2a vs C2b) & Independent CD45RO Validation
    # =========================================================================
    s5 = prs.slides.add_slide(blank)
    add_header_clean(s5, "C2 内部蛋白异质性：CD69⁺CD95⁺ 亚群（C2b）具独立记忆蛋白特征", 5, subtitle="GSE314596")
    add_picture_fit(s5, assets["fig01"], 0.45, 0.84, 12.43, 5.26)
    add_bottom_facts(s5, [
        "蛋白门控剔除 684 个隐匿 CD4 混杂后保留 15,973 纯 CD8（C2 = 2,153，26/26 供者检出）；按 CD69、CD95 双高划出 C2b（704，26/26 供者均有），C2a（1,449）含 750 双低 + 699 单阳。",
        "未参与分组的记忆蛋白 CD45RO 在 20 / 21 例可配对供者中均为 C2b 更高；供者内拟时序呈 C2a < C2b（22/23）< GZMK⁺（23/23）< PRF1⁺（20/20）。",
    ])
    set_notes(s5,
        "这是本阶段最扎实的核心结果。A 图展示蛋白纯化去掉 684 个隐匿 CD4 混杂；B 图在纯 C2 中按 CD69 和 CD95 表面蛋白分出 704 个双阳 C2b；"
        "C 图热图可以看到完全没参与分组的 CD45RO 蛋白在 20/21 个供者里都是 C2b 更高，同时 CD127、CD26、CD49f 保持高水平。"
        "注意口头说明：C2b 的 TCF7 RNA 检出率 60.1% 略低于 C2a 的 67.2%，所以定名为“记忆及驻留相关蛋白表型亚群”，不夸大成干性最强。")

    # =========================================================================
    # Slide 6: 41-Gene RNA Surrogate Benchmark & Carotid Independent Protein Check
    # =========================================================================
    s6 = prs.slides.add_slide(blank)
    add_header_clean(s6, "41 基因 RNA 模型实测表现与 6 例颈动脉独立蛋白比较", 6, subtitle="冠脉 + 颈动脉")
    add_picture_fit(s6, assets["fig10"], 0.45, 0.84, 12.43, 5.26)
    add_bottom_facts(s6, [
        "冠脉留一验证（A–B）：41 基因模型认 C2 命中 82.1%、找回 80.7%；认 C2b 命中 24.1%（472/1,956）、找回 67.0%，C2 内 AUC = 0.701。",
        "6 例颈动脉（C–D）：固定权重各患者内取前 10%（136 细胞），6/6 呈 CD127↑/CD26↑/CCR5↓（对应基因未入模）；CD69 非零仅 23.3%。",
    ])
    set_notes(s6,
        "这一页回答两个问题：没有蛋白时 RNA 能认到什么程度？其他血管能不能重复？"
        "在 26 份冠脉留一验证里，41 基因模型认整个 C2 命中率 82.1%、找回 80.7%；但要在全 CD8 里挑 C2b，命中率是 24.1%、找回 67%，最常混进同一大簇的 C2a（已知属于 C2 后折外 AUC 0.701），说明蛋白测量有明确增益。"
        "外部 6 例颈动脉里，复用冠脉权重按患者内前 10% 分组，6/6 例都是 CD127 更高、CD26 更高、CCR5 更低；而颈动脉 CD69 蛋白检出很稀疏（仅 23.3% 非零），所以只报跨血管重复了部分早期记忆蛋白特征，不下颈动脉 C2b 比例结论。")

    # =========================================================================
    # Slide 7: 4 External Pure Coronary RNA Cohorts
    # =========================================================================
    s7 = prs.slides.add_slide(blank)
    add_header_clean(s7, "另 4 套纯冠脉壁 / 斑块 RNA 整合验证（3,029 纯 CD8）", 7, subtitle="4 套外部冠脉")
    add_picture_fit(s7, assets["fig03"], 0.45, 0.84, 12.43, 5.26)
    add_bottom_facts(s7, [
        "4 套独立冠脉共 3,029 纯 CD8：改用 Seurat RPCA 后跨队列混合熵 0.07 → 0.51，共同贡献至低杀伤簇 RPCA_C6（197 细胞：76/51/45/25，GZMB 5%）。",
        "方法敏感性：197 细胞用罗方法迁移回查，76 归早期记忆样、89 归 GZMK⁺、32 归杀伤态；GSE184073 急/稳斑块每组仅 1 混池，仅作描述。",
    ])
    set_notes(s7,
        "在另外 4 套独立的纯冠脉壁/斑块 RNA 数据里，直接 Harmony 会按平台割裂，改用 RPCA 后 4 套来源共同聚出 197 个低杀伤早期记忆样细胞 RPCA_C6。"
        "我们也诚实检查了方法敏感性，换方法后大约四成仍落早期记忆、四成半归到 GZMK+ 过渡态，说明信号存在但边界对整合方法敏感。")

    # =========================================================================
    # Slide 8: Live-Cell Surface Antibody Panel
    # =========================================================================
    s8 = prs.slides.add_slide(blank)
    add_header_clean(s8, "面向活细胞分选的表面抗体组合筛选", 8, subtitle="冠脉 + 颈动脉")
    add_picture_fit(s8, assets["fig02"], 0.45, 0.84, 12.43, 5.26)
    add_bottom_facts(s8, [
        "不含 CD69/CD95 的 6 抗组合（CD127⁺ CD26⁺ CD49f⁺ CD62L⁺ CCR5⁻ PD-1⁻）在冠脉全 CD8 中留一识别 C2 的 AUC = 0.938。",
        "在 C2 内部区分 C2b 与其余 C2：仅用上述 6 个不参与定义的抗体留一 AUROC = 0.789（AUPRC = 0.620）；加回定义门 CD69、CD95 后为 0.970。",
    ])
    set_notes(s8,
        "因为 TCF7 是核内转录因子，如果要分选活细胞做功能实验，需要表面抗体组合。"
        "不用 CD69/CD95 时，6 个表面抗体在全 CD8 里认 C2 的留一 AUC 为 0.938，在 C2 内部独立区分 C2b 的 AUC 为 0.789；加上 CD69/CD95 则是重建原定义门（0.970）。"
        "后续如果做临床新鲜标本流式分选，可以直接以此作为候选面板。")

    # =========================================================================
    # Slide 9: Carotid Paired Core vs Adjacent & Aortic Dissection TCR Sharing
    # =========================================================================
    s9 = prs.slides.add_slide(blank)
    add_header_clean(s9, "颈动脉斑块分区配对与主动脉夹层 TCR 克隆跨态共享", 9, subtitle="跨血管旁证")
    add_picture_fit(s9, assets["fig04"], 0.45, 0.84, 12.43, 5.26)
    add_bottom_facts(s9, [
        "颈动脉分区配对（GSE159677，3 例同体，D–E）：钙化斑块核心 CD8 的 TCF7 检出率均高于自身邻近血管壁（7.0 vs 3.3%、9.3 vs 8.6%、15.6 vs 11.2%）。",
        "主动脉夹层 TCR（GSE222318，N=1，737 纯 CD8，A–C）：47/56 扩增克隆跨态共享（STARTRAC = 0.311；置换期望 53.75，P = 0.967，仅观察到共享）。",
    ])
    set_notes(s9,
        "这里补充两项较窄范围的旁证：下方 GSE159677 是罗论文图 3.11 已用队列，我们补做同体斑块核心对比邻近血管，3 人均为斑块核心 TCF7 更高（但单基因 TCF7 不能直接换算为 C2b）。"
        "上方 GSE222318 来自主动脉夹层研究（非粥样硬化斑块），实测 47/56 个扩增克隆跨态共享，但置换检验 P=0.967 不构成富集，仅说明观察到同克隆跨态共存，不推断斑块内分化方向。")

    # =========================================================================
    # Slide 10: Microenvironment Candidate Niche (CLEAN B/C/D/F — NO OLD 28-UMAP)
    # =========================================================================
    s10 = prs.slides.add_slide(blank)
    add_header_clean(s10, "全冠脉 15 万细胞微环境构成与候选配受体信号", 10, subtitle="GSE314596")
    add_picture_fit(s10, assets["fig07"], 0.45, 0.84, 12.43, 5.26)
    add_bottom_facts(s10, [
        "输入信号候选（图 C）：淋巴管内皮、成纤维细胞与血管内皮高表达 IL7、CCL21、CXCL12 及层粘连蛋白，与 C2b 受体配对（在 20–26/26 例动脉中检出）。",
        "输出信号分化（图 D、F）：C2b 偏好表达 FLT3L、CD40LG、XCL1 指向 cDC1，而终末杀伤 CD8 转向 IFNG、CCL5 指向巨噬细胞（纯转录候选线索，空间接触待切片验证）。",
    ])
    set_notes(s10,
        "把 C2b 放回 150,339 个全冠脉细胞生态里看通讯候选（这里已去掉旧版 28 类 UMAP，只展示构成与互作热图）。"
        "C 图提示淋巴管内皮和成纤维细胞表达 IL-7、CCL21、CXCL12；D 图提示 C2b 输出偏向树突状细胞 cDC1（FLT3L、CD40LG、XCL1），与杀伤态指向巨噬细胞明显不同。后续若做免疫荧光，可以把 cDC1 或淋巴管内皮作为共染候选。")

    # =========================================================================
    # Slide 11: Upstream TF Regulon Trends
    # =========================================================================
    s11 = prs.slides.add_slide(blank)
    add_header_clean(s11, "跨血管队列的上游转录因子调控子趋势", 11, subtitle="DoRothEA ULM")
    add_picture_fit(s11, assets["fig08"], 0.45, 0.84, 12.43, 5.26)
    add_bottom_facts(s11, [
        "冠脉 6 态（图 A–C）：沿 C2a → C2b → GZMK⁺ → PRF1⁺ 轴线，FOXO1、MYC、LEF1、RUNX3 活性递减，IRF1、TBX21、PRDM1 递升；另 4 套纯冠脉方向一致（图 E）。",
        "6 例颈动脉斑块配对验证（图 F）：大方向一致，271 项多重校正后仅 RUNX3 达 FDR < 0.05（FDR = 0.018）。",
    ])
    set_notes(s11,
        "上游转录因子推算显示，存活记忆相关调控子 FOXO1、MYC、LEF1、RUNX3 随分化下降，促炎杀伤调控子 IRF1、TBX21、PRDM1 上升。"
        "外部 6 例颈动脉严格多重校正后只有 RUNX3 过 0.05。这类调控子推断属于候选机制线索，未证实因果开关。")

    # =========================================================================
    # Slide 12: Exploratory Clinical Clues
    # =========================================================================
    s12 = prs.slides.add_slide(blank)
    add_header_clean(s12, "临床分组与代谢通路的探索性分析", 12, subtitle="GSE314596")
    add_picture_fit(s12, assets["fig05"], 0.45, 0.84, 12.43, 5.26)
    add_bottom_facts(s12, [
        "供体（5）、非缺血（9）、缺血心衰（12）三组 C2 中位占比 11.8% / 14.4% / 10.7%（P = 0.921）；心衰 C2b CD127 低于供体（n=4，心衰内与 LVEF r = 0.062）。",
        "心衰内既往心梗与 OXPHOS 评分呈负向趋势，剔除 4 份无法唯一匹配样本后仅余 4 例心梗（C2 / C2b 校正 P = 0.056 / 0.160），仅作探索线索。",
    ])
    set_notes(s12,
        "临床部分目前定位为探索性线索。三组 C2 比例没有检出差异（P=0.921）；CD127 在心衰和对照间有差异但对照仅 4 例且心衰内和射血分数几乎无相关；"
        "既往心梗和氧化磷酸化评分方向向下，但剔除 4 例临床表无法唯一匹配的样本后只剩 4 名心梗患者，样本量不足以下定论。")

    # =========================================================================
    # Slide 13: Next-Step Directions for Prof. Jiang to Choose
    # =========================================================================
    s13 = prs.slides.add_slide(blank)
    add_header_clean(s13, "阶段现状与下一步备选方向（请江老师指导选择）", 13)

    add_text(s13, 0.55, 0.94, 12.23, 0.78,
             "已明确：人冠脉稳定检出 C2（26/26），CD69/CD95 拆出独立 CD45RO 更高的 C2b（20/21）；41 基因认 C2 82.1% / C2b 24.1%；颈动脉 6/6 重复 CD127↑/CD26↑/CCR5↓。\n"
             "当前缺口：① 细胞在血管壁的具体空间层位（斑块核心 vs 外膜）；② C2b 与临床结局/斑块易损性的明确关联；③ 组织驻留与分化功能的实验验证。",
             size=11.4, color=INK, line_spacing=1.38)

    dir_rows = [
        ["备选方向", "主要推进内容", "解决的短板", "预期周期与条件"],
        ["方向一\n纯生信补齐，尽快成稿",
         "补公开人斑块空间转录组（查外膜/斑块层位及 IL7/CCL21 生态位）+ 带 scTCR 的斑块 CD8 数据（核查 C2 与 GZMK⁺ 克隆演化关系）。",
         "补齐空间层位与谱系线索，形成完整纯多组学故事。",
         "1–2 个月出初稿\n无需湿实验；缺少功能因果验证"],
        ["方向二\n轻度临床标本验证\n（免疫荧光 / 流式）",
         "用人冠脉或颈动脉斑块切片做 4–5 色免疫荧光（CD8/TCF7/CD69/CD95，可选加 cDC1/淋巴管标志）；若有鲜样，用筛选的 6+2 抗体做流式核实比例。",
         "直接实锤空间定位与蛋白双阳亚群（同时补足颈动脉 CD69 测序稀疏短板）。",
         "2–4 个月\n需少量人斑块切片或临床鲜样"],
        ["方向三\n临床大队列易损性关联",
         "将 41 基因 C2 特征迁移至公开人冠脉/颈动脉大样本 Bulk 临床队列（稳定 vs 易损斑块、有症状 vs 无症状），检验与缺血事件/斑块稳定性的关联。",
         "打通细胞表型与临床终点的联系（可单做，也可与方向一或二组合）。",
         "1–2 个月\n纯计算分析，衔接临床问题直接"],
        ["方向四\n小鼠模型深挖机制功能",
         "在动脉粥样硬化小鼠模型（ApoE⁻/⁻ 或 Ldlr⁻/⁻）中确认对应亚群，围绕维持驻留或向效应转化的关键通路（如 IL-7R/CD95 或 RUNX3 轴）做功能干预。",
         "直接回答该亚群对斑块进展是保护还是促炎的因果机制。",
         "半年以上\n需动物实验平台与较长周期"],
    ]
    tbl_s13 = s13.shapes.add_table(5, 4, Inches(0.55), Inches(1.90), Inches(12.23), Inches(4.90)).table
    style_table(tbl_s13, dir_rows, [2.15, 4.78, 2.85, 2.45], font_size=10.6, header_size=11.3)

    set_notes(s13,
        "江老师，以上就是目前已经收口的全部数据分析结果。当前核心缺口主要是空间定位、明确临床关联和功能验证。"
        "我整理了四个推进方向：纯生信补空间和 TCR 尽快成稿、补一组人斑块多色免疫荧光或流式、拓大样本临床队列看易损斑块关联，或者上小鼠模型深挖功能机制。"
        "想请您结合咱们课题组的条件和这篇文章的目标定位，帮我定一下优先往哪个方向推进？谢谢老师！")

    prs.save(str(OUT_PPTX))
    print(f"SAVED CLEAN PPTX: {OUT_PPTX} ({OUT_PPTX.stat().st_size:,} bytes, {len(prs.slides)} slides)")


if __name__ == "__main__":
    build()
