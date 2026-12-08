# -*- coding: utf-8 -*-
"""生成给导师审阅的最终版 Word 文档：
1. 前 2 页：人话版课题总体简介 + 本轮刚解决的 5 项关键复核勘误 + 请老师定夺的 3 件事
2. 后 13 页（严格一页对应一页 PPT）：高清嵌入终版 13 页 PPT 截图 + 本页核心结论 + 看图指引 + 严谨边界与答问要点
"""

from pathlib import Path
from docx import Document
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_ALIGN_VERTICAL
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement, parse_xml
from docx.oxml.ns import nsdecls, qn
from docx.shared import Cm, Pt, RGBColor

ROOT = Path(r"C:\Users\CYZ20\Documents\单细胞测序")
SLIDE_IMG_DIR = Path(r"C:\Users\CYZ20\.gemini\antigravity\brain\e976cc05-6184-4749-9a40-a49c05dc7bd9\scratch\ppt_preview_ready13")
OUT_DIR = ROOT / "reports" / "给老师检查的阶段汇报_20261124"
OUT_DOCX = OUT_DIR / "导师审阅版_人冠脉早期记忆样CD8细胞阶段进展简介与PPT逐页说明_最终版.docx"

FONT_NAME = "Microsoft YaHei"
NAVY = RGBColor(0x10, 0x2A, 0x43)
TEAL = RGBColor(0x0D, 0x73, 0x77)
AMBER = RGBColor(0xB4, 0x53, 0x09)
INK = RGBColor(0x1F, 0x29, 0x37)
MUTED = RGBColor(0x64, 0x74, 0x8B)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)


def set_run_font(run, size_pt=10.0, color=INK, bold=False):
    run.font.name = FONT_NAME
    run.font.size = Pt(size_pt)
    run.font.bold = bold
    run.font.color.rgb = color
    rPr = run._r.get_or_add_rPr()
    rFonts = rPr.find(qn("w:rFonts"))
    if rFonts is None:
        rFonts = OxmlElement("w:rFonts")
        rPr.insert(0, rFonts)
    rFonts.set(qn("w:ascii"), FONT_NAME)
    rFonts.set(qn("w:hAnsi"), FONT_NAME)
    rFonts.set(qn("w:eastAsia"), FONT_NAME)
    rFonts.set(qn("w:cs"), FONT_NAME)


def set_cell_shading(cell, fill_hex: str):
    tcPr = cell._tc.get_or_add_tcPr()
    shd = parse_xml(f'<w:shd {nsdecls("w")} w:fill="{fill_hex}"/>')
    tcPr.append(shd)


def set_cell_margins(cell, top=80, bottom=80, left=130, right=130):
    tcPr = cell._tc.get_or_add_tcPr()
    tcMar = parse_xml(
        f'<w:tcMar {nsdecls("w")}>'
        f'<w:top w:w="{top}" w:type="dxa"/>'
        f'<w:bottom w:w="{bottom}" w:type="dxa"/>'
        f'<w:left w:w="{left}" w:type="dxa"/>'
        f'<w:right w:w="{right}" w:type="dxa"/>'
        f'</w:tcMar>'
    )
    tcPr.append(tcMar)


def set_table_borders(table, color="CBD5E1", sz="4"):
    tblPr = table._tbl.tblPr
    borders = parse_xml(
        f'<w:tblBorders {nsdecls("w")}>'
        f'<w:top w:val="single" w:sz="{sz}" w:space="0" w:color="{color}"/>'
        f'<w:left w:val="single" w:sz="{sz}" w:space="0" w:color="{color}"/>'
        f'<w:bottom w:val="single" w:sz="{sz}" w:space="0" w:color="{color}"/>'
        f'<w:right w:val="single" w:sz="{sz}" w:space="0" w:color="{color}"/>'
        f'<w:insideH w:val="single" w:sz="{sz}" w:space="0" w:color="{color}"/>'
        f'<w:insideV w:val="single" w:sz="{sz}" w:space="0" w:color="{color}"/>'
        f'</w:tblBorders>'
    )
    tblPr.append(borders)


def set_cell_left_accent_border(cell, accent_hex="0D7377", border_hex="CBD5E1"):
    tcPr = cell._tc.get_or_add_tcPr()
    borders = parse_xml(
        f'<w:tcBorders {nsdecls("w")}>'
        f'<w:top w:val="single" w:sz="4" w:space="0" w:color="{border_hex}"/>'
        f'<w:left w:val="single" w:sz="24" w:space="0" w:color="{accent_hex}"/>'
        f'<w:bottom w:val="single" w:sz="4" w:space="0" w:color="{border_hex}"/>'
        f'<w:right w:val="single" w:sz="4" w:space="0" w:color="{border_hex}"/>'
        f'</w:tcBorders>'
    )
    tcPr.append(borders)


def add_page_number_field(paragraph):
    r1 = paragraph.add_run("第 ")
    set_run_font(r1, 8.5, MUTED)
    fld1 = OxmlElement("w:fldChar")
    fld1.set(qn("w:fldCharType"), "begin")
    instr = OxmlElement("w:instrText")
    instr.set(qn("xml:space"), "preserve")
    instr.text = " PAGE "
    fld2 = OxmlElement("w:fldChar")
    fld2.set(qn("w:fldCharType"), "end")
    r_pg = paragraph.add_run()
    set_run_font(r_pg, 8.5, MUTED, bold=True)
    r_pg._r.append(fld1)
    r_pg._r.append(instr)
    r_pg._r.append(fld2)
    r2 = paragraph.add_run(" 页")
    set_run_font(r2, 8.5, MUTED)


def add_section_heading(doc, text, space_before=10, space_after=4):
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(space_before)
    p.paragraph_format.space_after = Pt(space_after)
    p.paragraph_format.keep_with_next = True
    pPr = p._p.get_or_add_pPr()
    pBdr = parse_xml(f'<w:pBdr {nsdecls("w")}><w:bottom w:val="single" w:sz="8" w:space="3" w:color="0D7377"/></w:pBdr>')
    pPr.append(pBdr)
    r = p.add_run(text)
    set_run_font(r, 12.5, NAVY, bold=True)
    return p


def add_callout_box(doc, title, body_lines, fill_hex="ECFDF5", accent_hex="0D7377", border_hex="99F6E4", title_color=TEAL):
    tbl = doc.add_table(rows=1, cols=1)
    tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    tbl.autofit = False
    cell = tbl.cell(0, 0)
    cell.width = Cm(16.6)
    set_cell_shading(cell, fill_hex)
    set_cell_left_accent_border(cell, accent_hex=accent_hex, border_hex=border_hex)
    set_cell_margins(cell, top=90, bottom=90, left=160, right=150)

    p0 = cell.paragraphs[0]
    p0.paragraph_format.space_before = Pt(0)
    p0.paragraph_format.space_after = Pt(3)
    p0.paragraph_format.line_spacing = 1.22
    r0 = p0.add_run(title)
    set_run_font(r0, 10.2, title_color, bold=True)

    for idx, line in enumerate(body_lines):
        p = cell.add_paragraph()
        p.paragraph_format.space_before = Pt(0)
        p.paragraph_format.space_after = Pt(2 if idx < len(body_lines) - 1 else 0)
        p.paragraph_format.line_spacing = 1.24
        if isinstance(line, tuple):
            lead, rest = line
            r1 = p.add_run(lead)
            set_run_font(r1, 9.6, NAVY, bold=True)
            r2 = p.add_run(rest)
            set_run_font(r2, 9.6, INK)
        else:
            r = p.add_run(line)
            set_run_font(r, 9.6, INK)

    sp = doc.add_paragraph()
    sp.paragraph_format.space_before = Pt(0)
    sp.paragraph_format.space_after = Pt(4)


def add_bullet_list(doc, items, size_pt=9.6, space_after=3.5):
    for item in items:
        p = doc.add_paragraph()
        p.paragraph_format.left_indent = Cm(0.45)
        p.paragraph_format.first_line_indent = Cm(-0.32)
        p.paragraph_format.space_before = Pt(0)
        p.paragraph_format.space_after = Pt(space_after)
        p.paragraph_format.line_spacing = 1.24
        rd = p.add_run("▪ ")
        set_run_font(rd, size_pt, TEAL, bold=True)
        if isinstance(item, tuple):
            lead, rest = item
            r1 = p.add_run(lead)
            set_run_font(r1, size_pt, NAVY, bold=True)
            r2 = p.add_run(rest)
            set_run_font(r2, size_pt, INK)
        else:
            r = p.add_run(item)
            set_run_font(r, size_pt, INK)


def build_doc():
    doc = Document()

    # Configure A4 margins
    sec = doc.sections[0]
    sec.page_width = Cm(21.0)
    sec.page_height = Cm(29.7)
    sec.top_margin = Cm(1.75)
    sec.bottom_margin = Cm(1.70)
    sec.left_margin = Cm(2.15)
    sec.right_margin = Cm(2.15)
    sec.different_first_page_header_footer = True

    # Running header & footer (from page 2 onward)
    hdr_p = sec.header.paragraphs[0]
    hdr_p.alignment = WD_ALIGN_PARAGRAPH.RIGHT
    rh = hdr_p.add_run("课题阶段进展简介与 PPT 逐页说明（导师审阅最终版 · 2026-11-25）")
    set_run_font(rh, 8.5, MUTED)

    ftr_p = sec.footer.paragraphs[0]
    ftr_p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    add_page_number_field(ftr_p)

    # =========================================================================
    # PAGE 1: Executive Overview (Brief Version for Advisor)
    # =========================================================================
    # Title banner table
    btbl = doc.add_table(rows=1, cols=1)
    btbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    btbl.autofit = False
    bcell = btbl.cell(0, 0)
    bcell.width = Cm(16.7)
    set_cell_shading(bcell, "102A43")
    set_cell_margins(bcell, top=150, bottom=140, left=200, right=180)
    bp1 = bcell.paragraphs[0]
    bp1.paragraph_format.space_before = Pt(0)
    bp1.paragraph_format.space_after = Pt(4)
    rb1 = bp1.add_run("人冠状动脉早期记忆样 CD8 T 细胞的表型异质性研究")
    set_run_font(rb1, 16.5, WHITE, bold=True)
    bp2 = bcell.add_paragraph()
    bp2.paragraph_format.space_before = Pt(0)
    bp2.paragraph_format.space_after = Pt(0)
    rb2 = bp2.add_run("课题阶段进展简介、关键勘误说明与 13 页 PPT 逐页解读（导师审阅最终版 · 2026 年 11 月）")
    set_run_font(rb2, 9.8, RGBColor(0xCB, 0xD5, 0xE1))

    sp0 = doc.add_paragraph()
    sp0.paragraph_format.space_before = Pt(0)
    sp0.paragraph_format.space_after = Pt(4)

    # Golden one-sentence takeaway
    add_callout_box(
        doc,
        "一句话汇报给老师的核心结论",
        [
            "“我们参照罗论文，在人冠脉找到了跨供者可重复的早期记忆样 CD8 群（C2）；群内还能用表面蛋白分出一支 RNA 较难精确识别的亚群（C2b）。其他血管重复了部分早期记忆特征，完整亚群及其功能仍需验证。”",
            ("配套文件：", "本文档直接对应 13 页汇报 PPT《导师汇报_人冠脉TCF7高表达CD8细胞阶段进展_20261124_可汇报终版.pptx》，所有核心数字均已经过第三方从原始数据独立复算核验通过。"),
        ],
        fill_hex="ECFDF5", accent_hex="0D7377", border_hex="99F6E4", title_color=TEAL
    )

    # Section 1: 3 solid findings
    add_section_heading(doc, "一、目前最站得住的三项核心进展（可作为论文主线）", space_before=4, space_after=4)
    add_bullet_list(doc, [
        ("冠脉主队列找到 C2，并在群内发现可重复的表面蛋白异质性（C2b）：",
         "在 26 份人冠状动脉血管壁样本（GSE314596，共 150,339 个细胞，取自保留外膜的冠脉壁）中，剔除 NK 和 CD4 细胞后得到 16,657 个纯 CD8 T 细胞。参照罗仁飞论文人颈动脉图 3.11 的簇级标准，11 簇里的 C2（2,440 个细胞，14.65%，26/26 份样本全有）TCF7 检出率排第一（65.5%），共表达 CCR7（64.5%）、SELL（66.0%）和 CD44（72.2%）。进一步用表面蛋白去杂（留 15,973 纯 CD8，C2 为 2,153）并按 CD69、CD95 双高划出 704 个 C2b（26/26 样本全有；其余 1,449 个非双阳对照含 750 双低 + 699 单阳）。拿完全没参与分组的记忆蛋白 CD45RO 检验，21 份可配对样本中有 20 份都是 C2b 更高。"),
        ("单靠 RNA 认回大簇 C2 很准，但精确识别蛋白亚群 C2b 有限——说明蛋白测量有明确价值：",
         "在 26 份冠脉样本的全部 15,973 个纯 CD8 上做 26 折留一供者验证，用去掉同源基因（IL7R、CD69、FAS）的 41 基因 RNA 模型认大簇 C2 命中率 82.1%、找回率 80.7%（折外 AUROC = 0.978）。同一套模型去认全 CD8 中仅占 4.4% 的 C2b，在训练折 F1 阈值下挑出 1,956 个细胞，命中 472 个（命中率 24.1%、找回率 67.0%，较基线富集 5.5 倍），其中 54.1% 落在同簇 C2a；已知细胞属于 C2 后再区分 C2b 与 C2a 的折外 AUROC 为 0.701，表明 RNA 仍携带部分信息，但增加蛋白测量能显著提升分辨力。"),
        ("6 例外部颈动脉斑块重复出部分早期记忆蛋白特征（无基因-蛋白循环依赖）：",
         "复用冠脉 41 基因模型的冻结权重（输入完全不含 IL7R、DPP4、CCR5、CD69、FAS），在 6 位颈动脉手术患者（GSE253902，1,326 纯 CD8）各自内部对 RNA 重新标准化并取排名前 10%（共 136 个细胞，未用颈动脉蛋白训练）。与同患者其余 CD8 相比，6/6 位患者一致表现为 CD127 较高（+1.068 CLR）、CD26 较高（+0.500 CLR）、CCR5 较低（−0.996 CLR）。"),
    ], size_pt=9.4, space_after=4)

    # Section 2: Recent resolved issues & errata
    add_section_heading(doc, "二、本轮刚刚解决的五项关键复核与勘误（汇报前已全部修净）", space_before=6, space_after=4)
    fix_rows = [
        ["排查出的问题", "刚落地的解决办法与修订后的严谨口径"],
        ["1. 不同图一直换尺子，\n不确定 RNA 能认回多少 C2b",
         "补做冠脉 26 折留一基准（拆清 C2 命中 82.1%、C2b 命中 24.1%/富集 5.5 倍、C2 内 AUROC 0.701），并把“RNA 硬天花板 24%”修正为“本 41 基因模型在训练折 F1 阈值下的实测表现”，同时补存完整部署参数、26 供者 AUROC/AUPRC 与 15,973 逐细胞折外分数。"],
        ["2. 颈动脉原验证依赖 IL7R，\n且旧附表 B9 误标“双高”",
         "彻底删除 IL7R、CD69、FAS 后重验 6 例颈动脉，确认 CD127↑/CD26↑/CCR5↓ 全部 6/6 同向。同时核查发现 5/6 颈动脉患者 CD69 中位数为 0，旧 B9 标为“双高”的 618 细胞中 485 个（78.5%）原始计数为 0，现已正式撤回旧 B9“双高”结论并标为“现有数据无法判定”；对 CD95/CD45RO 只客观报高检出率与原始计数分布（非仪器饱和）。"],
        ["3. 图 7A 左下角图例\n遮挡大块平滑肌与内皮",
         "重绘排版洁净版图 7（图例移至右侧画框外、调小高亮点避免遮挡背景 T 细胞、补全各大细胞岛标注）及图 3（图 A/C 图例移至纯空白区），已同步替换进终版 PPT 第 7、10 页。"],
        ["4. 跨队列来源与\n表面面板自证边界",
         "明确 GSE222318 来自主动脉夹层研究（非粥样硬化斑块），且随机置换期望 53.75 > 实测 47（P=0.967），仅报观察到共享；明确 GSE159677 已用于罗图 3.11 属分区再分析；C2 内分选明确区分不含 CD69/CD95 的 6 抗独立区分力（AUC 0.789）与加回原门蛋白（0.970）；收紧“干细胞样”为“记忆及驻留相关表型”。"],
        ["5. 临床关联与样本归属边界",
         "三组 C2 比例 P=0.921 改称“当前样本未检出组间差异”；剔除 4 份无法唯一匹配的临床样本（sample19/26/37/47）后，心梗史分析仅剩 4 例心梗患者（C2 P=0.056、C2b P=0.160），CD127 供体仅 4 例且心衰内与 EF 相关仅 0.062，统一收口为探索性临床线索。"],
    ]
    ftbl = doc.add_table(rows=len(fix_rows), cols=2)
    ftbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    ftbl.autofit = False
    set_table_borders(ftbl, color="CBD5E1", sz="4")
    col_ws = [Cm(4.5), Cm(12.2)]
    for ri, row in enumerate(fix_rows):
        tr = ftbl.rows[ri]
        # prevent row split across pages; repeat header row if table spans pages
        trPr = tr._tr.get_or_add_trPr()
        trPr.append(OxmlElement("w:cantSplit"))
        if ri == 0:
            trPr.append(OxmlElement("w:tblHeader"))
        for ci, val in enumerate(row):
            cell = tr.cells[ci]
            cell.width = col_ws[ci]
            cell.vertical_anchor = WD_ALIGN_VERTICAL.CENTER
            set_cell_margins(cell, top=55, bottom=55, left=100, right=100)
            if ri == 0:
                set_cell_shading(cell, "102A43")
            elif ri % 2 == 1:
                set_cell_shading(cell, "FFFFFF")
            else:
                set_cell_shading(cell, "F8FAFC")
            p = cell.paragraphs[0]
            p.paragraph_format.space_before = Pt(0)
            p.paragraph_format.space_after = Pt(0)
            p.paragraph_format.line_spacing = 1.18
            for li, line in enumerate(val.split("\n")):
                if li > 0:
                    p = cell.add_paragraph()
                    p.paragraph_format.space_before = Pt(0)
                    p.paragraph_format.space_after = Pt(0)
                    p.paragraph_format.line_spacing = 1.18
                r = p.add_run(line)
                set_run_font(r, 9.0 if ri == 0 else 8.7, WHITE if ri == 0 else (NAVY if ci == 0 else INK), bold=(ri == 0 or ci == 0))

    # Section 3: Pending decisions for advisor
    add_section_heading(doc, "三、尚待验证的边界与下一步请老师定夺的三件事", space_before=8, space_after=4)
    add_callout_box(
        doc,
        "实事求是保留的未决边界（测序本身证明不了）",
        [
            "① 主冠脉取材含外膜，C2/C2b 究竟位于斑块核心、外膜还是管腔需独立切片染色定位；",
            "② C2b 是否具备长期驻留、持续自我更新和生成效应后代的能力，以及原 UMAP 边界紧密的主因，均待验证；",
            "③ 颈动脉完整 C2b 身份与比例、单份主动脉夹层的分化方向、微环境与调控子因果，以及临床 4 份不唯一样本均属待验证。",
        ],
        fill_hex="FFFBEB", accent_hex="D97706", border_hex="FDE68A", title_color=AMBER
    )
    add_bullet_list(doc, [
        ("请示 1（文章定位）：", "先围绕现有最扎实的“人冠脉 CD8 早期记忆表型异质性（C2 → C2b）与跨队列代理基准”组织成文，还是补完组织定位/功能实验后再冲更高定位？"),
        ("请示 2（湿实验优先级）：", "优先用独立人冠脉切片定位（区分斑块、外膜与管腔），还是优先用筛出来的表面抗体在新供者上做流式分选与功能检验？"),
        ("请示 3（临床线索取舍）：", "是否由课题组发邮件向 GSE314596 原作者核实 4 份不唯一匹配样本（sample19/26/37/47）的真实临床归属，还是先将临床部分作为探索性讨论收口？"),
    ], size_pt=9.4, space_after=3.5)

    # =========================================================================
    # PAGES 3–15: Slide-by-Slide Guide (1 A4 page per slide, crisp image + plain-human guide)
    # =========================================================================
    slides_guide = [
        (1, "封面页：人冠状动脉早期记忆样 CD8 T 细胞的表型异质性研究",
         "定下整场汇报的基调——不夸大“干细胞样自我更新”，直接亮出经过独立复算站得住的三张核心名片：冠脉 C2（2,440 细胞，26/26 样本）、C2b 独立蛋白 CD45RO（20/21 样本更高）、以及颈动脉无同源基因独立蛋白相对差异（6/6 同向）。",
         [
             ("左侧主副标题：", "点明主队列是 26 份保留外膜的人冠脉血管壁（150,339 细胞），辅以 4 套纯冠脉、2 套颈动脉和 1 例主动脉夹层 TCR 对照。"),
             ("右侧三张数字卡：", "最适合开场 30 秒让老师先抓住三个最硬的数字。"),
         ],
         "开场直接念这一句最稳：“老师好，我们参照罗论文，在人冠脉找到了跨供者可重复的早期记忆样 CD8 群；群内还能用表面蛋白分出一支 RNA 较难精确识别的亚群。其他血管重复了部分记忆特征，完整亚群及其功能仍需验证。”"),

        (2, "背景与数据：这阶段要回答什么问题？各套数据分别用来干嘛？",
         "交代清楚课题一开始的 3 个核心问题，并把四类公开数据的取材部位、样本量和分工摆在明面上，避免后面不同血管互相混用。",
         [
             ("上方三张问题卡：", "按“冠脉找不找得到 → 蛋白细分与 RNA 代理表现 → 跨血管与临床能说多强”的顺序展开。"),
             ("下方四行数据表：", "特别标清每套数据的来源与局限——主冠脉含外膜、GSE159677 是罗图 3.11 已用过的队列、GSE222318 来自主动脉夹层研究（非粥样硬化斑块）。"),
         ],
         "如果老师问“为什么不用一套数据直接说完？”可以答：单套数据容易孤证，但不同血管取材、病种和测序模态不同，所以我们把每套数据各自能回答的范围事先划清楚，绝不混为一谈。"),

        (3, "核心总览：一页看懂冠脉、颈动脉与主动脉的三条观察",
         "用最简洁的一页图先给老师看全局轮廓：冠脉找得到 C2、颈动脉原队列斑块核心 TCF7 检出更高、主动脉夹层单病变里可见跨状态共享克隆。",
         [
             ("左图（4 条绿柱）：", "冠脉 C2 内 4 个罗论文核心基因（TCF7 65.5%、CCR7 64.5%、SELL 66.0%、CD44 72.2%）的检出比例。"),
             ("中图（3 条上升折线）：", "3 位颈动脉患者同体比较，3 人均是斑块核心 TCF7 检出率高于邻近血管。"),
             ("右图（47 / 56）：", "1 例主动脉夹层病变 737 个配对 TCR 细胞中，56 个含早期记忆态的扩增克隆有 47 个同时含杀伤态细胞（严格 TCF7+ 非杀伤为 25/29）。"),
         ],
         "讲这页时顺口预告：右边两项旁证有各自严格的适用范围（后面第 8 页细讲），真正撑起论文主线的核心发现在冠脉主队列（第 4–6 页）。"),

        (4, "结果一：参照罗论文簇级逻辑，在 26 份人冠脉中全部找到目标群（C2）",
         "回答课题的起点问题：罗论文人冠脉图 3.12 当初报告未见明显群，但我们在 26 份人冠脉纯 CD8（16,657 细胞，11 簇）里按其颈动脉图 3.11 逻辑，稳定找到了 C2（2,440 细胞，26/26 样本检出）。",
         [
             ("图 A & B（柱状图）：", "C2 的 TCF7 检出率 65.5% 排 11 簇第一，显著高出第二名（37.4%）；归入 5 大状态后占总 CD8 的 14.6%。"),
             ("图 C（气泡图）：", "第一行 TCF7hi（即 C2）在 TCF7、CCR7、SELL、IL7R、CD44、LEF1 上又大又红，而在右边 GZMB、PRF1 等杀伤基因上几乎为淡蓝小点。"),
             ("图 D（罗表 2.10 评分）：", "绿柱子（C2）干性转录评分最高，毒性和耗竭评分最低。"),
         ],
         "顺便主动回应最初的 UMAP 疑问：C2 在 UMAP 上确实与旁边细胞贴得较紧，但多标记与 26 份样本重复已足以支持往下研究表型；贴得紧的主因（连续过渡 vs 整合算法）未增新对照，主冠脉含外膜故解剖位置待切片定位。"),

        (5, "结果二：C2 内部蛋白异质性——CD69+CD95+ 双阳亚群（C2b）具独立记忆表型",
         "这是目前正文最扎实的新发现：利用表面蛋白把 C2 进一步切出 704 个 CD69+CD95+ 双阳细胞（C2b），并用完全没参与分组的 CD45RO 在 20/21 份样本中反证其可重复记忆表型。",
         [
             ("图 A（蛋白去杂）：", "踢掉 684 个隐匿 CD4 蛋白混杂细胞（C2 表面 CD4.1 明显降下来），保留 15,973 纯 CD8，其中 C2 为 2,153 个。"),
             ("图 B（双蛋白散点图）：", "按完整精度阈值切出右上角红色 704 个 C2b（26/26 样本全有）；其余 1,449 个非双阳对照（C2a）含 750 双低 + 699 单阳。"),
             ("图 C–F（验证与轨迹）：", "图 C 示未参与分组的 CD45RO 在 C2b 明显变红（20/21 样本更高）；图 D 为差异基因（如 XCL1）；图 E–F 示供者内拟时序严格呈 C2a < C2b < GZMK+ < PRF1+。"),
         ],
         "严谨定名：C2b 是本项目新增蛋白细分（非罗原文定义），其 TCF7 RNA 检出率（60.1%）略低于 C2a（67.2%），故定性为“更具记忆及驻留相关蛋白表型的一支”，不急着称“干性最强”。"),

        (6, "新增补证（核心）：冠脉 41 基因 RNA 代理实测表现与颈动脉各患者独立蛋白相对差异",
         "本轮经独立复算通过的最关键补证：算清了没有蛋白、只用本项目 41 基因纯正交 RNA 模型能认回多少 C2 与 C2b，并在彻底去掉 IL7R/CD69/FAS 后核查了 6 例颈动脉的独立蛋白表现。",
         [
             ("图 A & B（冠脉 26 折留一实测）：", "41 基因模型认 C2 命中 82.1%、找回 80.7%；认全 CD8 中占 4.4% 的 C2b，在训练折 F1 阈值下命中 24.1%（472/1,956，富集 5.5 倍）、找回 67.0%，所选细胞中 54.1% 为同簇 C2a；已知属 C2 内折外 AUROC = 0.701。图 B 分母为各规则全部预测阳性细胞。"),
             ("图 C（颈动脉抗体检出分布）：", "颈动脉 CD69 原始计数非零仅 23.3%（5/6 患者中位=0，故正式撤回旧 B9“双高”）；CD95（99.4%，中位–P95 为 12–59）与 CD45RO（90.7%，9–105）检出率高（非仪器饱和），成因未定。"),
             ("图 D（颈动脉组间相对差异）：", "复用冠脉权重并在各患者内重新标准化取前 10%（136 细胞，最小患者 3 细胞，未用颈动脉蛋白训练），6/6 位患者一致呈 CD127↑、CD26↑、CCR5↓（对应基因均未入模）；CD69/CD95/CD45RO 未达显著。"),
         ],
         "两句必须守紧的口径：① 24.1% 仅描述本 41 基因模型与 F1 阈值的实测表现（支持增加蛋白有明确价值，未测所有 RNA 方法理论上限）；② 颈动脉结果反映组间相对差异，支持部分早期记忆呼应，完整颈动脉 C2b 身份与比例待验证。"),

        (7, "结果四：另 4 套纯冠脉壁/斑块 RNA 整合（四队列均有信号，成员受方法影响）",
         "把另外 4 套独立人冠脉单细胞数据（GSE198750、184073、131778、317680，共 3,029 纯 CD8）合在一起检验，确认不靠主数据也能在其他冠脉壁/斑块中聚出低杀伤早期记忆样细胞群。",
         [
             ("图 A vs B（去批次改进）：", "按“数据来源”涂色——图 A 直接跑 Harmony 时 4 套数据割裂成孤岛（混合熵 0.07）；图 B 改用 Seurat RPCA 后均匀融合（混合熵升至 0.51），4 套队列共同汇入顶部的 RPCA_C6（197 个细胞，依次贡献 76/51/45/25 个）。"),
             ("图 C–E（细胞分群与标记）：", "图 C（图例已修净零遮挡）顶部红帽即 RPCA_C6，图 E 示其 TCF7/LEF1/IL7R 高且 GZMB 仅 5%。"),
             ("图 F（各队列比例）：", "列出各队列目标比例，橙色提醒框专门注明 GSE184073 急性/稳定斑块每组仅 1 个混池。"),
         ],
         "必须如实向老师说明两点：① 同一批 197 个细胞用罗方法迁移版回查，76 个仍标为早期记忆样、89 个归 GZMK+、32 个归杀伤，说明具体成员归属受方法影响；② GSE184073 单混池仅作描述，不作人群推断。"),

        (8, "结果五：较窄范围的跨血管旁证——颈动脉原队列分区配对 & 主动脉夹层 TCR",
         "展示另外两套血管数据的有限旁证，并把每条旁证的适用边界明明白白写死，防止过度解读。",
         [
             ("图 D–E（颈动脉 3 人分区再分析）：", "GSE159677（罗图 3.11 已用队列）3 名患者各自对比“斑块核心 vs 邻近血管”，3 人均为斑块核心记忆比例和 TCF7 检出率更高（7.0% vs 3.3%、9.3% vs 8.6%、15.6% vs 11.2%）。"),
             ("图 A–C（主动脉夹层单病变 TCR）：", "GSE222318（主动脉夹层研究，N=1）737 个配对 TCR 纯 CD8 中，56 个含早期记忆态的扩增克隆有 47 个同时含杀伤态（严格 TCF7+ 非杀伤 25/29；官方 STARTRAC = 0.311）。"),
             ("图 F（边界声明框）：", "浓缩了公式校准和范围说明。"),
         ],
         "三条绝对不能越过的红线：① 保留克隆大小打乱状态 10,000 次，期望共享 53.75 高于实测 47（富集 P=0.967），只报“观察到共享”，不报“富集”或“分化方向”；② 该样本来自主动脉夹层研究，绝不能写成动脉粥样硬化斑块分化；③ 颈动脉单看 TCF7 不能换算成 C2b 增多（冠脉 TCF7+ 中仅 8.2% 是 C2b）。"),

        (9, "结果六：面向湿实验的活细胞表面抗体组合（拆清独立区分力与原门重建）",
         "TCF7 在细胞核内不方便分选活细胞，因此从 200+ 表面蛋白中筛出一组活细胞流式候选抗体，并严格拆开了“独立区分力”和“加回原定义蛋白的自证重建”。",
         [
             ("图 A–B（冠脉 26 折留一 ROC/稳定性）：", "在全 CD8 中用不含 CD69/CD95 的 6 抗核心组合（CD127+、CD26+、CD49f+、CD62L+、CCR5-、PD-1-）挑 C2，留一 AUC 达 0.938。"),
             ("图 C–D（模拟流式门控与权重）：", "展示按负排 CCR5/PD-1 → 正选 CD127/CD26/CD49f → 加 CD69/CD95 的阶梯富集过程及标准化权重。"),
             ("图 E–F（颈动脉外推）：", "结合第 6 页去 IL7R 独立验证，CD127+/CD26+/CCR5- 是跨血管最稳的三个表面标志。"),
         ],
         "老师若追问“有没有自己考自己？”这样答最加分：在 C2 内部区分 C2b 与其余 C2 时，只用不参与定义的 6 个抗体留一 AUROC 为 0.789（AUPRC 0.620），把定义 C2b 的 CD69/CD95 加回去才升至 0.970（属重建原蛋白门）。功能验证须依赖独立读数与新供者实测纯度/回收率。"),

        (10, "结果七：全冠脉 15 万细胞（28 类）微环境互作候选线索（图 7A 遮挡已修净）",
         "把 C2b 放回整条冠脉全部 150,339 个细胞（28 类，含已补齐的 188 个 ISG+ CD8）里，梳理血管基质、淋巴管和树突状细胞之间的候选配受体信号轴。",
         [
             ("图 A（全组织 WNN 地图，已修净）：", "图例已整体移至右侧外部，此前被遮挡的平滑肌/周细胞、调节型平滑肌与血管内皮现在 100% 露清，各大细胞岛一目了然。"),
             ("图 B（26 动脉组成闭环）：", "三组样本 28 类细胞严丝合缝加到 100%，零漏计。"),
             ("图 C–F（候选配受体与复核）：", "图 C 提示淋巴管、成纤维和内皮表达 IL-7、CCL21、CXCL12 及层粘连蛋白与 C2b 配对；图 D 示 C2b 倾向发出 FLT3L、CD40LG、XCL1 指向 cDC1，而杀伤态转向释放 IFNG、CCL5 指向巨噬细胞；图 E–F 为 Wirka 冠脉复查与 26 动脉转录定位。"),
         ],
         "口径限定：配受体分析经 1,000 次供体内分层置换检验并在多份动脉中复核，仅用于提出优先验证的候选信号轴，尚不能提供空间接触或功能因果的直接证据。"),

        (11, "结果八：跨血管队列的上游转录因子候选趋势",
         "通过靶基因活性推算细胞内部的“总开关”转录因子，看从早期记忆样向杀伤态过渡时的调控程序切换。",
         [
             ("图 A–C（冠脉 6 态热图、火山图与拟时序）：", "沿 C2a → C2b → GZMK+ 过渡 → 终末杀伤轴线，存活记忆相关调控子（FOXO1、MYC、LEF1、RUNX3）逐步下降，促炎杀伤调控子（IRF1、TBX21、PRDM1）逐步上升。"),
             ("图 D–F（跨队列核查）：", "图 D 透明列出表面分数与各调控子的相关与阳性细胞数；图 E 示另 4 套纯冠脉斑块方向一致；图 F 示 6 例颈动脉经 271 项严格多重校正后仅 RUNX3 达显著（FDR = 0.018）。"),
         ],
         "透明披露：ULM 评分 266/266 项完整无缺失；AUCell 另有 25 个抑制型转录因子原样留空未填补。转录因子活性为基因靶标推算，不代表已证实因果开关。"),

        (12, "结果九：探索性临床线索（未检出比例差异，代谢与 CD127 待扩样核实）",
         "如实汇报在主队列 26 份冠脉中看到的临床现象与样本限制——既不隐瞒苗头，也绝不写成确定因果。",
         [
             ("图 A–B（氧化磷酸化转录评分）：", "图 A 实测非空样本为供体 4、非缺血 8、缺血 11（总 n=23，KW P=0.0104）；图 B 示全部心衰中既往心梗组评分偏低，但剔除 4 份不唯一匹配样本后仅余 4 名心梗患者（C2 P=0.0561、C2b P=0.1601）。"),
             ("图 C（表面 CD127 蛋白）：", "心衰组（19 例）C2b 表面 CD127 低于供体（仅 4 例），但心衰内部与左室射血分数几乎平缓（r = +0.062, P = 0.802）。"),
             ("图 D–F（通路谱）：", "展示去除非血管传染病数据库伪影后的生理学 KEGG 通路及探索性合并糖尿病线索。"),
         ],
         "核心汇报口径：三组 C2 比例 P=0.921 只能说明“当前样本未检出组间差异”；心梗代谢评分方向仍向下但唯一匹配样本太少（仅 4 例）且 C2a 同向，缺血性心衰亦不同于局部斑块分级，故统一作为探索性线索。"),

        (13, "总结与请示：文章主线建议与下一步请老师定夺的三件事",
         "把整场汇报收束回清晰可落地的行动项：左边确认可写进论文的主线结果，右边诚实列出测序证明不了的四条边界，底部给出请老师拍板的三个具体问题。",
         [
             ("左侧绿框（已验证主线）：", "冠脉 26 例 C2 → C2b 可重复蛋白异质性（CD45RO 20/21） + 41 基因 RNA 代理实测表现 + 颈动脉 6/6 部分早期记忆蛋白呼应 + 其余支线边界澄清。"),
             ("右侧橙框（待验证边界）：", "冠脉解剖定位（斑块/外膜/管腔）、长期驻留与自我更新功能、4 份临床样本与独立大队列验证、以及克隆方向与微环境因果。"),
             ("底部三张决策卡：", "依次请老师定夺文章定位、湿实验优先级和 4 份临床样本是否联系原作者核实。"),
         ],
         "结尾再次用那句核心话收尾即可，把主动权自然交给老师讨论下一步实验或写稿安排。"),
    ]

    for pg_num, pg_title, core_msg, guide_bullets, boundary_tip in slides_guide:
        doc.add_page_break()

        # Header bar for each slide guide
        htbl = doc.add_table(rows=1, cols=1)
        htbl.alignment = WD_TABLE_ALIGNMENT.CENTER
        htbl.autofit = False
        hcell = htbl.cell(0, 0)
        hcell.width = Cm(16.7)
        set_cell_shading(hcell, "F1F5F9")
        set_cell_left_accent_border(hcell, accent_hex="102A43", border_hex="CBD5E1")
        set_cell_margins(hcell, top=65, bottom=65, left=140, right=120)
        hp = hcell.paragraphs[0]
        hp.paragraph_format.space_before = Pt(0)
        hp.paragraph_format.space_after = Pt(0)
        r_tag = hp.add_run(f"PPT 第 {pg_num} 页 / 共 13 页   |   ")
        set_run_font(r_tag, 10.0, TEAL, bold=True)
        r_ttl = hp.add_run(pg_title)
        set_run_font(r_ttl, 11.2, NAVY, bold=True)

        # Slide preview image inside crisp 1-cell border frame
        img_path = SLIDE_IMG_DIR / f"幻灯片{pg_num}.JPG"
        assert img_path.exists(), f"Missing slide preview: {img_path}"
        itbl = doc.add_table(rows=1, cols=1)
        itbl.alignment = WD_TABLE_ALIGNMENT.CENTER
        itbl.autofit = False
        set_table_borders(itbl, color="CBD5E1", sz="6")
        icell = itbl.cell(0, 0)
        icell.width = Cm(16.2)
        set_cell_margins(icell, top=45, bottom=45, left=45, right=45)
        ip = icell.paragraphs[0]
        ip.alignment = WD_ALIGN_PARAGRAPH.CENTER
        ip.paragraph_format.space_before = Pt(0)
        ip.paragraph_format.space_after = Pt(0)
        ip.add_run().add_picture(str(img_path), width=Cm(15.85))

        sp_mid = doc.add_paragraph()
        sp_mid.paragraph_format.space_before = Pt(0)
        sp_mid.paragraph_format.space_after = Pt(4)

        # Core message block
        p_core = doc.add_paragraph()
        p_core.paragraph_format.space_before = Pt(2)
        p_core.paragraph_format.space_after = Pt(4)
        p_core.paragraph_format.line_spacing = 1.24
        rc1 = p_core.add_run("【这页核心意思】")
        set_run_font(rc1, 10.0, NAVY, bold=True)
        rc2 = p_core.add_run(core_msg)
        set_run_font(rc2, 9.7, INK)

        # Figure reading guide
        p_gh = doc.add_paragraph()
        p_gh.paragraph_format.space_before = Pt(2)
        p_gh.paragraph_format.space_after = Pt(2)
        rgh = p_gh.add_run("【图上怎么看 / 重点指哪讲】")
        set_run_font(rgh, 10.0, TEAL, bold=True)
        add_bullet_list(doc, guide_bullets, size_pt=9.4, space_after=3.0)

        # Boundary / advisor Q&A callout
        add_callout_box(
            doc,
            "汇报口径与老师追问应对",
            [boundary_tip],
            fill_hex="FFFBEB", accent_hex="D97706", border_hex="FDE68A", title_color=AMBER
        )

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    doc.save(str(OUT_DOCX))
    print(f"SAVED FINAL WORD DOC: {OUT_DOCX} ({OUT_DOCX.stat().st_size:,} bytes)")


if __name__ == "__main__":
    build_doc()
