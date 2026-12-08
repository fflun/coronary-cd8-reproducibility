from __future__ import annotations

import csv
from pathlib import Path

from docx import Document
from docx.enum.section import WD_SECTION
from docx.enum.table import WD_ALIGN_VERTICAL, WD_CELL_VERTICAL_ALIGNMENT, WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_BREAK, WD_LINE_SPACING
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Inches, Pt, RGBColor


ROOT = Path(r"C:\Users\CYZ20\Documents\单细胞测序")
TABLES = ROOT / "results" / "tables"
FIGURES = ROOT / "results" / "figures"
POLISHED = FIGURES / "report01_polished"
REPORTS = ROOT / "reports"
OUT_DOCX = REPORTS / "ATLAS-REPORT-01_导师阶段性汇报候选稿.docx"
OUT_FIG_INV = TABLES / "ATLAS-REPORT-01_figure_inventory.csv"
OUT_EVIDENCE = TABLES / "ATLAS-REPORT-01_source_evidence_map.csv"


BLUE = "2E74B5"
DARK_BLUE = "1F4D78"
LIGHT_BLUE = "EAF2F8"
PALE_BLUE = "F3F7FA"
GREY = "F2F4F7"
MID_GREY = "D9E1E8"
DARK_GREY = "4A5560"
GREEN = "E8F3EC"
AMBER = "FFF4D6"
RED = "FDECEC"
WHITE = "FFFFFF"


def set_run_font(run, name="Microsoft YaHei", size=10.5, bold=False, color=None, italic=False):
    run.font.name = name
    run._element.rPr.rFonts.set(qn("w:eastAsia"), name)
    run.font.size = Pt(size)
    run.font.bold = bold
    run.font.italic = italic
    if color:
        run.font.color.rgb = RGBColor.from_string(color)


def shade_cell(cell, fill):
    tc_pr = cell._tc.get_or_add_tcPr()
    shd = tc_pr.find(qn("w:shd"))
    if shd is None:
        shd = OxmlElement("w:shd")
        tc_pr.append(shd)
    shd.set(qn("w:fill"), fill)


def set_cell_margins(cell, top=80, start=100, bottom=80, end=100):
    tc = cell._tc
    tc_pr = tc.get_or_add_tcPr()
    tc_mar = tc_pr.first_child_found_in("w:tcMar")
    if tc_mar is None:
        tc_mar = OxmlElement("w:tcMar")
        tc_pr.append(tc_mar)
    for m, v in (("top", top), ("start", start), ("bottom", bottom), ("end", end)):
        node = tc_mar.find(qn(f"w:{m}"))
        if node is None:
            node = OxmlElement(f"w:{m}")
            tc_mar.append(node)
        node.set(qn("w:w"), str(v))
        node.set(qn("w:type"), "dxa")


def set_cell_text(cell, text, bold=False, color=None, size=8.5, align=None):
    cell.text = ""
    p = cell.paragraphs[0]
    if align is not None:
        p.alignment = align
    p.paragraph_format.space_after = Pt(0)
    p.paragraph_format.line_spacing = 1.0
    r = p.add_run(str(text))
    set_run_font(r, size=size, bold=bold, color=color)
    cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
    set_cell_margins(cell)


def no_table_row_split(row):
    tr_pr = row._tr.get_or_add_trPr()
    cant_split = OxmlElement("w:cantSplit")
    tr_pr.append(cant_split)


def add_table(doc, headers, rows, widths=None, font_size=8.2, header_fill=GREY):
    table = doc.add_table(rows=1, cols=len(headers))
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    table.style = "Table Grid"
    for i, h in enumerate(headers):
        set_cell_text(table.rows[0].cells[i], h, bold=True, color=DARK_BLUE, size=font_size)
        shade_cell(table.rows[0].cells[i], header_fill)
    no_table_row_split(table.rows[0])
    for ridx, row in enumerate(rows):
        cells = table.add_row().cells
        for i, value in enumerate(row):
            set_cell_text(cells[i], value, size=font_size)
            if ridx % 2 == 1:
                shade_cell(cells[i], "FAFBFC")
        no_table_row_split(table.rows[-1])
    if widths:
        for row in table.rows:
            for i, w in enumerate(widths):
                row.cells[i].width = Inches(w)
    doc.add_paragraph().paragraph_format.space_after = Pt(0)
    return table


def add_para(doc, text="", *, bold=False, color=None, size=10.5, align=None, before=0, after=6, line=1.1, italic=False):
    p = doc.add_paragraph()
    if align is not None:
        p.alignment = align
    p.paragraph_format.space_before = Pt(before)
    p.paragraph_format.space_after = Pt(after)
    p.paragraph_format.line_spacing = line
    r = p.add_run(text)
    set_run_font(r, size=size, bold=bold, color=color, italic=italic)
    return p


def add_bullet(doc, text, level=0):
    p = doc.add_paragraph(style="List Bullet" if level == 0 else "List Bullet 2")
    p.paragraph_format.left_indent = Inches(0.25 + 0.25 * level)
    p.paragraph_format.first_line_indent = Inches(-0.18)
    p.paragraph_format.space_after = Pt(4)
    p.paragraph_format.line_spacing = 1.08
    r = p.add_run(text)
    set_run_font(r, size=10.2)
    return p


def add_numbered(doc, text, number):
    p = doc.add_paragraph()
    p.paragraph_format.left_indent = Inches(0.28)
    p.paragraph_format.first_line_indent = Inches(-0.20)
    p.paragraph_format.space_after = Pt(5)
    r = p.add_run(f"{number}. {text}")
    set_run_font(r, size=10.2)
    return p


def add_heading(doc, text, level=1):
    p = doc.add_paragraph(style=f"Heading {level}")
    p.paragraph_format.keep_with_next = True
    r = p.add_run(text)
    return p


def add_info_box(doc, title, lines, fill=LIGHT_BLUE):
    table = doc.add_table(rows=1, cols=1)
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    cell = table.cell(0, 0)
    shade_cell(cell, fill)
    set_cell_margins(cell, top=120, start=150, bottom=120, end=150)
    p = cell.paragraphs[0]
    p.paragraph_format.space_after = Pt(4)
    r = p.add_run(title)
    set_run_font(r, size=10.5, bold=True, color=DARK_BLUE)
    for line in lines:
        p = cell.add_paragraph()
        p.paragraph_format.space_after = Pt(2)
        r = p.add_run("• " + line)
        set_run_font(r, size=9.5)
    doc.add_paragraph().paragraph_format.space_after = Pt(0)


def add_metrics(doc, metrics):
    table = doc.add_table(rows=1, cols=len(metrics))
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    for i, (big, small) in enumerate(metrics):
        cell = table.cell(0, i)
        shade_cell(cell, PALE_BLUE)
        set_cell_margins(cell, top=140, start=80, bottom=120, end=80)
        p = cell.paragraphs[0]
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        p.paragraph_format.space_after = Pt(2)
        r = p.add_run(big)
        set_run_font(r, size=17, bold=True, color=BLUE)
        p2 = cell.add_paragraph()
        p2.alignment = WD_ALIGN_PARAGRAPH.CENTER
        p2.paragraph_format.space_after = Pt(0)
        r2 = p2.add_run(small)
        set_run_font(r2, size=8.2, color=DARK_GREY)
    doc.add_paragraph().paragraph_format.space_after = Pt(0)


def add_image(doc, path, width=6.3):
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_after = Pt(3)
    r = p.add_run()
    r.add_picture(str(path), width=Inches(width))
    return p


def add_caption(doc, label, text, note):
    p = doc.add_paragraph()
    p.paragraph_format.space_after = Pt(3)
    p.paragraph_format.keep_with_next = True
    r = p.add_run(f"{label}  {text}")
    set_run_font(r, size=9, bold=True, color=DARK_BLUE)
    p2 = doc.add_paragraph()
    p2.paragraph_format.space_after = Pt(8)
    r2 = p2.add_run("这张图说明什么：" + note)
    set_run_font(r2, size=9, color=DARK_GREY)


def add_field(paragraph, field):
    run = paragraph.add_run()
    fld_char1 = OxmlElement("w:fldChar")
    fld_char1.set(qn("w:fldCharType"), "begin")
    instr_text = OxmlElement("w:instrText")
    instr_text.set(qn("xml:space"), "preserve")
    instr_text.text = field
    fld_char2 = OxmlElement("w:fldChar")
    fld_char2.set(qn("w:fldCharType"), "end")
    run._r.append(fld_char1)
    run._r.append(instr_text)
    run._r.append(fld_char2)


def write_csv(path, headers, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.writer(f)
        w.writerow(headers)
        w.writerows(rows)


def build_companion_tables():
    fig_rows = [
        ["F1", "总体分析流程", "Word原生流程条（无新增计算）", "基于冻结DAG", "是", "否", "仅描述既有工作流，不代表疾病推断"],
        ["F2", "Whole-tissue broad lineage UMAP", str(POLISHED / "Fig01_whole_tissue_UMAP_reviewed_v1.png"), "reviewed-v1 / frozen core", "是", "否", "仅优化裁切、标题和清晰度；mixed-lineage群仍为QC边界"],
        ["F3", "四个primary dataset的样本级主要细胞组成均值", str(POLISHED / "Fig02_dataset_major_composition_reviewed_v1.png"), "reviewed-v1 descriptive", "是", "否", "按现有reviewed sample-level summary重新排版；不做跨队列疾病推断"],
        ["F4", "Unified T-cell UMAP", str(POLISHED / "Fig03_unified_T_UMAP_reviewed_v1.png"), "reviewed-v1", "是", "否", "仅优化裁切、标题和清晰度；pending/state边界不变"],
        ["F5", "CD8-only 11-cluster UMAP", str(POLISHED / "Fig04_CD8_frozen_partition_UMAP.png"), "partition frozen-v1", "是", "否", "已将历史provisional标题改为frozen reviewed partition；图体未变"],
        ["F6", "CD8 canonical marker DotPlot", str(POLISHED / "Fig05_CD8_canonical_marker_dotplot.png"), "reviewed evidence", "是", "否", "按现有cluster×marker表重新排版；不以单marker命名"],
        ["F7", "Frozen 11-cluster program score heatmap", str(POLISHED / "Fig06_CD8_program_heatmap.png"), "reviewed evidence", "是", "否", "按现有cluster×program summary重新排版；state/boundary不等于lineage"],
        ["F8", "127候选在既有CD8 UMAP上的位置", str(FIGURES / "atlas_CD8_target01_proposed_status_existing_UMAP.png"), "candidate集合已freeze；图中文字为freeze前版本", "附录/备选", "是", "图内仍写awaiting freeze，主文暂不采用"],
        ["F9", "多程序联合证据概览", str(POLISHED / "Fig07_CD8_candidate_program_overview.png"), "reviewed evidence", "是", "否", "仅替换历史任务标题；比较框架和数值不变，不是最终身份认证"],
        ["F10", "127 candidate dataset/sample分布", "Word原生冻结计数表；来源 reviewed metadata/candidate freeze", "frozen descriptive", "是", "否", "不得把细胞数或比例直接解释为疾病富集"],
        ["F11", "Metadata与分析资格矩阵", "Word原生表；来源 atlas_CD8_metadata_gate01_reviewed_v1_analysis_eligibility.csv", "metadata frozen with restrictions", "是", "否", "明确区分donor/sample/pool和未授权分析"],
        ["Future-1", "报告版127 candidate高亮UMAP", str(FIGURES / "atlas_CD8_target01_proposed_status_existing_UMAP.png"), "future re-layout only", "暂不", "是", "只允许重排标题/图例，不改变条码集合或阈值"],
    ]
    write_csv(
        OUT_FIG_INV,
        ["Figure编号", "图内容", "来源文件", "冻结或验收状态", "导师汇报适用性", "需要重新排版", "解释限制"],
        fig_rows,
    )

    ev_rows = [
        ["whole-tissue atlas n=262,773", "STATUS.md; atlas_major_reviewed_v1_gate.csv", "已冻结", "四primary队列细胞数闭合"],
        ["primary datasets=4 / sample_batch=52 / clusters=32", "ATLAS-FREEZE-01_Coronary_Atlas_Freeze_Gate.md", "已冻结", "结构边界"],
        ["major cell counts", "atlas_reviewed_v1_sample_major_counts.csv", "reviewed-v1", "按sample_batch表聚合；不含mixed excluded"],
        ["mixed-lineage边界不进入正式composition", "atlas_major_reviewed_v1_cluster_decisions.csv; atlas_reviewed_v1_sample_major_counts.csv", "reviewed-v1", "导师版不硬报内部不同审计口径的排除总数"],
        ["unified T atlas n=49,783", "atlas_T_reviewed_v1_subtype_x_dataset.csv; STATUS.md", "reviewed-v1", "48,460 primary T + 1,323 GSE184073 clean singlet T"],
        ["15 T subtype/state labels", "atlas_T_reviewed_v1_subtype_x_dataset.csv", "reviewed-v1", "cycling/IFN为state；MAIT/innate-like为pending"],
        ["CD8 atlas n=16,323 / 11 clusters", "atlas_CD8_only_reviewed_partition_v1_manifest.csv; cluster_decisions.csv", "frozen", "resolution 0.6 working partition"],
        ["cluster 0–10 working annotation", "atlas_CD8_only_reviewed_partition_v1_cluster_decisions.csv; TR1_candidate_broad_annotations.csv", "reviewed working annotation", "2/4 unresolved；8 cycling；10 IFN-high"],
        ["127 provisional target-compatible candidates", "atlas_CD8_target01_orchestrator_freeze_v1.csv; cell_proposed_status.csv", "operational freeze", "不是已验证细胞类型；high-confidence=0"],
        ["473 supporting unresolved", "atlas_CD8_target01_proposed_freeze_summary.csv", "frozen unresolved", "不得并入127"],
        ["127 dataset=121/5/1", "atlas_CD8_metadata_gate01_reviewed_v1_candidate127_coverage.csv", "metadata frozen with restrictions", "GSE314596/GSE198750/GSE184073"],
        ["127 covers 27 sample_batch and 3 datasets", "atlas_CD8_target01_proposed_freeze_summary.csv", "operational freeze", "coverage不是生物学重复数"],
        ["candidate multi-program rule", "scripts/atlas/10_cd8_target01.R; CD8-TARGET-01_orchestrator_freeze.md", "frozen rule", "T/CD8 + memory + context；低terminal/NK/state/competing"],
        ["strict overlap=21; high-confidence=0", "atlas_CD8_target01_proposed_freeze_summary.csv", "reviewed", "strict仅敏感性对照"],
        ["GSE314596=26 working sample units", "atlas_CD8_metadata_gate01_reviewed_v1_donor_manifest.csv", "frozen with restrictions", "不得称donor"],
        ["GSE198750 5 CA libraries→3 verified donors", "atlas_CD8_metadata_gate01_reviewed_v1_sample_manifest.csv; donor_manifest.csv", "frozen", "Non_diseased_reference，不称healthy"],
        ["GSE131778 8 libraries→4 donor groups", "atlas_CD8_metadata_gate01_reviewed_v1_donor_manifest.csv", "frozen with provenance caveat", "无内部正常对照"],
        ["GSE184073 SAP/ACS pooled", "atlas_CD8_metadata_gate01_reviewed_v1_donor_manifest.csv", "frozen with restrictions", "clean singlet T only；不作whole-tissue denominator"],
        ["GSE317680 13 samples→9 donors; P4 Ctl/Athero", "atlas_CD8_metadata_gate01_reviewed_v1_sample_manifest.csv", "frozen", "P4不拆donor；当前仅描述"],
        ["GSE218166 mapping/sensitivity only", "UPSTREAM-PROVENANCE-REVIEW-01_orchestrator_adjudication.md", "reviewed boundary", "不进入discovery atlas/127"],
        ["scrublet sensitivity", "provenance_review01_issue01_*; metadata reviewed_v1 scrublet_sensitivity.csv", "reviewed warning", "CD8 159/13,330；127中2/121；不自动删除"],
        ["disease inference/pseudobulk eligibility=FALSE", "atlas_CD8_metadata_gate01_reviewed_v1_analysis_eligibility.csv", "frozen restriction", "当前不可做正式Ctl/Athero/CAV推断"],
    ]
    write_csv(OUT_EVIDENCE, ["关键数字或结论", "权威来源", "证据状态", "使用边界"], ev_rows)


def configure_document(doc):
    sec = doc.sections[0]
    sec.top_margin = Inches(0.78)
    sec.bottom_margin = Inches(0.72)
    sec.left_margin = Inches(0.82)
    sec.right_margin = Inches(0.82)
    sec.header_distance = Inches(0.36)
    sec.footer_distance = Inches(0.36)

    styles = doc.styles
    normal = styles["Normal"]
    normal.font.name = "Microsoft YaHei"
    normal._element.rPr.rFonts.set(qn("w:eastAsia"), "Microsoft YaHei")
    normal.font.size = Pt(10.5)
    normal.paragraph_format.space_after = Pt(6)
    normal.paragraph_format.line_spacing = 1.1

    for name, size, color, before, after in (
        ("Heading 1", 16, BLUE, 16, 8),
        ("Heading 2", 13, BLUE, 12, 6),
        ("Heading 3", 11.5, DARK_BLUE, 8, 4),
    ):
        st = styles[name]
        st.font.name = "Microsoft YaHei"
        st._element.rPr.rFonts.set(qn("w:eastAsia"), "Microsoft YaHei")
        st.font.size = Pt(size)
        st.font.bold = True
        st.font.color.rgb = RGBColor.from_string(color)
        st.paragraph_format.space_before = Pt(before)
        st.paragraph_format.space_after = Pt(after)
        st.paragraph_format.keep_with_next = True

    hdr = sec.header.paragraphs[0]
    hdr.alignment = WD_ALIGN_PARAGRAPH.RIGHT
    rr = hdr.add_run("冠状动脉单细胞图谱与 T/CD8 注释｜阶段性汇报")
    set_run_font(rr, size=8, color="718096")

    ftr = sec.footer.paragraphs[0]
    ftr.alignment = WD_ALIGN_PARAGRAPH.CENTER
    rr = ftr.add_run("ATLAS-REPORT-01  ·  2026-08-28  ·  第 ")
    set_run_font(rr, size=8, color="718096")
    add_field(ftr, " PAGE ")
    rr = ftr.add_run(" 页")
    set_run_font(rr, size=8, color="718096")


def build_docx():
    doc = Document()
    configure_document(doc)
    core_props = doc.core_properties
    core_props.title = "冠状动脉单细胞图谱与T/CD8精细注释阶段性汇报"
    core_props.subject = "ATLAS-REPORT-01"
    core_props.author = "项目组"
    core_props.keywords = "single-cell RNA-seq; coronary artery; CD8 T cell; atlas"

    # Cover / memo masthead
    add_para(doc, "阶段性研究汇报", size=10, bold=True, color=BLUE, after=4)
    add_para(doc, "冠状动脉单细胞图谱与 T/CD8⁺ T 细胞精细注释", size=22, bold=True, color=DARK_BLUE, after=8)
    add_para(doc, "基于六个冠状动脉相关数据集的冻结分析结果", size=12, color=DARK_GREY, after=18)

    mast = add_table(
        doc,
        ["项目阶段", "报告日期", "权威版本"],
        [["图谱建立与候选群定位", "2026-08-28", "atlas-frozen-v1-core / CD8_metadata_reviewed_v1"]],
        widths=[2.0, 1.5, 3.0],
        font_size=9,
        header_fill=LIGHT_BLUE,
    )

    add_metrics(doc, [("262,773", "whole-tissue cells"), ("49,783", "unified T cells"), ("16,323", "frozen CD8 cells"), ("127", "provisional candidates")])

    add_info_box(doc, "一句话结论", [
        "已建立经过复核的冠状动脉全细胞、T细胞和CD8细胞三级图谱。",
        "在固定的多marker/多程序规则下定位到127个“目标相容性暂定CD8候选细胞”。",
        "当前可确认候选集合可重复定位，但尚不能命名为stem-like、progenitor-like或Tpex，也尚未授权正式疾病比较。",
    ], fill=GREEN)

    add_para(doc, "本报告回答", bold=True, color=DARK_BLUE, before=4, after=4)
    for text in [
        "哪些数据进入了全组织图谱、T细胞图谱和外部敏感性验证；",
        "CD8⁺T细胞的11个cluster目前如何保守解释；",
        "127个候选如何获得、分布在哪里、证据支持到什么程度；",
        "当前哪些结论可以汇报，哪些分析必须等待下一阶段。",
    ]:
        add_bullet(doc, text)

    doc.add_page_break()

    add_heading(doc, "1. 研究目的与当前阶段", 1)
    add_para(doc, "本项目关注人类冠状动脉疾病中的CD8⁺T细胞异质性，长期目标是识别并解释与stem-like / progenitor-like表型相容的CD8⁺T细胞状态。当前阶段的任务是建立可靠图谱、完成逐层注释并固定候选集合，而不是给出疾病机制或因果结论。")
    add_info_box(doc, "当前状态的四层含义", [
        "已冻结：全组织atlas结构、CD8 entry、11-cluster partition及127个候选条码集合。",
        "reviewed working annotation：CD8 cluster的大类/状态解释可用于阶段性汇报。",
        "provisional：127只是目标相容性候选，不是已验证的新细胞类型。",
        "尚未授权：正式Ctl/Athero/CAV比较、pseudobulk、trajectory和细胞通讯。",
    ])

    add_heading(doc, "2. 数据集与分析框架", 1)
    add_para(doc, "六个数据集的用途并不相同。四个全组织/10x相关队列构成primary whole-tissue atlas；GSE184073只在clean singlet T层加入；GSE218166只保留为跨平台mapping/sensitivity证据。")

    dataset_rows = [
        ["GSE314596", "primary whole-tissue", "150,277", "26 sampleID=working units；donor/condition未冻结", "CD8 13,330；candidate 121"],
        ["GSE198750", "primary whole-tissue / 非病变参考", "68,915", "5 CA libraries→3 verified donors", "CD8 2,281；candidate 5；不称healthy"],
        ["GSE131778", "primary whole-tissue / 粥样硬化", "11,756", "8 libraries→rca1–rca4四donor groups", "CD8 282；无内部正常对照"],
        ["GSE317680", "primary whole-tissue", "31,825", "13 samples→9 donors；P4同donor跨Ctl/Athero", "CD8 48；Ctl/Athero/CAV不合并"],
        ["GSE184073", "CD45+ enriched T层验证", "T层1,323", "SAP_POOL_4DONORS / ACS_POOL_3DONORS", "CD8 382；candidate 1；不进组织分母"],
        ["GSE218166", "cross-platform mapping/sensitivity", "mapped 27,899", "不建立discovery统计单位", "不进入primary/T/CD8 discovery或127"],
    ]
    add_table(doc, ["数据集", "当前用途", "进入对象的规模", "样本/供体结构", "关键边界"], dataset_rows, widths=[0.8, 1.25, 0.75, 1.8, 1.9], font_size=7.6)

    add_heading(doc, "2.1 分析流程", 2)
    flow = add_table(
        doc,
        ["① 数据分层", "② 全组织图谱", "③ 联合T图谱", "④ CD8入口与重聚类", "⑤ 候选认证"],
        [["4 primary + 2辅助", "262,773 cells\nmajor lineages", "49,783 cells\n15 labels/states", "16,323 cells\n11 clusters", "127 provisional\n473 unresolved"]],
        widths=[1.25, 1.25, 1.25, 1.35, 1.25],
        font_size=8.2,
        header_fill=LIGHT_BLUE,
    )
    add_para(doc, "流程说明：每一步使用独立门禁；富集队列不进入全组织组成分母，外部mapping不改变discovery atlas。", size=9, color=DARK_GREY, italic=True)

    add_heading(doc, "3. Whole-tissue coronary atlas", 1)
    add_para(doc, "Primary atlas整合GSE314596、GSE131778、GSE198750和GSE317680，共262,773个细胞、52个sample_batch和32个cluster。当前唯一权威大类字段为 major_type_reviewed。")
    add_metrics(doc, [("63,402", "SMC/Pericyte"), ("48,460", "T"), ("45,161", "Fibroblast"), ("44,460", "Myeloid")])
    add_para(doc, "其余大类包括Endothelial 30,483、B 10,222、NK 5,936、Dendritic 4,972、Mast 1,880、Glial 1,742、Plasma 1,334和Lymphatic Endothelial 1,127。mixed-lineage边界细胞按reviewed规则保留用于质量审计，但不进入正式composition。", size=9.5)

    add_image(doc, POLISHED / "Fig01_whole_tissue_UMAP_reviewed_v1.png", width=6.10)
    add_caption(doc, "图1", "冠状动脉全组织图谱的reviewed-v1大类注释。", "主要结构细胞、免疫细胞和血管相关细胞在联合表达空间中形成可区分区域；带exclude的mixed-lineage群仅作为质量边界保留，不参与组成汇总。")

    add_image(doc, POLISHED / "Fig02_dataset_major_composition_reviewed_v1.png", width=6.25)
    add_caption(doc, "图2", "四个primary dataset的样本级主要细胞组成均值。", "四个队列均覆盖多个主要谱系，但组成存在明显队列差异。柱高来自sample_batch层描述性均值，不代表可直接进行跨队列疾病比较。")

    add_info_box(doc, "Whole-tissue atlas的解释边界", [
        "Harmony校正用于构建联合表达空间，但UMAP混合不等于批次效应被完全消除。",
        "四个primary队列未执行完全统一的项目级doublet-removal流程；定向scrublet敏感性未实质改变major/T/CD8/127结论。",
        "GSE184073与GSE218166均不进入whole-tissue composition denominator。",
    ], fill=AMBER)

    doc.add_page_break()
    add_heading(doc, "4. Unified T-cell atlas", 1)
    add_para(doc, "从四个primary atlas中获得48,460个reviewed T cells，并加入GSE184073的1,323个clean singlet T cells，形成49,783-cell unified T atlas。该对象包含16个cluster和15个reviewed-v1工作标签。")
    t_rows = [
        ["CD8相关", "CD8_GZMK_memory 7,172；CD8_GZMK_effector 6,546；CD8_cytotoxic 4,517；CD8_Temra 1,142"],
        ["CD4/调节性", "CD4_KLRB1_memory 6,956；CD4_CCR6_memory 4,777；CD4_naive_Tcm 4,639；CD4_IL7R_KLRB1_memory 2,781；Treg 2,193"],
        ["混合/待定", "Naive_Tcm_mixed 3,927；Mixed_memory_T 957；MAIT_like_pending 2,705；Innate_like_T_pending 278"],
        ["叠加状态", "Cycling_T_unresolved_lineage 773；IFN_high_T_unresolved_lineage 420"],
    ]
    add_table(doc, ["层级", "reviewed-v1工作标签与细胞数"], t_rows, widths=[1.15, 5.1], font_size=8.3)

    add_image(doc, POLISHED / "Fig03_unified_T_UMAP_reviewed_v1.png", width=6.10)
    add_caption(doc, "图3", "49,783个T细胞的联合UMAP及reviewed-v1工作标签。", "联合T层显示CD4、CD8、Treg、MAIT-like及状态相关群。Cycling和IFN-high作为叠加状态；MAIT-like与innate-like仍保留pending边界，不被强行并入conventional CD8。")

    add_heading(doc, "4.1 进入CD8分析的门禁", 2)
    add_para(doc, "CD8 entry不是简单的CD8A单基因筛选。门禁同时参考T-lineage、CD8A/CD8B、竞争谱系、MAIT/γδT、NK-like和doublet/污染边界；最终冻结KEEP 16,323、HOLD 8,869、HOLD_MAIT 2,663、DROP 21,928。只有KEEP进入conventional CD8-only atlas。")

    add_heading(doc, "5. CD8⁺T-cell atlas：16,323 cells / 11 clusters", 1)
    add_para(doc, "CD8-only atlas固定使用resolution 0.6的11-cluster working partition。Clusters 2和4在跨样本复核后保持独立且unresolved；cluster 8的cycling和cluster 10的IFN-high只作为state，不作为新lineage。")

    add_image(doc, POLISHED / "Fig04_CD8_frozen_partition_UMAP.png", width=6.10)
    add_caption(doc, "图4", "冻结的CD8-only 11-cluster partition。", "11个cluster可在既有CD8表达空间中稳定定位；经TR1复核后，该partition已冻结为CD8_atlas_reviewed_partition_v1。")

    cluster_rows = [
        ["0", "2,917", "GZMK memory/effector-like", "GZMK主导；T/CD8证据完整", "接受"],
        ["1", "2,596", "GZMK–cytotoxic transition-like", "GZMK与细胞毒/NK相关程序并存", "接受，保留NK-like边界"],
        ["2", "2,583", "unresolved CD8", "IFNG/HLA-II/TNFRSF9/DUSP4；activation-like", "独立保留，不强命名"],
        ["3", "1,979", "GZMK memory/effector-like", "GZMK + HLA-II-rich", "接受"],
        ["4", "1,747", "unresolved CD8", "CD8证据强；activation/metabolic-like；depth/platform影响", "独立保留，不强命名"],
        ["5", "1,706", "GZMK memory/effector-like", "JUN/FOS/DUSP1；即时早期激活", "接受，state叠加"],
        ["6", "1,501", "naive/Tcm-like", "SELL/CCR7/LEF1/IL7R/KLF2", "接受，作为naive/Tcm参照"],
        ["7", "597", "cytotoxic-like", "FGFBP2/GZMB/GNLY/NKG7/GZMH/PRF1", "接受，细胞毒边界"],
        ["8", "257", "conventional CD8 background unresolved", "MKI67/TOP2A/TYMS", "cycling state"],
        ["9", "251", "GZMK-like", "TSC22D3/NFKBIA/TNFAIP3/ZFP36L2", "activation/stress state"],
        ["10", "189", "conventional CD8 background unresolved", "IFI44L/IFIT1/MX1/RSAD2", "IFN-high state"],
    ]
    add_table(doc, ["Cluster", "n", "保守工作注释", "关键marker/program", "统筹解释"], cluster_rows, widths=[0.45, 0.55, 1.55, 2.25, 1.45], font_size=7.1)

    add_image(doc, POLISHED / "Fig05_CD8_canonical_marker_dotplot.png", width=6.35)
    add_caption(doc, "图5", "CD8 cluster的canonical marker DotPlot。", "各cluster均需联合T/CD8、naive/Tcm、GZMK、cytotoxic和NK-like多marker解释。NKG7、GNLY、PRF1等高表达不自动等同于NK污染，CD8A/CD8B dropout也不自动排除真实CD8细胞。")

    add_image(doc, POLISHED / "Fig06_CD8_program_heatmap.png", width=6.35)
    add_caption(doc, "图6", "冻结11-cluster的多程序证据热图。", "不同cluster呈现naive/Tcm、memory、GZMK、cytotoxic、cycling、IFN和stress等连续程序。程序和状态可以叠加，因此不能把单一高分直接当作独立lineage。")

    doc.add_page_break()
    add_heading(doc, "6. 目标相容性暂定CD8候选细胞", 1)
    add_metrics(doc, [("127", "provisional candidate"), ("473", "supporting unresolved"), ("21", "strict overlap"), ("0", "high-confidence target")])
    add_para(doc, "当前冻结名称为“目标相容性暂定CD8候选细胞”（target-compatible provisional CD8 candidate）。127/127均通过预定义的多程序联合门禁，但这一定义只表示与目标表型相容，不等于已验证的stem-like、progenitor-like或Tpex细胞类型。")

    gate_rows = [
        ["身份轴", "CD3D/CD3E/TRAC/CD247/CD8A/CD8B", "保留T/CD8多marker支持"],
        ["memory/self-renewal轴", "TCF7/LEF1/IL7R/BCL2/SLAMF6/ID3/MAL", "需要多marker与program支持；非单TCF7"],
        ["context轴", "PDCD1/TIGIT/TOX/LAG3/HAVCR2/CTLA4/ENTPD1/TNFRSF9/NR4A/CXCL13", "提供情境证据，单独不足以定名"],
        ["竞争解释", "naive/Tcm、GZMK transition、cytotoxic/terminal、NK-like", "与候选轴并行比较"],
        ["混杂排查", "cycling、IFN、IEG/stress、CD4/γδT/MAIT/myeloid", "高混杂者不进入127"],
    ]
    add_table(doc, ["证据层", "代表marker/program", "门禁含义"], gate_rows, widths=[1.2, 3.45, 1.8], font_size=8)

    add_heading(doc, "6.1 127与473必须严格分开", 2)
    candidate_rows = [
        ["127 provisional candidate", "GSE314596 121；GSE198750 5；GSE184073 1", "冻结条码集合；可作定位、marker/program与来源描述"],
        ["473 supporting unresolved", "GSE314596 436；GSE198750 16；GSE184073 11；GSE131778 6；GSE317680 4", "保留为memory-supporting/dataset-dominant unresolved；不得并入127"],
    ]
    add_table(doc, ["集合", "dataset分布", "当前地位"], candidate_rows, widths=[1.45, 3.15, 1.85], font_size=8)

    add_heading(doc, "6.2 127在CD8 cluster中的分布", 2)
    c127_rows = [
        ["0", "16"], ["1", "55"], ["2", "22"], ["3", "2"], ["4", "4"], ["5", "20"], ["6", "1"], ["8", "2"], ["9", "5"],
    ]
    add_table(doc, ["CD8 cluster", "127 candidate细胞数"], c127_rows, widths=[2.8, 2.8], font_size=8.5)
    add_para(doc, "候选细胞分散于9个cluster，说明它们是跨cluster的多程序门控集合，而不是把某一个cluster整体改名。Cluster 1贡献最多，但仍保留GZMK–cytotoxic transition边界。", size=9.5)

    add_image(doc, POLISHED / "Fig07_CD8_candidate_program_overview.png", width=6.35)
    add_caption(doc, "图7", "候选臂与naive、GZMK、cytotoxic/NK及状态对照的多程序概览。", "候选判定来自多个轴的联合关系，而不是单基因阳性。该图用于展示证据框架和竞争解释，不能替代跨队列生物学验证。")

    add_heading(doc, "6.3 目前支持与不足", 2)
    support_rows = [
        ["支持", "多marker T/CD8身份；memory-preserving与context联合门禁；低terminal/NK/state/competing flags；覆盖27个sample_batch"],
        ["不足", "high-confidence=0；GSE314596占121/127；跨dataset一致性弱；memory程序跨样本稳定性不足；naive/Tcm与GZMK/activation边界仍重叠"],
        ["因此", "可以冻结“目标相容性暂定候选集合”，不能冻结stem-like/progenitor-like/Tpex身份"],
    ]
    add_table(doc, ["判断", "依据"], support_rows, widths=[0.9, 5.5], font_size=8.4)

    add_heading(doc, "7. Metadata Gate与统计边界", 1)
    add_para(doc, "CD8-METADATA-GATE-01已通过但带限制。它解决了dataset→sample→donor/pool→condition的权威映射，也明确了哪些描述可以进行；它没有自动创造足够的生物学重复，因此没有授权疾病推断或pseudobulk。")

    eligibility_rows = [
        ["GSE317680", "verified donor/sample；P4保留同donor跨condition", "donor/sample覆盖描述", "正式Ctl/Athero/CAV推断；pseudobulk"],
        ["GSE198750", "3 verified donors；library先供体内聚合", "non-diseased reference覆盖描述", "称healthy；队列内疾病效应"],
        ["GSE131778", "4 donor groups；library先供体内聚合", "Atherosclerosis donor-group描述", "把library当n=8；无内部对照的疾病效应"],
        ["GSE184073", "SAP/ACS pooled units", "pool-level免疫状态描述", "donor-level SAP/ACS推断；whole-tissue composition"],
        ["GSE314596", "26 working sample units", "sample-level描述；scrublet敏感性", "称为donor；使用未解析临床字段做疾病推断"],
        ["GSE218166", "mapping/sensitivity only", "跨平台敏感性说明", "discovery、composition、127 routing或疾病推断"],
    ]
    add_table(doc, ["Dataset", "当前统计单位", "允许", "不允许"], eligibility_rows, widths=[0.8, 2.0, 1.55, 2.1], font_size=7.5)

    add_heading(doc, "7.1 127的已授权描述", 2)
    for text in [
        "dataset分布：GSE314596 121、GSE198750 5、GSE184073 1；",
        "覆盖27个sample_batch；GSE198750的5个细胞覆盖3个verified donors；",
        "GSE184073的1个细胞只可表述为来自SAP pool；",
        "GSE314596的121个细胞只能按working sample unit描述，不能转换为donor结论；",
        "scrublet score可评估的127细胞为121个，其中2个>0.2；该阈值只作敏感性标记，不自动删除。",
    ]:
        add_bullet(doc, text)

    add_heading(doc, "7.2 当前不能做疾病统计的原因", 2)
    add_numbered(doc, "各数据集的组织来源、富集方式、平台和临床condition不等价，不能把pooled cells当作重复。", 1)
    add_numbered(doc, "GSE314596尚不能把sampleID解释为donor，核心候选又高度集中于该队列。", 2)
    add_numbered(doc, "GSE317680的Athero与CAV各仅2个donors，CD8层仅48个细胞且127候选为0。", 3)
    add_numbered(doc, "GSE184073为分组混池的CD45+队列，无法回溯个体；GSE131778没有内部正常对照。", 4)
    add_numbered(doc, "因此当前只允许来源与覆盖描述，不允许正式Ctl/Athero/CAV效应、pseudobulk或跨dataset疾病比较。", 5)

    add_heading(doc, "8. 当前阶段结论", 1)
    conclusions = [
        "已建立并冻结由四个primary队列构成的262,773-cell人类冠状动脉whole-tissue atlas；GSE184073和GSE218166的辅助角色已与组织组成分母分开。",
        "已完成49,783-cell unified T atlas和16,323-cell conventional CD8 atlas；CD8层冻结为11个独立cluster，并保留unresolved与state边界。",
        "在不重聚类、不改单细胞入口的前提下，固定得到127个目标相容性暂定CD8候选细胞；另有473个supporting unresolved细胞，二者严格分离。",
        "127个候选具备T/CD8、memory和context多程序联合证据，并排除了明显terminal/NK/state/competing-lineage解释；但high-confidence target set为0，跨dataset鲁棒性不足。",
        "本阶段可以向导师汇报“候选集合存在、位置可追溯、分析边界明确”，不能汇报疾病富集、因果机制或正式stem-like/progenitor-like/Tpex身份。",
    ]
    for idx, c in enumerate(conclusions, start=1):
        add_numbered(doc, c, idx)

    add_heading(doc, "9. 下一阶段建议（待导师确认）", 1)
    add_info_box(doc, "建议优先请导师确认的两个问题", [
        "是否接受当前127-cell operational candidate作为后续生物学解释的固定起点；",
        "是否优先补齐GSE314596 donor/condition元数据，还是先开展不依赖疾病标签的候选身份与外部正交验证。",
    ], fill=AMBER)

    add_heading(doc, "A. 若导师认可当前candidate方向", 2)
    for text in [
        "先补充独立/正交身份证据：TCR、已有ADT、空间或独立队列；",
        "在冻结127不变的前提下，解释stemness/memory、GZMK transition、cytotoxic/exhaustion和state confounders；",
        "完成GSE314596 donor/condition闭合后，重新评估donor-level设计与pseudobulk可行性；",
        "再依次考虑trajectory、巨噬细胞/EC/SMC/fibroblast互作和外部验证。",
    ]:
        add_bullet(doc, text)

    add_heading(doc, "B. 若导师认为candidate定义需调整", 2)
    add_para(doc, "先讨论生物学定义、marker/program组合和目标表型的必要/排除条件。本报告不重新筛选127，也不通过调阈值或重聚类制造更“漂亮”的目标群。")

    add_heading(doc, "10. 汇报时建议使用的表述", 1)
    phrase_rows = [
        ["推荐", "目标相容性暂定CD8候选细胞；reviewed working annotation；cross-platform sensitivity；non-diseased reference"],
        ["暂不使用", "stem-like CD8；progenitor-like CD8；Tpex；健康对照；疾病富集；独立验证"],
        ["统计表述", "sample/donor/pool覆盖描述，不提供疾病p值或pooled-cell推断"],
    ]
    add_table(doc, ["类别", "表述"], phrase_rows, widths=[1.0, 5.4], font_size=8.8)

    add_para(doc, "附注：本报告为导师阶段性候选稿。所有数字、标签与边界均来自冻结对象、reviewed metadata、统筹验收报告和既有图件；未在报告制作过程中运行新的PCA、Harmony、聚类、重注释或疾病分析。", size=8.5, color=DARK_GREY, italic=True, before=10)
    add_para(doc, "配套文件：ATLAS-REPORT-01_figure_inventory.csv；ATLAS-REPORT-01_source_evidence_map.csv。", size=8.5, color=DARK_GREY)

    REPORTS.mkdir(parents=True, exist_ok=True)
    doc.save(OUT_DOCX)


if __name__ == "__main__":
    build_companion_tables()
    build_docx()
    print(OUT_DOCX)
    print(OUT_FIG_INV)
    print(OUT_EVIDENCE)
