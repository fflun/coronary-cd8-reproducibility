const fs = require("fs");
const path = require("path");
const {
  Document, Packer, Paragraph, TextRun, Table, TableRow, TableCell, ImageRun,
  Header, Footer, AlignmentType, HeadingLevel, BorderStyle, WidthType,
  ShadingType, PageNumber, LevelFormat, VerticalAlign,
} = require("docx");

const ROOT = path.resolve(__dirname, "../..");
const FIG = path.join(ROOT, "results", "figures", "revision_v6");
const OUT = path.join(ROOT, "reports", "六个数据集T细胞注释结果_revision_v6.docx");

const PAGE_W = 11906;
const PAGE_H = 16838;
const MARGIN = 1134;
const CONTENT_W = PAGE_W - MARGIN * 2;
const FONT = "Microsoft YaHei";

const border = { style: BorderStyle.SINGLE, size: 4, color: "BFBFBF" };
const borders = { top: border, bottom: border, left: border, right: border };
const headFill = "1F4E79";
const altFill = "F2F6FA";

const SIZES = {
  "Fig01_six_dataset_overview.png": [1688, 984],
  "Fig02_T_lineage_percent.png": [1688, 984],
  "Fig03_T_subtype_percent.png": [2087, 1061],
  "Fig04_CD8_state_counts.png": [1688, 1023],
  "Fig05_confidence.png": [1688, 984],
  "Fig06_stem_marker_664_vs_1240.png": [1649, 984],
  "Fig07_stem_ADT.png": [1688, 987],
  "Fig08_donor_HF_median.png": [1532, 984],
  "Fig09_donor_664_points.png": [1688, 1023],
  "Fig10_664_donor_share.png": [1627, 1100],
  "Fig11_usable_vs_low.png": [1791, 946],
  "FigU_GSE131778_T_UMAP.png": [1296, 972],
  "FigU_GSE184073_T_UMAP.png": [1296, 972],
  "FigU_GSE198750_T_UMAP.png": [1296, 972],
  "FigU_GSE218166_T_UMAP.png": [1296, 972],
  "FigU_GSE314596_CD8_state_UMAP.png": [1440, 1007],
  "FigU_GSE314596_stem664_UMAP.png": [1332, 972],
  "FigU_GSE317680_T_UMAP.png": [1296, 972],
};

function p(text, opts = {}) {
  return new Paragraph({
    spacing: { after: opts.after ?? 160, before: opts.before ?? 0, line: 276 },
    alignment: opts.align || AlignmentType.LEFT,
    children: [new TextRun({ text, font: FONT, size: opts.size || 22, bold: !!opts.bold, color: opts.color || "222222", italics: !!opts.italics })],
  });
}

function h1(text) {
  return new Paragraph({
    heading: HeadingLevel.HEADING_1,
    spacing: { before: 280, after: 160 },
    border: { bottom: { style: BorderStyle.SINGLE, size: 12, color: "1F4E79", space: 4 } },
    children: [new TextRun({ text, font: FONT, size: 32, bold: true, color: "1F4E79" })],
  });
}

function h2(text) {
  return new Paragraph({
    heading: HeadingLevel.HEADING_2,
    spacing: { before: 220, after: 120 },
    children: [new TextRun({ text, font: FONT, size: 26, bold: true, color: "2E75B6" })],
  });
}

function caption(text) {
  return new Paragraph({
    spacing: { after: 240, before: 60 },
    children: [new TextRun({ text, font: FONT, size: 18, italics: true, color: "555555" })],
  });
}

function bullet(text) {
  return new Paragraph({
    numbering: { reference: "bullets", level: 0 },
    spacing: { after: 80 },
    children: [new TextRun({ text, font: FONT, size: 22 })],
  });
}

function img(name, maxPx = 610) {
  const [w, h] = SIZES[name];
  const width = maxPx;
  const height = Math.round(maxPx * h / w);
  return new Paragraph({
    alignment: AlignmentType.CENTER,
    spacing: { before: 80, after: 40 },
    children: [new ImageRun({
      type: "png",
      data: fs.readFileSync(path.join(FIG, name)),
      transformation: { width, height },
      altText: { name, description: name, title: name },
    })],
  });
}

function cell(text, width, opts = {}) {
  return new TableCell({
    borders,
    width: { size: width, type: WidthType.DXA },
    shading: { fill: opts.fill || "FFFFFF", type: ShadingType.CLEAR },
    margins: { top: 60, bottom: 60, left: 80, right: 80 },
    verticalAlign: VerticalAlign.CENTER,
    children: [new Paragraph({
      alignment: opts.align || AlignmentType.LEFT,
      children: [new TextRun({
        text: String(text),
        font: FONT,
        size: opts.size || 18,
        bold: !!opts.bold,
        color: opts.color || "222222",
      })],
    })],
  });
}

function makeTable(headers, rows, widths) {
  const head = new TableRow({
    children: headers.map((h, i) => cell(h, widths[i], { fill: headFill, bold: true, color: "FFFFFF", align: AlignmentType.CENTER })),
  });
  const body = rows.map((r, ri) => new TableRow({
    children: r.map((v, i) => cell(v, widths[i], {
      fill: ri % 2 ? altFill : "FFFFFF",
      align: i === 0 ? AlignmentType.LEFT : AlignmentType.CENTER,
      bold: i === 0,
    })),
  }));
  return new Table({
    width: { size: CONTENT_W, type: WidthType.DXA },
    columnWidths: widths,
    rows: [head, ...body],
  });
}

const w = [2100, 1508, 1508, 1508, 1508, 1506]; // 9638

const doc = new Document({
  styles: {
    default: { document: { run: { font: FONT, size: 22 } } },
    paragraphStyles: [
      { id: "Heading1", name: "Heading 1", basedOn: "Normal", next: "Normal", quickFormat: true,
        run: { size: 32, bold: true, font: FONT, color: "1F4E79" },
        paragraph: { spacing: { before: 280, after: 160 }, outlineLevel: 0 } },
      { id: "Heading2", name: "Heading 2", basedOn: "Normal", next: "Normal", quickFormat: true,
        run: { size: 26, bold: true, font: FONT, color: "2E75B6" },
        paragraph: { spacing: { before: 220, after: 120 }, outlineLevel: 1 } },
    ],
  },
  numbering: {
    config: [{
      reference: "bullets",
      levels: [{ level: 0, format: LevelFormat.BULLET, text: "•", alignment: AlignmentType.LEFT,
        style: { paragraph: { indent: { left: 420, hanging: 220 } } } }],
    }],
  },
  sections: [{
    properties: {
      page: {
        size: { width: PAGE_W, height: PAGE_H },
        margin: { top: MARGIN, bottom: MARGIN, left: MARGIN, right: MARGIN },
      },
    },
    headers: {
      default: new Header({ children: [new Paragraph({
        border: { bottom: { style: BorderStyle.SINGLE, size: 8, color: "1F4E79", space: 6 } },
        spacing: { after: 80 },
        children: [
          new TextRun({ text: "血管疾病 scRNA-seq  |  stem-like CD8 T 细胞注释", font: FONT, size: 16, color: "1F4E79" }),
          new TextRun({ text: "    revision_v6", font: FONT, size: 16, color: "888888" }),
        ],
      })] }),
    },
    footers: {
      default: new Footer({ children: [new Paragraph({
        border: { top: { style: BorderStyle.SINGLE, size: 6, color: "BFBFBF", space: 6 } },
        alignment: AlignmentType.RIGHT,
        children: [
          new TextRun({ text: "仅描述，未做疾病推断  |  第 ", font: FONT, size: 14, color: "888888" }),
          new TextRun({ children: [PageNumber.CURRENT], font: FONT, size: 14, color: "888888" }),
          new TextRun({ text: " 页", font: FONT, size: 14, color: "888888" }),
        ],
      })] }),
    },
    children: [
      p("六个目标数据集 T / CD8 细胞注释结果", { size: 40, bold: true, color: "1F4E79", after: 80 }),
      p("现行口径 revision_v6  |  2026-08-15  |  只在 coronary_Tcell 完成", { size: 20, color: "666666", after: 80 }),
      p("这份材料把表格收成图和结论。正式数字以 results/tables/revision_v6_six_dataset_summary.csv 为准。未覆盖作者或 v4 RDS。", { size: 20, color: "444444" }),

      h1("1. 先看结论"),
      p("六个 GEO 队列都标完了，但只有 GSE314596 能当主证据。stem-like CD8 工作候选只有 664 个细胞，而且只出现在这一队。"),
      bullet("GSE314596：CITE-seq，T 保留 38,756，锁定 CD8 13,720，stem-like 664。ADT 确认 CD8+、CD45RA>RO。"),
      bullet("GSE198750 / GSE184073：单队列能分开 CD4 / GZMK CD8 / 细胞毒。184073 是 CD45+ 分选，不能当全组织比例。"),
      bullet("GSE131778 / GSE317680：细胞少，但单队列已经能分开 CD4 与 CD8（锁定 CD8 分别为 83 和 99）。"),
      bullet("GSE218166：plate-seq，保留 1,871 全是 Low，锁定 CD8 = 0。"),
      bullet("664 不是疾病差异：9 个供体为 0；sample25+WashU1+sample36 占 66%。宽口径 1,904 看起来均匀，其实混进了 GZMK 记忆细胞。"),
      p("没有 TCR，没有做过疾病检验。HF = Donor/ICM/NICM 仍是数据模式推断。"),

      h1("2. 六个队列差多少"),
      img("Fig01_six_dataset_overview.png"),
      caption("图 1. 六个目标队列的 T 保留、锁定 CD8 和 stem-like 细胞数（对数轴）。stem-like 只在 GSE314596 出现。单位：细胞。来源：revision_v6_six_dataset_summary.csv。"),
      img("Fig11_usable_vs_low.png"),
      caption("图 2. T 保留里 High/Moderate 与 Low 的细胞数。218166 全部 Low；131778 一半以上 Low。这决定了哪些队列能进后续比较。"),
      makeTable(
        ["数据集", "T 保留", "锁定 CD8", "stem-like", "质量", "注意"],
        [
          ["GSE314596", "38,756", "13,720", "664", "高", "主队列，有 ADT"],
          ["GSE198750", "4,360", "1,504", "0", "中高", "对照冠脉"],
          ["GSE184073", "1,058", "550", "0", "中高", "CD45+ 分选"],
          ["GSE218166", "1,871", "0", "0", "低", "plate-seq，全 Low"],
          ["GSE131778", "835", "83", "0", "中", "细胞少"],
          ["GSE317680", "298", "99", "0", "中", "细胞少"],
        ],
        [1900, 1400, 1400, 1300, 1100, 2538]
      ),
      p("锁定 CD8 = 谱系 CD8_T 且置信度 High/Moderate。GSE314596 用纯化 CD8 对象。NK/ILC 不计入 T 保留。", { size: 18, color: "555555", after: 200 }),

      h1("3. T 细胞亚型"),
      img("Fig03_T_subtype_percent.png"),
      caption("图 3. 各队列 T 保留细胞的亚型百分比。314596 能分出 naive/Tcm、memory、Treg、GZMK、细胞毒；218166 以 mixed 为主；317680 几乎只有 CD4 memory 和 CD8 cytotoxic。单位：占该队列 T 保留的 %。"),
      img("Fig02_T_lineage_percent.png"),
      caption("图 4. 谱系组成。图中 CD8 T 含 Low 的 pending，不等于锁定 CD8。"),
      img("Fig05_confidence.png"),
      caption("图 5. 注释置信度。只有 High/Moderate 适合作为亚型结论。"),

      h1("4. 锁定的 CD8"),
      img("Fig04_CD8_state_counts.png"),
      caption("图 6. 锁定 CD8 的状态。314596 以 GZMK em 为主，stem-like 664 只是底部一小截。218166 锁定 CD8 为 0。"),
      img("FigU_GSE314596_CD8_state_UMAP.png", 580),
      caption("图 7. GSE314596 锁定 CD8 的 UMAP（unified CD8，n=13,720）。stem-like（蓝）在 naive/Tcm 一端；Temra（粉）分开；GZMK（绿）占主体。"),

      h1("5. stem-like 候选：664"),
      p("定义：旧纯化对象 cluster 9 的 691 ∩ 统一 CD8 cluster 0/10 ∩ 保留细胞 = 664。宽口径 cluster 0+10 = 1,904，其中多出的 1,240 不是同一群。"),
      img("FigU_GSE314596_stem664_UMAP.png", 560),
      caption("图 8. 664 个细胞在 CD8 UMAP 上聚在 naive 端，不是散在各处。"),
      img("Fig06_stem_marker_664_vs_1240.png"),
      caption("图 9. RNA：664 的 TCF7/CCR7/SELL 明显高于宽口径多余的 1,240；GZMK 8.4% vs 47.7%。阳性 = RNA data 层 >0。"),
      img("Fig07_stem_ADT.png"),
      caption("图 10. ADT：664 是 CD45RA>RO（naive 表型），1,240 偏 CD45RO。两组 ADT CD8 都 >95%。来源：GSE314596_CD8_purified.rds。"),
      img("Fig08_donor_HF_median.png"),
      caption("图 11. 供体中位比例。宽口径 1,904 在 Donor/ICM/NICM 都约 12%，看起来像“疾病无关的普遍存在”；664 则是 Donor 0.60 / ICM 2.92 / NICM 0.25。两套数不是同一群细胞。n_CD8≥20，26 个供体。仅描述，未做检验。"),
      img("Fig09_donor_664_points.png"),
      caption("图 12. 每个供体一个点。NICM 的高点是 sample25（约 30%）；多数供体接近 0。不能写成 ICM/NICM 差异。"),
      img("Fig10_664_donor_share.png", 520),
      caption("图 13. 664 个细胞的供体来源。sample25+WashU1+sample36 = 439/664 = 66%。"),

      h1("6. 其余五队 UMAP"),
      img("FigU_GSE184073_T_UMAP.png", 500),
      caption("图 14. GSE184073 单队列：CD4 naive/memory、GZMK、Temra、细胞毒分开。紫色 low_T_identity 已 EXCLUDE。n=1,131。"),
      img("FigU_GSE198750_T_UMAP.png", 500),
      caption("图 15. GSE198750：CD4 memory、GZMK CD8、细胞毒可分。粉岛是 NK_like（不进 T 保留）。绿岛是 cytotoxic pending，不锁 CD8。n=4,726。"),
      img("FigU_GSE131778_T_UMAP.png", 500),
      caption("图 16. GSE131778 单队列已拆出 CD4 memory 和 GZMK CD8。大量 mixed 仍在。n=835。"),
      img("FigU_GSE317680_T_UMAP.png", 500),
      caption("图 17. GSE317680：CD4 memory 199 与 CD8 cytotoxic 99。细胞少，但谱系能分开。n=298。"),
      img("FigU_GSE218166_T_UMAP.png", 500),
      caption("图 18. GSE218166 细胞级标签混在一起，这是 plate-seq 的限制，不是没标。UMAP 仅在内存计算，未写回 RDS。全部 Low。"),

      h1("7. 方法（简）"),
      bullet("输入：coronary_Tcell 内已有对象，未从 FASTQ 重比对。"),
      bullet("单队列：QC → DoubletFinder（Seurat5 兼容重写，期望率 7.5%）→ 多 marker 抽 T → 本队列聚类。"),
      bullet("GSE314596 T/CD8 标签来自统一对象的 v6 修补表；stem-like 锚在单队列旧 cluster 9。"),
      bullet("CD8 锁定：CD8A/B 程序 + CD4 低；有 ADT 的队列用蛋白复核。IFN/周期/应激只作 state。"),
      bullet("stem-like 不用 TCF7 单基因；664 还要求与终末细胞毒互斥，并通过 ADT RA>RO。"),

      h1("8. 限制，以及不要写成的话"),
      bullet("没有 TCR/克隆型，664 仍是工作候选。"),
      bullet("HF 编码未对照 Science 补充表。"),
      bullet("不要把 1,904 / 2,574 / 3,930 当 stem-like。"),
      bullet("不要把六个队列的细胞比例放在一起做疾病比较。"),
      bullet("不要把 218166 的 CD8 转录阳性当成锁定 CD8。"),
      p("下一步如果做，只对 GSE314596 的 664 做供体级描述或补 TCR，而不是再标一遍细胞。", { after: 80 }),
    ],
  }],
});

Packer.toBuffer(doc).then((buf) => {
  fs.writeFileSync(OUT, buf);
  console.log("WROTE", OUT, "bytes", buf.length);
});
