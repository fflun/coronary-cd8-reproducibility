"""Writing/layout only. Immutable accepted results; no expression or statistics."""
from pathlib import Path
import csv, hashlib, io, json, re, shutil, sys
from datetime import datetime, timezone
from xml.sax.saxutils import escape
from pypdf import PdfReader, PdfWriter, Transformation
from reportlab.pdfgen import canvas
from reportlab.lib import colors
from reportlab.lib.styles import ParagraphStyle
from reportlab.platypus import Paragraph, SimpleDocTemplate, Table, TableStyle, Spacer
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

ROOT = Path(__file__).resolve().parents[2]
TAG = 'HUMAN-CD8-SNN10-MAINFIG-RESULTS-INTEGRATION-01'
OUT = ROOT/'reports'/f'{TAG}_v2'
FIG = ROOT/'results/figures'/f'{TAG}_v2'
OLD = ROOT/'results/figures'/f'{TAG}_v1'
TAB = ROOT/'results/tables/HUMAN_CD8_LUO_TARGET_FUNCTION_COMPARISON_01'
NEW = ROOT/'results/figures/HUMAN_CD8_LUO_TARGET_FUNCTION_COMPARISON_01'
GZ = ROOT/'results/HUMAN_GSE314596_SNN10_GZMK_CLINICAL_GAP_01_v1/run01/figures'
FUNC = ROOT/'results/HUMAN_GSE314596_SNN10_WITHIN_DONOR_FUNCTION_01_v1/run01/figures/01_donor_differences.pdf'
PREV = ROOT/'reports'/f'{TAG}_v1b/Results_中英与图注.md'
ACCEPT = ROOT/'reports/HUMAN-CD8-LUO-TARGET-FUNCTION-COMPARISON-01_controller_acceptance.md'
SOURCES = [PREV, ACCEPT, ROOT/'STATUS.md', FUNC, *sorted(OLD.glob('*.pdf')),
           *sorted(NEW.glob('*.pdf')), *sorted(GZ.glob('*.pdf')), *sorted(TAB.glob('*.csv'))]
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
before = {str(p.relative_to(ROOT)):sha(p) for p in SOURCES}
assert not OUT.exists(), 'New-version directory already exists; do not overwrite'
OUT.mkdir(parents=True); FIG.mkdir(parents=True, exist_ok=False)
shutil.copy2(ROOT/'PROJECT_CURRENT.md', OUT/'PROJECT_CURRENT_before_integration.md')

md = PREV.read_text(encoding='utf-8')
def replace_once(old, new):
    global md
    assert md.count(old)==1, (old[:100], md.count(old))
    md = md.replace(old,new,1)
replace_once('版本：2026-10-21 v1b（纳入已验收GZMK临床探索）', '版本：2026-10-21 v2（并入已验收罗论文式DE与GO；保留v1b临床探索）')
replace_once('v1及其PDF保持历史原件；本v1b为现行可编辑文字，增加两张既有GZMK图的补充引用，未重新出图或导出新版PDF。', 'v1/v1b及其PDF保持历史原件。v2扩展图2为A同供者程序、B差异基因、C GO；图1/3原样保留，补充图S1–S4完整收录。只整合既有结果和图，不重绘数据、不新增分析。大图阅读册另附图2各原面板，供放大阅读；不是新的实验或独立验证。')
replace_once('than group 6 (Fig.2).', 'than group 6 (Fig.2A).')
replace_once('细胞毒/终末相关程序（图2）。', '细胞毒/终末相关程序（图2A）。')
en = '''### Differential expression added HLA-II and translation-related transcriptional context

Following the applicable marker-annotation and differential-expression-to-enrichment workflow of the Luo paper, we characterized group 10 without changing the frozen partition or memberships. In GSE314596, the cell-level comparison of 240 group-10 cells against the other 13,090 CD8 cells tested 4,538 genes and identified 155 upregulated and 49 downregulated genes (Seurat Wilcoxon test, Bonferroni-adjusted P<0.05 and |log2FC|≥0.25; Fig.2B). These analyses described expression within the existing RNA-defined states; they were not additional donor-level tests. Genes already used for state annotation or program definitions were flagged in the source tables and were not treated as independent identity evidence.

Upregulated genes were over-represented in HLA-II-associated antigen-processing/presentation, immune-receptor and activation-regulatory annotations, together with ribosomal and cytoplasmic-translation annotations (Fig.2C and the complete GO table). The HLA-II antigen-presentation term GO:0019886 included eight genes, including CD74 and HLA class-II members (BH-adjusted P=5.38×10^-6). Cytoplasmic translation (GO:0002181) included 21 genes (BH-adjusted P=4.75×10^-5), providing additional transcriptional context rather than a direct measurement of protein synthesis. Downregulated genes included seven genes assigned to cell killing (GO:0001906; BH-adjusted P=0.0247). Related GO terms shared genes and were not independent functional validations. HLA-II enrichment refined the previously observed expression signal rather than establishing antigen-presenting function.

Fixed comparator contrasts further located this state. Relative to the naive/Tcm-associated group 6, group 10 had higher GZMK, CCL5, NKG7 and PRF1 expression and lower TCF7 expression. Relative to the strongly cytotoxic group 8, it retained more memory-associated expression and lower cytotoxic-gene expression. The pooled group-0/3 contrast showed higher SELL, IL7R and TCF7 and lower GZMK expression; this cell-level contrast did not supersede the weaker within-donor memory trends against groups 0 and 3 separately. The cell-level comparisons and the previous donor-level score comparisons addressed different statistical units.

Group 10 was concentrated in one study (240/245 cells), and sample37 contributed 107/240 cells within that study. No depth adjustment was introduced in this DE/GO analysis. Accordingly, the findings supported a memory-associated state with effector and HLA-II transcriptional features, not demonstrated antigen presentation, translation rate, self-renewal or exhausted-progenitor function. ENTPD1 was not used as a principal state claim because its overall increase was concordant in only 7/21 evaluable working samples. KEGG was not evaluated because the resource could not be retrieved; it was not interpreted as a negative enrichment result.

'''
replace_once('### A carotid study provided partial support', en+'### A carotid study provided partial support')
zh = '''### 3. 差异基因增加了HLA-II及翻译相关转录背景

按罗论文适用的“组合marker注释—差异基因—功能富集”顺序，我们在不改变既有分区或成员的前提下进一步表征群10。在GSE314596内，240个群10细胞与其余13,090个CD8细胞比较，4,538个可检验基因中有155个上调、49个下调（Seurat细胞级Wilcoxon检验，Bonferroni校正P<0.05且|log2FC|≥0.25；图2B）。这些是原RNA状态内的表达描述，不是新增供者级推断。已用于注释或程序定义的基因在来源表中单独标记，不用于再次独立证明身份。

上调基因的GO过度富集涉及HLA-II相关抗原加工呈递、免疫受体及激活调节注释，以及核糖体/胞质翻译相关条目（图2C及完整GO表）。其中HLA-II相关呈递条目GO:0019886命中CD74及HLA-II成员等8个基因，BH校正P=5.38×10^-6；胞质翻译GO:0002181命中21个基因，BH校正P=4.75×10^-5，作为新增转录背景，不代表已测得蛋白合成增强。下调基因中7个命中cell killing条目GO:0001906，BH校正P=0.0247。多个条目共享基因，不是多次独立功能验证；HLA-II富集是既有信号的基因级细化，不是抗原呈递功能确证。

固定参照进一步限定其位置：相对naive/Tcm相关群6，群10的GZMK、CCL5、NKG7和PRF1较高、TCF7较低；相对强细胞毒群8，记忆相关表达较多、细胞毒相关表达较低。群0+3合并参照的细胞级比较显示SELL、IL7R和TCF7较高、GZMK较低，但不能替换此前分别对群0、3所得的较弱同供者记忆趋势。细胞级DE与供者级程序比较的统计单位不同，不能混称新增患者复现。

群10的245个细胞中240个来自单一研究，sample37贡献该研究内107/240个细胞；本次DE/GO没有校正深度。因此，这些结果扩展“记忆伴效应及HLA-II表达”的转录状态描述，不证明抗原呈递、翻译速率、自我更新或耗竭前体功能。ENTPD1虽有总体上调，但仅7/21可评价工作样本同向，不作主要身份依据。KEGG因资源获取失败未评价，不能写成无富集。

'''
replace_once('### 3. 独立颈动脉数据', zh+'### 4. 独立颈动脉数据')
replace_once('### 4. 状态差异与未明确', '### 5. 状态差异与未明确')
start=md.index('### Figure 2. '); end=md.index('### Figure 3. ', start)
md=md[:start]+'''### Figure 2. Within-donor differences and additional DE/GO context of group 10

A，完整复用既有九格供者级程序比较，不删除不显著格。列为群10分别减群6、0、3，行为记忆保持、GZMK相关效应及细胞毒/终末程序；两群各≥5细胞，各比较14位供者。黑线为供者等权差值中位数，空圈为保留的sample37。原双侧配对Wilcoxon符号秩检验exact=FALSE、correct=TRUE；九项统一Holm校正。相对0/3的记忆P=0.050243/0.060185，不能按图上四舍五入视为显著。

B，原主DE火山图完整嵌入：GSE314596群10共240细胞，对其余13,090细胞；4,538基因被检验，155上/49下。DE选择阈值为Bonferroni校正P<0.05及|log2FC|≥0.25；该P不是A的供者级P，也不是GO的BH校正。横轴及纵轴、点和原标签均不改。三个固定解释参照的完整DE保留原表，不另筛图中“最好看”的对照。

C，原GO六格图完整嵌入，主DE上/下调分开，BP/CC/MF分别检验及BH校正。气泡/颜色/原图灰色非显著条目沿原编码保留，展示的是原图各家族前列条目，不是完整结果。胞质翻译BP条目的准确数值来自完整GO表，不能声称它必然在前列展示图中。可检验映射背景为4,451个唯一基因，按本体可注释背景再取交集；基因集大小10–500。GO为ORA而非GSEA，不给NES。123个校正通过条目相互重叠，不是123项独立功能；下调CC无校正通过项。KEGG未评价，无KEGG图。

A–C分别是既有供者级比较、细胞级表达和同RNA基因集注释，不能当三次独立验证。sample37、来源集中、未校正深度及定义相关基因标记均保留。图2总览为阅读拼版，原A/B/C各自全尺寸页面随阅读册附后；全部面板等比例完整嵌入，不裁切或重绘。

'''+md[end:]
replace_once('- 群10对群6稳定差异：图2、图S1', '- 群10对群6稳定差异：图2A、图S1')
replace_once('- 群10对群0/3的记忆优势：图2，趋势', '- 群10对群0/3的记忆优势：图2A，趋势')
replace_once('- 跨研究支持：图3', '- DE/GO补充描述：图2B/C，155上/49下及有限功能主题；不替换供者级结果，不证明实测功能。核糖体/翻译作为新增同RNA背景，HLA-II作为既有线索细化。完整表见下方证据索引。\n- 跨研究支持：图3')
replace_once('结构顺序为状态描述、同供者对照、独立研究支持、临床边界。', '结构顺序为状态描述、同供者对照、DE/GO功能注释、部分跨研究支持、临床边界。')
# Retain the prior change history as history; append current-version methods and provenance.
replace_once('### v1b写作变更说明', '### 历史v1b写作变更说明（不代表v2仍未整合）')
md += '''

## v2方法与统计口径补记

已落实原文适用的marker组合注释、四套UCell和FindMarkers→功能富集逻辑；不能声称所有原文参数均逐项原样复现。当前群号来自15群SNN工作分区，不是旧11群同号群。原文未报告项及必要适配已在冻结方法对照/任务书中记录。

新增写入的DE使用R4.5.3、Seurat5.5.1，RNA data层Wilcoxon；min.pct=0.1、logfc.threshold=0、pseudocount=1、以2为底，不下采样、不加入深度协变量。DE的Bonferroni分母为RNA assay全13,777基因，不是4,538；后者是本次主对照实际可检验数。群10对rest及6、0+3、8的细胞集合固定，四对照嵌套，不是四次复现。

GO采用clusterProfiler4.18.4、org.Hs.eg.db及GO.db3.22.0，GO本体日期2025-07-22、Entrez注释日期2025-Sep24。主对照4,538可检验基因映射为4,451唯一背景基因，87个未映射保留审计；BP/CC/MF实际本体背景分别4,175/4,320/4,301。每个方向×本体内独立BH，集合大小10–500，校正P<0.05。上调BP/CC/MF分别64/39/15条通过，下调2/0/3条通过。禁止把DE的Bonferroni、供者程序的Holm和GO的BH混写。KEGG资源失败，未计算；不追加替代数据库。

本轮仅文字/版面整合，没有读取RDS、重算统计、重新评分或改变成员。原127/473、A90/B222及其他名单保留；本稿研究状态不与这些历史候选等同。

## 完整证据索引（冻结原表，不另算数值）

- [DE完整汇总](../../results/tables/HUMAN_CD8_LUO_TARGET_FUNCTION_COMPARISON_01/DE_summary.csv)
- [主DE全部基因](../../results/tables/HUMAN_CD8_LUO_TARGET_FUNCTION_COMPARISON_01/DE_10_vs_rest.csv)
- [固定参照基因效应](../../results/tables/HUMAN_CD8_LUO_TARGET_FUNCTION_COMPARISON_01/fixed_reference_effects.csv)
- [全部GO结果与KEGG状态](../../results/tables/HUMAN_CD8_LUO_TARGET_FUNCTION_COMPARISON_01/ORA_all_results.csv)
- [全部命中基因](../../results/tables/HUMAN_CD8_LUO_TARGET_FUNCTION_COMPARISON_01/ORA_hit_genes.csv)
- [定义相关基因标记](../../results/tables/HUMAN_CD8_LUO_TARGET_FUNCTION_COMPARISON_01/gene_roles.csv)
- [正式DE/GO验收](../HUMAN-CD8-LUO-TARGET-FUNCTION-COMPARISON-01_controller_acceptance.md)

### v2变更与研究问题

研究问题：人源动脉CD8中，记忆相关表达与效应/HLA-II表达能否共同出现，它相对固定参照具有怎样的转录差异与功能注释？不是“必须证明Tpex”，也不把已有HLA-II生物学现象宣称首次发现。本稿的证据贡献是同细胞组合、同供者参照关系和有限跨研究支持的整合；具体创新性仍需全文与文献对照，不能由GO显著性代替。

已验证：上述既有描述与数值。待验证：独立功能、完全相同状态的外部复制及明确疾病关系。计划：仅供审阅当前主线，不启动其他科学任务。目标期刊和全论文图号尚未指定，本稿为可编辑Results模块，不宣称整篇论文已定稿。
'''
(OUT/'Results_中英与图注.md').write_text(md,encoding='utf-8')

README='''# 群10完整结果主线 v2：阅读入口与向老师汇报

状态：已验收DE/GO并入现有三张主图和中英文Results；无新增科学计算。旧v1/v1b、原图、原表、冻结名单和STATUS不变。

## 先看什么

1. `三张主图与补充图_阅读版.pdf`：图1状态组合；图2同供者区别+DE/GO；图3颈动脉部分支持。后附图2A/B/C大图及S1–S4，不是额外的新主图。
2. `Results_中英与图注.md`：可编辑主稿，含英文/中文Results、图注、方法补记及原表链接。
3. `Results_中英与图注_阅读版.pdf`：同稿阅读副本。

## 一分钟向老师汇报

老师，我按您指定论文的顺序，把CD8状态注释、参照比较和功能解释接起来了。群10不是最静息的naive样细胞，而是保留部分记忆相关表达，同时带有效应和HLA-II特征的状态。它相对群6的程序差别在同供者比较中比较稳定；相对普通GZMK效应记忆群的记忆优势则弱一些。

这次差异基因和GO把这个状态说得更具体：除了已有的HLA-II线索，还有核糖体、翻译及免疫调节相关的转录背景。另一批颈动脉数据支持其中的效应/HLA-II组合，但记忆部分没有完整复现。

所以当前可以写成一个“记忆相关CD8状态及其转录特征”的研究结果，尚不能称确证Tpex或证明功能。来源比较集中、深度还有限制，疾病关联没有建立；KEGG未完成。下一步先请您看这组主图是否符合您要的主线，而不是继续加零散分析。

## 三图讲法

|图|回答什么|一句话|
|---|---|---|
|图1|这种组合是否真的在同一批细胞中出现？|存在记忆、效应和HLA-II共同检出，但不是群10独有|
|图2A|它与固定参照有何不同？|对群6差异稳定，对群0/3的记忆差异较弱|
|图2B/C|这些差异涉及什么转录程序？|DE/GO细化HLA-II、免疫调节及核糖体/翻译背景，不是实测功能|
|图3|另一研究是否也看见类似组合？|部分支持，记忆关系及深度敏感性不完全一致|
|S1–S4|结果是否稳、与疾病是否有关？|保留供者敏感性及未确立疾病关联的完整结果|

## 保留的限制

- 群10为245细胞，240来自GSE314596；sample37贡献其中107个，仍保留。
- 群6非纯naive；新细胞级DE不能替代供者级比较。
- 深度未校正；核糖体和记忆相关差异尤其不能排除检出影响。
- 颈动脉只部分支持，不把C3/A/B等同群10。
- 比例/HLA-II未明确关联；GZMK差距方向保留但P=0.230，仍非确立疾病关联。
- KEGG为未评价，不是阴性；本轮不补算。

本包是结果模块，不是完整投稿论文。没有增加轨迹、疾病分析、评分、候选或新的数据集。
'''
(OUT/'README_阅读顺序与老师汇报.md').write_text(README,encoding='utf-8')

# Vector assembly: every source page stays complete and uniformly scaled.
BLUE=colors.HexColor('#183c57'); GRAY=colors.HexColor('#525d65')
placements=[]
def text(c,x,top,txt,width,size=14,bold=False):
    st=ParagraphStyle('t',fontName='Helvetica-Bold' if bold else 'Helvetica',fontSize=size,leading=size*1.35,textColor=BLUE if bold else GRAY)
    p=Paragraph(txt,st); _,h=p.wrap(width,2000);p.drawOn(c,x,c._pagesize[1]-top-h)
    return top+h
def assemble(name,w,h,title,subtitle,boxes,notes):
    b=io.BytesIO(); c=canvas.Canvas(b,pagesize=(w,h))
    text(c,32,20,title,w-64,24,True); text(c,32,57,subtitle,w-64,14)
    for x,y,label,width in notes:text(c,x,y,label,width,14,True)
    c.setFont('Helvetica',10); c.setFillColor(GRAY)
    c.drawString(32,18,'Accepted evidence only | v2 / 2026-10-21 | No new analysis | Full original panels preserved')
    c.save(); page=PdfReader(io.BytesIO(b.getvalue())).pages[0]
    for key,p,x,top,bw,bh in boxes:
        source=PdfReader(p).pages[0]; sw,sh=map(float,(source.mediabox.width,source.mediabox.height))
        scale=min(bw/sw,bh/sh); tx=x+(bw-sw*scale)/2;ty=h-top-bh+(bh-sh*scale)/2
        assert tx>=0 and ty>=30 and tx+sw*scale<=w and ty+sh*scale<=h-80
        page.merge_transformed_page(source,Transformation().scale(scale).translate(tx,ty))
        placements.append(dict(output=name,panel=key,source=str(p.relative_to(ROOT)),sha256=sha(p),scale=scale,operation='full-page uniform scale, no crop/redraw'))
    wr=PdfWriter();wr.add_page(page)
    with (FIG/name).open('wb') as f:wr.write(f)
    return FIG/name

for name in ['Fig1_state_context.pdf','Fig3_partial_cross_study_support.pdf','FigS1_function_sensitivity.pdf','FigS2_disease_composition.pdf']:
    shutil.copy2(OLD/name,FIG/name)
    placements.append(dict(output=name,panel='unchanged',source=str((OLD/name).relative_to(ROOT)),sha256=sha(OLD/name),scale=1,operation='byte-identical copy; historical v1 label retained'))
f2=assemble('Fig2_function_DE_GO.pdf',1800,1480,'FIGURE 2 | Reference differences and transcriptional context',
 'GSE314596 | A: donor-level programs; B: cell-level DE; C: GO annotations | These are not three independent validations',
 [('A',FUNC,30,125,810,608),('B',NEW/'01_target_vs_rest_volcano.pdf',30,800,810,608),('C',NEW/'02_GO_context.pdf',875,150,895,951)],
 [(30,96,'A  Within-donor program contrasts: all nine comparisons',810),(30,766,'B  Group 10 versus rest: 155 up / 49 down',810),
  (875,112,'C  GO over-representation: up/down and BP/CC/MF',895),
  (890,1130,'DE: Bonferroni; GO: separate BH within each direction/ontology. ORA, not GSEA.',860),
  (890,1200,'Shared genes connect multiple GO terms. HLA-II, activation regulation and translation-related annotations are not demonstrated functions.',860),
  (890,1300,'Sample37 retained (107/240). Source concentration and unadjusted depth remain. KEGG: NOT EVALUATED.',860)])
details=[]
for letter,p,title in [('A',FUNC,'Within-donor program differences'),('B',NEW/'01_target_vs_rest_volcano.pdf','Cell-level DE: group 10 versus rest'),('C',NEW/'02_GO_context.pdf','GO context: complete original six-panel figure')]:
    page=PdfReader(p).pages[0];w=float(page.mediabox.width);h=float(page.mediabox.height)
    details.append(assemble(f'Fig2{letter}_reading_detail.pdf',w+64,h+150,f'FIGURE 2{letter} | {title}',
      'Reading enlargement of the same accepted panel; not another analysis or main figure',[(letter,p,32,105,w,h)],[]))
for n,p in [('FigS3_GZMK_clinical_gap.pdf',GZ/'01_primary_and_ge3.pdf'),('FigS4_GZMK_sensitivity_depth.pdf',GZ/'02_LOO_and_depth.pdf')]:
    shutil.copy2(p,FIG/n); placements.append(dict(output=n,panel='unchanged',source=str(p.relative_to(ROOT)),sha256=sha(p),scale=1,operation='byte-identical copy'))
book=PdfWriter()
for p in [FIG/'Fig1_state_context.pdf',f2,FIG/'Fig3_partial_cross_study_support.pdf',*details,*[FIG/n for n in ['FigS1_function_sensitivity.pdf','FigS2_disease_composition.pdf','FigS3_GZMK_clinical_gap.pdf','FigS4_GZMK_sensitivity_depth.pdf']]]:
    book.append(str(p))
with (OUT/'三张主图与补充图_阅读版.pdf').open('wb') as f:book.write(f)

# Reading PDF, editable Markdown is the primary text. No graphs recreated here.
pdfmetrics.registerFont(TTFont('CN','C:/Windows/Fonts/simsun.ttc',subfontIndex=0))
def clean(s):
    s=re.sub(r'\[([^\]]+)\]\([^)]+\)',r'\1',s)
    return s.replace('−','-').replace('–','-').replace('—','-').replace('**','').replace('`','')
styles={}
for lang,font in [('CN','CN'),('EN','Helvetica')]:
    for kind,size,leading in [('Body',10.5,16),('H1',16,23),('H2',12.5,19)]:
        styles[lang+kind]=ParagraphStyle(lang+kind,fontName=font if lang=='CN' or kind=='Body' else 'Helvetica-Bold',fontSize=size,leading=leading,spaceAfter=9,spaceBefore=10 if kind!='Body' else 0,wordWrap='CJK' if lang=='CN' else None,keepWithNext=kind!='Body',textColor=BLUE if kind!='Body' else colors.black)
story=[]
for block in md.split('\n\n'):
    block=block.strip()
    if not block or block.startswith('!['):continue
    kind='H1' if block.startswith(('# ','## ')) else 'H2' if block.startswith('### ') else 'Body'
    block=clean(re.sub(r'^#{1,3} ','',block))
    lang='CN' if re.search('[\u4e00-\u9fff]',block) else 'EN'
    if block.startswith('|'):
        data=[]
        for line in block.splitlines():
            if re.fullmatch(r'[|: \-]+',line):continue
            data.append([Paragraph(escape(v.strip()),styles['CNBody']) for v in line.strip('|').split('|')])
        table=Table(data,colWidths=[511/len(data[0])]*len(data[0]),repeatRows=1)
        table.setStyle(TableStyle([('VALIGN',(0,0),(-1,-1),'TOP'),('BACKGROUND',(0,0),(-1,0),colors.HexColor('#edf2f6')),('LINEBELOW',(0,0),(-1,0),.5,BLUE),('BOTTOMPADDING',(0,0),(-1,-1),6)]))
        story.extend([table,Spacer(1,10)])
    else:story.append(Paragraph(escape(block).replace('\n','<br/>'),styles[lang+kind]))
def footer(c,d):
    c.setFont('Helvetica',8); c.setFillColor(GRAY);c.drawString(42,23,'SNN10 Results | Accepted evidence | 2026-10-21 v2 | Writing/layout only');c.drawRightString(553,23,str(d.page))
SimpleDocTemplate(str(OUT/'Results_中英与图注_阅读版.pdf'),pagesize=(595,842),leftMargin=42,rightMargin=42,topMargin=38,bottomMargin=45).build(story,onFirstPage=footer,onLaterPages=footer)

with (OUT/'figure_source_map.csv').open('w',encoding='utf-8-sig',newline='') as f:
    writer=csv.DictWriter(f,fieldnames=list(placements[0]));writer.writeheader();writer.writerows(placements)
assert all(sha(ROOT/k)==v for k,v in before.items()), 'Source modified'
receipt=dict(task=TAG,version='v2',status='LAYOUT_COMPLETE_PENDING_VISUAL_REVIEW',timestamp=datetime.now(timezone.utc).isoformat(),new_scientific_analysis=False,raw_expression_read=False,server_connected=False,membership_changed=False,
    figure_book_pages=len(PdfReader(OUT/'三张主图与补充图_阅读版.pdf').pages),results_pages=len(PdfReader(OUT/'Results_中英与图注_阅读版.pdf').pages),
    source_count=len(before),sources=[dict(path=k,sha256=v,post_same=True) for k,v in before.items()],versions=dict(python=sys.version.split()[0],pypdf=__import__('pypdf').__version__,reportlab=__import__('reportlab').Version),
    preserved_limits=['source concentration','depth not adjusted','disease association not established','KEGG not evaluated','partial cross-study support','cell-level DE not donor-level confirmation'])
(OUT/'layout_receipt.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({k:v for k,v in receipt.items() if k!='sources'},ensure_ascii=False))
