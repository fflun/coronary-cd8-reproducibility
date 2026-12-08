"""Assemble reviewed evidence into DOCX; no expression or new scientific analysis."""
from pathlib import Path
import csv, json, hashlib
from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_CELL_VERTICAL_ALIGNMENT
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from PIL import Image

R=Path(__file__).resolve().parents[2]
O=R/'reports/MA-REPORT-01'
O.mkdir(exist_ok=True)
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))
source=[]
for item in json.loads((R/'results/tables/MA-F1_reviewed_freeze_v1.json').read_text(encoding='utf-8'))['entries']:
    if item['role']=='POINT_IN_TIME_STATUS': continue
    p=R/item['path']
    assert sha(p)==item['sha256'] and p.stat().st_size==item['bytes'], str(p)
    source.append(dict(path=item['path'],sha256=sha(p),bytes=p.stat().st_size,role='AUTHORITY'))
figs=[('S1','01_UMAP_cluster.png'),('S1','04_program_heatmap.png'),('R2','04_prespecified_sensitivity.png'),('S1','02_memory_context.png')]
figpaths=[]
for phase,name in figs:
    base=R/f'results/MA_{phase}_v1/run01'
    ix=rows(base/('report/figure_delivery_index.csv' if phase=='S1' else 'output_manifest.csv'))
    item=next(x for x in ix if (x.get('relative_path') or x['path'])=='figures/'+name)
    if phase=='S1': assert item['role']=='DELIVERY_FIGURE'
    p=base/'figures'/name
    assert sha(p)==item['sha256']
    figpaths.append(p)
    source.append(dict(path=p.relative_to(R).as_posix(),sha256=sha(p),bytes=p.stat().st_size,role='FIGURE',pixels=list(Image.open(p).size)))
task=R/'reports/tasks/MA-REPORT-01_executor_task_v1.md'
source.append(dict(path=task.relative_to(R).as_posix(),sha256=sha(task),bytes=task.stat().st_size,role='AUTHORIZED_TASK'))
snap=O/'source_manifest_v1.json'
if snap.exists():
    assert json.loads(snap.read_text(encoding='utf-8'))==source
else: snap.write_text(json.dumps(source,ensure_ascii=False,indent=2),encoding='utf-8')

d=Document(); sec=d.sections[0]
for border in list(d.styles.element.xpath('.//w:pBdr')):
    border.getparent().remove(border)
for grid in list(sec._sectPr.findall(qn('w:docGrid'))): sec._sectPr.remove(grid)
sec.page_width=Inches(8.5); sec.page_height=Inches(11)
sec.top_margin=sec.bottom_margin=Inches(.65)
sec.left_margin=sec.right_margin=Inches(.70)
sec.footer_distance=Inches(.3)
for nm,size in [('Normal',11),('Title',22),('Heading 1',16),('Heading 2',12),('Caption',9)]:
    s=d.styles[nm]; s.font.name='Calibri'; s.font.size=Pt(size); s.font.color.rgb=RGBColor(0,0,0)
    s.element.get_or_add_rPr().get_or_add_rFonts().set(qn('w:eastAsia'),'Microsoft YaHei')
    s.paragraph_format.space_before=Pt(0); s.paragraph_format.space_after=Pt(7); s.paragraph_format.line_spacing=1.15
    snap=OxmlElement('w:snapToGrid'); snap.set(qn('w:val'),'0'); s.element.get_or_add_pPr().append(snap)
    if nm=='Caption': s.font.bold=False; s.font.italic=False
    if nm in ('Title','Heading 1','Heading 2'): s.font.bold=True
    if nm in ('Heading 1','Heading 2'): s.paragraph_format.space_before=Pt(10)
normal=d.styles['Normal']; normal.paragraph_format.widow_control=True
cp=d.core_properties; cp.title='小鼠主动脉CD8图谱导师阶段汇报'; cp.author=''; cp.subject='CD8参考图谱及目标身份证据边界'; cp.comments=''
foot=sec.footer.paragraphs[0]; foot.alignment=WD_ALIGN_PARAGRAPH.CENTER
run=foot.add_run('MA-REPORT-01  |  2026年9月8日  |  '); run.font.size=Pt(8)
fld=OxmlElement('w:fldSimple'); fld.set(qn('w:instr'),'PAGE'); foot._p.append(fld)
settings=d.settings.element
ns=OxmlElement('w:doNotAutoCompressPictures'); settings.append(ns)
def p(text,style=None): return d.add_paragraph(text,style)
def h(text): d.add_heading(text,level=1)
def page(): d.add_page_break()
def fig(i,caption):
    para=d.add_paragraph(); para.paragraph_format.keep_with_next=True
    pic=para.add_run().add_picture(str(figpaths[i]),width=Inches(7.1))
    pic._inline.docPr.set('descr',caption)
    cp=p(caption,'Caption'); cp.paragraph_format.space_after=Pt(7)
def table(headers,data,widths):
    t=d.add_table(rows=1, cols=len(headers)); t.autofit=False
    for c,w in zip(t.columns,widths): c.width=Inches(w)
    for i,x in enumerate(headers): t.rows[0].cells[i].text=x
    for row in data:
        cells=t.add_row().cells
        for c,x in zip(cells,row): c.text=str(x)
    borders=OxmlElement('w:tblBorders')
    for edge in ['top','left','bottom','right','insideH','insideV']:
        e=OxmlElement('w:'+edge); e.set(qn('w:val'),'single'); e.set(qn('w:sz'),'4'); e.set(qn('w:color'),'D9D9D9'); borders.append(e)
    t._tbl.tblPr.append(borders)
    for ri,row in enumerate(t.rows):
        trpr=row._tr.get_or_add_trPr(); trpr.append(OxmlElement('w:cantSplit'))
        if ri==0: trpr.append(OxmlElement('w:tblHeader'))
        for ci,c in enumerate(row.cells):
            c.width=Inches(widths[ci]); c.vertical_alignment=WD_CELL_VERTICAL_ALIGNMENT.CENTER
            pr=c._tc.get_or_add_tcPr(); margins=OxmlElement('w:tcMar')
            for e,v in [('top','70'),('bottom','70'),('left','90'),('right','90')]:
                x=OxmlElement('w:'+e); x.set(qn('w:w'),v); x.set(qn('w:type'),'dxa'); margins.append(x)
            pr.append(margins)
            if ri==0:
                shade=OxmlElement('w:shd'); shade.set(qn('w:fill'),'E8EEF3'); pr.append(shade)
            for pa in c.paragraphs:
                pa.paragraph_format.space_after=Pt(0); pa.paragraph_format.line_spacing=1.05
                if ci<2: pa.alignment=WD_ALIGN_PARAGRAPH.CENTER
                for rr in pa.runs: rr.font.size=Pt(10); rr.bold=(ri==0)
    p('')
    return t

d.add_paragraph('小鼠主动脉CD8图谱导师阶段汇报','Title')
d.add_heading('阶段摘要',level=1)
p('我们已完成五队列小鼠血管相关CD8参考图谱和多轴状态刻画。当前可汇报的是细胞分布、记忆与细胞毒等转录特征及其来源限制；尚不能确认一个稳定、可用于病程研究的Tpex目标群。')
p('分析入口包含15,593个质控后细胞，其中T细胞5,059个、conventional CD8细胞1,757个。CD8沿用8个工作cluster，未为了寻找目标群重新分群。')
p('既定规则得到13个记忆与刺激背景共表达工作标记，但10个仍未决，3个带边界证据。建议先讨论现有图谱成果及目标验证所需证据，不继续调整同一数据的阈值来增加候选数量。')
h('数据来源与统计单位')
p('本汇报聚焦小鼠分支。表中unit指来源记录单位，可能是混样或技术来源，不能直接当作独立小鼠。ATLO指动脉相关三级淋巴器官，需与斑块组织分开解释。')
table(['来源标识','CD8数','来源单位及主要限制'],[
('Wang2023',566,'6个来源单位；ATLO 430、plaque 136；个体与配对关系未闭合'),
('Lavillegrand2024',444,'13个标记双主动脉pool；两技术通道不增加生物学重复'),
('Slenders2022',163,'5个双主动脉pool；当前只有一个条件'),
('Cochain2018',110,'3个源样本；各条件组内重复不足'),
('Winkels2018',474,'2个条件库；每库10主动脉pool，不等于每组n为10')],[1.65,.65,4.8])
p('来源名称沿用项目标识；合计29个registered units，不是29只已确认独立小鼠。参考：MA-R1与MA-U1已验收结果。','Caption')
p('下页cluster 2中175/176、cluster 6中90/92来自Wang，不能称为跨队列复现的新亚型。Cycling和IFN属于叠加状态，不是独立谱系。')

page(); h('八个工作cluster展示重叠的CD8状态')
p('UMAP展示现有1,757个CD8细胞的表达空间。cluster编号用于定位，不代表互斥的功能类型；空间分离或混合均不能单独证明新状态或批次效应已消除。')
fig(0,'图1  既有CD8 UMAP。每点为一个细胞，颜色为原cluster；沿用原坐标。来源：MA-S1正式图01，MA-F1解释边界。')
table(['Cluster','细胞数','报告用描述'],[
(0,754,'cytotoxic与GZMK相关程序'),(1,308,'naive/Tcm及memory相关，叠加IEG'),(2,176,'GZMK、checkpoint与activation；强来源集中'),(3,139,'memory相关，不据此命名Tpex'),(4,136,'cycling叠加状态'),(5,120,'naive/Tcm、memory-support与activation重叠'),(6,92,'naive/Tcm及memory/IEG；强来源集中'),(7,32,'IFN叠加，GZMK/cytotoxic背景；小群')],[.85,.7,5.55])

page(); h('多轴刻画支持连续特征而非单一身份标签')
p('每个来源分别用原生RNA特征评价18个预设程序。图中展示cluster内评分中位数，帮助同时查看记忆、刺激背景、细胞毒和混杂状态；单个程序高分不能完成Tpex身份判定。')
fig(1,'图2  五队列分层程序热图。行是原cluster，列是程序，颜色为UCell评分中位数；灰色为NA，白色空行不作阴性解释。来源：MA-S1正式图04。')
p('不同队列的特征覆盖和测序深度不同，不能按同一颜色直接比较绝对效应。85/90个cohort-program组合可解释；gdT边界程序在五队列均覆盖不足。未测量或不可评价不能写成“没有该谱系”。')
p('因此，当前采用多标签和连续分数描述CD8背景，不把整个cluster或少数高分细胞直接升级为stem-like、progenitor-like或Tpex。')

page(); h('内部程序一致性成立但目标相关证据仍有限')
p('固定基因拆分后，memory、naive/Tcm、cytotoxic和GZMK在主分析中分别有4、4、3、4个可汇总来源支持内部协调性。Checkpoint只有1个来源可汇总；这些结果不能拼接成一个已验证目标群。')
fig(2,'图3  预指定敏感性结果。左侧n为可汇总cohort数，右侧n为可评价registered units；二者均不是独立mouse数。数值为深度调整相关性汇总，非条件效应。来源：MA-R2正式图04。')
p('关键限制是memory的来源覆盖：删除各队列最大CD8单位后，可汇总来源从4个降至1个。剩余相关性为正不能说明结果对大单位移除稳健。')
p('去掉memory与naive程序共享的Tcf7/Lef1后，两者关联减弱或不一致，且可评价单位同时改变。目前仍不能独立排除普通naive/memory解释。来源留出检验是已有数据内部检验，不是新的外部验证。')

page(); h('十三个联合工作标记仍不构成Tpex身份确证')
p('13个标记同时满足既定memory与checkpoint-context规则及细胞毒限制，覆盖7个来源单位。下图展示它们在全CD8背景中的位置；横纵轴为队列内评分，不是耗竭功能或自我更新能力测量。')
fig(3,'图4  Memory与checkpoint-context评分分布。蓝色为未决，红色为带边界的联合证据，绿色为无联合工作标记；分面坐标范围不同，不作跨来源绝对效应比较。来源：MA-S1正式图02。')
p('其中Wang贡献8个，全部来自ATLO；Slenders贡献2个；Winkels贡献3个且集中于一个WD pool。该分布不证明组织特异性或病程差异。')
p('当前10个为UNRESOLVED，3个带边界证据，满足全部边界清楚条件者为0。这是身份尚未建立，不是“小鼠中不存在Tpex”；也不推翻已验收的conventional CD8入口。')
p('报告用名称保留为“记忆与刺激背景共表达CD8工作标记”。本次没有改变13个细胞的集合，也没有与人源127个暂定候选建立同源对应。')

page(); h('下一步先确定验证问题而非继续增加分析')
p('当前结果可作为CD8参考图谱和连续状态的阶段成果。原课题仍聚焦stem-like相关CD8状态，但这一特定身份尚未获得足够证据，不宜立即开展“目标群随病程变化”的推断。')
d.add_heading('已经具备的成果',level=2)
p('统一的RNA支持T/CD8入口、8个工作cluster、多来源分层程序图，以及来源集中和程序覆盖限制均已明确。两队列607个CD8细胞可对齐lineage ADT原始信号，但没有完成目标蛋白身份验证，也不能覆盖全部边界细胞。')
d.add_heading('当前不能回答的问题',level=2)
p('尚不能确认目标细胞的自我更新、抗原特异性或功能耗竭，也不能把memory与刺激背景共表达等同于Tpex。没有可靠mouse目标身份，便不能声称已完成与人源候选的同源验证。')
p('10个预设条件对比中，4个仅可描述、2个来源关系待确认、4个不可估，目前没有获准正式推断的对比。不能将不同组织、基因型、混样或时间标签拼成统一病程轴。')
d.add_heading('建议与导师确认',level=2)
p('建议先以当前图谱和多轴状态完成一次阶段讨论，保留目标身份未决。请导师确认：是否认可这些结果作为课题的描述性基础，以及下一步最需要验证的是“普通记忆与目标状态的区别”还是“刺激背景与功能耗竭的区别”。')
p('只有在明确新增证据能解决哪项身份歧义后，再单独制定验证方案，例如具备合适对照的独立多模态或实验验证；这仍是待讨论计划，尚未启动或承诺能够获得。重复调整同一数据的阈值不能代替独立证据。')
d.add_heading('暂不开展的工作',level=2)
p('不启动疾病或时间比较、pseudobulk、拟时序、细胞通讯或新的目标筛选，不修改人源16,323个CD8、127个暂定候选及473个支持性未决细胞。当前13个mouse工作标记与人源候选分别保留各自定义。')
p('结论依据：MA-F1正式收尾及MA-R1、MA-L1、MA-U1、MA-S1、MA-R2已验收证据，版本截至2026年9月8日。图源与文件版本清单随项目归档。','Caption')

out=O/'小鼠主动脉CD8图谱导师阶段汇报_v1.docx'
d.save(out)
for x in source: assert sha(R/x['path'])==x['sha256']
assert len(d.inline_shapes)==4 and len(d.tables)==2
print(json.dumps({'docx':str(out),'bytes':out.stat().st_size,'sha256':sha(out),'figures':4,'tables':2,'source_entries':len(source)},ensure_ascii=False))
