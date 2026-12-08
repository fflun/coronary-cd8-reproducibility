"""Assemble local Markdown reading aids and verify source files unchanged."""
from pathlib import Path
import hashlib, json, re

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'reports'/'罗仁飞论文_全文精读_20261021'
sm=json.loads((OUT/'source_map.json').read_text(encoding='utf-8'))
main=OUT/'paper.md'
text=main.read_text(encoding='utf-8')
for a in sm['assets']:
    if a['kind']!='figure': continue
    k=int(a['label'].split('.')[1])
    cap=a['caption'].replace('\n',' ')
    block=f'<a id="{a["id"]}"></a>\n\n![{a["label"]} 原图]({a["path"]})\n\n**原图注（{a["caption_id"]}）：** {cap}\n\n**原文定位：** [PDF第{a["page"]}页／印刷第{a["printed_page"]}页](原文逐页对照.md#P{a["page"]:03})。'
    text=text.replace('{{FIG:'+str(k)+'}}',block)
for label in ['2.1','2.2','2.3','2.4','2.5','2.6','2.7','2.8','2.9','2.10','3.1']:
    a_list=[a for a in sm['assets'] if a['kind']=='table' and a['label']=='表'+label]
    block=[]
    for a in a_list:
        block.append(f'<a id="{a["id"]}"></a>\n\n![{a["label"]}，PDF第{a["page"]}页]({a["path"]})\n\n原表定位：{a["id"]}，[PDF第{a["page"]}页／印刷第{a["printed_page"]}页](原文逐页对照.md#P{a["page"]:03})。')
    text=text.replace('{{TABLE:'+label+'}}','\n\n'.join(block))
main.write_text(text,encoding='utf-8')

page_notes={
1:'封面核实题名、作者、导师、学位与日期。',2:'声明和授权属于行政前置页，不是科研证据；联系方式不在导读中复述。',
3:'研究背景、三条目的及第一步方法。区分作者想回答的问题与已经获得的答案。',
4:'四步方法在此展开。样本混合、人体治疗分组等须与正文交叉阅读。',
5:'摘要结果前半，正文区分naive、高TCF7与低TCF7三群，不能简化为只有两群。',
6:'摘要结果后半与结论。TC相关系数与正文不一致；来源和分化保留可能性。',
7:'英文背景和目的对应中文摘要。中文白话解释见导读第一节。',
8:'英文方法前半对应中文PDF3—4。分组叙述同样不能替代表2.1。',
9:'英文来源／血脂方法与结果开头。译义及解释见导读摘要与各方法节。',
10:'英文结果续。蛋白阳性比例与RNA群体比例必须分开。',
11:'英文结论比中文更确定；导读保留中文“可能”而非升级分化因果。',
12:'目录前半：引言与方法，用于导航，不是新的结果。',13:'目录后半：结果、讨论、结论与综述。',
14:'缩略词表开头，包括TCF1。',15:'缩略词表续，帮助识别疾病／组织／方法名称。',16:'缩略词表末，正文下一页起印刷页码1。',
17:'引言1.1—1.2：从疾病负担、残余风险引向免疫。背景数据不是本研究新结果。',
18:'引言1.2—1.3：免疫研究与CD8异质性；临床试验证据来自外部引用。',
19:'引言1.4—1.5：借其他疾病概念提出假说，所引过继转移不是本研究已做。',
20:'表2.1三组动物；WT的0周干预与另两组24周有重要解释影响。',
21:'表2.2仪器和表2.3试剂开头，分别服务于RNA、蛋白、组织与生化证据。',
22:'试剂续，PD-L1抗体条目确实存在，不应改称PD-1。',23:'TCF1、Ki67与人流式相关试剂，以及免疫荧光抗体。',24:'试剂表末，含血脂检测。',
25:'公共数据库与主动脉消化配方。配方是技术流程，不是细胞功能结果。',26:'PVAT与BAT配方，不同组织处理不同。',
27:'iWAT/eWAT配方、染色配制与R版本。',28:'软件与取材步骤，包含血管周围组织处理。',
29:'四只动物混合明确写在此页；混样不能当作四个独立文库。',30:'表2.8队列清单与质控；五套小鼠GSE、UMI≥1000原文均需保留。',
31:'标准化、注释marker表。TCF7高不是唯一marker，表内疑似拼写不自动修正。',
32:'PCA、Harmony、差异、富集、轨迹与评分；参数有报告也有缺项。',33:'增殖基因集最后的Zwint及四基因干性集；脂肪混样流程。',
34:'脂肪、脾脏和PBMC样本处理，具体组织统计单位不能混用。',35:'流式固定通透与胞内染色；未完整报告IFN刺激等细节。',
36:'切片、HE与免疫荧光步骤，关注空间定位作用。',37:'免疫荧光、血脂及统计；相关方法和事后检验未明确。',
38:'图3.1：26,089细胞、21簇、13种注释。',39:'图3.2：细胞构成和表达计数，不把汇总当供者级重复。',
40:'图3.3：naive与目标高群都表达Tcf7，区别来自多marker组合。',41:'图3.4：差异表达与GO是RNA层面解释。',
42:'图3.5：高群占比升高，同时群内Tcf7表达降低；不是同一个指标。',43:'图3.6：目标对其他群的差异、GO、UCell；比较对象要明确。',
44:'图3.6续及图3.7的正文解释，须核对下一页图题和方向。',45:'图3.7存在ND/HFD方向解释待核对；随后引入拟时序。',
46:'图3.8：预测排序；公共小鼠结果称6套与表列5套未解。',47:'图3.9：公共小鼠状态与分组变化；并引入图3.10。',
48:'图3.10公共小鼠差异；人颈动脉三套数据分析开始。',49:'人颈动脉簇5说明及冠脉未见明显高群。',50:'图3.11：簇内35.7%与群占比8.3%分母不同。',
51:'图3.12冠脉与图3.13共染，同页两图各自独立。',52:'主动脉流式结果正文，TCF7阳性下降、IFN/Ki67相关指标上升。',
53:'图3.14门控与汇总，图注n=4。',54:'图3.15功能相关蛋白，PD-L1门与其他门不同；外周血结果起始。',
55:'图3.16血液，图注n=6，部分功能图注的TCM分母需留意。',56:'无病变主动脉是特定老年供体，不能当普遍健康。',
57:'图3.17：Con27.4%、TAA17.1%；来源探索转向脂肪。',58:'人冠脉PVAT结果，终末期心衰／移植背景。',
59:'图3.18：高群7.17%，组别构成不是来源追踪。',60:'图3.19：胸腹PVAT差异；来源作者也称未定。',
61:'图3.20脂肪与脾脏正文；脾TCF7阳性趋势P>0.05。',62:'图3.21脾脏；人FH分成12已治疗、8未治疗、19健康。',
63:'表3.1人体基线、各指标及TC/LDL相关系数正文。',64:'图3.22：正文／图为noLLT，图注部分写LLT；LDL相关图有明确数值。',
65:'讨论提出潜在供给—效应机制，不是增加了新因果实验。',66:'跨疾病marker与IL-15等机制猜测，区别于直接验证。',
67:'年龄、空间与来源讨论；脾>80%与结果数值不一致。',68:'作者明确承认功能与来源未充分验证，缺少动态和早期样本。',
69:'结论保留可能性，“首次”未在本轮独立验证。',70:'主研究参考文献1—15，属于原作者书目；未逐篇外部核查。',
71:'主研究参考文献16—33，含概念和评分来源。',72:'主研究参考文献34—47；43明确为Correction。',
73:'独立附后综述开始，不是主研究的新结果；引文编号重新计算。',74:'技术背景与小鼠异质性，注意不同研究分母。',
75:'年龄相关状态与前人转移实验，不能补算为作者实验。',76:'空间部位、外膜、PVAT及三级淋巴结构。',
77:'可塑性和新亚群，其他研究的velocity等不是主研究方法。',78:'新亚群续及人体斑块总体特征。',
79:'人体亚群命名多样；不同编号和marker不能自动一一对应。',80:'临床事件关联和联合测序，不等于本研究FH血液的结论。',
81:'ATAC、TCR、CITE与外周血，区分每种技术实际测量对象。',82:'外周血续与综述总结，提供背景不提供新实验。',
83:'综述参考文献1—17。',84:'综述参考文献18—33。',85:'综述参考文献34—48，46是Fan等研究条目。',
86:'综述参考文献48续—64。',87:'综述参考文献64续—70；PDF至此结束，无额外结果附页。'}

def chapter(n):
    if n<=16:return 'story'
    if n<=19:return 'intro'
    if n<=37:return 'methods'
    if n<=64:return 'figures'
    if n<=68:return 'discussion'
    if n==69:return 'conclusion'
    if n<=72 or n>=83:return 'references'
    return 'review'

lines=['# 原文逐页对照与阅读提醒','',
'本文件保留用户提供PDF的文字层，用于原文查找；主要解释见[全文精读](paper.md)。图表原图在全文精读对应位置。保留原文拼写、数字和可能错误，未冒充校订本。英文摘要保留原文，其意思已由中文摘要和导读解释；本任务不是中英翻译。',
'','文字块编号依据PDF提取顺序；部分块实际是排版行而非完整段落。表格文字不保证列关系，应查看原图。联系方式省略；第二页声明只作说明，不重复行政个人信息。','',
'## 页码索引','', ' · '.join(f'[PDF {n}](#P{n:03})' for n in range(1,88)), '']
for pg in sm['pages']:
    n=pg['pdf_page']; note=page_notes[n]
    pg['reading_note']=note; pg['analysis_anchor']=chapter(n)
    lines.extend([f'<a id="P{n:03}"></a>',f'## PDF第{n}页／印刷{pg["printed_page"]}','',f'**中文：** {note} [查看对应解读](paper.md#{chapter(n)})',''])
    if n==2:
        lines.append('**Original:** 学位论文独创性声明和版权使用授权书（行政内容略，原PDF第2页可查）。')
    else:
        lines.extend(['<details>','<summary>展开本页原文文字与稳定编号</summary>',''])
        for b in [b for b in sm['blocks'] if b['page']==n]:
            lines.extend([f'<a id="{b["id"]}"></a>',f'**Original:** [{b["id"]}]', '', b['original'], ''])
        lines.extend(['</details>',''])
    for a in [a for a in sm['assets'] if a['page']==n]:
        lines.extend([f'- [{a["label"]}（{a["id"]}）](paper.md#{a["id"]})',''])
(OUT/'原文逐页对照.md').write_text('\n'.join(lines),encoding='utf-8')
sm['glossary']=[dict(term=t,note=n) for t,n in [
('TCF7/TCF1','RNA、蛋白和群体命名分开；原文大小写不一不静默统一'),('Tcf7hi/lo','相对表达群，统一阈值未报告'),('TCF7+','流式门下阳性，非单细胞群成员'),('UCell','原文另写Ucells；版本未报告'),('PD-L1','配体，与PD-1区分'),('TCM','中央记忆状态；图3.16门需明确'),('FH','20例分为12已治疗、8未治疗'),('PVAT','血管周围脂肪，分胸腹及人鼠背景')]]
sm['reader_mode']='Chinese original + Chinese teaching analysis, full source companion; no redundant Chinese translation requested'
(OUT/'source_map.json').write_text(json.dumps(sm,ensure_ascii=False,indent=2),encoding='utf-8')

before=json.loads((OUT/'核验'/'source_fingerprints.json').read_text(encoding='utf-8'))
after={p:hashlib.sha256(Path(p).read_bytes()).hexdigest() for p in before}
links=re.findall(r'!\[[^\]]*\]\(([^)]+)\)',text)
checks=dict(source_pdf_pages=len(sm['pages']),source_text_blocks=len(sm['blocks']),figure_count=sum(a['kind']=='figure' for a in sm['assets']),distinct_tables=len(set(a['label'] for a in sm['assets'] if a['kind']=='table')),table_segments=sum(a['kind']=='table' for a in sm['assets']),all_87_pages_have_notes=len(page_notes)==87,all_images_exist=all((OUT/x).is_file() for x in links),all_37_assets_embedded=all(a['path'] in links for a in sm['assets']),no_unresolved_template_tokens='{{' not in text,source_current_status_unchanged=before==after,not_done=['未复算作者原始数据','未逐篇外部核实参考文献','未更新PROJECT_CURRENT或STATUS','未改任何名单、图谱、冻结报告'],checks_scope='文件完整性、来源页码、图表引用与源文件不变；不是科学结果独立复现')
assert checks['all_images_exist'] and checks['all_37_assets_embedded'] and checks['no_unresolved_template_tokens'] and checks['source_current_status_unchanged']
(OUT/'核验'/'completion_receipt.json').write_text(json.dumps(checks,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(checks,ensure_ascii=False,indent=2))
