"""Controller review and v3 manuscript layout; existing evidence only, no statistics."""
from pathlib import Path
import csv,hashlib,json,io,re,shutil,sys
from datetime import datetime,timezone
from xml.sax.saxutils import escape
from pypdf import PdfReader,PdfWriter,Transformation
from reportlab.pdfgen import canvas
from reportlab.lib import colors
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.utils import ImageReader
from reportlab.platypus import Paragraph,SimpleDocTemplate,Table,TableStyle,Spacer
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
ROOT=Path(__file__).resolve().parents[2]
TAG='HUMAN-CD8-SNN10-MAINFIG-RESULTS-INTEGRATION-01'
TASK='HUMAN-GSE314596-SNN10-DEPTH-MEMORY-COMPARISON-01'
OUT=ROOT/'reports'/f'{TAG}_v3';FIG=ROOT/'results/figures'/f'{TAG}_v3'
PREV=ROOT/'reports'/f'{TAG}_v2';OLD=ROOT/'results/figures'/f'{TAG}_v2'
RUN=ROOT/'results/HUMAN_GSE314596_SNN10_DEPTH_MEMORY_COMPARISON_01_v1/run01'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def dump(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
def valid_manifest(p,admin=False):
 rows=read(p);verified=0;historical=[]
 for r in rows:
  f=ROOT/r['path']
  if admin and r['role']=='administrative point-in-time snapshot':
   historical.append(r['path']);continue
  assert f.exists() and f.stat().st_size==int(r['bytes']) and sha(f)==r['sha256'],str(f)
  verified+=1
 return dict(entries=len(rows),verified=verified,historical_administrative_excluded=historical)
audit=dict(depth_manifest=valid_manifest(RUN/'output_manifest.csv'),v2_manifest=valid_manifest(PREV/'output_manifest.csv',True))
pre=json.loads((RUN/'receipts/input_pre_integrity.json').read_text(encoding='utf-8'))
post=json.loads((RUN/'receipts/input_post_integrity.json').read_text(encoding='utf-8'));assert pre==post and len(pre)==18
for r in pre:assert sha(ROOT/r['path'])==r['sha256'] and (ROOT/r['path']).stat().st_size==r['bytes']
for name,n in [('python_checks.csv',366),('R_independent_checks.csv',175)]:
 rows=read(RUN/'receipts'/name);assert len(rows)==n and all(r['passed'].lower()=='true' for r in rows)
completion=json.loads((RUN/'receipts/completion.json').read_text(encoding='utf-8'))
for name,n in completion['expected_table_rows'].items():assert len(read(RUN/'tables'/name))==n
s=read(RUN/'tables/summary_three_layers.csv');i=read(RUN/'tables/interpretation_matrix.csv');l=read(RUN/'tables/leave_one_donor_out.csv')
def sel(ref,threshold,layer):return next(r for r in s if int(float(r['reference']))==ref and int(float(r['threshold']))==threshold and r['layer']==layer)
assert abs(float(sel(3,5,'common_depth')['median_delta'])-.015097014729435032)<1e-14
assert abs(float(sel(3,5,'common_depth')['p'])-.29450739368011)<1e-14
assert sel(0,5,'common_depth')['p']=='NA'
assert i[0]['direction_preserved_all_prespecified']=='True' and i[1]['direction_preserved_all_prespecified']=='False'
assert len(l)==9 and all(r['p']=='NA' for r in l)
audit.update(frozen_inputs_unchanged=18,numerical_QA='Reused completed 366 Python and 175 independent R checks; source summary/interpretation/LOO agreement inspected; no tests recomputed',status='ACCEPT WITH LIMITATIONS / CLOSED',new_analysis=False)
assert not OUT.exists() and not FIG.exists()
OUT.mkdir();FIG.mkdir()
shutil.copy2(ROOT/'PROJECT_CURRENT.md',OUT/'PROJECT_CURRENT_before_integration.md')
sources=[p for p in RUN.rglob('*') if p.is_file()]+[p for p in PREV.rglob('*') if p.is_file()]+list(OLD.glob('*.pdf'))+[ROOT/'STATUS.md']
before={str(p.relative_to(ROOT)):sha(p) for p in sources}
dump(OUT/'controller_review_checks.json',audit)
accept=ROOT/'reports'/f'{TASK}_controller_acceptance.md'
assert not accept.exists()
accept.write_text('''# 群10深度可比记忆比较：正式统筹验收

2026-10-21。**ACCEPT WITH LIMITATIONS / CLOSED**。

接收完整任务结果，不以P值或是否保留优势决定执行通过。75/75执行包文件bytes/SHA256通过；18项冻结输入现值及pre/post一致；复用55项合成/环境、366项Python与175项独立R检查，核对三层摘要、供者资格、9行LOO、NA和解释表。没有重算检验/评分。既有两图及排版修复回执接收，并在新版图文整合时再次检查可见数字。

## 科学裁决

1. 对群3：同6位原值+0.042821降至深度共同范围+0.015097（109/255细胞；4正2负；名义P=0.294507）。≥3九位+0.017014；六次LOO中位差+0.013180至+0.017014均为正。接受“较弱但预定敏感性中汇总方向保留”，不能写显著或所有供者一致。
2. 对群0：同3位原+0.026566变为−0.018484（22/157）；≥3四位−0.003037；LOO−0.042245至+0.006896，方向不稳定，仅描述。不保留“群10普遍高于群0/3”的笼统结论。
3. sample37仍在主分析；正式名单不变。共同范围是分析层，不是新细胞集合。群3主6位的群10 nCount中位数仍全部较高，深度未充分排除；差异减弱不能全归因于技术，也不能说明无生物学差异。
4. 本次不否定既有同细胞记忆/效应/HLA-II组合、群6参照区别或DE/GO转录注释。不增加自我更新、分化、Tpex确证或疾病作用的结论。

## 执行完整性及修订

导出表范围断言和UTF-8 BOM是工程修复；旧代码、错误与修复证据保留。聚合和唯一主检验未重复，后续仅续行QA和修复图边距，不改变统计规则。无科学blocker；小供者数、来源集中、残余深度、后续探索及参照依赖为保留限制。

## 版本处置

批准仅合入三主图及中英文Results v3：图2新增D深度对照，补充S5逐供者图；图1/3、旧A–C及旧S1–S4内容保留。v2与原执行包不覆盖。当前PROJECT_CURRENT记录验收及合稿，历史STATUS保留。

本轮到合稿后停止。下一步建议完成这条状态主线的Discussion与文献差异定位，回答“这种组合状态相对已知记忆/活化CD8描述新增什么”；不再追加0/3阈值搜索或疾病计算。该建议尚未执行，不自动启动新任务。
''',encoding='utf-8')
shutil.copy2(accept,OUT/'统筹验收.md')
md=(PREV/'Results_中英与图注.md').read_text(encoding='utf-8')
def replace(a,b):
 global md
 assert md.count(a)==1,(a[:80],md.count(a))
 md=md.replace(a,b,1)
replace('版本：2026-10-21 v2（并入已验收罗论文式DE与GO；保留v1b临床探索）','版本：2026-10-21 v3（并入已验收深度共同范围记忆比较；保留既有DE/GO及临床探索）')
start=md.index('性质：');end=md.index('\n\n## Draft:',start)
md=md[:start]+'''性质：已验收结果的主图与Results整合稿，不是新分析或整篇论文终稿。原图和数值不改。v1/v1b/v2及全部原结果保留；v3在图2A–C之后新增D深度共同范围结果，图1/3原样保留，附图2A–D放大页和S1–S5。本文用“群10”“记忆相关程序”“深度共同范围”分别指冻结工作群、已有秩百分位程序及分析层，不替换为纯Tpex、功能或深度完全校正。图号仅属本结果模块。'''+md[end:]
en='''In the subsequent frozen depth-overlap analysis, the positive memory-score trend against group 3 was attenuated (Fig.2D). Among the same six eligible donors, the median difference decreased from +0.042821 using all original cells to +0.015097 within the joint nCount/nFeature range (109 group-10 and 255 group-3 cells; four positive and two negative donor differences; nominal paired Wilcoxon P=0.294507). The broader three-cell threshold retained nine donors and a median difference of +0.017014. All six leave-one-donor-out median differences remained positive (+0.013180 to +0.017014), including omission of sample37. These results retained a weak aggregate direction, not a statistically established difference or uniform donor-level direction.

The supplementary group-0 comparison did not retain a positive memory advantage. Among the same three donors, the median difference changed from +0.026566 in the original cells to -0.018484 in the common range (22/157 cells; one positive and two negative differences). At the three-cell threshold, four donors gave a near-zero median difference of -0.003037; donor-omission medians crossed zero (-0.042245 to +0.006896). These analyses were descriptive, without additional P values. Sample37 was retained in the main analyses, and the original memberships were unchanged (Fig.S5).

The common range did not equalize depth distributions: group-10 nCount medians remained higher in all six donors in the group-3 comparison. Thus, the memory-score contrast was reference- and depth-range-dependent. The results did not support a general memory advantage over both GZMK-associated states, nor did they negate the previously observed combination of memory-associated, effector and HLA-II transcripts.

'''
replace('### Differential expression added',en+'### Differential expression added')
zh='''在随后冻结的深度共同范围比较中，群10对群3的记忆正向趋势减弱（图2D）。同6位供者由原全细胞的中位差+0.042821降至共同范围+0.015097，共109个群10及255个群3细胞，4位为正、2位为负；名义配对Wilcoxon P=0.294507。≥3细胞敏感性保留9位，中位差+0.017014；6次逐供者剔除，包括sample37，汇总中位差均为正（+0.013180至+0.017014）。因此，仅接收“较弱但预定敏感性中汇总方向保留”，不写成显著差异或所有供者同向。

群0补充比较未保留正向记忆优势。同3位供者原中位差+0.026566，在共同范围变为−0.018484（22/157细胞，1正2负）；≥3时4位中位差−0.003037，接近零，逐供者剔除中位差跨零（−0.042245至+0.006896）。这些仅描述，不新增P。sample37保留主分析，原群和候选成员均不变（图S5）。

共同范围没有使深度分布完全平衡：群3主比较6位供者中，群10的nCount中位数仍全部较高。因此记忆差别依赖参照及深度范围，不能概括为群10比所有GZMK相关状态更有记忆性；这也不否定其已有记忆相关、效应及HLA-II转录组合。

'''
replace('### 3. 差异基因增加',zh+'### 3. 差异基因增加')
replace('No new depth adjustment was performed for these comparisons. Thus, the memory-retention trends against groups 0/3 could not be attributed entirely to biology.','These original comparisons did not adjust for depth; the subsequent common-range analysis is reported separately below.')
replace('本比较未重新匹配或调整深度，因此记忆保留趋势不能全部归因于生物学。','上述原比较未调整深度；随后完成的共同范围结果另列如下，不能把两个分析层混称同一结果。')
replace('this cell-level contrast did not supersede the weaker within-donor memory trends against groups 0 and 3 separately.','this cell-level contrast did not supersede the weak depth-overlap trend against group 3 or the unstable comparison against group 0.')
replace('但不能替换此前分别对群0、3所得的较弱同供者记忆趋势。','但不能替换深度共同范围下对群3较弱正向、对群0不稳定的供者级结果。')
replace('whereas coronary group 10 showed only a weak positive memory trend against groups 0/3.','whereas the coronary depth-overlap result retained only a weak positive trend against group 3 and no stable advantage against group 0. This reference dependence did not establish matching states between studies.')
replace('未完整复制冠脉群10相对群0/3的较弱记忆优势。','不能作为冠脉群10的完整记忆关系复制；冠脉深度共同范围结果自身亦仅对群3保留较弱正向，对群0无稳定优势。两研究参照不同，不能据符号相同或不同直接认定相同或相反状态。')
replace('### Figure 2. Within-donor differences and additional DE/GO context of group 10','### Figure 2. Reference comparisons, DE/GO context and depth-overlap sensitivity of group 10')
replace('A–C分别是既有供者级比较、细胞级表达和同RNA基因集注释，不能当三次独立验证。sample37、来源集中、未校正深度及定义相关基因标记均保留。图2总览为阅读拼版，原A/B/C各自全尺寸页面随阅读册附后；全部面板等比例完整嵌入，不裁切或重绘。','''D，完整嵌入已验收深度记忆汇总图，分别展示原14位引用、同批供者原全细胞、共同范围及LOO。10−3主6位（109/255细胞），≥3九位（119/344）；10−0主3位（22/157），≥3四位（25/172）。唯一新P为10−3主比较双侧配对Wilcoxon，exact=FALSE、correct=TRUE，P=0.294507，名义探索性口径，不混写成A的九项Holm。LOO横线为剔除后中位差范围，不是置信区间；橙圈为剔除sample37的敏感性，不代表将其删除。主分析均保留sample37。对群3方向保留但减弱，对群0不稳定。共同范围内仍有残余深度差异。

A–D分别是既有供者级比较、细胞级表达、同RNA基因集注释及同一来源的深度敏感性，不是四次独立验证。D不回写A–C，不代表DE/GO已校正深度。原A/B/C及D各自完整放大页随册附后，图S5保留逐供者变化。所有面板完整等比例嵌入，不重绘数据。''')
s5='''### Supplementary Figure S5. Donor-specific memory differences before and within the common depth range

原逐供者图完整嵌入。空圈为同供者原全细胞差值，蓝圆为共同范围两群各≥5，三角为仅≥3，橙圈保留sample37；连接线不是时间轨迹。两项比较资格独立，主6/3位、宽松9/4位，不相加当独立重复。共同范围为冻结nCount及nFeature各群Q10–Q90交集，两维均满足，含端点。复用旧七基因秩百分位记忆程序，不是UCell、不重新评分；不匹配单细胞，不完全消除深度偏倚。逐供者的正负变化保留，不以总体中位方向替代个体一致性。

'''
replace('## 术语与证据对照',s5+'## 术语与证据对照')
replace('- 群10对群0/3的记忆优势：图2A，趋势；深度限制突出，未达到校正0.05。','- 记忆参照依赖：图2A为旧趋势，图2D/S5为后续共同范围结果；对群3减弱后汇总方向保留但P=0.294507，对群0优势未保留且LOO不稳。不能称普遍记忆优势，残余深度保留。')
md+='''

## v3方法补记与版本关系

本次只将已验收的HUMAN-GSE314596-SNN10-DEPTH-MEMORY-COMPARISON-01结果并入文字和主图，不重算。共同范围采用预存的同供者nCount/nFeature两群Q10–Q90交集（type7、含端点），≥5主、≥3描述性敏感性。每位供者贡献一个两群记忆中位差，等权；固定6+3次主LOO，不重选范围。唯一新增检验在原执行阶段完成，为10−3主6位名义双侧配对Wilcoxon；本次没有新增任何P值。差值不是倍数或自我更新功能量。

原14位数值仅引用；同供者原结果与共同范围并列，从而区分供者组成变化和范围限制。群0/3细胞及供者有重叠，不能视为独立复现。共同范围不等于校正成功，群3主6位群10 nCount中位数仍较高。记忆程序沿用TCF7、LEF1、BCL2、IL7R、SLAMF6、ID3、MAL原秩百分位值；与原文方法复现的四套UCell及颈动脉程序区别标注。

- [正式深度比较验收](../HUMAN-GSE314596-SNN10-DEPTH-MEMORY-COMPARISON-01_controller_acceptance.md)
- [三层完整摘要](../../results/HUMAN_GSE314596_SNN10_DEPTH_MEMORY_COMPARISON_01_v1/run01/tables/summary_three_layers.csv)
- [逐供者比较](../../results/HUMAN_GSE314596_SNN10_DEPTH_MEMORY_COMPARISON_01_v1/run01/tables/donor_memory_comparison.csv)
- [逐供者剔除](../../results/HUMAN_GSE314596_SNN10_DEPTH_MEMORY_COMPARISON_01_v1/run01/tables/leave_one_donor_out.csv)
- [残余深度](../../results/HUMAN_GSE314596_SNN10_DEPTH_MEMORY_COMPARISON_01_v1/run01/tables/residual_depth_context.csv)

写作结构继续为：组合状态→固定参照区别及深度限定→DE/GO转录背景→部分跨研究支持→未明确疾病关联。此次补充用于校准“记忆保留”的相对含义，不重新命名目标或否定此前状态组合。旧v2保留，原报告中的“未匹配深度”限定于原分析；本稿对新增共同范围单列，不宣称其他结果已做深度校正。

已验证：上述有限转录状态描述与已完成比较。未证实：Tpex身份、功能与明确疾病关系。下一步仅建议整理Discussion及与已有文献的差异定位，不继续围绕群0/3加阈值、换参照找显著；没有自动执行该建议。
'''
(OUT/'Results_中英与图注.md').write_text(md,encoding='utf-8')
(OUT/'README_阅读顺序与老师汇报.md').write_text('''# 群10结果主线 v3

本次正式验收：ACCEPT WITH LIMITATIONS / CLOSED。只有写作与图表整合，无新科学分析。旧版本、原名单、原分数、STATUS和原执行包全部保留。

## 阅读顺序

1. 三张主图与补充图_阅读版.pdf：图1组合状态；图2参照区别、DE/GO及新增D深度限定；图3颈动脉部分支持。附图2A–D放大及S1–S5。
2. Results_中英与图注.md：可编辑中英文稿；PDF是阅读副本。
3. 统筹验收.md：本次结果的证据与限制。

## 向老师简单汇报

老师，我们按罗论文适用的方法，先用marker组合及程序注释CD8状态，再固定参照比较表达和功能注释，最后看另一研究是否支持。在冠脉图谱中，群10保留TCF7相关记忆表达，同时有GZMK效应和HLA-II特征，不是最静息的naive样群。

它相对群6的区别较稳定；但相对其他效应记忆群的“记忆更强”不能说得太满：深度可比后，对群3仍略高但未显著，对群0不稳定。DE/GO增加了免疫调节、HLA-II和核糖体/翻译相关的转录背景；颈动脉只能支持其中部分组合，不能视为同群完整复制。

现在主线是“人源动脉中一个记忆相关、伴效应和HLA-II表达的CD8状态及其参照关系”，不是已经发现并验证Tpex。疾病关联尚未确立，来源集中和深度限制保留，KEGG仍未评价。

## 下一步最值得做什么

先完成Discussion与已有文献的差异定位：明确我们的新增信息在同细胞组合、同供者参照关系和部分跨研究支持，而不是把已知记忆或HLA-II标记当首次发现。不建议马上继续对群0/3加算或换阈值。若论文必须以疾病作用为核心，当前缺的是独立、临床信息完整且能复现同状态的数据，不是再做一个零散检验；本轮不启动寻找或计算。

## 这次改了什么

- 图1、图3及旧补充结果不变；图2加入D，原A/B/C完整保留；S5展示所有可评价供者，未隐藏反向点。
- 中英文Results、图注及证据对照同步区分群3与群0，不再笼统称“群0/3均有记忆优势”。
- 各种P值口径不混用：旧九项Holm、DE Bonferroni、GO BH、本次名义单项P。
- 共同范围仍有残余深度差异；不把本次敏感性写成DE/GO已校正或功能已证实。
''',encoding='utf-8')
BLUE=colors.HexColor('#183c57');GRAY=colors.HexColor('#525d65');placements=[]
def txt(c,x,top,t,width,size=16,bold=False):
 st=ParagraphStyle('t',fontName='Helvetica-Bold' if bold else 'Helvetica',fontSize=size,leading=size*1.3,textColor=BLUE if bold else GRAY)
 p=Paragraph(t,st);_,h=p.wrap(width,3000);p.drawOn(c,x,c._pagesize[1]-top-h)
def pdf_panel(page,p,x,top,w,h,totalh):
 source=PdfReader(p).pages[0];sw,sh=float(source.mediabox.width),float(source.mediabox.height);sc=min(w/sw,h/sh)
 page.merge_transformed_page(source,Transformation().scale(sc).translate(x+(w-sw*sc)/2,totalh-top-h+(h-sh*sc)/2))
def image_page(p,name,title,subtitle):
 dest=FIG/name;c=canvas.Canvas(str(dest),pagesize=(1400,740))
 txt(c,28,15,title,1344,20,True);txt(c,28,48,subtitle,1344,12)
 c.drawImage(str(p),28,95,width=1344,height=576,preserveAspectRatio=True,anchor='c')
 txt(c,28,669,'Source image embedded without cropping or redrawing; accepted v1 results. v3 writing/layout only.',1344,11)
 c.save();placements.append(dict(output=name,source=str(p.relative_to(ROOT)),sha256=sha(p),operation='complete original PNG uniformly embedded'))
 return dest
for name in ['Fig1_state_context.pdf','Fig3_partial_cross_study_support.pdf','Fig2A_reading_detail.pdf','Fig2B_reading_detail.pdf','Fig2C_reading_detail.pdf','FigS1_function_sensitivity.pdf','FigS2_disease_composition.pdf','FigS3_GZMK_clinical_gap.pdf','FigS4_GZMK_sensitivity_depth.pdf']:
 shutil.copy2(OLD/name,FIG/name);placements.append(dict(output=name,source=str((OLD/name).relative_to(ROOT)),sha256=sha(OLD/name),operation='byte-identical copy; historical source footer retained'))
dimage=RUN/'figures/02_layers_and_sensitivity.png'
image_page(dimage,'Fig2D_reading_detail.pdf','FIGURE 2D | Memory comparison within the frozen common depth range','Group 10 minus 3: weak positive aggregate direction; minus 0: unstable. Residual depth remains.')
image_page(RUN/'figures/01_donor_original_vs_common.png','FigS5_donor_memory_depth.pdf','FIGURE S5 | Individual donor differences: original and common-range cells','All evaluable donors retained, including sample37. Same scores, fixed ranges; no new tests.')
w,h=2400,2000;buf=io.BytesIO();c=canvas.Canvas(buf,pagesize=(w,h))
txt(c,40,20,'FIGURE 2 | State contrasts, transcriptional context and depth sensitivity',2320,28,True)
txt(c,40,65,'GSE314596 | Existing results only | Donor programs, cell-level DE and GO are different evidence layers',2320,18)
txt(c,40,116,'A  Original within-donor contrasts (all nine comparisons)',1120,19,True)
txt(c,40,1050,'B  Cell-level DE: group 10 versus rest',1120,19,True)
txt(c,1240,116,'C  GO context: up/down; BP/CC/MF',1120,19,True)
txt(c,1240,1110,'D  Depth-overlap memory comparison (same scores)',1120,19,True)
c.drawImage(str(dimage),1240,h-1150-480,width=1120,height=480,preserveAspectRatio=True)
txt(c,1240,1660,'10 minus 3: +0.0151; 4/6 positive; nominal P=0.2945. Main, >=3 and LOO medians remain positive, but the evidence is weak.',1120,18)
txt(c,1240,1745,'10 minus 0: -0.0185; 1/3 positive; LOO direction changes. No stable memory advantage. No extra P values.',1120,18)
txt(c,1240,1830,'Common depth range is not full adjustment. Sample37 retained; study concentration persists. DE/GO were not depth-adjusted. KEGG not evaluated.',1120,18)
txt(c,40,1950,'v3 / 2026-10-21 | Complete original panels; no data redrawn | Enlarged A-D panels follow',2320,13)
c.save();page=PdfReader(io.BytesIO(buf.getvalue())).pages[0]
FUNC=ROOT/'results/HUMAN_GSE314596_SNN10_WITHIN_DONOR_FUNCTION_01_v1/run01/figures/01_donor_differences.pdf'
DE=ROOT/'results/figures/HUMAN_CD8_LUO_TARGET_FUNCTION_COMPARISON_01'
for p,x,top,pw,ph in [(FUNC,40,155,1120,830),(DE/'01_target_vs_rest_volcano.pdf',40,1100,1120,820),(DE/'02_GO_context.pdf',1240,155,1120,890)]:
 pdf_panel(page,p,x,top,pw,ph,h);placements.append(dict(output='Fig2_function_DE_GO_depth.pdf',source=str(p.relative_to(ROOT)),sha256=sha(p),operation='full vector source uniformly embedded'))
placements.append(dict(output='Fig2_function_DE_GO_depth.pdf',source=str(dimage.relative_to(ROOT)),sha256=sha(dimage),operation='full original PNG uniformly embedded'))
wr=PdfWriter();wr.add_page(page)
with (FIG/'Fig2_function_DE_GO_depth.pdf').open('wb') as f:wr.write(f)
book=PdfWriter()
order=['Fig1_state_context.pdf','Fig2_function_DE_GO_depth.pdf','Fig3_partial_cross_study_support.pdf',*[f'Fig2{x}_reading_detail.pdf' for x in 'ABCD'],'FigS1_function_sensitivity.pdf','FigS2_disease_composition.pdf','FigS3_GZMK_clinical_gap.pdf','FigS4_GZMK_sensitivity_depth.pdf','FigS5_donor_memory_depth.pdf']
for n in order:book.append(str(FIG/n))
with (OUT/'三张主图与补充图_阅读版.pdf').open('wb') as f:book.write(f)
# Reuse the established text-PDF renderer, isolated from the old script's authoring code.
code=(ROOT/'scripts/reporting/HUMAN_CD8_SNN10_mainfig_results_integration02.py').read_text(encoding='utf-8')
segment=code[code.index("pdfmetrics.registerFont(TTFont('CN'"):code.index('with (OUT/\'figure_source_map.csv\')')]
segment=segment.replace('2026-10-21 v2','2026-10-21 v3')
exec(compile(segment,'reused_text_renderer_only','exec'),globals())
with (OUT/'figure_source_map.csv').open('w',encoding='utf-8-sig',newline='') as f:
 wr=csv.DictWriter(f,fieldnames=list(placements[0]));wr.writeheader();wr.writerows(placements)
assert all(sha(ROOT/k)==v for k,v in before.items())
dump(OUT/'layout_receipt.json',dict(status='LAYOUT_COMPLETE_PENDING_VISUAL_QA',source_files=len(before),sources=[dict(path=k,sha256=v) for k,v in before.items()],figure_pages=len(book.pages),results_pages=len(PdfReader(OUT/'Results_中英与图注_阅读版.pdf').pages),new_scientific_analysis=False,task=TASK,verdict='ACCEPT WITH LIMITATIONS / CLOSED'))
print(json.dumps(dict(status='LAYOUT_COMPLETE',audit=audit,figure_pages=len(book.pages),results_pages=len(PdfReader(OUT/'Results_中英与图注_阅读版.pdf').pages)),ensure_ascii=False))
