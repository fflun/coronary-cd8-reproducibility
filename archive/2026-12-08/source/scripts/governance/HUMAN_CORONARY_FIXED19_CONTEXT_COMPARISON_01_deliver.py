"""Package completed fixed-result comparison. Does not rerun numerical aggregation."""
from pathlib import Path
import csv,json,hashlib
from collections import Counter
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/HUMAN_CORONARY_FIXED19_CONTEXT_COMPARISON_01_v1a'
def read(name):
    with (OUT/name).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def save(name,obj):
    p=OUT/name;assert not p.exists(),p
    p.write_text(json.dumps(obj,ensure_ascii=False,indent=2),encoding='utf-8')
rows=read('fixed19_summary.csv');units=read('fixed19_by_working_unit.csv')
assert len(rows)==19 and len(units)==399
routes={'B1_PREVIOUS_SELECTION_FLAG':'定义相关','TARGET_NEGATIVE_GATE_GENE':'负向筛选相关','PRIOR_CONTEXT_PROGRAM_NOT_NEW_EVIDENCE':'既有context','NO_EXPLICIT_MARKER_OVERLAP_IN_REVIEWED_RULES_NOT_PROOF_OF_INDEPENDENCE':'重点12项'}
ordered=[r for r in rows if r['focus12']=='True']+[r for r in rows if r['focus12']!='True']
chartrows=[]
for r in ordered:
    for col,label in [('same_units','同向'),('opposite_units','反向'),('flat_units','平坦')]:
        chartrows.append({'gene':r['gene']+(' *' if r['focus12']!='True' else ''),'direction':label,'units':int(r[col])})
source={'label':'GSE314596固定19基因同工作样本同旧群对照','files':['fixed19_summary.csv','fixed19_by_working_unit.csv','fixed19_availability_and_circularity.csv'],'caveats':['分母为21个工作样本，不是21位已核实独立患者。','同向仅描述符号，不表示统计显著；12项重点基因也非完全独立证据。','星号项涉及候选定义、负向筛选或既有context，不能算新增正交复现。']}
save('direction_chart.json',{'schemaVersion':1,'id':'coronary-fixed19-directions','queryId':'saved-unit-directions','title':'固定19基因：21个冠脉工作样本中的方向','description':'同向/反向均相对颈动脉原差异方向；* 为定义相关或既有context项。','height':640,'chart':{'type':'horizontalStackedBar','x':'gene','y':'units','series':'direction','showValues':False,'showXAxisLabel':True,'xLabel':'工作样本数（每项合计21）','showYAxisLabel':False,'startAtZero':True},'rows':chartrows,'source':source,'theme':'codex-classic'})
save('sources_receipt.json',{'schemaVersion':1,'items':[{'id':'fixed19-results','title':'固定冠脉结果提供有限的方向支持','queries':[{'id':'unit-directions','source':source,'rows':[{'gene':r['gene'],'same':int(r['same_units']),'opposite':int(r['opposite_units']),'flat':int(r['flat_units']),'class':routes[r['evidence_route']]} for r in ordered],'columns':['gene','same','opposite','flat','class'],'summary':'重点12项中10项总体中位方向同向，同向样本数为11至15/21；RUNX3与RPS8总体反向。HOPX同向15/21。','methods':[{'language':'calculation','code':'对每个基因先在工作样本内取旧群差值的中位数，再在21个工作样本间取等权中位数。正负方向容差1e-10；平坦单列，缺失不补0。'}]}]}]})
arrows={'up':'↑','down':'↓','flat':'平坦','NA':'NA'}
tab='\n'.join(f"|{r['gene']}|{routes[r['evidence_route']]}|{arrows[r['carotid_direction']]}|{arrows[r['coronary_median_direction']]}|{r['same_units']}/{r['opposite_units']}/{r['flat_units']}|{float(r['coronary_unit_median_effect']):.5f}|" for r in ordered)
text=f'''# HUMAN-CORONARY-FIXED19-CONTEXT-COMPARISON-01 完成报告

日期：2026-10-11（香港）。终态：`COMPLETE / LIMITED DESCRIPTIVE CROSS-SOURCE DIRECTIONAL CONTEXT / STOPPED`。

## 一句话结论

在不重算模型、不改变细胞的情况下，原冠脉现成对照提供了**有限而非全面一致的跨来源方向支持**：重点12项有10项总体中位方向与颈动脉一致，但其同向覆盖只有11–15/21个工作样本；RUNX3、RPS8总体反向。不是10项统计显著、10项独立验证或Tpex身份确认。

## 真实执行范围

- 来源仅GSE314596，旧B1 v1 primary_1to5：120候选/600参照、21工作样本、54个样本×旧NN群分层；旧127/473以及颈动脉2698/七状态/A90/B222不变。
- 从既有逐分层导出表提取19×54=1026行，按旧B1中位数规则汇总为19×21=399行；完整19项均保留。没有读RDS或表达矩阵、重评分、重匹配、重新归一化、DE、通路或服务器操作。
- 当前是工作样本内、旧工作群内的局部对照，不是21位独立患者，也不是颈动脉原C1的同状态复制。
- 12项合成预检通过；4598项输入、键、计数、差值、方向、独立中位数算术与保全检查通过。23项执行输入pre/post一致。检查数量是算术与完整性证据，不是生物学证据等级。
- 首轮在读取效应前因WashU1/2不是sample数字名而排序失败；保留v1失败脚本/日志与预检。改为原标签字典序，仅展示顺序改变，v1a完成一次正式汇总；没有任何模型重跑或阈值改变。

## 全部19基因

下表同向/反向/平坦分母均为21，NA均为0。冠脉差值是旧normalized RNA均值差的两层中位数，不是logFC；不能与颈动脉logFC比较绝对幅度或相除。接近0的差值仍按原容差分方向，不能据此认为效应有生物学重要性。

|基因|证据层|颈动脉方向|冠脉总体方向|同向/反向/平坦|冠脉差值|
|---|---|---|---|---|---:|
{tab}

## 如何理解新增信息

1. **较一致的描述性线索**：HOPX为15/21同向；ITM2C、CD63、LGALS1为13/21。XCL1、XCL2、RGS1为12/21；XCL2和ITM2C各有1个平坦单位。均存在反向单位，不能称跨样本完全稳定。
2. **弱一致性**：NSA2、LDHB、APOBEC3G为11/21同向，中位差值分别约+0.00886、+0.02438和−0.01549；不可把总体符号一致当作有力复现。
3. **不一致也保留**：RUNX3是9/21同向、RPS8是10/21同向，总体方向反转。不能由此推出血管床特异性，因为候选定义、参照状态及技术背景不同。
4. **定义相关不能重复计证据**：GZMA/CST7/CCL4分别15/21、15/21、14/21同向，但已参与冠脉负向门禁；CD247/TRAC/KLF2定义相关；HLA-DRB1保守列为既有context。不能拿这7项宣称新正交复现。12项也仅是未发现显式marker重叠，不保证统计或生物学独立，不对10/12做二项检验。
5. 全19总体14同向/5反向只是完整描述，不用它覆盖12项分层。旧群分面表全部公开，包括小于几细胞的稀疏群，不挑选符合方向的群。群内符号也不均一，例如RUNX3在旧C0/C5中位向下、C1/C2中位向上；这说明总体不能代表每个RNA背景。

## 论文中增加了什么

可作为补充结果写：

> 在冠状动脉来源GSE314596的既有、不同规则定义的候选—参照对照中，剔除直接定义重叠及既有context后的12项重点特征有10项呈现与颈动脉一致的总体方向。然而，同向覆盖为11–15/21个工作样本，存在明显异质性；该结果提供部分转录方向的跨来源语境支持，不构成原A/B候选或细胞身份的独立复制。

这是在颈动脉患者内结果和GSE246315部分配对复现之外的一层较弱补充，不替代二者，不将不同候选集合包装成同一细胞类型。它并非“原五队列一起验证”，仅一个冠脉来源；其余四队列没有新增推断。

仍保留旧B1深度不完全平衡、原NN分区与SNN影子关系不稳定、候选定义与颈动脉不同、单位独立性未认证等限制。本轮未证明图选择稳健、深度偏倚消失、临床关联、疾病作用或Tpex。

## 关于用户提出的“两版”

此处按既往上下文将“T-PACS”理解为Tpex。**需要区分研究问题，但不应现在复制两套阈值、挑更阳性的一套。**

- **转录状态版（建议主线）**：研究记忆相关状态与同背景CD8的非定义性转录差异。当前颈动脉发现、外部配对复现和本次冠脉补充可各按证据等级使用。旧冠脉127受原门禁限定，不能简单改名为“全部广义记忆/前体状态”，也不能认为它代表冠脉中所有此类细胞。若确需广义冠脉问题，应先独立设计状态/连续程序分析层，明确相对于普通naive/Tcm、memory、activation的对照；不从本次19基因结果反向选择细胞，不覆盖127。
- **Tpex导向版（严格身份假说）**：保留原候选作待鉴别对象，审查记忆/前体相关与checkpoint/exhaustion语境组合及竞争解释；不存在用本次19项方向把旧127升级为Tpex的授权或依据。是否还值得做身份分支，取决于是否有真实新增鉴别输入，不是换cutoff。当前未发现新增输入，本轮不重开。
- 因研究问题改变而修订方法可以合理，但应当在新分析前写清楚独立版本、输入、参照、定义性与非定义性终点，并报告新旧对象关系；不是把旧结果改名，也不是两版竞赛后择优发表。

## 交付与停止

正式数据目录：`results/HUMAN_CORONARY_FIXED19_CONTEXT_COMPARISON_01_v1a/`。包括逐分层/逐工作样本/逐旧群/19项汇总、定义分层、原输入pre/post、代码与任务书hash、合成预检和checks。方向图显示所有19项，星号项单独标明证据性质。

本任务已完成并停止；仅行政状态更新，保留PROJECT_CURRENT/STATUS执行前快照及旧正文。没有启动第二版候选、新疾病分析、人鼠对应或下一科学任务。
'''
p=ROOT/'reports/HUMAN-CORONARY-FIXED19-CONTEXT-COMPARISON-01_completion_v1.md'
assert not p.exists(),p
p.write_text(text,encoding='utf-8')
print('Report and reviewed figure inputs packaged; no scientific model run.')
