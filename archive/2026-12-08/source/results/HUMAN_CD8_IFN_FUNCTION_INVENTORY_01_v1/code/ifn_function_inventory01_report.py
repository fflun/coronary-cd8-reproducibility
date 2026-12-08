"""Descriptive reporting and provenance checks for stage3 inventory."""
from pathlib import Path
import pandas as pd,numpy as np,json,hashlib,datetime,shutil
R=Path(__file__).resolve().parents[1];W=R/'results/HUMAN_CD8_IFN_FUNCTION_INVENTORY_01_v1';S=R/'results/HUMAN_CD8_STATE_DEPTH_01_v1'
def rd(n):return pd.read_csv(W/'tables'/n,float_precision='round_trip')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def wr(n,v):(W/n).write_text(v,encoding='utf-8')
def put(n,v):wr(n,json.dumps(v,ensure_ascii=False,indent=2))
def csv(d,n):d.to_csv(W/'tables'/n,index=False,encoding='utf-8-sig',na_rep='NA')
def md(d):
 def fmt(v):return 'NA' if pd.isna(v) else f'{v:.6g}' if isinstance(v,float) else str(v)
 return '| '+' | '.join(d.columns)+' |\n|'+'|'.join(['---']*len(d.columns))+'|\n'+'\n'.join('| '+' | '.join(fmt(v) for v in row)+' |' for row in d.itertuples(index=False,name=None))
m=rd('ALL224_MEMBERS_10_BRANCHES.csv');f=rd('LE_FREQUENCY_WITH_DENOMINATORS.csv');pr=rd('ALL41_AND_SIX_PROGRAMS_EXISTING.csv');dc=rd('DIRECTION_COUNTS_WITH_DENOMINATORS.csv');pt=rd('PATIENT_DELTA_DESCRIPTIVE.csv');dl=rd('EXISTING_PATIENT_DELTA_LONG.csv');branches=rd('BRANCH_INVENTORY.csv')
focus=['HLA-DRB1','CD74','PSMB9','PSME1','PSME2','B2M','CD69','GZMA','LY6E','MT2A']
checks=[]
def ck(n,v):
 checks.append(dict(check=n,passed=bool(v)))
 if not v:raise AssertionError(n)
source=rd('SOURCE_MANIFEST.csv')
for a in source.itertuples():ck('source unchanged '+a.path,sha(R/a.path)==a.sha256)
for a in branches.itertuples():
 x=m[m.branch==a.branch];ck(a.branch+'224',len(x)==224 and x.gene.is_unique)
 for p in pr[pr.branch==a.branch].itertuples():
  if p.status=='NOT_RUN_EXISTING_SCOPE':ck(a.branch+' missing program '+p.pathway,pd.isna(p.P) and pd.isna(p.q) and pd.isna(p.NES))
for (b,g),x in dl.groupby(['branch','gene']):
 y=pt[(pt.branch==b)&(pt.gene==g)].iloc[0];v=x.existing_delta_log2CPM.dropna()
 ck(b+' patient '+g,len(v)==y.n_available and (v<0).sum()==y.negative and (v>0).sum()==y.positive and (v==0).sum()==y.exact_zero)
 if len(v):ck(b+' patient median '+g,float(v.median())==y['median'])
ck('depth delta not duplicated',not dl.branch.str.endswith('_depth').any())
f['LE_fraction_descriptive']=f.LE_count/f.evaluable_branches.replace(0,np.nan);f['interpretation_status']=np.where(f.evaluable_branches>0,'OBSERVED_LE_FREQUENCY_NOT_A_TEST','NOT_EVALUABLE_NO_PROGRAM_OR_GENE')
csv(f,'LE_FREQUENCY_ANNOTATED.csv')
# No novel functional labels are assigned to the other 214 genes.
annotation=[]
notes={
 'HLA-DRB1':('MHC-II branch','Parent initial literature boundary; do not combine with MHC-I functional capacity'),
 'CD74':('MHC-II associated branch','Parent initial literature boundary; gene transcription does not establish antigen presentation'),
 'HLA-A':('MHC-I structural branch','Parent initial literature boundary; distinct from MHC-II'),
 'B2M':('MHC-I structural branch','Parent initial literature boundary; not a unique activation readout'),
 'PSMB9':('Processing branch','Parent initial literature boundary; keep distinct from structure and MHC-II'),
 'PSME1':('Processing branch','Parent initial literature boundary; not proof of presentation capacity'),
 'PSME2':('Processing branch','Parent initial literature boundary; preserve direction discordance'),
 'CD69':('Residency / activation context','Parent cites Depuydt plaque and Kumar2017 tissue memory; not a one-gene low-activation conclusion'),
 'GZMA':('Cytotoxic-context candidate for literature review','Existing CD8+.cytotoxic membership is recorded; independent functional interpretation pending'),
 'LY6E':('Specific functional label deferred','Do not designate as a specific activation marker'),
 'MT2A':('Specific functional label deferred','Do not designate as a specific activation marker')}
for gene in sorted(m.gene.unique()):
 lab,note=notes.get(gene,('UNASSIGNED','No functional annotation inferred solely from IFN membership'))
 annotation.append(dict(gene=gene,user_focus=gene in focus,working_annotation=lab,annotation_evidence='PARENT_INITIAL_BOUNDARY_FULL_BIBLIOGRAPHY_PENDING' if gene in notes else 'NOT_REVIEWED',interpretation_limit=note,source='Parent supplementary instruction 2026-10-19; complete verified citation pending' if gene in notes else 'None'))
csv(pd.DataFrame(annotation),'FUNCTION_LABEL_REVIEW.csv')
view=[]
for g in focus:
 row={'基因':g}
 for phase,label in [('baseline','基线'),('depth','单D')]:
  d=dc[(dc.gene==g)&(dc.phase==phase)&(dc.modality=='RNA_BACKGROUND')].iloc[0]
  le=f[(f.gene==g)&(f.phase==phase)&(f.modality=='RNA_BACKGROUND')&(f.family==('ORIGINAL41' if phase=='baseline' else 'SIX_FIXED'))&(f.pathway==('HALLMARK_INTERFERON_GAMMA_RESPONSE' if phase=='baseline' else 'gamma_full'))].iloc[0]
  row[label+'负向/可评']=f'{d.negative}/{d.evaluable_branches}';row[label+'γLE/可评']=f'{le.LE_count}/{le.evaluable_branches}'
 view.append(row)
view=pd.DataFrame(view);csv(view,'FOCUS10_COMPACT_READOUT.csv')
one='''# 第三步：低IFN响应伴随的功能特征——既有证据盘点

2026-10-19 · HUMAN-CD8-IFN-FUNCTION-INVENTORY-01 v1 · 本轮没有新增模型、GSEA、检验或归一化

**已验证：部分IFN成员在四RNA队列保持负向，但不是所有关注基因一致，也不能将MHC-II、MHC-I结构、加工和活化合成一个已证实的功能缺陷。**

'''+md(view)+'''

基线γLE来自原41集合，单DγLE来自已完成六集合；两种来源明确分列。分母要求该基因在该分支完整排序且该集合已检验。单D是同一批细胞的条件模型，不是新增4个独立队列。10基因皆可评，但“方向一致/LE出现”不等于单基因通过原BH或功能得到验证。完整224成员并未按这10基因或P值截断。

**原41集合给出的支持和不支持：** `CD8+.cytotoxic`四RNA基线均负且原家族q<0.05；蛋白TR_Tcm基线/深度亦负。`REACTOME_ANTIGEN_PROCESSING_CROSS_PRESENTATION`四RNA基线均负，253903/246315/196943原q<0.05，314596 RNA q=0.089547；蛋白基线/深度q约0.499/0.493，未获得原BH支持。`KEGG_PROTEASOME`四RNA基线均负，但只有253903/196943原q<0.05。`PID_TCR_PATHWAY`四RNA基线方向混合且均未获原BH支持；AP1、NFAT和记忆集合也不一致。不能写“所有活化或呈递程序普遍降低”。

**患者层已有证据：** 五个背景均找到原配对log2CPM差值，尺度为edgeR TMM log2CPM（prior.count=2），AB−CU。GZMA负向患者为7/7、8/8、15/16、7/8，蛋白8/8；CD74为5/7、5/8、16/16、7/8，蛋白5/8。这不同于队列模型logFC；个体异质性完整保留。没有现成的深度条件患者Δ，蛋白深度目录中的Δ实际与基线表一致，不能当作调整后患者效应。

**蛋白补充支持的边界：** 蛋白背景10基因在基线/深度均为负，但B2M不在γLE；主背景HLA-DRB1 gene q=0.126191、深度q=0.674683。原36可检验集合家族IFNγ深度q=0.030921，与12计划项敏感性q=0.057976并列。CD95只说“未见一致偏向”，不是等效；同314596背景48细胞重合，不是外部验证。

**待验证：** 功能标签的完整文献对应、蛋白/功能读出、精度与因果机制。CD69须同时考虑驻留与活化；LY6E/MT2A没有被归为特异活化marker。MHC-II、MHC-I结构和加工支线分开。当前不能从转录表推断CD8细胞的实际呈递能力或统一低活化状态。

**最小下一步（仅草案）：** 完成逐项功能文献核对后，将上述支持/不支持写成一条有边界的结果叙事；先不新拆微型集合。若要验证实际功能，先另行明确独立样本/测量与估计目标，再授权实施。第二步不追加深度模型，EF封存，临床/TCR/通讯不展开。

[完整成员](../tables/ALL224_MEMBERS_10_BRANCHES.csv) · [LE分母](../tables/LE_FREQUENCY_ANNOTATED.csv) · [原41及六集合全表](../tables/ALL41_AND_SIX_PROGRAMS_EXISTING.csv) · [患者分布](../tables/PATIENT_DELTA_DESCRIPTIVE.csv) · [验证草案](VALIDATION_DRAFT.md)
'''
wr('reports/ONE_PAGE.md',one)
draft='''# 验证草案：先完成已有证据的解释闭环

## 当前问题与状态

问题是冻结AB−CU比较中低IFN响应伴随哪些具体转录功能特征。已完成本地盘点，不启动任何新DE/GSEA/评分/微型集合/检验/深度模型。四RNA背景并不等价，且246315为作者IL7R-naive，不能把全部背景改称纯斑块记忆细胞；表述须注明每队列原入口。蛋白背景测的是同队列RNA效应，不是蛋白本身的差异模型。

## 证据组织

1. 保留完整γ200∪α97=224成员，固定六集合只是原有分区标签；不以关注10基因替代全集。逐基因保留logFC、原P、原gene q及范围、可评状态。没有新gene BH。四RNA单D gene q是未计算，不能说不显著。
2. MHC-II（HLA-DRB1/CD74）、MHC-I结构（HLA-A/B2M）和加工支线（PSMB9/PSME1/PSME2）分别整理；功能含义依父任务初步边界，完整出处未齐前不作机制定论。CD69驻留/活化双义；GZMA保留细胞毒集合上下文；LY6E/MT2A暂缓特异marker标签。FUNCTION_LABEL_REVIEW.csv记录哪些已获得初步边界、哪些仍未核对。
3. 与原41集合逐项并列：全表保留41个准确名称、NES/P/q/覆盖/LE与原BH分母。具名上下文表按集合名称而非显著性摘录加工、记忆、细胞毒及信号相关项，未创建新集合或重算q。基因方向/LE与程序结果不一致时原样保留，不“投票”合并为显著机制。
4. LE频数分别在RNA基线4队列、RNA单D4队列、蛋白基线1背景、蛋白单D1背景内统计。原41和六集合分列；分母=基因在完整排序且该程序已检验的分支数。分母0记不可评，不能按0%解释。十个分支不是十个独立重复。

## 患者Δ及缺口

已有五个原始宽表原样保存在inputs/RAW_DELTA_*.csv。EXISTING_PATIENT_DELTA_LONG仅连接已有数值，保留所有224成员×患者的缺失位；PATIENT_DELTA_DESCRIPTIVE仅数正负/精确零、中位数及四分位数，不新归一化、拟合或检验。尺度是原cpm(y,log=TRUE,prior.count=2)中同患者AB−CU，来自原TMM DGEList；不是细胞CLR、平均单细胞表达或模型logFC。

深度条件患者Δ没有现成定义/输出。可用原始字段为冻结feature_id、患者/arm、伪bulk counts、原TMM offset、每组中位UMI和设计矩阵；路径由原COHORTS.json及本轮PATIENT_DELTA_READINESS.csv记录。推荐当前仅用原始配对Δ描述患者异质性，与单D队列系数并列说明。未来若确需“调整后的患者差值”，应先定义估计量与可识别性再另行授权；本轮不从cohort logFC复制、也不重新生成条件残差或标准化值。

## 最小验证顺序（计划，未实施）

先完成逐基因和原集合名称的原文/官方资源核对，尤其区分结构表达、加工、交叉呈递实际功能及驻留/活化；保留完整引用和反例。当前10基因清单是用户关注列表，不是新统计家族或已验证模块。

随后用现成全表写结果：方向一致性、不同背景的LE/可评分母、患者Δ分布、原41集合一致与不一致部分。优先报告现有反向/缺失证据，不追逐微型集合显著性。

只有明确要回答转录结果不能回答的功能问题时，才提出有界新验证任务：明确独立样本或正交测量、冻结比较背景、患者为统计单位、适当对照及预定主要终点。蛋白丰度、刺激响应和实际抗原加工/呈递功能是不同目标，不能互相替代。当前不选新实验门槛、不拟新分数，也不承诺这些验证已可执行。

## 停止边界

输入身份、比较方向、表达层或原q范围冲突即暂停对应对照，不静默修复冻结源。生物学标签缺证据标待核，不填“支持”。不存在的RNA单D原41运行标NOT_RUN_EXISTING_SCOPE，不能从基线结果复制充当深度结果。本轮后续只等审阅/来源补齐，不自动启动其他分析。第二步已正式收口，EF不读取也不修改。
'''
wr('reports/VALIDATION_DRAFT.md',draft)
families=pr[pr.status!='NOT_RUN_EXISTING_SCOPE'][['branch','family','BH_n','q_scope']].drop_duplicates()
wr('reports/METHODS_AND_PROVENANCE.md','''# 数据来源与解释边界

## 数据与范围

224成员×10分支=2240条完整成员记录；10分支为4RNA队列的基线/已有单D及同314596蛋白TR_Tcm基线/已有单D。完整基因背景依次853/3447/1159/6064，蛋白780。10个关注基因均有现成系数，但全集缺失/过滤/定义排除仍保留。旧IFN_MEMBER_INVENTORY.csv原样归档，仅复用固定成员和原注释线索；其旧827/763或A−B行不当作当前完整背景证据。当前RNA值来自最新SIX_SET_ALL_MEMBERS_COMPARISON及224唯一并集，protein来自原all_genes。

所有成员效应均是RNA表达，即使背景由蛋白门定义。available=false时效应/P/q不填零；未匹配符号不等于未表达。RNA深度没有gene q，protein原深度有780基因q，明确分列，不统一伪造q。

## 原校正范围

'''+md(families)+'''

原41 family实际BH n分别为36/38/37/39（四RNA基线）、36/36（蛋白基线/深度），不是一律固定n41。RNA六集合每分支BH n6含NA；蛋白六集合×两分支BH n12含NA。470条程序记录含246条已有原41记录、164条RNA深度原41未运行占位和60条已有六集合记录。未重新调整P，未混用原core17或旧受限853 q。

具名上下文表包括全部选定名称与全部10分支，包括NA/反向/未运行，不按P/q筛选。全41表另完整交付；名称包含activation并不能自动证明“整体活化”的生物学含义。

## 患者表达层

四RNA原脚本及protein_background01_analysis.R均以cpm(y,log=TRUE,prior.count=2)生成TMM log2CPM，再同患者AB−CU。仅复用旧宽表数值；不将definition25列当患者。不合并患者ID跨队列，不把蛋白背景同患者当新独立样本。protein_depth_patient_deltas表与基线数值一致，证据仅一个未调整患者层，不复制到深度作为新增观测。

本轮10528个成员×患者位置含NA，属于47个“背景内患者对位置”，不是47独立供体（314596背景重叠）。五个背景各224行患者摘要，包含可用数/正负/零/median/Q1/Q3。未纳入正式非定义比较的成员保留缺口，不借拟合保留的定义基因生成新比较。

## 复用与验证

新scripts/ifn_function_inventory01.py只做已有表连接、计数和转成长表；report脚本只核对/写报告。没有调用edgeR/fgsea，也没有改核心算法。源文件SHA在SOURCE_MANIFEST.csv；执行、核验和原始输入副本在receipts/logs/inputs。无原RDS/counts读取，无安装、网络或EF操作；单进程串行。功能解释初步边界来自父任务，完整文献核实另存LITERATURE_HANDOFF（若收到）。未核实处不作正式引文或机制结论。
''')
csv(pd.DataFrame(checks),'REPORT_QA.csv');put('receipts/REPORT_COMPLETE.json',dict(status='PASS',checks=len(checks),time_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),functional_bibliography='INITIAL_PARENT_BOUNDARIES_ONLY_FULL_SOURCES_PENDING',new_tests=0))
wr('README.md','# 第三步既有功能证据盘点\n\n先读reports/STEP2_CLOSURE.md及ONE_PAGE.md，验证草案在VALIDATION_DRAFT.md。tables提供完整224成员、10个关注基因、全部原41/六集合结果、分层LE频数及可评价分母、现成患者Δ分布。所有表保留缺失/未运行；没有新增统计检验。\n\ncode为项目scripts/中的同名字节归档副本。来源与SHA见tables/SOURCE_MANIFEST.csv。完整文献标签仍待来源补齐，非执行阻断。EF封存；第二步不追加深度模型。\n')
shutil.copyfile(Path(__file__),W/'code'/Path(__file__).name)
print('REPORT_COMPLETE',len(checks));print(families.to_string(index=False))
