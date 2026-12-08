"""Verify and document descriptive output; no scientific tests."""
from pathlib import Path
import json,hashlib,datetime,shutil,sys,html,ast
import numpy as np
import pandas as pd
import matplotlib
R=Path(__file__).resolve().parents[1];W=R/'results/HUMAN_CD8_STATE_DEPTH_DESCRIPTIVE_01_v1';S=R/'results/HUMAN_CD8_STATE_DEPTH_01_v1'
def rd(p):return pd.read_csv(p,float_precision='round_trip')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def wr(n,t):(W/n).write_text(t,encoding='utf-8')
def put(n,v):wr(n,json.dumps(v,ensure_ascii=False,indent=2))
def md(d):
 def f(v):return 'NA' if pd.isna(v) else f'{v:.6g}' if isinstance(v,float) else str(v)
 return '| '+' | '.join(d.columns)+' |\n|'+'|'.join(['---']*len(d.columns))+'|\n'+'\n'.join('| '+' | '.join(f(v) for v in row)+' |' for row in d.itertuples(index=False,name=None))
bg=rd(W/'tables/ALL_NONDEFINITION_GENE_COMPARISON.csv');m=rd(W/'tables/SIX_SET_ALL_MEMBERS_COMPARISON.csv');u=rd(W/'tables/IFN224_UNIQUE_MEMBERS_COMPARISON.csv');sm=rd(W/'tables/DESCRIPTIVE_COUNTS.csv')
spec=json.loads((S/'inputs/COHORTS.json').read_text(encoding='utf-8'));checks=[]
def ck(n,v):
 checks.append(dict(check=n,passed=bool(v)))
 if not v:raise AssertionError(n)
for s in spec:
 co=s['cohort'];g=bg[bg.cohort==co].set_index('feature_id');x=m[m.cohort==co]
 if g.empty:continue
 b=rd(R/s['rank_path']).rename(columns={'submitted_symbol':'symbol'}).set_index('feature_id');a=rd(S/co/'FULL_NONDEFINITION_RANK.csv').set_index('feature_id')
 for label,t in [('baseline',b),('depth',a)]:
  for col in ['logFC','PValue','F']:ck(co+' '+label+' '+col+' exact',np.array_equal(g[col+'_'+label],t.loc[g.index,col]))
  sorted_ids=t.sort_values(['logFC','symbol'],ascending=[False,True]).index.tolist();actual=g.sort_values('rank_'+label).index.tolist();ck(co+' '+label+' full ranking',actual==sorted_ids)
  ck(co+' '+label+' normalized rank',np.allclose(g['normalized_rank_'+label],(g['rank_'+label]-1)/(len(g)-1),atol=0,rtol=1e-15))
 qcol='FDR' if co=='GSE253903' else 'q_BH_full_nondefinition';ck(co+' q exact',np.array_equal(g.gene_q_existing_baseline,b.loc[g.index,qcol]))
 ck(co+' coefficient delta',np.array_equal(g.delta_logFC,g.logFC_depth-g.logFC_baseline));ck(co+' absolute delta',np.array_equal(g.delta_abs_logFC,abs(g.logFC_depth)-abs(g.logFC_baseline)))
 ck(co+' gene zero counts',int((g.logFC_baseline==0).sum())==int(sm[(sm.cohort==co)&(sm.scope=='ALL_NONDEFINITION_BACKGROUND')].baseline_Z.iloc[0]) and int((g.logFC_depth==0).sum())==int(sm[(sm.cohort==co)&(sm.scope=='ALL_NONDEFINITION_BACKGROUND')].depth_Z.iloc[0]))
 for path,h in x.groupby('pathway'):
  a2=h[h.comparable];ss=sm[(sm.cohort==co)&(sm.scope==path)].iloc[0];ck(co+' '+path+' expected population',len(h)==ss.defined_members and len(a2)==ss.comparable)
  for col in ['logFC_baseline','logFC_depth','PValue_baseline','PValue_depth','gene_q_existing_baseline']:
   ck(co+' '+path+' '+col+' inherited exact',np.array_equal(a2[col],g.loc[a2.feature_id,col]))
  ck(co+' '+path+' negative retained',int(((a2.logFC_baseline<0)&(a2.logFC_depth<0)).sum())==ss.N_to_N_closer+ss.N_to_N_away+ss.N_to_N_equal)
  ck(co+' '+path+' negative flipped',int(((a2.logFC_baseline<0)&(a2.logFC_depth>0)).sum())==ss.N_to_P)
  ck(co+' '+path+' positive flipped',int(((a2.logFC_baseline>0)&(a2.logFC_depth<0)).sum())==ss.P_to_N)
  ck(co+' '+path+' untested LE missing',h.loc[h.LE_status_baseline.isin(['MEMBER_NOT_IN_RANK','PATHWAY_NOT_TESTED']),'LE_baseline'].isna().all() and h.loc[h.LE_status_depth.isin(['MEMBER_NOT_IN_RANK','PATHWAY_NOT_TESTED']),'LE_depth'].isna().all())
manifest=rd(W/'tables/SOURCE_MANIFEST.csv')
for row in manifest.itertuples():ck('unchanged '+row.path,sha(R/row.path)==row.sha256)
for p in (W/'code').glob('*.py'):ast.parse(p.read_text(encoding='utf-8'))
pd.DataFrame(checks).to_csv(W/'tables/INDEPENDENT_ARITHMETIC_QA.csv',index=False,encoding='utf-8-sig')
put('receipts/REPORT_VERIFICATION.json',dict(status='PASS',checks=len(checks),method='Independent expressions and source-value joins by same executor, not external audit',time_utc=datetime.datetime.now(datetime.timezone.utc).isoformat()))
q=json.loads((W/'receipts/COMPARISON_COMPLETE.json').read_text(encoding='utf-8'));totalchecks=q['checks']+len(checks)
gamma=sm[sm.scope=='gamma_full'].copy();gamma['negative_retained']=gamma.N_to_N_closer+gamma.N_to_N_away+gamma.N_to_N_equal
gt=gamma[['cohort','comparable','negative_retained','N_to_N_closer','N_to_N_away','N_to_P','P_to_N','P_to_P']].copy();gt.columns=['队列','可比较γ成员','负向保持','其中向零','其中远离零','负→正','正→负','正向保持']
rt=gamma[['cohort','rank_TOWARD_POSITIVE_END','rank_TOWARD_NEGATIVE_END','rank_UNCHANGED']].copy();rt.columns=['队列','向全背景较正端移动','向较负端移动','排名不变']
one='''# 第二方向：现有结果的逐基因整理

2026-10-19 · HUMAN-CD8-STATE-DEPTH-DESCRIPTIVE-01 v1 · 仅描述性对照

**已验证：单D前后的系数改变不是统一向零收缩；相对完整背景的排名也发生变化。现有结果不能用“所有IFN基因负效应减弱”概括，更不能将富集P/q变化直接归因于深度或精度。**

'''+md(gt)+'''

“向零/远离零”在上表仅比较两次均为负的基因：|单D logFC|小于/大于|基线 logFC|。正负翻转单列，无最小变化阈值，不表示显著改变。γ成员及全体非定义基因中，本轮原表记录的精确零均为0；数值完全相同的logFC也为0。缺失不是零。

246315的γ负向成员从44变为46，196943从84变为83，但既有γ程序统计支持仍变弱。**负向成员数量本身不能解释加权富集结果**；需要同时看到系数大小和全背景相对排序。本次只给出这些已存系数的对照，不做新的富集归因或精度分解。

'''+md(rt)+'''

排名按完整非定义背景logFC从正到负排列；归一化排名=(rank−1)/(N−1)，0最正、1最负。它描述相对位置，不是表达效应大小；两个图分开显示，未计算相关性P值。

**完整性：** 11523条全非定义基因记录（853/3447/1159/6064）、896条224唯一IFN成员×队列记录、2868条固定六集合成员×队列记录。集合全成员及缺失均保留；六集合重叠，不能累加为独立基因。原5共同LE/11同向基因仅保留历史选择标记，不重新选择或当独立验证。

**CD95原结果并列：** RNA P16患者Δ中位−0.470060、14/16负向；蛋白TR_Tcm−0.028557、4/8负向。Δ为每患者AB细胞CLR中位数减CU细胞CLR中位数，再汇总患者Δ；沿用原270蛋白分母。原表/图原样复制，无新检验或门控；两背景同队列且48细胞重合。

**待验证：** SE/置信区间与估计精度变化、成熟状态/深度的因果解释、刺激特异性和IFNγ产生。本次仅整理现有系数/排名，不能从P、q、NES变化直接判定上述原因。

**交付及计划：** 当前整理完成，供统筹审阅和章节写作；不自动追加分析。DE/GSEA/新统计检验/新q/评分/门控/网络均0，输入一致无阻断。

[全部六集合成员](../tables/SIX_SET_ALL_MEMBERS_COMPARISON.csv) · [完整背景](../tables/ALL_NONDEFINITION_GENE_COMPARISON.csv) · [详细规则与结果](RESULTS_AND_RULES.md) · [来源SHA](../tables/SOURCE_MANIFEST.csv)
'''
wr('reports/ONE_PAGE.md',one)
selected=json.loads((W/'inputs/HISTORICAL_LISTS.json').read_text(encoding='utf-8'))
missing=u.groupby(['cohort','previous_availability_status']).size().rename('n').reset_index()
display=sm[sm.scope.isin(json.loads((W/'inputs/SIX_SETS.json').read_text(encoding='utf-8')))][['cohort','scope','comparable','missing_or_unavailable','N_to_N_closer','N_to_N_away','N_to_N_equal','N_to_P','P_to_N','P_to_P','baseline_Z','depth_Z']]
detail=one+'''
## 固定六集合全部描述计数

N=原表logFC<0，P=>0，Z==0。N_to_N_closer/away/equal为负向保持后绝对值更小/更大/相等。其他涉及Z的五类在完整DESCRIPTIVE_COUNTS.csv逐列保留，本轮均0。下表不按显著性截断；低覆盖α-only仍可描述已有成员系数，但程序本身未检验的LE保持NA。

'''+md(display)+'''

原负向成员的绝对值比较（包括翻转）另列baseline_negative_absolute_CLOSER/AWAY/SAME_including_flips三列。这三列与符号转变类别重叠，不能相加；主表使用负向保持内的向零/远离零，避免把越过零后变正混作负向保持。

## 缺失、未检验与精确零

'''+md(missing)+'''

缺失原因直接复用前期IFN224_members_all_comparisons.csv，不重做过滤或符号映射。ABSENT_EXACT_SOURCE_SYMBOL表示原固定符号表没有精确匹配，不能断言生物学不存在或测序未测到。BELOW_FROZEN_EXPRESSION_FILTER和EXCLUDED_DEFINITION_RELATED为原记录；新旧完整排序的成员范围完全相同，因此没有新删除基因。

LE区分：MEMBER_NOT_IN_RANK=集合成员未进入当前完整非定义排序；PATHWAY_NOT_TESTED=成员有系数但所在集合覆盖不足、程序未检验；IN_LE/NOT_IN_LE=该集合已检验后，是否出现在对应分支已存LE。全背景表的NOT_MEMBER仅表示不属于该固定集合。六集合表中LE NA不可当FALSE，系数缺失不可填0。精确零指现成文本表读出的数值==0，不代表浮点未舍入真值为零；本次不设近零带。

## P/q、排名和来源

基线gene P来自各队列原paired edgeR QLF AB−CU。基线gene q分别来自FDR（253903）或q_BH_full_nondefinition（三队列），BH家族为该队列853/3447/1159/6064个完整非定义基因。原253903脚本p.adjust对primary_family执行，fit_receipt确认853；其他基线表列名及既有报告说明完整家族。单D gene P来自已完成的条件模型；该任务明确没有新gene BH，所以gene_q_existing_depth全NA，状态NOT_COMPUTED_IN_APPROVED_SINGLE_D_RUN。不能把原gene q搬到新模型或把NA称作不显著。

program_pval、program_q_BH_sensitivity、program_NES分别来自第一方向RNA六集合和单D六集合原表；两分支各自每队列固定6计划项BH，覆盖不足NA也计n6。没有重做BH，没有混入旧41/蛋白12项。基线/单D集合覆盖和LE均以该六集合原表为准；历史5共同LE名单则来自更早原41结果，二者来源明确区分。

完整背景按feature_id一对一连接并要求symbol精确相同，不按显著性截断。rank根据原fgsea caller的logFC降序、symbol字典序规则重建；rank_delta=单D−基线，>0表示相对位置朝负端，<0朝正端。normalized_rank=(rank−1)/(N−1)，不同N转换到0–1只方便看位置，不产生新的统计量或可比表达尺度。某基因系数变得更负仍可能向相对正端移动，因为完整背景也改变。

本次对logFC计算delta和绝对值大小，仅为保存系数之间的算术差，不是新生物学效应检验或衰减百分比。完整表保存原F/P，未计算SE、CI、标准误比、相关性检验、共线修正或中介分解。fgsea原输入为logFC，而非gene P或F；不能把df减少机械解释为GSEA失显著。

## 历史选择名单

旧5共同LE：'''+', '.join(selected['shared_LE5'])+'''。

旧11共同负向：'''+', '.join(selected['negative11'])+'''。

名单只从既有历史表提取，附表HISTORICAL_SELECTED_LISTS_ONLY.csv有四队列同一基因前后值及当前六集合γ的LE状态。它们不是新的预注册集合，也不是独立外验；本次完整六集合及224唯一并集均同时交付。

## CD95与原设计诊断

EXISTING_FAS_*三表与EXISTING_FAS_PATIENT_PAIRS.png原样复制，字节SHA一致。无重算患者差值或新检验。原设计诊断、六集合前后对照及深度支持表也原样并列，EXISTING前缀表的P/q来源与原范围均保持，见P_Q_PROVENANCE.csv及原RESULTS.md。

## 执行与限制

先保存EXECUTION_RECORD.md的六项范围，再执行描述脚本。没有读取RDS、原counts或重建模型；仅Python表连接、排序、严格符号比较和计数。已有环境版本：Python '''+sys.version.split()[0]+', pandas '+pd.__version__+', numpy '+np.__version__+', matplotlib '+matplotlib.__version__+'''。1进程串行，未安装软件。原计算edgeR4.8.2/fgsea1.36.2，仅作为输入来源；本次没有调用它们。

'''+f'主脚本{q["checks"]}项核对与另一脚本{len(checks)}项原值/排序/计数复核合计{totalchecks}项PASS，{len(manifest)}个实际读取源文件SHA保持。核查由同一执行者完成，不是独立审计。三个新图目视通过，CD95图与旧图字节一致。'+'''

初次清点时误读不存在的旧reports/RESULTS.md，保留FileNotFoundError说明后改读列目录确认的ONE_PAGE.md；没有输入修补或科学重跑。输入身份冲突会停对应队列，当前无冲突/无阻断。现有数据仍为RNA标签选择后的条件比较，不把结果写成疾病因果或独立机制证明。
'''
wr('reports/RESULTS_AND_RULES.md',detail)
dictionary='''# 表与字段说明

|文件|粒度与用途|
|---|---|
|ALL_NONDEFINITION_GENE_COMPARISON.csv|11523行；队列×完整非定义feature_id；前后logFC/P/F/q、原/归一化排名、算术变化、六集合LE状态；无筛选|
|IFN224_UNIQUE_MEMBERS_COMPARISON.csv|896行；队列×224唯一符号；缺失原因、前后效应与排名、历史选择标记|
|SIX_SET_ALL_MEMBERS_COMPARISON.csv|2868行；队列×固定集合×每个成员；增加该集合前后LE、NES/P/q及其来源；有重叠不独立|
|DESCRIPTIVE_COUNTS.csv|32行；每队列6集合+224并集+完整背景；完整类别与计数，不是新检验|
|HISTORICAL_SELECTED_LISTS_ONLY.csv|历史已选11基因四队列，含旧5标记；只供定位，不替代完整表|
|P_Q_PROVENANCE.csv|基因P/q来源、方法及原BH范围；程序字段另由成员表program_q_scope记录|
|EXISTING_*.csv|旧CD95、设计、支持与集合结果的原样副本；来源及SHA见SOURCE_MANIFEST|
|SOURCE_MANIFEST.csv|本次实际使用源路径/bytes/SHA，源文件前后不变|

gene对应固定symbol；连接用feature_id，缺失时feature_id为NA。comparable表示两完整非定义排序均有该基因；comparison_status说明缺失状态。logFC/PValue/F后缀baseline/depth标分支。gene_q_existing_baseline为旧完整非定义家族q；gene_q_existing_depth全NA且给出未计算说明。program_*为集合层统计量，重复到成员行便于溯源，不能当作基因P/q或增加检验数。

rank_*为降序整数位置，normalized_rank_*为(rank−1)/(N−1)，*_delta均为depth−baseline。sign_N/P/Z严格取数值符号；绝对变化CLOSER/AWAY/SAME只比较两个绝对值大小。N_to_N_equal和delta==0为文件精度上的完全相等，无epsilon。缺失符号状态源于前期账本，缺失不代表未表达。

historical_selected_*是旧数据选择的描述名单标记。LE布尔NA必须配合LE_status读，不将未检验当非LE。图中所有可比较γ200成员都高亮；灰色为完整背景，并非P/q筛选。图中对角虚线是x=y参考线，不是拟合回归线；坐标全范围保留极端值。
'''
wr('reports/DATA_DICTIONARY.md',dictionary)
wr('README.md','# 第二方向现有结果整理\n\n先读reports/ONE_PAGE.md；详细范围在reports/EXECUTION_RECORD.md。INDEX.html为离线图表入口。tables提供完整背景/所有六集合成员及原P/q/LE，reports/DATA_DICTIONARY.md说明缺失和校正家族。\n\n仅已保存结果的描述性连接，无新模型或检验。执行源脚本在项目scripts/state_depth_descriptive01.py与state_depth_descriptive01_report.py，code/为归档副本；脚本按项目路径定位，不从归档副本启动。源代码为本次表处理适配，没有复制或修改edgeR/fgsea核心算法。\n')
wr('code/README.md','# 复现与来源\n\n项目scripts/state_depth_descriptive01.py完成已存表的一对一连接、排序、计数和作图；state_depth_descriptive01_report.py独立核对输出值并生成报告。本目录为相同字节归档副本，定位项目根路径时使用项目scripts/版本。\n\n代码仅使用已安装Python/pandas/numpy/matplotlib，直接复用的是旧输出/旧六集合/旧LE/CD95图表；没有执行或修改任何作者核心算法。排序规则来自HUMAN_CD8_STATE_DEPTH_01_v1/code/ifn_sensitivity.R的run_sets，统计来源与既有Cai代码许可沿用原交付，不声称此次为作者新增算法。无RDS读取、R调用或网络调用。输入身份冲突停止相应比较，不更改冻结输入。\n')
links=[('一页中文解读','reports/ONE_PAGE.md'),('比较规则与完整计数','reports/RESULTS_AND_RULES.md'),('全部六集合成员','tables/SIX_SET_ALL_MEMBERS_COMPARISON.csv'),('完整背景','tables/ALL_NONDEFINITION_GENE_COMPARISON.csv'),('字段说明','reports/DATA_DICTIONARY.md'),('来源SHA','tables/SOURCE_MANIFEST.csv')]
page='<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width"><title>第二方向逐基因整理</title><style>body{max-width:1150px;margin:32px auto;padding:0 22px;font:17px/1.7 system-ui;color:#1b303b}h1{font-size:28px}a{color:#126481}img{width:100%;border:1px solid #ddd;margin:12px 0}table{border-collapse:collapse;font-size:14px}td,th{padding:7px;border:1px solid #ccd}</style><body><h1>第二方向：同基因系数与完整背景排名</h1><p>2026-10-19 · 已有结果描述性整理；新增模型/检验/DE/GSEA均0</p><p><b>系数变化并非统一向零收缩。</b>四队列均存在负向保持、正负翻转及相对排名变化；这些实际读出的变化不能直接解释为深度因果或精度变化。</p><p>'+' · '.join('<a href="'+p+'">'+label+'</a>' for label,p in links)+'</p>'+gt.to_html(index=False)+'<p>向零/远离零只在两次均负的成员内比较绝对值大小。缺失与精确零分别记录，无最小变化阈值。所有六集合成员均在完整表，旧5/11名单仅作历史标记。</p>'
for f,title in [('GENE_logFC.png','系数变化：所有背景基因，固定γ成员高亮'),('GENE_normalized_rank.png','相对排名变化：0最正、1最负'),('SIX_SET_DIRECTION_COUNTS.png','固定六集合全部可比较成员计数'),('EXISTING_FAS_PATIENT_PAIRS.png','CD95原图并列：本次未新增计算')]:page+='<h2>'+title+'</h2><img src="figures/'+f+'" alt="'+title+'">'
page+='<p>图源：冻结edgeR4.8.2输出表；单位=队列内基因（CD95为患者）。排序/计数仅描述，无新统计检验。完整源路径及SHA可追溯。没有SE/CI变化或因果分解。</p></body></html>';wr('INDEX.html',page)
put('receipts/VISUAL_QA.json',dict(status='PASS',method='Three new PNGs viewed using view_image; axes, legends, all background points and annotations checked. CD95 unchanged source copy.',files=['GENE_logFC.png','GENE_normalized_rank.png','SIX_SET_DIRECTION_COUNTS.png','EXISTING_FAS_PATIENT_PAIRS.png']))
shutil.copyfile(Path(__file__),W/'code'/Path(__file__).name)
print('DOCUMENTED',totalchecks,'checks',len(manifest),'sources')
