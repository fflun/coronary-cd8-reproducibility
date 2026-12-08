"""Package already validated results, provenance and readable reports."""
from pathlib import Path
import json,hashlib,shutil,datetime,html
import pandas as pd
R=Path(__file__).resolve().parents[1];W=R/'results/HUMAN_CD8_STATE_DEPTH_01_v1'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def wr(n,t):(W/n).write_text(t,encoding='utf-8')
def put(n,o):wr(n,json.dumps(o,ensure_ascii=False,indent=2))
def md(df):
 def fmt(x):return 'NA' if pd.isna(x) else f'{x:.6g}' if isinstance(x,float) else str(x)
 return '| '+' | '.join(df.columns)+' |\n|'+'|'.join(['---']*len(df.columns))+'|\n'+'\n'.join('| '+' | '.join(fmt(x) for x in row)+' |' for row in df.itertuples(index=False,name=None))
d=pd.read_csv(W/'tables/ALL24_DEPTH_SIX_SET_RESULTS.csv');comp=pd.read_csv(W/'tables/BASELINE_VS_DEPTH_ALL24.csv');diag=pd.read_csv(W/'tables/DESIGN_DIAGNOSTICS.csv');fas=pd.read_csv(W/'tables/FAS_BACKGROUND_DESCRIPTION.csv')
gamma=comp[comp.pathway=='gamma_full'][['cohort','covered_n_depth','NES_baseline','q_BH_sensitivity_baseline','NES_depth','pval_depth','q_BH_sensitivity_depth']]
gamma.columns=['队列','γ200覆盖','基线NES','基线q(6)','单DNES','单DP','单Dq(6)']
one='''# 单D深度敏感性与CD95：一页结果

2026-10-19 · HUMAN-CD8-STATE-DEPTH-01 v1 · EXECUTION COMPLETE / QC PASS / AWAITING CONTROLLER REVIEW

**已验证：四队列γ200仍为负向；单D调整后只有253903保留队列内六项BH支持。不能据显著性变化认定深度解释或消除了IFN差异。**

'''+md(gamma)+'''

比较均为冻结AB−C+U；同细胞、同患者、同counts/filter/TMM offset、同完整非定义排序范围。新设计只加入患者内中心化log2组内单细胞UMI中位数。7/8/16/8患者对，满秩，df5/6/14/6。每队列固定六项BH，包括覆盖不足NA；不是跨队列全局FDR，也未用旧q重新校正。

253903共享γ/α73集合q=0.043947、γ-only127 q=0.048498、γ196 q=0.037897；其余队列六项均无q<0.05。共享集合也保留支持，不能声称γ刺激特异。246315的α97及α-only为正向但不显著；196943的α-only也为正向不显著。两个低覆盖α-only仍保留NA。

**CD95连续描述：** RNA P16中，16患者的组内中位CLR差值（AB−CU）有14负/2正，患者差值中位数−0.470060；蛋白TR_Tcm中8患者为4负/4正，差值中位数−0.028557。未作新检验或CD95阳性门。两个背景同属314596，48细胞重合，不是独立外验，也不能证明成熟度完全匹配。

**待验证：** 成熟状态与IFN差异的关系、刺激/受体/分泌和功能因果。AB与D相关（四队列r约0.776/0.904/0.849/0.627），条件效应的精度和解释受限；当前没有完整独立成熟度协变量。低响应程序不等于低IFNγ产生。

**计划：** 交统筹审阅后收窄论述；不自动追加评分、匹配、状态回归、CD127/IFNGR1或新队列。

315项身份/数值/哈希核对PASS，165受保护源文件SHA保持，两个图件已目视核查。各队列新DE/GSEA各1次；CD95仅1697精确并集导出1次。首次SSH DNS失败，等待≥60秒后的唯一实际重试成功；无剩余执行阻断。此为同一执行者核验，非独立外部审计。

[完整结果](RESULTS.md) · [方法与修复](METHODS.md) · [全部24项](../tables/ALL24_DEPTH_SIX_SET_RESULTS.csv) · [CD95患者配对](../tables/FAS_PATIENT_PAIRED_DELTAS.csv)
'''
wr('reports/ONE_PAGE.md',one)
result=one.split('[完整结果]')[0]+'''
## 全部六集合

'''+md(d[['cohort','pathway','covered_n','NES','pval','q_BH_sensitivity']])+'''

原200/97/73/127/24/196集合均保留，拆解仅为已冻结敏感性。γ196排除原Cai细胞毒集合重叠B2M/CCL5/GZMA/KLRK1，不按本轮结果重选。覆盖与基线相同，22/24可检验；5–9覆盖只标低覆盖，不另设判定线。

## 设计与输入核验

'''+md(diag[['cohort','pairs','AB','CU','fit_features','test_features','rank','df','condition_number','depth_group_correlation']])+'''

253903从原14库全整数counts和864冻结mask复原，TMM norm.factor最大差4.88498130835069e-15；核对后直接沿用旧记录lib.size/norm.factors。其他三队列复用原保存y、mask和offset。未重新过滤/归一化，也未重拟合基线。每个新模型与基线的offset逐项相同。gene P仅保存作排序和审计，本轮没有单基因BH或单基因推断家族。

AB与D相关性是描述，不用新相关系数/condition-number阈值删患者或作通过判定。四队列正式背景仍各异：253903 C1混合记忆/活化、246315作者IL7R-naive、314596 RNA cluster6 naive/Tcm-like、196943 mixed-memory。D取每患者每组深度摘要，不能代表细胞状态已匹配。该模型条件效应与基线效应不同；NES差和q变化不是正式模型间差异检验，更不是中介比例。

## CD95测量与患者描述

'''+md(fas)+'''

患者是描述单位，各患者先算每组细胞的raw/CLR中位数，再算AB−CU；总表报告患者差值的中位数和四分位数。RNA P16共1302细胞、蛋白TR_Tcm共443细胞；1745成员记录对应1697唯一细胞，48细胞在两背景重合。原279抗体行去9个isotype，CLR分母始终为270蛋白：exp(mean(log1p(raw)))，CD95 CLR=log1p(FAS_raw/分母)。新旧分母最大绝对差3.90798504668055e-14。原RDS前后SHA一致，目标细胞/样本/患者/arm精确接合。

原蛋白门不含RNA cluster6过滤；本轮也未添加。raw_nonzero_fraction仅表示计数非零，不是生物学阳性率。CD95测量只能增加当前状态描述，不能区分全部TSTEM/TPEX或证明功能/因果。蛋白背景保留“相近经典记忆表型”表述，没有声称完整复刻Galletti TCM。

## 证据保全与交付

旧41项、第一方向RNA六项、蛋白12项原P/q均未覆盖。本次对照只把此前RNA六项基线原值与新分支并列，不做跨分支显著性选择。全新基因效应/非定义排序/设计/模型RDS在各GSE目录，24项全表与基线对照在tables。无执行阻断；功能机制与严格同成熟状态比较仍待验证。
'''
wr('reports/RESULTS.md',result)
methods='''# 方法、复用及执行记录

本次执行来自用户批准的v2三项范围；`inputs/REVIEW_USER_TASKBOOK.md`保留批准前审阅稿字节，因此其中“仅准备/未运行”是历史行政状态，现行执行配置见`inputs/RUN_CONFIG.json`及完成回执。科学阈值和标签未修改。行政前快照另存，不声称PROJECT_CURRENT/STATUS字节未变。

## 复用与最小改动

|计算环节|直接来源|本次变化|
|---|---|---|
|paired edgeR|原项目`paired_core.R:fit_base/qlfit`，函数体原样复制|精确y/offset上追加单D列；df变化时按原chooseLowessSpan规则更新top.proportion；新拟合各一次|
|D定义|`protein_background01_analysis.R`既有深度实现|用于四个冻结RNA比较，按患者内中心化log2组内UMI中位数；不是文献规定公式|
|fgsea|Cai2022作者runGSEA及项目现成`run_sets/family_BH`|仅输入新的完整非定义logFC；仍seed25390341，nperm10000，min5/max500/std/gseaParam1/SerialParam；每队列BH n6含NA|
|FAS导出|项目protein_background01_export.R导出/CLR公式|目标换成两个正式成员精确并集，仅FAS.1；保留270蛋白分母，不重新门控|
|汇总|新`state_depth01_finalize.py`|只读已完成模型表及CD95连续值，配对描述/独立BH算术/哈希/图；无模型和新显著性检验|

Cai et al. (2022), https://doi.org/10.1038/s41467-022-35281-7，作者归档https://zenodo.org/records/7309628，CC-BY-4.0，https://creativecommons.org/licenses/by/4.0/。本次复制现有适配函数；原作者代码和许可出处另见reference/ATTRIBUTION.md与CODE_PROVENANCE.json。没有声称复跑作者细胞级MAST或原图。

muscat样本级设计依据、Galletti记忆表型及Traeuble蛋白验证结构来自已核文献，仅作为设计/解释依据；没有复制它们未知的成熟度校正代码。详细原文链接与适用限制保留于inputs/REVIEW_USER_TASKBOOK.md和REVIEW_CHANGES_AND_REUSE.csv。Galletti公开仓库主要ATAC，未声称有可直接复用RNA成熟度校正脚本。

## 环境与参数

本地R4.6.1；edgeR4.8.2、limma3.66.0、statmod1.5.2、fgsea1.36.2、BiocParallel1.44.0。复用项目私有R-library及已有用户库，不安装/升级。具体包路径与session见receipts。QL保持dispersion=NULL、robust=TRUE、legacy=FALSE、abundance.trend=TRUE、winsor.tail.p=(.05,.10)，top.proportion按原chooseLowessSpan(n_features*sqrt(df),small.n=20,min.span=.02)。比较系数candidate_statuscandidate，参考为CU。

本地合成预检先运行paired QL、设计秩/df、offset恒等、六计划BH和完整CLR分母；不读真实研究对象。随后prepare阶段核真实counts/mask/offset，fit阶段四队列串行各一次。1worker、BLAS线程1，沿用冻结SerialParam；任务小、避免并行开销和复现变动，计划CPU2/内存8GB。预算没有操作系统硬限制，本轮未采集可靠全进程峰值，不能声称实测峰值达标。

服务器R4.5.3、Matrix1.7.4、jsonlite2.0.0、digest0.6.39，/home/data/t130627/R_libs；先合成验证CLR接口再读取原ADT对象一次，仅处理目标列。不重新读取大型RNA Seurat对象。统计拟合本地正式UTC15:20:26.559428至15:20:31.146223，exit0；R/服务器回执中的无时区Sys.time文本为环境本地时，排序以包装日志UTC为准。

## 技术故障与恢复

1. 复用私有库、中文路径SHA采用二进制连接readBin，避免R digest直接文件路径适配问题；R启动C.UTF8警告保留，显式设置Windows UTF8。原fgseaSimple/nperm提示保留，没有切换算法。
2. SSH首次2026-10-19 UTC15:20:12 DNS解析失败，未认证也未启动远端导出。原transport将此归为未知阶段，任务适配保存停止证据后按现行规则只允许一次实际重试。一次过早调用被本地60秒守卫拦截，未发连接；日志保留。达到≥60秒后同payload SHA的唯一实际重试成功，启动唯一导出PID640314。之后只读收取exit/结果成功，无重复计算。首次DNS原因未进一步确定，不能未经证据归为风控。
3. 315项数值/ID/完整背景/输入SHA核对PASS，两PNG目视清晰、标签完整。QA由同一执行者完成，不是独立审计。预检、prepare、fit各成功一次；正式DE4/GSEA4/ADT导出1；无重跑、无新门控、无新gene BH。原失败stdout/stderr/时间/退出阶段独立留存。

## 复现入口

`scripts/state_depth01_setup.py`建新任务目录；`scripts/state_depth01_launch.py`运行preflight/prepare/fit；已有开始回执阻止重复拟合。`scripts/state_depth01_remote.py`仅对授权服务器做launch/status/retry_once，须遵守现有连接预算，不能为复现自动重连或重复导出。已完成数据的本地汇总可用`python scripts/state_depth01_finalize.py`，仅重建派生表图；`python scripts/state_depth01_document.py`重建报告。执行前以现行用户授权为准。本次完成后不自动启动任何下一步。
'''
wr('reports/METHODS.md',methods)
# Actual copied sources and attribution remain traceable without editing reused code.
sources=[('results/HUMAN_CD8_FULLBACKGROUND_VALIDATION_01_v1/code/paired_core.R','code/paired_core.R','Unmodified project functions'),('results/HUMAN_CD8_IFN_FOLLOWUP_01_v1/code/scripts/ifn_sensitivity.R','code/ifn_sensitivity.R','Unmodified; extracted run_sets/family_BH only'),('results/HUMAN_CD8_IFN_FOLLOWUP_01_v1/code/scripts/cai_runGSEA_adapted.R','code/cai_runGSEA_adapted.R','Unmodified existing adaptation; CC-BY-4.0 Cai2022'),('results/HUMAN_CD8_PROTEIN_BACKGROUND_01_v1/code/protein_background01_analysis.R','code/protein_background01_analysis.R','Read-only source of D formula; not executed as full script')]
prov=[]
for src,dest,note in sources:
 assert sha(R/src)==sha(W/dest)
 prov.append(dict(source=src,copy=dest,source_sha256=sha(R/src),copy_sha256=sha(W/dest),change=note))
(W/'reference').mkdir(exist_ok=True)
src=R/'results/HUMAN_CAI2022_S7A_METHOD_REVIEW_01_v1/sources/gsea_funcs.R';shutil.copyfile(src,W/'reference/gsea_funcs.R')
assert sha(src)=='3d83093e23ad902c83528863b3977f53581eec6b149f7523143ba3fae935836a'
prov.append(dict(source=str(src.relative_to(R)),copy='reference/gsea_funcs.R',source_sha256=sha(src),copy_sha256=sha(W/'reference/gsea_funcs.R'),change='Unmodified original Cai2022, CC-BY-4.0'))
wr('reference/ATTRIBUTION.md','# Cai2022作者代码及改动\n\nCai et al., Nature Communications (2022), https://doi.org/10.1038/s41467-022-35281-7 。作者归档 https://zenodo.org/records/7309628 ，SUPPLEMENTARY_CODE_AND_DATA.zip / Referenced_code/gsea_funcs.R。CC-BY-4.0许可 https://creativecommons.org/licenses/by/4.0/ ，沿用父任务已核归档记录。\n\ngsea_funcs.R为原样复制；code/cai_runGSEA_adapted.R沿用项目既有适配：fgsea显式namespace及项目固定参数，caller固定seed和唯一symbol，convert_to_entrez=FALSE。新模型是项目患者伪bulk，非作者原细胞级分析复跑。见../CODE_PROVENANCE.json。本次未下载原压缩包。\n')
put('CODE_PROVENANCE.json',prov)
wr('code/README.md','# 代码入口\n\npaired_core.R、ifn_sensitivity.R、cai_runGSEA_adapted.R、protein_background01_analysis.R为原样源副本；后两整体分析脚本不要直接source执行，入口只抽取指定函数。原有注释相对链接可能来自旧目录，当前有效出处为../reference/ATTRIBUTION.md与../CODE_PROVENANCE.json。\n\nstate_depth01_model.R三模式preflight/prepare/fit；state_depth01_fas_export.R仅精确并集导出。state_depth01_finalize.py只读现成输出做描述及核对。实际执行脚本位于项目scripts/，此目录为归档副本；不要从归档副本推断项目根路径并直接启动。完整入口与重跑防护见../reports/METHODS.md。\n')
wr('README.md','# HUMAN-CD8-STATE-DEPTH-01 v1\n\n用户批准v2后的实际执行交付；不是尚待执行的审阅稿。\n\n- INDEX.html：离线结果入口。\n- reports/ONE_PAGE.md、RESULTS.md、METHODS.md：结论、完整结果、复用与修复。\n- tables：全部24集合/基线对照、设计诊断、CD95患者描述与315项QA。\n- GSE*：全拟合效应、完整非定义排序、设计、深度、原offset对照、模型RDS。\n- inputs：冻结输入/SHA/批准配置与历史行政快照。\n- receipts、logs、adt、ssh*：环境/运行/导出/传输原始回执。\n- CODE_PROVENANCE.json、code、reference：代码、来源及许可。\n\nEXECUTION COMPLETE / QC PASS / AWAITING CONTROLLER REVIEW。无执行阻断，不自动后续分析。\n')
wr('INDEX.html','<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width"><title>单D与CD95结果</title><style>body{max-width:1150px;margin:36px auto;padding:0 22px;font:17px/1.7 system-ui;color:#172c36}a{color:#126481}img{width:100%;border:1px solid #ddd;margin:12px 0}table{border-collapse:collapse;font-size:14px}td,th{padding:7px;border:1px solid #ccd}h1{font-size:29px}.tag{color:#236b52}</style><body><h1>低IFN响应：单D深度敏感性与CD95</h1><p class="tag">2026-10-19 · 执行完成 / QC PASS / 待统筹审阅</p><p><b>四队列γ200仍为负向，调整后仅253903保留队列内六项BH支持。</b>显著性变化不能证明深度消除了差异。CD95患者配对描述显示RNA背景14/16负向，蛋白背景4/8负向；没有新门控或成熟度匹配结论。</p><p><a href="reports/ONE_PAGE.md">一页结果</a> · <a href="reports/RESULTS.md">完整报告</a> · <a href="reports/METHODS.md">方法与修复</a> · <a href="tables/ALL24_DEPTH_SIX_SET_RESULTS.csv">全部24项</a> · <a href="tables/FAS_PATIENT_PAIRED_DELTAS.csv">CD95配对表</a></p>'+gamma.to_html(index=False,float_format=lambda v:f'{v:.6g}')+'<img src="figures/DEPTH_SIX_SETS.png" alt="四队列六集合单D结果"><img src="figures/FAS_PATIENT_PAIRS.png" alt="两个冻结背景CD95患者配对描述"><p>同一执行者315项数值与身份核查、165受保护文件SHA保持、图件目视通过。无执行阻断。低Hallmark响应不等于低IFNγ产生，也不证明受体缺陷或因果抑制。</p></body></html>')
put('receipts/VISUAL_QA.json',dict(status='PASS',review='Viewed both PNGs via view_image; labels, legends, source/unit/method/version footers readable; no clipping',files=['figures/DEPTH_SIX_SETS.png','figures/FAS_PATIENT_PAIRS.png']))
shutil.copyfile(Path(__file__),W/'code'/Path(__file__).name)
print('REPORTS_WRITTEN')
