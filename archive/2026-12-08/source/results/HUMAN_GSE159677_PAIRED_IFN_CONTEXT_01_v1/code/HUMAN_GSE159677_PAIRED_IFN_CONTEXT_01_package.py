"""Package already calculated descriptive results; never reads the full object."""
import sys,json,hashlib,html,shutil,re
from pathlib import Path
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'results/HUMAN_GSE247238_GSE294291_PAIRED_CD8_FEASIBILITY_01_v1/private_packages'))
import pandas as pd
OUT=ROOT/'results/HUMAN_GSE159677_PAIRED_IFN_CONTEXT_01_v1'
def md(d):
 def val(x):
  if pd.isna(x):return 'NA'
  if isinstance(x,float):return f'{x:.6g}'
  return str(x).replace('|','/')
 return '| '+' | '.join(d.columns)+' |\n| '+' | '.join(['---']*len(d.columns))+' |\n'+'\n'.join('| '+' | '.join(map(val,r))+' |' for r in d.itertuples(index=False,name=None))
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
 return h.hexdigest()
def write(name,text):
 p=OUT/name
 if p.exists():raise FileExistsError(p)
 p.write_text(text,encoding='utf-8')
qa=json.loads((OUT/'receipts/VERIFICATION.json').read_text(encoding='utf-8'))
assert qa['status']=='PASS'
sets=json.loads((OUT/'inputs/FROZEN_SIX_SETS.json').read_text(encoding='utf-8'))
coverage=pd.read_csv(OUT/'tables/set_coverage_overall.csv')
access=pd.read_csv(OUT/'tables/data_access_and_composition.csv')
tall=pd.read_csv(OUT/'tables/set_member_direction_tallies.csv')
cons=pd.read_csv(OUT/'tables/member_direction_consistency.csv')
pairs=pd.read_csv(OUT/'tables/paired_patient_members.csv')
read=json.loads((OUT/'logs/R_extract.receipt.json').read_text(encoding='utf-8'))
rcfg=json.loads((OUT/'inputs/RUN_CONFIG.json').read_text(encoding='utf-8'))
gamma=tall[tall.set_name=='gamma_full'][['state','patient','metric','positive','negative','exact_zero','unavailable']]
gcons=[]
for state in ['all_CD8','CD8_TEM','CD8_TEFF']:
 for metric in ['median','mean']:
  a=cons[(cons.state==state)&(cons.metric==metric)&cons.gene.isin(sets['gamma_full'])]
  gcons.append(dict(state=state,metric=metric,three_positive=int((a.up==3).sum()),three_negative=int((a.down==3).sum()),three_exact_zero=int((a.zero==3).sum()),other_direction_pattern=int(((a.up<3)&(a.down<3)&(a.zero<3)&(a.n_eligible_patients==3)).sum()),unavailable=int((a.n_eligible_patients<3).sum())))
gcons=pd.DataFrame(gcons)
gcons.to_csv(OUT/'tables/gamma200_three_patient_direction_summary.csv',index=False,encoding='utf-8-sig')
counts=access.pivot(index=['patient','state'],columns='tissue',values='n_cells').reset_index()[['patient','state','PA','AC']]
examples=pairs[pairs.gene.isin(['GZMA','HLA-DRB1'])][['gene','state','patient','PA_median','AC_median','D_median','D_mean']]
result=f'''# GSE159677配对组织IFN情境：探索性结果 v1

2026-10-20；HUMAN-GSE159677-PAIRED-IFN-CONTEXT-01。执行完成，等待统筹审阅；不自动启动后续。

**已验证结论：AC−PA的IFN成员读数具有患者、细胞状态和汇总方式差异，不能概括为病灶核心统一“低IFN”。整体CD8及TEM中多数可评价gamma200成员的组织均值差值为正；TEFF因患者而异。主要中位数读数高度稀疏，不能用均值方向计数替代程序评分或富集检验。**

这是3名患者病灶核心AC与同患者近端邻近动脉PA的组织比较，不是A+B−C+U，不是健康对照、纵向轨迹或空间定位，也不重新验证stem-like身份。既有第三步与EF封存结论不变。

## 输入与配对资格（已验证）

完整RDS实际读取1次，33,538基因×40,272细胞；保留全部6,450既有作者CD8（TEM 5,505，TEFF 945）。条码唯一，标签、患者/组织/GSM、全基因UMI、nFeature和既有8基因计数与旧底表完全闭合。标签为Pauli对GSE159677的重注释，不是重新聚类。

{md(counts)}

整体CD8/TEM/TEFF每位患者每组织均≥20细胞，沿用旧配对覆盖标准；没有凑配对或降低AB流程的六患者门槛。9组“患者×状态”并不是9名独立患者。

TEM比例PA→AC分别为28.69%→87.58%、87.76%→93.77%、22.87%→74.95%。组织组成明显不同；分层展示减少混合解释，但不证明已排除全部成熟度、活化、深度及其他状态差异。

## 冻结集合覆盖（已验证）

{md(coverage)}

224个联合成员中221个精确唯一映射。MARCHF1、WARS1无同名行；SOD2同名多行，均保留NA，无新增别名或合并。BATF2有唯一行但6,450 CD8均未检出，保留真实零，不能改作缺失或生物学不存在。gamma200与alpha97均具备大部分成员的描述性覆盖；其他分区只是既有集合成员注释，不代表配体特异性。gamma196仅沿用冻结成员清单，不增加新的敏感性检验。

## 完整gamma200成员方向：每个患者单独展示（已验证）

方向均为AC−PA；median为组织内每基因细胞log1p(CP10K)的中位数，mean为旧代码已有的均值伴随读数。正/负/零是成员计数，不是独立生物重复、显著基因数或程序分数。每行固定200名成员，3项不可评价。

{md(gamma)}

整体CD8主中位数中，三名患者分别有180、179、176个成员差值恰为0；不能据此声称生物学等效。整体CD8均值正/负方向为112/73、132/60、118/72；TEM为118/65、132/58、119/70；TEFF为72/96、95/84、119/65。均值与中位数回答不同汇总问题，未根据结果切换主终点。

## 三患者方向一致性（已验证）

{md(gcons)}

一致方向是描述，不含置信区间或显著性。集合内成员相互相关，不将197个可评价成员当197个独立样本。完整224成员、所有患者和零值/NA均保留于表和按字母顺序的热图。

以下两项沿用旧IFN问题中已关注的成员，仅解释分层读数，不构成新集合或筛选规则：GZMA在整体CD8的中位数差值3/3为正，在TEFF的中位数与均值差值均3/3为负；HLA-DRB1在整体CD8及TEM中均值/中位数均3/3为正，TEFF不一致。这说明组织比较不能直接套用先前AB−参照的方向；也不能仅凭分层方向把差异因果归于组成变化。

{md(examples)}

## 方法、来源与限制

复用旧R读取适配与Python患者组织汇总代码：全基因原计数总UMI作每细胞分母，取自然对数log1p(count/total×10,000)，逐基因输出组织中位数、均值、四分位数、检出比例和患者内差值。逐成员三患者汇总等权；只在3人均可评价时给出均值，不按细胞数加权。没有新增IFN评分、DE/GSEA、P/q、深度模型/限制或细胞门控。

原raw_counts来自GEO AGGREGATEMAPPED，记录为Cell Ranger aggr 3.0.2 --normalize mapped；不是六文库未下采样的原始计数。RDS为Pauli公开Zenodo 17521879参考对象，SHA256 {rcfg['source']['sha256']}。原来源及QC版本差异沿用本地可测性回执，本轮没有重新在线核实或重跑作者模型。

仅3名无症状患者，TEM/TEFF是已有粗粒度状态，未证明刺激响应、IFNγ分泌、因果抑制、杀伤/呈递功能或stem-like细胞疾病作用。共享/特异标签只是集合交并关系，不证明IFNα/γ刺激特异。

## 核验、资源与具体缺口

{qa['check_records']:,}条身份/算术/缺失/文件核验记录PASS（{qa['checked_scalar_units']:,}个记录字段或标量核对，非生物学检验），最大均值差{qa['max_absolute_mean_difference']:.3g}、最大中位数差{qa['max_absolute_median_difference']:.3g}。另与旧252基因缓存中16个可唯一映射的共同基因逐细胞计数闭合。{qa['protected_files_unchanged']}个保护文件SHA不变，包括源RDS、冻结集合、旧组织结果、第三步和EF文件。

本地R单进程、内部1线程，实际读取{read['start']}至{read['end']}，退出码0；峰值工作集{read['peak_rss_bytes']/1024**3:.2f} GiB（预算28 GiB）。仅1次完整读取；后续汇总/QA/制图使用小表。无服务器连接、下载或安装。合成预检通过后才读取真实对象。

首次R预检未发现已安装jsonlite，补充子进程R 4.6库路径后通过；Windows性能计数器不可用，资源检查改用只读GlobalMemoryStatusEx。两项均在读取真实对象前修复，失败日志保留。首次检查组成图图例遮挡，已只修布局与缺失说明，原图存logs/figures_layout_before；数值未重算。QA pandas碎片化提示只涉及内存布局，全部算术检查通过。

**待验证/缺口：** 三项成员未获唯一精确映射；程序整体效应大小、NES、置信区间和统计检验未设计/未运行，而不是零。没有整体IFN评分，不能用成员方向多数代替程序活性升降。无未完成进程或不确定执行。

**计划：** 本次交付后停止，由统筹审阅；任何评分、推断模型、映射规则扩展或新实验均不自动启动。

## 交付索引

- [数据接入与组成](../tables/data_access_and_composition.csv)
- [逐组织覆盖](../tables/set_coverage_by_tissue.csv)；[全体覆盖](../tables/set_coverage_overall.csv)；[精确映射](../tables/gene_mapping.csv)
- [4,032行组织成员表达](../tables/tissue_member_expression.csv)；[2,016行完整患者配对](../tables/paired_patient_members.csv)
- [逐成员三患者方向](../tables/member_direction_consistency.csv)；[六冻结集合成员方向计数](../tables/set_member_direction_tallies.csv)
- [可复用小计数表](../tables/cell_IFN_raw_counts.csv.gz)；[冻结成员](../tables/frozen_set_members.csv)
- [代码复用与修改](../tables/code_reuse_and_changes.csv)；[运行配置](../inputs/RUN_CONFIG.json)；[核验回执](../receipts/VERIFICATION.json)
- [中位数配对图](../figures/gamma200_paired_median.pdf)；[均值配对图](../figures/gamma200_paired_mean.pdf)；[全部成员中位数差值](../figures/all224_member_deltas_median.pdf)；[全部成员均值差值](../figures/all224_member_deltas_mean.pdf)；[组织组成](../figures/tissue_composition.pdf)
'''
write('reports/RESULTS.md',result)
methods='''# 方法与最小适配 v1

问题：同患者AC−PA组织情境的固定IFN成员描述；主关注gamma200，其他冻结清单只解释成员归属。

1. 输入接入保留完整RDS原层raw_counts、既有CD8_TEM/CD8_TEFF、barcode后缀1/2=P1 PA/AC、3/4=P2 PA/AC、5/6=P3 PA/AC。与旧40,272标签账本及6,450细胞计数账本闭合。没有重新QC、聚类或选AB。
2. 映射严格使用gene_name精确唯一匹配。缺失/多行=NA；唯一行零计数=0。冻结六清单200/97/73/127/24/196，联合224，原文件字节不变。未添加别名，未使用旧252缓存推断完整覆盖。
3. 每细胞表达自然对数log1p(raw_count / all-gene total UMI * 10,000)，全部零细胞计入。沿用旧尺度，不对224基因重算分母；输出每基因组织median、mean、q25/q75、原计数和与检出比例。
4. 每患者×每状态组织数均保留。两组织均>=20细胞才给配对差值；单组织读数不因不合格而丢弃。沿用旧阈值，不降低六患者AB差异流程门槛。主median与旧mean伴随读数均在真实表达汇总前写入RUN_CONFIG。
5. AC减PA，精确正/负/零，无近零阈值。逐成员三患者汇总等权；不按细胞数加权。集合方向计数是成员读数整理，不是新评分、P值或富集统计。
6. 无IFN程序评分、无新模型/DE/GSEA/检验/P/q、无深度过滤/模型、无同义名修复、无新标签或生物学阈值。程序整体推断需另行设计。
7. 图件保留全224成员按字母顺序分页、固定连续色轴，NA灰色；配对散点每点为同患者一个gamma200成员，三缺失不作零，重合零点说明明确。没有按结果筛图。

代码来源：scripts/governance/HUMAN_GSE159677_PAIRED_CD8_MEASURABILITY_01.R 和 HUMAN_GSE159677_PAIRED_UP32_CONTEXT_01.py。前者仅替换提取成员和输出路径并加强旧账本闭合；后者保留表达尺度/组织汇总/配对资格，删除UP32评分及额外depth/LOO分支，新增完整成员输出与图件。原代码只读，适配脚本位于scripts/governance，执行副本在本目录code。

作者数据来源沿用本地已核记录：Pauli Zenodo 17521879；Pauli创建与注释代码在MendenLab/Carotid_artery_plaque；原数据预处理TorkamaniLab/Carotid.Art.Dis.scRNA_Seq。此次没有下载、执行、修改或重新分发作者算法仓库，不声称复现作者IFN算法。项目来源与最小改动逐项见tables/code_reuse_and_changes.csv。原raw_counts已有Cell Ranger aggr mapped-depth归一化；作者QC文字与代码版本差异见原可测性报告。

环境以receipts/PYTHON_PREFLIGHT.json、R_PREFLIGHT.json和R_SESSION.txt为准：实际R4.6.1/Matrix1.7.5/jsonlite2.0.0；Python/numpy/pandas/matplotlib实际版本与加载位置均记录。复用原Python私有包目录、已安装R4.6库，未安装/升级。一次R读取，1worker×1thread，28GiB预算，监测日志逐秒保存；小表阶段每程序1线程。制图与算术核验可并行，输出隔离且不读取大型对象。

证据级别：CSV、R导出回执、日志和图件为本次已验证；生物机制、刺激响应、程序整体推断为待验证；后续无自动计划。
'''
write('reports/METHODS.md',methods)
write('README.md','''# GSE159677配对组织IFN情境 v1

[可读总览](INDEX.html) · [完整结果](reports/RESULTS.md) · [方法](reports/METHODS.md)

EXECUTION COMPLETE / DESCRIPTIVE QC PASS / AWAITING CONTROLLER REVIEW / STOPPED。

执行入口：scripts/governance/HUMAN_GSE159677_PAIRED_IFN_CONTEXT_01.py 的prepare、extract、describe、figures；对应R脚本提供preflight和extract；verify.py核验小表，package.py生成报告。现有目录已完成，禁止重复extract；复用tables/cell_IFN_raw_counts.csv.gz即可核查。本目录并非可随意重跑的空目录，进一步工作须在授权范围内独立保存。

无新IFN评分、DE/GSEA、显著性检验或AB分析；组织比较AC−PA，患者N=3。缺失成员MARCHF1/WARS1/SOD2保留NA。旧结果与冻结集合不修改，行政状态版本单独保全。
''')
# Simple semantic HTML; local links only, no external network resources.
def html_table(d):return d.to_html(index=False,border=0,na_rep='NA',float_format=lambda v:f'{v:.5g}',classes='data')
body=f'''<header><p class="eyebrow">探索性配对组织描述 · GSE159677 · v1 / 2026-10-20</p><h1>AC−PA的IFN成员变化并不统一</h1><p>3名患者 · 6份组织 · 6,450 CD8 · 完整计数读取一次</p></header>
<section class="callout"><strong>结果边界</strong><p>整体CD8与TEM的成员均值方向多数为正，TEFF因患者而异；主要中位数读数大多为零。组织组成不同，不能概括为统一“低IFN”，也不能以方向计数声称程序活性升高。此次没有程序评分、GSEA或显著性检验。</p></section>
<nav><a href="reports/RESULTS.md">完整中文结果</a><a href="reports/METHODS.md">方法与适配</a><a href="tables/paired_patient_members.csv">完整患者配对CSV</a><a href="tables/code_reuse_and_changes.csv">代码复用清单</a><a href="receipts/VERIFICATION.json">核验回执</a></nav>
<h2>覆盖与缺失</h2>{html_table(coverage)}<p>MARCHF1、WARS1无同名行；SOD2同名多行，均NA。BATF2唯一映射但全CD8未检出，保留0。其他分区只作冻结成员解释。</p>
<h2>患者与状态配对</h2>{html_table(counts)}<img src="figures/tissue_composition.png" alt="三患者PA/AC已有TEM与TEFF组成"><p>PA为邻近动脉，不是健康人对照；标签是Pauli对GSE159677的既有重注释。TEM比例在AC均较高，但组成变化不等于已证明全部表达差异的原因。</p>
<h2>gamma200：每位患者的成员方向</h2>{html_table(gamma)}<p>positive/negative/exact_zero是成员数；每行固定200成员，3项NA。median主读数与mean伴随读数共同保留；不把成员数当样本量或显著项。</p>
<h2>完整配对读数</h2><a href="figures/gamma200_paired_median.pdf">中位数PDF</a><img src="figures/gamma200_paired_median.png" alt="gamma200成员组织中位数配对散点"><a href="figures/gamma200_paired_mean.pdf">均值PDF</a><img src="figures/gamma200_paired_mean.png" alt="gamma200成员组织均值配对散点">
<h2>三患者方向一致性</h2>{html_table(gcons)}<p>这只是描述性方向整理；没有程序效应量、NES、P/q或因果结论。完整成员见下列热图和CSV。</p>
<h2>全部224成员差值图</h2><p><a href="figures/all224_member_deltas_median.pdf">全部中位数差值PDF（4页）</a> · <a href="figures/all224_member_deltas_mean.pdf">全部均值差值PDF（4页）</a> · <a href="tables/member_direction_consistency.csv">逐成员方向CSV</a> · <a href="tables/tissue_member_expression.csv">全部组织表达CSV</a></p>'''
for metric in ['median','mean']:
 for page in range(1,5):body+=f'<details><summary>{metric} 全成员差值，第{page}/4页</summary><img loading="lazy" src="figures/all224_member_deltas_{metric}_page{page}.png" alt="{metric}全成员差值第{page}页"></details>'
body+=f'''<h2>完成范围与可追溯证据</h2><p>{qa['check_records']:,}条核验记录通过；{qa['protected_files_unchanged']}个保护文件SHA不变。模型、思考深度和快速模式未修改；无网络、安装或上传。原第三步和EF继续封存。</p><p><a href="inputs/RUN_CONFIG.json">冻结运行配置</a> · <a href="tables/data_access_and_composition.csv">数据接入表</a> · <a href="tables/set_coverage_by_tissue.csv">逐组织覆盖</a> · <a href="tables/frozen_set_members.csv">冻结成员</a> · <a href="tables/gene_mapping.csv">映射表</a> · <a href="tables/cell_IFN_raw_counts.csv.gz">小型原计数导出</a></p><p>待验证：缺失三成员、程序整体推断、刺激/分泌/功能与因果。计划：交付后停止，等待统筹审阅，不自动追加分析。</p>'''
style='body{font:16px/1.65 system-ui,"Microsoft YaHei",sans-serif;color:#183044;max-width:1120px;margin:40px auto;padding:0 24px;background:#fbfcfd}h1{font-size:34px;line-height:1.3}h2{margin-top:36px;border-bottom:1px solid #cfdae2;padding-bottom:8px}.eyebrow{color:#55768a}nav{display:flex;flex-wrap:wrap;gap:18px;padding:18px 0}a{color:#086c93}img{max-width:100%;height:auto;margin:18px 0}table{border-collapse:collapse;font-size:13px;width:100%;display:block;overflow:auto}th,td{padding:8px 10px;border-bottom:1px solid #d8e1e8;text-align:left;white-space:nowrap}th{background:#eaf1f6}.callout{background:#eaf3f5;border-left:5px solid #2a788b;padding:15px 20px}details{margin:14px 0}summary{cursor:pointer;font-weight:600}'
write('INDEX.html','<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>GSE159677 配对组织IFN情境</title><style>'+style+'</style><body>'+body+'</body></html>')
write('reports/TECHNICAL_LOG.md','''# 技术处理记录

- 研究对象读取前：首次R预检失败（jsonlite不在默认库）；已有C:/Users/CYZ20/AppData/Local/R/win-library/4.6含jsonlite2.0.0。仅对子进程指定R_LIBS_USER；第二次合成预检PASS，stderr空，无安装。原失败stdout/stderr/退出回执保留。
- 读取前：psutil.swap_memory触发Windows Pdh性能计数器不可用；替换为只读GlobalMemoryStatusEx，并检查可用commit>=24GiB。没有修改系统性能计数器、网络或安全设置。
- 正式R读取一次，exit0；读取后旧身份/计数闭合。缺失及多行symbol按冻结精确规则NA，未修复科学映射。
- 汇总、制图、核验实际完成。QA出现pandas DataFrame fragmented性能提示，数值核验PASS，不为无害内存布局提示重跑科学链。
- 第一次图检查：组成图图例覆盖柱形、散点图缺失/重合零说明可改善。仅调整布局/图注并保存第一次图和FIGURES回执至logs/figures_layout_before；数值表未重算。
- 核查时一次PowerShell小文本查看采用默认GBK导致UTF-8配置读失败；之后明确UTF-8读取。配置文件无变化。
- 没有连接服务器、下载、安装、发送邮件或上传。未改变模型、思考深度、快速模式。
''')
# Preserve initial numerical-run snapshot before updating the delivery code copy for layout changes.
code=OUT/'code/HUMAN_GSE159677_PAIRED_IFN_CONTEXT_01.py'
if code.exists():shutil.copy2(code,OUT/'code/HUMAN_GSE159677_PAIRED_IFN_CONTEXT_01_numeric_run_snapshot.py')
for p in Path(__file__).parent.glob('HUMAN_GSE159677_PAIRED_IFN_CONTEXT_01*'):
 if p.is_file() and p.suffix in ['.R','.py']:shutil.copy2(p,OUT/'code'/p.name)
print('REPORTS WRITTEN',OUT)
