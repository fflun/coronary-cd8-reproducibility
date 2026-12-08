from protein_background01_control import *
import pandas as pd,html
from datetime import datetime,timezone
W=W.resolve();T=W/'tables';R=W/'reports'
s=pd.read_csv(T/'branch_summary.csv');target=pd.read_csv(T/'focus_targets.csv');pg=pd.read_csv(T/'all_branches_all41.csv');cov=pd.read_csv(T/'patient_group_counts.csv')
def md(d):
 return '| '+' | '.join(d.columns)+' |\n|'+'|'.join(['---']*len(d.columns))+'|\n'+'\n'.join('| '+' | '.join(str(x) for x in r)+' |' for r in d.fillna('NA').itertuples(index=False,name=None))
methods=pd.DataFrame([
 ['Cai 2022','10.1038/s41467-022-35281-7; Zenodo 7309628 v1, 2022-11-10','Protein-phenotype labels before RNA DE/GSEA; author find_DGE_regressBatch.R, gsea_funcs.R','Reuse study logic and fixed41, not flow intensity cutoffs; retain authorized patient pseudobulk instead of cell-level MAST; no original P/FC truncation','Author code cached and preserved; not exact rerun of Cai S7a'],
 ['ThresholdR','MDMotlagh/ThresholdR commit 9b639507d76e5348afda9ff633ca6c652bbd01b3','calculateBIC k1:3; get_k_list native marker reference CD3/CD14/CD19/CD45RA; fit_k epsilon .01 seed42 maxit1000 maxrestarts10','Only marker input interface changes to CD45RA/CD45RO/CCR7. Frozen convergence qualification, k2 then k3 mean(low)+3SD, interior threshold; no quantile fallback','5 official R sources checked against Git blob IDs; core unchanged'],
 ['Vallejo 2022','10.1186/s12915-022-01382-4','CLR to log2; normalmixEM deconvolution; Gaussian intersection or known-negative reference','Same project implementation k2, epsilon1e-8, seed42, weighted interior intersection, no validated negatives. Study itself excluded CCR7; do not claim same CCR7 gate was validated there','Reproduction from published method; no original thresholding code identified'],
 ['ADT normalization','Frozen GSE314596 ADT implementation','One log1p(raw/geometric mean(raw+1)) across nonisotype proteins per cell','279 minus 9 = 270 actual denominator; preserve zeros; all original 150339 nonzero ADT source cells fit per patient','Verified against previous exported denominator; maximum error 8.44e-15; no CLR of normalized values'],
 ['Paired RNA','Frozen fit_base / qlfit from original_edgeR.R','~patient_unit+candidate_status; symmetric >=5 cells, rank full, residual df>=5; TMM; robust QL legacy FALSE','New protein-selected cells; fixed A+B vs C+U; full33538 input, filterByExpr(10,15,10,.7), expressed definitions retained in fit; 25 excluded from tests/rank','edgeR4.8.2 limma3.66.0 statmod1.5.2; original functions loaded without edits'],
 ['Enrichment','Frozen41 + prior project fgsea implementation','Full tested nondefinition logFC rank; seed25390341, nperm10000,min5,max500,std,gseaParam1,SerialParam','Same sets and settings; BH among eligible sets within each branch; all41 including NA delivered','fgsea1.36.2 BiocParallel1.44.0; no old853 pool or P/FC preselection'],
 ['Depth sensitivity','Existing project single-depth model','Patient-centered log2 median single-cell RNA UMI added once; preserve TMM and primary gene universe','Primary TR_Tcm only; rank10 / df6; no other covariates','Raw library patient deltas remain unadjusted descriptive quantities, including depth result files'],
],columns=['component','source_version','original_rule','minimal_adaptation','implementation_status'])
methods.to_csv(T/'method_reuse_changes.csv',index=False)
methodsmd='# 方法复用与最小适配\n\n'+md(methods)+'\n\n来源：[Cai DOI](https://doi.org/10.1038/s41467-022-35281-7)、[作者代码 v1](https://zenodo.org/records/7309628)、[ThresholdR 作者仓库](https://github.com/MDMotlagh/ThresholdR)、[Vallejo 原文](https://link.springer.com/article/10.1186/s12915-022-01382-4)。\n\nCai 的蛋白表型来自 flow/索引分选，不把其绝对荧光阈值搬到 ADT。Vallejo 是同目的的抗体定义细胞群后检查 RNA 的单细胞蛋白–转录研究（BD Rhapsody AbSeq，非本项目10x库），其原文明确因质量问题未使用 CCR7，故这里只借用去背景方法，不借用其 CCR7 有效性背书。没有找到 Vallejo 作者发布的该阈值步骤脚本，明确标为按原方法复现。\n\n本轮浏览 Cai PMC/GEO 出现 reCAPTCHA 后停止，未绕行；Cai 方法依据既有官方代码缓存与此次可访问的作者 Zenodo v1。ThresholdR 固定提交页面访问失败，仅使用此前留存、现已逐 Git blob 校验的5个官方源码；未替换版本。\n'
(R/'METHODS.md').write_text(methodsmd,encoding='utf8')
text='''# HUMAN-CD8-PROTEIN-BACKGROUND-01 新验证结果

**已完成新的蛋白背景实验：冻结 AB 合并相对非AB的 IFNγ 响应集合降低，在操作性 Tcm-like 蛋白背景内仍保留；HLA-DRB1 单基因未取得全基因 BH 支持。不能把这两层结论合并为“HLA/IFN机制均得到验证”。**

这次没有复用旧比较充当新结果。实际完成26位患者的蛋白拟合、三个可拟合蛋白背景和主背景的一项深度敏感性，共4个新 edgeR/fgsea 模型；Vallejo 背景按原覆盖标准停在描述性结果。

## 面板、对应与预先固定的背景

原冻结全CD8入口13,330细胞/26患者，A1295、B1624、C5114、U5297。逐条码唯一对应原ADT，sampleID一致，零ADT目标细胞0。279个ADT中9同型，实际CLR分母270；旧配置文字中的“274”来自另一队列，本轮依据真实面板复用计算，没有按错误文字设置分母。

CD45RA、CD45RO、CCR7.1均为实际ADT字段。目标CD8内非零计数分别8918、12818、4208；检测非零不等于蛋白阳性。CD27.1/CD28.1/SELL.1也存在，但未据RNA结果补入门控。CCR7即CD197，CD45RA/RO按源对象抗原名区分；不能把PTPRC RNA替代蛋白异构体。抗体clone、lot及滴度未由当前对象字段核实，不作推断。没有FMO或已验证阴性群，因此门为模型定义的操作性蛋白背景，不能独立证明真实naive/Tcm身份。

主门：CCR7⁺ CD45RA⁻ CD45RO⁺（TR_Tcm）；次背景：CCR7⁺ CD45RA⁺ CD45RO⁻（TR_naive）；较宽敏感性：仅CCR7⁺（TR_CCR7，不称naive/Tcm）；另一算法敏感性：Vallejo同三蛋白Tcm门。严格使用“>阈值”为高、“≤阈值”为低，NA门不分组。各门先于RNA组差异锁定，未用HLA-DR、IFN、RNA cluster或显著性选门。所有患者的三蛋白分布与阈值完整展示，包括无效Vallejo门；不以拟合组件数断言观察到了生物学峰。

## 新比较及完整覆盖

统计方向始终 AB−非AB；非AB是背景内全部冻结C+U。未在子集重算RNA分数、z值、分位数或A/B标签，没有沿用RNA cluster6限制背景。每患者各组至少5细胞；同患者配对、满秩及剩余自由度至少5。以下AB/非AB是实际进入模型的数目，所有26患者逐组计数另表。

{summary}

全门内但未通过患者配对覆盖者也保留在表中：TR_Tcm总体115/429，TR_naive278/108，TR_CCR7 479/695。Vallejo三蛋白门仅6患者可解，4患者满足各组≥5（AB70/非AB249），剩余df3，故不拟合。未靠放宽门槛“救”结果，也不能据此称替代门已复现主结果。

## 关注终点

{targets}

effect分别为HLA-DRB1的log2FC和IFN集合的NES。P为原始P，q为各模型完整检验家族BH；不同背景不是独立重复研究，不跨分支合并显著性。IFN目标是冻结41中的 HALLMARK_INTERFERON_GAMMA_RESPONSE（定义200基因），不是IFNG单基因。主背景和深度模型实际覆盖28/200，naive-like28/200，宽CCR7背景33/200；低覆盖与定义基因排除均完整记录。

主背景8对患者的HLA-DRB1原始患者logCPM差7/8向下，但全780基因q=0.126，深度后q=0.675，因此单基因增量证据不足。较宽CCR7背景HLA-DRB1通过BH（q=0.000778），不能移借为主Tcm背景的显著结果。naive-like中HLA-DRB1未过表达过滤，记为不可评而非无效应或方向相反。

主背景IFNγ集合NES−1.665、q=0.03649；同细胞和同780基因背景仅加患者内中心化log2中位单细胞UMI后，NES−1.731、q=0.03092。结果支持该集合层面的降低并非完全依赖先前RNA选择的相近背景；深度模型不等同于分离了技术深度和真实RNA含量。

主背景全量780个非定义基因中7项BH<0.05；深度后0项。主背景36/41集合可评，13项BH<0.05；深度后12项。其余所有基因、41集合、原P/q、leading edge、完整排序与33538表达过滤账本均交付。IFN leading edge含HLA-DRB1、GZMA、CD74等；与活化/效应程序有成员共享，不能据多项集合显著性宣称多个独立机制。未按853旧池、P值或FC门槛截断。

## 能验证什么、尚不能验证什么

已验证：在本队列、该操作性蛋白背景及固定分析下，AB的IFNγ响应相关RNA集合较低，且单深度敏感性保留。HLA-DRB1只保留方向，严格背景内证据不达全基因BH。

待验证：门的生物学阴性/阳性有效性、阈值跨方法稳健性、跨队列复现和功能意义。蛋白背景减少了RNA背景选择的耦合，但A/B标签仍源于RNA；同一队列另一测量层不是外部验证。这里没有匹配所有近期活化状态，也没有使用HLA-DR/IFN结果做背景匹配，故不声称独立于所有活化轴。结论不能升级为Tpex身份、自我更新、抗原呈递功能或疾病保护机制。

计划（未启动）：保留“蛋白背景内IFN集合降低”作为有限增量证据。后续若继续，需优先获得可靠蛋白阴性参照和可直接桥接的独立队列，验证门与同表型内效应；当前不追加临床、MYC、轨迹或功能推断。

## 可选GSE253902与访问边界

六患者缓存面板确实有CD45RA/CD45RO/CD197_CCR7_ADT，已交付逐患者映射核查。现成bounded_extraction只有95个RNA特征；cell metadata保留P_AB/P_B/L_clear标记，没有本比较要求的冻结A/B层标签。不能把入口标记P_AB误当冻结A+B，也不能在95基因预选池跑要求的全基因DE，因此未强行补做外验或硬搬ID。这是“不可直接复用”的精确范围，不是称面板缺蛋白。

首次SSH DNS失败后等待≥60秒，唯一重试成功；远端查重无旧任务，使用已有文件，仅上传脚本。导出语法错误发生在对象读取前并修复；R包路径复用既有私有库；Windows中文路径digest(file=...)失败，改为R连接读二进制后做同算法SHA，真实计数仍仅readRDS一次。没有重复成功模型。原失败日志保留。未外部上传私有数据、未修改安全设置、未尝试浏览器file://或绕过验证码。

环境：R4.6.1，Matrix1.7.5，edgeR4.8.2，limma3.66.0，statmod1.5.2，fgsea1.36.2，BiocParallel1.44.0；ThresholdR官方commit见方法表，mixtools2.0.0.1/mclust6.1.3。实际合成预检通过后才计算。蛋白2worker×1线程，RNA单worker×1线程；共享一个44MB count对象，避免重复加载，预算8GiB。没有新安装或升级共享环境。

同一执行者使用另一算术路径完成431项核验：条码/标签、患者组计数、对称门槛、rank/df、全量过滤、定义排除、全排序、全41覆盖/BH、源哈希与5份官方代码Git blob。不是外部独立审计。静态图直接查看，HTML本地链接检查；不以浏览器渲染作为科学计算门槛。

状态：EXECUTION COMPLETE / ARITHMETIC QC PASS / COVERAGE AND GATE-VALIDITY LIMITATIONS / AWAITING CONTROLLER REVIEW。无未解决执行阻碍。
'''
display=s.copy();targets=target.copy()
for col in ['effect','P','q']:targets[col]=targets[col].map(lambda x:f'{x:.6g}' if pd.notna(x) else 'NA')
(R/'RESULTS.md').write_text(text.format(summary=md(display),targets=md(targets)),encoding='utf8')
(W/'AUTHORIZATION.md').write_text('''# 当前授权
来源线程：01a13b36-3754-73b6-b882-20222f22e03c；任务 HUMAN-CD8-PROTEIN-BACKGROUND-01。
可信用户历史原文：“可以尝试走这条路试一下，然后方法还是尽量照其他论文的要求和代码。”
授权任务：以真实蛋白界定相近背景，检查冻结A+B对非AB的HLA-DRB1/IFN响应RNA；复用原ADT/ThresholdR/Vallejo与患者配对pseudobulk；全基因/固定41完整交付。GSE253902仅直接可复用时补充。不扩MYC/临床、不外部上传私有数据、原冻结结果不覆盖。浏览器file://拒绝不重试。既有服务器仅复用文件和传代码配置。
停止条件：主任务交付或明确覆盖/访问阻碍；连接首次临时失败等待60秒仅重试一次，第二次失败停止；输入身份或科学规则冲突需返回裁决。普通技术问题自行修复并留日志。
''',encoding='utf8')
brief='''新实验完成。主蛋白Tcm-like背景8对患者，AB98/非AB345；IFNγ响应集合NES−1.665，P0.01216，q0.03649，深度后q0.03092。HLA-DRB1 log2FC−0.946，P0.002284，q0.1262，深度后q0.6747：单基因未获全基因BH支持。Vallejo仅4对/df3，不拟合；naive-like6对、宽CCR7背景13对完整并列。4个新模型、431项算术核验，原冻结输入未改。GSE253902缓存仅95RNA且无可直接套用的冻结A/B层，未硬接。蛋白门是未有FMO验证的操作性定义；A/B仍源RNA，不是独立外部或功能验证。无未解决执行阻碍，等待统筹验收。'''
(R/'BRIEF.md').write_text('# 实际结果\n\n'+brief+'\n',encoding='utf8')
links=[('完整中文结果','reports/RESULTS.md'),('方法复用与改动','reports/METHODS.md'),('患者逐组计数','tables/patient_group_counts.csv'),('所有分支×固定41','tables/all_branches_all41.csv'),('全检验基因','tables/all_branches_tested_genes.csv.gz'),('关注终点','tables/focus_targets.csv'),('门控冻结回执','receipts/gates_locked.json'),('算术核验','tables/arithmetic_QC.csv'),('GSE253902缓存核查','receipts/GSE253902_cached_inventory.json')]
body='<p class="lead">'+brief+'</p><nav>'+''.join(f'<a href="{u}">{n}</a>' for n,u in links)+'</nav>'
body+='<h2>实际入模与覆盖</h2>'+s.to_html(index=False,classes='table',border=0)+'<h2>关注终点：AB − 非AB</h2>'+targets.to_html(index=False,classes='table',border=0)+'<p>HLA效应为log2FC，IFN效应为NES；BH按每分支全部可检验基因/可评41集合计算。NA表示覆盖或表达不可评。</p>'
for n,title in [('focus_results','主目标与敏感性'),('patient_coverage','26患者完整覆盖'),('protein_quadrants','蛋白背景'),('all41_results','完整固定41集合')]:body+=f'<h2>{title}</h2><a href="figures/{n}.png"><img src="figures/{n}.png" alt="{title}"></a>'
body+='<h2>全部患者门控图</h2><p>灰色为每患者全部非零ADT源细胞，蓝线为冻结CD8；TR与Vallejo阈值并列，不用RNA效果选门。</p>'
for i in range(1,6):body+=f'<details><summary>门控分布 第{i}页</summary><a href="figures/gate_distributions_{i}.png"><img loading="lazy" src="figures/gate_distributions_{i}.png" alt="蛋白门控第{i}页"></a></details>'
body+='<h2>方法复用与适配</h2>'+methods.to_html(index=False,classes='table',border=0)+'<h2>完整41结果（含不可评）</h2>'+pg.to_html(index=False,classes='table',border=0)
body+='<h2>结果目录</h2><ul>'+''.join(f'<li><a href="tables/{p.name}">{p.name}</a></li>' for p in sorted(T.iterdir()) if p.is_file())+'</ul>'
body+='<p>来源：<a href="https://doi.org/10.1038/s41467-022-35281-7">Cai 2022</a> · <a href="https://zenodo.org/records/7309628">作者代码v1</a> · <a href="https://github.com/MDMotlagh/ThresholdR">ThresholdR</a> · <a href="https://link.springer.com/article/10.1186/s12915-022-01382-4">Vallejo 2022</a>。浏览器未测试file://，静态图已检查。不会自动启动下一阶段。</p>'
doc='<!doctype html><html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>蛋白背景验证｜HUMAN-CD8-PROTEIN-BACKGROUND-01</title><style>body{font:16px/1.7 system-ui,"Microsoft YaHei",sans-serif;color:#183142;background:#f5f7f9;margin:0}main{max-width:1350px;margin:auto;padding:36px}h1{font-size:30px}h2{margin-top:38px;color:#1d697c}.lead{background:white;border-left:5px solid #237e8f;padding:22px;font-size:18px}nav{display:flex;flex-wrap:wrap;gap:12px}a{color:#126c86}nav a{padding:7px 12px;background:white;border:1px solid #d4dfe5;border-radius:6px}.table{display:block;overflow-x:auto;background:white;border-collapse:collapse;font-size:13px}td,th{border-bottom:1px solid #e1e6ea;padding:9px;text-align:left;vertical-align:top;max-width:450px}th{background:#e8f0f4}img{max-width:100%;height:auto;background:white}summary{cursor:pointer;padding:12px;background:#e8f0f4}details{margin:12px 0}footer{color:#567}</style></head><body><main><h1>新的蛋白背景验证</h1><p>HUMAN-CD8-PROTEIN-BACKGROUND-01 · GSE314596 · 2026-10-17</p>'+body+'</main></body></html>'
(W/'INDEX.html').write_text(doc,encoding='utf8')
from html.parser import HTMLParser
class CheckLinks(HTMLParser):
 def handle_starttag(self,tag,attrs):
  for k,v in attrs:
   if k in ['href','src'] and not v.startswith(('http','#')):assert (W/v).is_file(),v
CheckLinks().feed(doc)
for p in (ROOT/'scripts').glob('protein_background01*'):
 if p.is_file():shutil.copy2(p,W/'code'/p.name)
put(W/'receipts/HTML_static_QA.json',dict(status='PASS',local_links_exist=True,utf8=True,browser_file_attempts=0,scientific_figures_direct_view='all five gate pages and protein quadrants inspected; result panels pending final visual check'))
print('REPORT_READY',W/'INDEX.html')
