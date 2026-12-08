from common import *
import shutil,html,zipfile
import numpy as np,pandas as pd
assert json.loads((RUN/'independent_numeric_QA.json').read_text())['status']=='PASS'

methods='''# 方法来源、适配与执行记录

日期：2026-12-08。任务：固定当前C2，比较外部刺激参考与患者RNA、CD127表型；不是重新鉴定细胞，也不是新的疾病队列。

## 1. 实际沿用哪些已发表研究和公开代码

|来源|可核实做法|本轮采用与区别|
|---|---|---|
|Horstmann等，EHJ 2026，doi:10.1093/eurheartj/ehag553|Methods的Differential expression / Cytokine response inference：患者pseudobulk、LIBRA/edgeR、huCIRA cytokine dictionary + GSEA；其研究另做实验验证|采用患者汇总、独立刺激签名和GSEA这一分析结构；本轮直接调用edgeR QL，而不是声称复刻作者LIBRA/LRT全流程；没有套用其CAD结论，也没声称完成实验验证|
|Amrute等，Nature 2024，doi:10.1038/s41586-024-08008-5|Methods的Pseudobulk DGE：按患者汇总原始计数，研究心衰与供体的细胞状态差异|统计单位和汇总方式一致；其用DESeq2，本轮用edgeR，不宣称参数完全相同；未重新分析GSE217494|
|huCIRA官方教程与代码|Human Cytokine Dictionary，允许自定义基因排序；参考默认adj.P≤0.01、logFC≥1|直接执行固定commit的原始_get_genesets函数，主体代码不改；AnnData接口仅用var_names适配；差异排序由患者edgeR模型生成，富集用GSEApy原生实现|
|Human Cytokine Dictionary|健康人PBMC的24小时细胞因子刺激，12供体、90种刺激；本轮用总CD8、naive和memory对应条目|原始资源仓库引用2025 bioRxiv预印本，不能称原始资源本身已正式发表；EHJ已发表研究采用了该工具。参考并非冠脉C2的直接功能实测|

来源：[EHJ原文](https://academic.oup.com/eurheartj/advance-article/doi/10.1093/eurheartj/ehag553/8761390?login=false)、[Nature原文Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12334188/)、[huCIRA教程](https://hucira.readthedocs.io/en/latest/notebooks/quick_start_cytokine_enrichment.html)、[原字典预印本](https://pmc.ncbi.nlm.nih.gov/articles/PMC12724453/)。2026-12-08查核；网页工具对EHJ后续find调用间歇报错，已成功取得的正文/检索结果明确载有上述Methods内容，没有绕过访问限制。

## 2. 输入、顺序与冻结

现有2,153个C2、26个工作样本全部保留；主资格继承前轮25个患者工作键、2,148个C2，5供体对照与20心衰。T1053的5个C2保留在全26人对账，但不进入原主资格。临床与工作样本连接沿用既有表，本轮没有认证所有旧临床细节或变更连接。

先在实际本机环境以合成300基因、200细胞、25患者完成完整链路预检，保存R/Python回执；然后下载/固定参考、写入plan.json与gene_sets_frozen.json，最后才读取真实C2计数。RNA来自已核实的14,275基因冻结对象，不是早期13,777基因映射缓存。患者整数计数总和12,935,846，聚合前后相同。按edgeR filterByExpr默认规则进入表达模型的基因4,993个；这是表达过滤，不是新增删除细胞。

## 3. 参考与实际参数

- huCIRA commit：eb0b5b2633312f881de568066672b4b16dbd13ab；HumanCytokineDict mini固定cc733cd，下载文件SHA见logs/fetch_*与交付清单。mini本身预过滤q<0.1、abs(logFC)>0.5，本轮更严格默认范围被其覆盖。
- 直接用原代码参考筛选：排除well_biased，q≤0.01；诱导logFC≥1、抑制logFC≤−1。原helper的下调阈值需传−1，不错传+1。
- 主参考固定总CD8的IL-7诱导基因，IL-2、IL-15、IFNγ、IFNβ为并列竞争解释。IL-7主要clean签名223基因，188/227个full基因在原冻结空间，clean有184个在冻结空间、77个通过表达过滤。五类clean实测基因数依次77、75、148、27、82。
- clean排除前轮已固定的22个身份/状态定义或检查基因：CCL5、CCR7、CD3D/E/G、CD4、CD44、CD69、CD8A/B、FAS、GNLY、GZMB/H/K、IL7R、LEF1、NKG7、PRF1、SELL、TCF7、TRAC。没有根据本次P选择删除。full完全保留作补充；不能把删定义基因说成与C2所有相关特征完全独立。
- 同时冻结上/下调、total/naive/memory、clean/full共60套；54套满足实测10–1000基因要求，6套不足10基因未测。完整列表T09，未隐藏未达标签名。
- edgeR：filterByExpr(group=HF)；TMM；estimateDisp；glmQLFit/glmQLFTest默认nonrobust。主模型~HF；辅助~CD127_z与~HF+CD127_z。排名sign(logFC)*sqrt(F)，高值为HF或CD127关联正向。每患者是一个统计样本；没有把2,148个细胞当2,148人。
- GSEApy prerank：weight=1、min_size=10、max_size=1000、permutation_num=1000、threads=2、seed=20261208。保留原生FDR，以及名义P的BH列；二者算法不同，不互称同一校正。主参考5套与补充54套各自计算原生FDR；不能跨检验集合挑更小q。
- GSEA的置换是基因集背景，不是患者标签置换。输入排名来自患者模型。原输出P=0表示本次随机零假设抽样没见更极端，不是数学意义真实P=0。
- ssGSEA：同一4,993基因宇宙的TMM logCPM，prior.count=2；GSEApy rank/rank、weight=.25、permutation_num=0。用ES再跨25人标准化为Z，比较患者分数；不使用无置换时的ssGSEA P作为证据。
- 患者Welch组间差/95%CI，连续CD127 Spearman；各5项BH。rho的95%CI来自5/20组内分层患者bootstrap 10,000次；与Spearman近似P并非同一种区间反演，边缘情况下可不完全一致。解释性回归z(score)~z(CD127)+HF，HC3/use_t。
- 留一人：25次患者分数/相关；25次重拟合edgeR用于IL-7主签名ES方向。LOO方向与显著数分开报告，不称25次独立验证；未事后为每个显著补充签名追加整轮压测。

## 4. 环境、接口修复与资源

R 4.6.1，Matrix 1.7.5，edgeR 4.8.2，limma 3.66.0，data.table 1.18.4，jsonlite 2.0.0。复用results/HUMAN_CD8_MYC_VALIDATION_01_v1/R-library。

Python 3.12.10；既有私有venv与GSEApy缓存复用，未升级共享环境。科学计算的实际imports：numpy 2.5.2、pandas 3.0.5、scipy 1.16.3、gseapy 1.3.1、statsmodels 0.14.6。GSEA缓存路径影响其进程的matplotlib为3.10.8；独立出图进程未引入该缓存，实际matplotlib为3.11.1，分别记录在预检与render_receipt，不混写。

普通技术修复：Windows R启动的C.UTF-8设置无效，导致中文路径私有库未进入.libPaths；在脚本开头设LC_CTYPE=English_United States.utf8后加载通过。曾尝试GSEApy低层Python enrichment_score接口，因未装joblib失败；未增加依赖或重写算法，改用已存在原生prerank(permutation_num=0)只取ES，合成方向示例验证通过。两者不改变科学阈值；失败及修复说明记录在technical_events.json与本记录。

预算2 CPU/8 GiB；R线程1、GSEA线程2；有依赖的阶段顺序运行，避免重复载入；没有服务器连接或新GSE计算。来源下载有时间/大小边界，不自动无限重试。原始sources及下载回执留存。

## 5. 数值与保全核查

独立base R复算31项：Welch效应/区间/P、Spearman、HC3、BH、计数库总量、基因排序；最大绝对误差1.76e−11以内。它不等于又独立重写了一遍GSEA。3幅图逐张目视检查，无文字截断或重叠。交付QA核对6项科学输入与冻结基因集SHA；行政PROJECT_CURRENT/STATUS变更另存快照，不冒充行政字节未变。

执行顺序：preflight.R / preflight.py → freeze.py → pseudobulk.R → analyze.py → validate.R / inspect_results.py → render.py → deliver.py。各计算脚本有已完成停点，不盲重跑。患者pseudobulk和模型结果均留表，独立复核无需读取大对象。
'''

results='''# C2刺激参考比较：结果与下一步

2026-12-08；C2_STIMULUS_REFERENCE_20261208_v1。先看[三图入口](00_结果入口.html)，完整参数见[方法记录](方法与执行记录.md)。

**本轮有阳性的RNA富集线索，但还没有把“CD127蛋白下降”与“IL-7特异反应减弱”直接连起来。原来的蛋白主发现保留。** 不能概括为“完全没有结果”，也不能写成已经证明IL-7功能受损。

## 做了什么

固定原2,153个C2；沿用原主资格25人、2,148个C2（5供体对照、20心衰）。将每人的C2 RNA计数汇总，用公开edgeR/GSEA实现，与独立人CD8刺激参考比较：IL-7、IL-2、IL-15、IFNγ、IFNβ。参考基因和参数在看本轮结果前固定；不改C2身份、不切CD127高低组。

## 阳性、未明确和已保留证据放在一起

|证据|实测结果|如何使用|
|---|---|---|
|已有CD127蛋白内部参照主结果|同患者C2−GZMK的CD127差值，在HF较低：组间差−0.435 CLR，95%CI[−0.790,−0.080]，Welch P=0.0231，患者置换P=0.0323；旧留一25/25同向、23/25名义显著|保留为阳性探索性主结果。本轮只是复用，并非独立重复|
|此前同一C2的STAT5相关RNA均分|HF较低，差−0.0334，P=0.000480，BH q=0.00144|保留为相关转录状态补充；不是IL-7专属，也不是本轮新增|
|**本轮IL-15诱导基因富集**|HF方向NES=−1.711，GSEA原生q=0.00571（5签名）；1000次随机背景中原输出P=0|**阳性探索性富集结果**；患者分数差−0.690 SD、95%CI[−1.553,0.174]、P=0.105；留一25/25负向、1/25显著。保留富集，不因辅助P>0.05抹掉；尚不称患者均一致功能下降|
|**本轮IL-2诱导基因富集**|HF方向NES=−1.466，名义P=0.0206，原生q=0.0271（5签名）；同5名义P的BH=0.0516|阳性探索性富集线索；另种校正接近边界，明示即可。患者ssGSEA均分方向反为+0.152 SD、P=0.754，不能声称各读数一致|
|**本轮IL-7刺激抑制基因**（预列补充）|总CD8参考33个实测基因，HF方向NES=+1.688，P=0.00555，原生q=0.0193（54补充签名）；naive/memory相同类别亦正富集|**阳性补充结果**：实验中被IL-7压低的基因，在HF排序中偏向升高端，是与刺激相反的一部分RNA线索，不是完整反应证明|
|本轮IL-7诱导基因主参考|77基因；HF方向NES=−1.201，P=0.136，原生q=0.143（5签名）；患者分数差−0.099 SD，95%CI[−0.852,0.653]，P=0.780|主参考没有形成明确组间差异；留一24/25负向、1/25翻向，不能把方向多数写成强效应|
|实测C2 CD127与IL-7诱导分数|Spearman rho=−0.226，95%分层bootstrap CI[−0.552,0.153]，P=0.277，BH q=0.632；调整HF后beta=−0.303，P=0.197|尚未检出明确蛋白—RNA连续联系；不是证明不存在关系|

注：本轮GSEA基于患者模型的基因排序，但其P是竞争性基因集置换P，不是患者标签置换P；原生FDR和名义P的BH不是同一种算法。5签名主家族与54签名补充家族须分别标注。IL-2放入54套补充家族时原生q=0.0608；IL-15为0.0132，不拿哪个更小来替换原家族。

## 为什么“有富集”与“患者分数不显著”会同时出现

富集问的是：这套基因是否集中在患者差异排名的一端；ssGSEA问的是：每位患者整套基因相对其余基因的表达排序是否改变。两者权重、背景和检验对象不同，IL-2甚至出现方向差异。不能要求它们每项都P<0.05，也不能当成互相独立且一致的验证。我们保留富集阳性，完整呈现患者效应及区间。

IL-7诱导77基因中有51个与IL-2共享、67个与IL-15共享；患者分数相关rho约0.775/0.806。因此这些反应存在大量共同成分，无法只靠富集给出“只有IL-7受损”的结论。IL-7抑制签名的leading edge包括PIK3IP1、THEM4、FCMR、CEP68、DLGAP1-AS1、NELL2、CD27、YPEL2、ARRDC2、TSC22D3；保留其逐基因结果，不把十个基因逐一显著作为新增门槛。

## 常规局限与真正不能跨过的结论

5对20的样本量、跨组织24小时外周血刺激参考、IL-7 clean参考223基因仅77个通过本队列表达过滤，主要限制精度和适用范围，**不自动否定阳性富集**。补充naive/memory参考也不能当作3个独立患者队列。来源代理有5对18在sample_named来源、另外2个HF在WashU_named；有组间重叠，但代理不是完整实验批次，不能声称批次已完全消除。

“C2是同一细胞群”“患者是统计单位”本轮均保持；没有用新标签换对象。尚缺的直接证据是：同一个患者的受体变化是否和独立下游反应可靠相连，以及另一批独立患者是否重复疾病相关蛋白变化。IL-7不足与刺激反馈下调受体等解释，现阶段仍不能区分。

## 如何讲给老师

“冠脉C2的CD127受体蛋白，在心衰中相对同患者GZMK细胞降低，这是目前主发现。我们沿用公开的刺激参考分析，又看到部分相关RNA程序变化：IL-15诱导程序偏低，IL-7刺激抑制的部分基因反向变化。不过蛋白与IL-7 RNA反应尚未直接对应，因此先把它定位为受体表型改变伴有转录线索，继续在独立患者中验证。”

## 已验证／待验证／计划

- 已验证：上述患者统计、富集、覆盖与重叠；独立base R数值核对31项通过；6项原科学输入保全。三图、完整表与脚本独立保存。
- 待验证：IL-7特异解释、直接蛋白—RNA联系、独立疾病蛋白重复；不把未明确关系说成已排除。
- 计划：本轮先交另一AI独立复核“阳性结果是否被过度降级”；之后优先核查可独立验证疾病关联的队列资格。GSE217494有强重叠证据不充当独立重复；已检索GSE289422只有RNA资格线索（29 CAD/15 No CAD），尚未开展表达分析，不能替代心衰CD127蛋白复现。用户以生信为主，不把新实验作为继续项目的前提。
'''

handoff='''# 请独立复核：C2/CD127近期生信结果，是否被过度严格地解释

这是用户交给另一AI的复核稿。请先阅读证据，再独立判断，不需要赞同当前AI，也不要预设“没出结果就是统计太严格”。本次要求核查和建议；不要自行覆盖旧结果、改变C2定义或启动新队列。若需要最小复算，可在独立目录进行，并说明计算对象。

## 一、用户真正要问什么

研究方向是血管疾病中的Stem-like CD8。主对象C2按罗仁飞论文人源簇级转录组逻辑识别；本轮冻结2,153个C2（26个工作样本），主比较继承25个患者工作键、2,148个C2，5供体对照vs20心衰。C2b是C2的蛋白细分，不替换完整C2。

用户以纯生信发文为主，希望对齐已经发表的心血管单细胞研究：样本级推断、合理内部参照、单样本/批次检查；不要求每个辅助敏感性P都<0.05。不要用小样本、单队列、缺湿实验把所有探索发现一票否决。

请回答：**到底已经有什么阳性结果值得讲？当前AI是否把可发表的探索性线索过度降级了？哪些结论的限制确实必要？下一步哪一项生信最有价值？**

## 二、先核准“不是完全没有阳性”

|类别|结果|应保留的实际定位|
|---|---|---|
|现有蛋白主结果（复用）|患者内D=C2−GZMK的CD127差值，HF−Donor=−0.434873 CLR，95%CI[−0.789815,−0.079931]；Welch P=0.023135；患者置换P=0.032298；25/25留一方向负、23/25名义P<0.05|阳性探索性疾病蛋白关联，不是临床完全没结果|
|原C2蛋白自身（复用）|HF均值1.3386 vs Donor1.9071；Welch P=0.09467，MWU P=0.04235，置换P=0.04205|不能只报最小P；较强的主证据是上述内部参照差值|
|近期同一C2的RNA辅助结果|STAT5相关程序HF均分较低，Δ=−0.033407，95%CI[−0.048727,−0.018087]；P=0.0004796，BH q=0.001439|阳性RNA状态关联，但不是IL-7专属，也不是独立队列|
|本轮新增IL-15诱导签名|HF方向NES=−1.71056；主5签名GSEA原生FDR=0.005714；置换原输出P=0（1000次随机背景无更极端，不是真P为0）|阳性探索性富集，不因ssGSEA辅助P=0.105而抹掉|
|本轮新增IL-2诱导签名|HF方向NES=−1.46614；P=0.020642；主5签名原生FDR=0.027143；另列BH5=0.051606|名义和原生GSEA FDR阳性、另一校正边缘；请判断正常论文如何准确呈现|
|本轮新增IL-7刺激抑制签名|预列补充，总CD8 clean 33基因：HF方向NES=+1.68831，P=0.005545，54补充签名原生FDR=0.019305；naive/memory同类方向亦为正|阳性补充富集，说明实验中受IL-7压低的一部分基因在HF排名中偏升，不能遗漏或说全部阴性|

主原生FDR在5套签名中计算，补充在54套中计算。IL-2补充原生q=0.06084，IL-15补充q=0.01321；完整结果保留，不跨家族择优。原生GSEA FDR不是对名义P直接做BH，二者不要求相同。

## 三、没明确连上的是什么

1. 主参考是总CD8的IL-7**诱导**clean签名：77个实测基因，HF方向NES=−1.20130，P=0.13605、主原生FDR=0.14333。患者ssGSEA组间Δ=−0.09947 SD，95%CI[−0.85209,0.65315]，P=0.77971。
2. CD127作为连续蛋白读数，与该IL-7诱导患者分数的Spearman rho=−0.22615，分层患者bootstrap 95%CI[−0.55179,0.15272]，P=0.27702，BH5=0.63170。调整HF的解释性HC3系数−0.30267，P=0.19674。不是先分高低组再找P。
3. 前轮同患者CD127与STAT5/凋亡/AP1的rho=0.2346/0.3362/0.2092，P=0.259/0.100/0.315，未建立清楚的连续联系。不能把组间STAT5低当作与CD127已经逐人相关。
4. IL-15的患者分数方向与富集一致：Δ=−0.68959 SD，CI[−1.55321,0.17403]，P=0.10463，LOO25/25负、1/25显著。IL-2患者分数却为+0.15175 SD、P=0.75450，与富集方向不同。两个方法比较对象不同，不能称全部读数一致。
5. 主IL-7分数LOO24/25负、1/25正，0/25显著；蛋白相关LOO25/25负、0/25显著。IL-7排名ES删除sample40时翻正。当前没有对每个补充阳性再追加25次模型压力测试。

当前AI的判断是：**“保留CD127蛋白主关联，新增IL-15/IL-2及IL-7抑制签名的探索性转录线索；但尚未证明CD127降低就是IL-7特异功能减弱。”** 请独立评估这句话是否过度保守。不是因为单个辅助P>0.05撤销主结果，而是区分受体表型、相关转录状态和直接机制三种不同主张。

## 四、这轮到底按谁的方法做的

- EHJ 2026，Horstmann等《Immunological risk identified by single-cell multi-omics and cardiovascular outcomes》，doi:10.1093/eurheartj/ehag553。原文采用患者pseudobulk/LIBRA/edgeR和huCIRA刺激响应GSEA；本轮采用同类分析框架，直接调用成熟edgeR/GSEApy实现，不声称复制其CAD队列或全套作者脚本。
- Nature 2024《Targeting immune–fibroblast cell communication in heart failure》，doi:10.1038/s41586-024-08008-5，Methods支持按患者聚合原始计数；其用DESeq2，本轮用edgeR QL，明确不同。
- 原样复用huCIRA固定commit的_get_genesets函数，原参考阈值adj.P≤0.01，logFC≥1（下调≤−1）；轻量var_names接口适配，不改核心算法。原Human Cytokine Dictionary来自健康PBMC 24小时刺激，12供体、90种细胞因子；仓库引用为2025预印本，EHJ正式论文已采用工具。不能把工具资源预印本说成正式发表原始工具论文。
- 参考先冻结：总CD8主参考、naive/memory补充；IL-7/IL-2/IL-15/IFNγ/IFNβ；clean/full、诱导/抑制共60套，其中54套有10–1000个实测基因。
- 先实际合成链路预检，再读真实对象。按患者汇总RNA原始计数，14,275冻结基因，经edgeR filterByExpr默认保留4,993；TMM、estimateDisp、glmQLFit/glmQLFTest；HF模型~HF，连续蛋白模型~CD127_z及~HF+CD127_z。
- 排名sign(logFC)*sqrt(F)。GSEApy prerank：weight=1、min_size=10、max_size=1000、permutation_num=1000、seed=20261208，2线程；保留原生FDR与BH名义P列。**富集P是基因集竞争性检验，输入是患者模型；不是细胞级检验，也不是患者标签置换。**
- ssGSEA同一表达宇宙、TMM logCPM prior.count=2、rank/rank、weight=.25、permutation=0；ES跨患者Z标准化；患者Welch、连续蛋白Spearman、HC3解释模型。参数不随结果优化。
- clean剔除22个前轮固定的定义/身份检查基因，完整列表在plan.json；full均保留。主IL-7 clean223个参考基因，184在原冻结基因空间、77通过表达过滤。full227→188→79。请审查表达过滤和参考选择的适配性，而不是默认这些都是唯一正确做法。
- 五类对照排除了部分循环定义，但不能称完全生物独立：IL-7的77基因与IL-2共享51、与IL-15共享67；患者分数rho约0.775/0.806。补充naive/memory不是新外部队列。

## 五、请特别判断这些地方是否过严，允许明确不同意见

1. **保留阳性富集是否足够？** IL-15/IL-2及IL-7抑制签名能否作为“C2维持相关转录状态重塑”的探索性结果，而不要求患者ssGSEA或蛋白相关全部显著？可否用更积极但不超出证据的措辞？
2. **是否把上调签名主比较看得过重？** 上/下调均在结果前冻结，下调作为补充出现清楚结果。它应该获得多大篇幅？不能只因不是主比较就忽略，也不能看完结果改称预设主要终点。
3. **参数有没有不必要地降低检测力？** 请核filterByExpr（4,993/14,275）、22基因排除、总CD8 vs memory参考，以及edgeR QL是否合理。完整签名/亚型对照已留存。如提出改变，请说明科学理由、预期影响和限定的一次对照，不以变成显著为验收标准。
4. **统计结果口径是否准确？** GSEA原生FDR与BH、主5/补54家族、患者P与基因集置换P、LOO方向与显著数，不得互换。小样本或某辅助P跨.05通常限制精度，不等于硬错误。
5. **“受体表型改变+部分RNA线索”能否形成合理纯生信文章结构？** 哪些已足够主讲、哪些适合补充，最缺独立验证还是更多内部机制分析？不以期刊名称代替具体证据判断。
6. **有无真正硬错误？** 若发现数据/代码错、患者或细胞定义错配、完全疾病批次混杂，请指出文件与行；若只是研究判断差异，请明确属于建议，而不是说计算失败。

请输出四栏：结论/证据位置/你的判断（支持、过于保守、过度解读或硬错误）/最小必要修改。最后给出一段能向老师汇报的准确积极表述，以及一个优先下一步。

## 六、同日其他新进展，避免把外部验证混为一谈

**颈动脉6人C2对应与蛋白：** 冻结1,326个CD8，用户批准的CD8内部参考映射分支得到81个C2对应细胞，各人0/24/17/14/25/1；4人足以比较。4/4对应群CD127高于同患者GZMK，均差+1.181 CLR，95%CI[0.476,1.887]，配对t P=0.01293，符号翻转P=0.125；LOO4/4正向、3/4名义显著。支持外部细胞表型，不是HF疾病下降的独立重复。全T/NK竞争参考分支保留、不能隐去；8/81仍有非CD8竞争提示。主参考内部留出性能不当作外部真值。

**GSE217494去重：** 原文22条心肌临床记录与冠脉记录有8组强匹配、4组高度疑似但字段冲突，另外2样本弱匹配、8未找到对应。未找到对应≠认证独立。当前不作独立疾病蛋白重复，未开始其表达分析。临床原表与逐字段证据保存，不擅自改作者冲突字段。

**扩展检索：** GSE289422公开44个PBMC文库（29 CAD/15 No CAD），有RNA可用线索，但CD127蛋白及逐人生存表尚未核实；研究疾病和组织与HF冠脉不同。仅资格线索，未启动新队列计算。GSE190570按用户要求收口，不再重算。

## 七、最重要的本地证据路径

项目根：C:\\Users\\CYZ20\\Documents\\单细胞测序

本轮：
- reports/C2刺激反应参考比较_20261208_v1/00_结果入口.html（三幅图）
- reports/C2刺激反应参考比较_20261208_v1/结果与下一步.md
- reports/C2刺激反应参考比较_20261208_v1/方法与执行记录.md
- results/C2_STIMULUS_REFERENCE_20261208_v1/run01/plan.json（结果前冻结方案）
- results/C2_STIMULUS_REFERENCE_20261208_v1/run01/inputs/gene_sets_frozen.json
- results/tables/C2_STIMULUS_REFERENCE_20261208_v1/T07_edgeR_*.csv（患者基因模型）
- T09_signature_gene_coverage.csv（覆盖）
- T10_GSEA_patient_rank_primary.csv（全部主家族富集，3个模型）
- T11_GSEA_reference_subtype_full_down_supplement.csv（全部补充，不只显著项）
- T13_patient_scores_and_protein.csv（25人完整分数/蛋白）
- T14_patient_CD127_stimulus_associations.csv（连续关系）
- T15_patient_HF_score_comparison.csv（患者组间效应）
- T16_protein_HF_adjusted_explanatory.csv（HC3解释模型）
- T17/T18/T24（LOO全表与摘要）
- T19（签名重叠）、T20（深度/组成背景）、T21（来源交叉）、T22（IL-7实测基因方向）
- scripts/c2_stimulus_20261208_v1/（实际运行代码）
- results/C2_STIMULUS_REFERENCE_20261208_v1/run01/delivery_QA.json（数值检查与SHA保全）

近期复用：
- results/tables/C2_CD127_STATE_SPECIFICITY_20261206_v1/T05_primary_effects_and_direct_interaction.csv
- reports/CD127与RNA状态联合分析_20261208_v1/结果与下一步.md
- results/tables/C2_CD127_RNA_COUPLING_20261208_v1/T07_continuous_association_primary_and_companion.csv
- results/tables/C2_CD127_RNA_COUPLING_20261208_v1/T13_program_disease_context_not_replication.csv
- reports/颈动脉六人C2对齐与CD127_20261208_v1/结果与解释.md
- results/tables/GSE253902_C2_CD127_20261208_v1/conditional_CD8/（外部映射适配版）
- reports/C2供体去重与生信扩展检索_20261208_v1/01_核查结论与生信路线.md
- results/tables/C2_DONOR_AND_PUBLIC_OPTIONS_20261208_v1/T01_cross_study_record_candidates.csv
- results/tables/C2_DONOR_AND_PUBLIC_OPTIONS_20261208_v1/T02_field_by_field_evidence.csv

代码与引用：[EHJ论文](https://doi.org/10.1093/eurheartj/ehag553)、[Nature方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC12334188/)、[huCIRA官方](https://github.com/theislab/huCIRA)、[HumanCytokineDict](https://github.com/theislab/HumanCytokineDict)。

## 八、复核范围与实际完成状态

已验证：本轮患者计算/富集完成，独立base R复算31项通过，最大绝对差约1.76e−11；3套PNG/SVG/PDF逐图目视核验；6项旧科学来源及本轮冻结基因集SHA保全。旧对象、旧图、正式名单与注释未覆盖。

待验证：IL-7特异机制、受体与反应的直接衔接、独立疾病蛋白重复。上述不是计算未完成。

计划：先根据独立复核决定论文表述和最小下一步；不为了凑阳性修改C2门槛或无限扫通路。用户当前请求是交接复核，不代表自动授权外部AI上传数据、修改正式结果或另开新队列。
'''

(REP/'方法与执行记录.md').write_text(methods,encoding='utf8')
(REP/'结果与下一步.md').write_text(results,encoding='utf8')
(REP/'交给另一AI_复核是否过严.md').write_text(handoff,encoding='utf8')
(REP/'复制给另一AI.txt').write_text(handoff,encoding='utf-8-sig')

g=pd.read_csv(TAB/'T10_GSEA_patient_rank_primary.csv');g=g[g.contrast=='HF_vs_Donor'][['Term','NES','NOM p-val','FDR q-val','BH5_nominal_P']]
gf=g.copy();gf['Term']=gf.Term.str.split('|').str[1]
cards=[]
for name,title,desc in [
 ('Fig01_CD127_and_IL7_patient_evidence','1. 原蛋白发现和新RNA联系','蛋白主结果复用；新的IL-7诱导分数及连续关系没有形成明确衔接。'),
 ('Fig02_cytokine_GSEA_and_IL7_context','2. 保留阳性富集线索','IL-15/IL-2诱导基因偏向HF下调端；IL-7刺激抑制基因偏向HF上调端。不是“全部没结果”。'),
 ('Fig03_patient_effects_and_reference_overlap','3. 患者效应和共有基因','辅助检验不一票否决主结果；参考共享明显，暂不作IL-7专属解释。')]:
 uri='../../results/figures/'+TAG+'/'+name
 cards.append(f'<section><h2>{title}</h2><p>{desc}</p><a href="{uri}.png"><img src="{uri}.png" alt="{title}"></a><p><a href="{uri}.pdf">PDF</a> · <a href="{uri}.svg">SVG</a></p></section>')
page='''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>C2刺激反应参考比较</title><style>body{max-width:1280px;margin:35px auto;padding:0 22px;font:17px/1.8 "Microsoft YaHei",sans-serif;color:#20313c}h1{font-size:30px}h2{font-size:23px}section{margin:28px 0;border-top:1px solid #ddd;padding-top:14px}img{width:100%;height:auto}a{color:#216685}table{border-collapse:collapse;font-size:14px}th,td{padding:8px;border:1px solid #ddd}.lead{background:#f0f6f8;padding:18px}small{color:#555}</style>
<h1>C2刺激反应参考比较</h1><p>2026-12-08 · 固定C2 · 5供体对照 / 20心衰 · 纯生信</p>
<p class="lead"><b>有阳性RNA富集线索；CD127蛋白主发现保留。</b><br>目前还不能把受体降低直接解释为IL-7特异功能减弱。阳性和未明确结果一起交给另一AI复核。</p>
<p><a href="复制给另一AI.txt">直接复制给另一AI</a> · <a href="交给另一AI_复核是否过严.md">完整复核交接稿</a> · <a href="结果与下一步.md">结果解释</a> · <a href="方法与执行记录.md">方法与公开代码</a></p>'''+''.join(cards)+'<section><h2>主家族完整富集结果</h2><p>NES来自患者edgeR排名；原输出P=0代表本次随机背景无更极端，不是真实P等于0。原生FDR与BH分别保留。</p>'+gf.to_html(index=False,border=0,float_format=lambda x:f'{x:.6g}')+f'<p><a href="../../results/tables/{TAG}/T11_GSEA_reference_subtype_full_down_supplement.csv">全部54套补充结果</a> · <a href="../../results/{TAG}/run01/delivery_QA.json">交付核验</a> · <a href="复核资料包.zip">下载复核资料包</a></p></section><small>未改正式细胞名单、注释或旧结果。报告不等于完成独立疾病蛋白重复。</small></html>'
(REP/'00_结果入口.html').write_text(page,encoding='utf8')

# Actual numeric validation and preservation, before updating administrative state.
before=json.loads((RUN/'input_manifest_before.json').read_text());after=[]
for r in before:
 p=ROOT/r['path'];h=sha(p);after.append({'path':r['path'],'before':r['sha256'],'after':h,'same':h==r['sha256']})
assert all(r['same'] for r in after)
plan=json.loads((RUN/'plan.json').read_text());assert sha(RUN/'inputs/gene_sets_frozen.json')==plan['gene_sets_sha256']
p=pd.read_csv(TAB/'T13_patient_scores_and_protein.csv');old=pd.read_csv(ROOT/'results/tables/C2_CD127_STATE_SPECIFICITY_20261206_v1/T05_primary_effects_and_direct_interaction.csv').set_index('endpoint')
for group,col in [(0,'mean_Donor'),(1,'mean_HF')]:assert abs(p.loc[p.HF==group,'D_mean'].mean()-old.loc['D_mean',col])<1e-12
dump(RUN/'input_manifest_after.json',after)
dump(RUN/'technical_events.json',{'events':[{'phase':'R package preflight','issue':'C.UTF-8 unavailable; Chinese private-library path ignored under C LC_CTYPE','fix':'English_United States.utf8 before libPaths','status':'resolved, synthetic chain passed'},{'phase':'LOO ES interface','issue':'gseapy.algorithm import missing joblib','fix':'Use installed native prerank(permutation_num=0); take ES only; synthetic positive-direction example passed','status':'resolved; no algorithm rewrite or new dependency'}]})
render=json.loads((RUN/'render_receipt.json').read_text());render.update(status='PASS',visual_review='All 3 PNGs viewed; labels, captions and margins legible without clipping or overlap')
dump(RUN/'render_receipt.json',render)
qa={'status':'PASS','date_HK':'2026-12-08','numeric_checks':json.loads((RUN/'independent_numeric_QA.json').read_text()),'source_inputs_checked':len(after),'all_source_SHA_unchanged':True,'gene_sets_SHA_unchanged':True,'old_primary_protein_means_parity':True,'figures_visual_review':True,'figures':3,'tables':len(list(TAB.glob('*.csv')))+len(list(TAB.glob('*.csv.gz'))),'new_GSE_computation_started':False,'formal_labels_changed':False}
dump(RUN/'delivery_QA.json',qa)

# Scientific output manifest excludes mutable administrative docs and itself.
paths=[*TAB.glob('*'),*FIG.glob('*'),*REP.glob('*.md'),REP/'复制给另一AI.txt',REP/'00_结果入口.html',*Path(__file__).parent.glob('*.py'),*Path(__file__).parent.glob('*.R'),RUN/'plan.json',RUN/'inputs/gene_sets_frozen.json',RUN/'inputs/reference_CD8_five_cytokines.csv',RUN/'delivery_QA.json']
manifest=[{'path':str(p.relative_to(ROOT)).replace('\\','/'),'bytes':p.stat().st_size,'sha256':sha(p)} for p in paths if p.is_file()]
dump(RUN/'delivery_file_manifest.json',manifest)

marker='## 2026-12-08 C2刺激反应参考比较完成与独立AI复核交接'
update='''

已验证：固定2153个C2，继承25人/2148个C2（5供体对照、20HF），完成患者pseudobulk edgeR/GSEA及连续CD127比较，真实合成预检和31项独立base R数值复核通过。主参考在新结果前冻结；旧6项科学来源与基因集SHA保全。

已验证：保留阳性探索性富集——IL15诱导NES−1.711/原生q0.00571、IL2诱导NES−1.466/q0.0271（主5签名；IL2另列BH0.0516）；预列补充IL7抑制签名NES+1.688/q0.0193（补54签名）。主IL7诱导NES−1.201/P0.136/q0.143，患者分数P0.780；连续CD127–IL7分数rho−0.226/P0.277，尚未直接衔接。IL15患者分数LOO25/25负但WelchP0.105，保留富集，不按辅助P一票否决。大量签名共享，不能解释为IL7特异功能实测。

已完成：3套PNG/SVG/PDF、完整患者/富集/LOO表、中文方法与结果、复制给另一AI的复核交接稿及资料包。用户要求重点复核是否过于严苛，交接稿包含阳性、阴性、实际方法、可质疑的适配点与全部证据路径。未改旧名单/注释/结果，未启动新GSE。

待验证：独立疾病蛋白重复、受体与RNA反应直接关系、刺激特异机制。计划：先按独立复核意见决定论文表述和最小补项；不自动启动新队列或实验。

[三图入口](reports/C2刺激反应参考比较_20261208_v1/00_结果入口.html) · [交接稿](reports/C2刺激反应参考比较_20261208_v1/交给另一AI_复核是否过严.md) · [方法](reports/C2刺激反应参考比较_20261208_v1/方法与执行记录.md) · [QA](results/C2_STIMULUS_REFERENCE_20261208_v1/run01/delivery_QA.json)
'''
for fn in ['PROJECT_CURRENT.md','STATUS.md']:
 p=ROOT/fn;oldtext=p.read_text(encoding='utf-8-sig')
 if marker not in oldtext:
  shutil.copy2(p,RUN/'source_snapshot'/('before_delivery_'+fn))
  text=marker+update+'\n'+oldtext if fn=='PROJECT_CURRENT.md' else oldtext+'\n\n'+marker+update
  p.write_text(text,encoding='utf8')
dump(RUN/'admin_update_receipt.json',{'files':[{'path':fn,'before_sha256':sha(RUN/'source_snapshot'/('before_delivery_'+fn)),'after_sha256':sha(ROOT/fn)} for fn in ['PROJECT_CURRENT.md','STATUS.md']],'note':'Administrative status updated with prior snapshots; not claimed byte-unchanged scientific input.'})

# Portable audit bundle, without large cell-level objects or the 78 MB full dictionary.
bundle_paths=set(p for p in paths if p.is_file())
bundle_paths.update([RUN/'delivery_file_manifest.json',RUN/'input_manifest_before.json',RUN/'input_manifest_after.json',RUN/'r_preflight.json',RUN/'python_preflight.json',RUN/'independent_numeric_QA.json',RUN/'technical_events.json',RUN/'render_receipt.json'])
bundle_paths.update((RUN/'sources').glob('*.py'));bundle_paths.add(RUN/'sources/hucira_license.txt')
bundle_paths.update((RUN/'logs').glob('*.log'))
for rel in [
 'results/tables/C2_CD127_STATE_SPECIFICITY_20261206_v1/T05_primary_effects_and_direct_interaction.csv',
 'results/tables/C2_CD127_RNA_COUPLING_20261208_v1/T07_continuous_association_primary_and_companion.csv',
 'results/tables/C2_CD127_RNA_COUPLING_20261208_v1/T13_program_disease_context_not_replication.csv',
 'reports/颈动脉六人C2对齐与CD127_20261208_v1/结果与解释.md',
 'reports/C2供体去重与生信扩展检索_20261208_v1/01_核查结论与生信路线.md',
 'results/tables/C2_DONOR_AND_PUBLIC_OPTIONS_20261208_v1/T01_cross_study_record_candidates.csv',
 'results/tables/C2_DONOR_AND_PUBLIC_OPTIONS_20261208_v1/T02_field_by_field_evidence.csv']:
  q=ROOT/rel;assert q.exists();bundle_paths.add(q)
bundle_paths.update((ROOT/'results/tables/GSE253902_C2_CD127_20261208_v1/conditional_CD8').glob('T1[567]*.csv'))
with zipfile.ZipFile(REP/'复核资料包.zip','w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
 for p in sorted(bundle_paths):z.write(p,p.relative_to(ROOT))
with zipfile.ZipFile(REP/'复核资料包.zip') as z:assert z.testzip() is None
dump(RUN/'bundle_receipt.json',{'path':str((REP/'复核资料包.zip').relative_to(ROOT)),'files':len(bundle_paths),'bytes':(REP/'复核资料包.zip').stat().st_size,'sha256':sha(REP/'复核资料包.zip'),'zip_integrity':'PASS','exclusions':'Large cell-level RDS and full dictionary not bundled; pseudobulk tables, fixed gene sets and filtered reference included. Existing original paths retained in scripts.'})
print(json.dumps(qa,ensure_ascii=False,indent=2));print('Bundle:',len(bundle_paths),'files',round((REP/'复核资料包.zip').stat().st_size/1024/1024,2),'MiB')
