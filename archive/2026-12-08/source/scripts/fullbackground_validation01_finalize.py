"""Seal already-computed results; never fits a model or runs permutations."""
from pathlib import Path
from datetime import datetime, timezone
import csv
import hashlib
import json
import shutil

BASE = Path(__file__).resolve().parents[1]
R = BASE / 'results/HUMAN_CD8_FULLBACKGROUND_VALIDATION_01_v1'
NOW = datetime.now(timezone.utc).isoformat()
def sha(p):
    h = hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda: f.read(1024 * 1024), b''):
            h.update(b)
    return h.hexdigest()
def write(rel, s):
    p = R / rel
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(s, encoding='utf-8')
def js(rel, d):
    write(rel, json.dumps(d, ensure_ascii=False, indent=2) + '\n')

assert not (R / 'receipts/COMPLETE.json').exists(), 'Already sealed; do not repeat'
qc = json.loads((R/'receipts/ARITHMETIC_QA.json').read_text(encoding='utf-8'))
assert qc['status'] == 'PASS' and qc['checks'] == 451
for c in ['GSE246315', 'GSE314596']:
    for f in ['DE_COMPLETE.json', 'GSEA_COMPLETE.json']:
        assert json.loads((R/c/f).read_text(encoding='utf-8'))['status'] == 'PASS'

write('reports/RESULTS.md', '''# 两队列完整基因背景验证

HUMAN-CD8-FULLBACKGROUND-VALIDATION-01 · 2026-10-19 · 已完成；等待统筹审阅。

**已验证：IFNγ响应程序在两个RNA背景中均为负方向，但完整排序背景下，仅GSE314596保留多重校正支持。GSE246315的旧显著性对受限853目标背景敏感。不能再表述为“两队列均显著复现”。**

这次问题是：A+B相对C+U的程序结果，是否依赖旧导出的853目标基因范围？不是A对B，也不是疾病对健康。GSE246315沿用作者IL7R-naive背景；GSE314596沿用冻结RNA cluster6 naive/Tcm-like背景。两者具有同一比较问题，但组织和选定背景并非完全等同。

|队列／患者配对|AB／参考细胞|旧排序→完整非定义排序|IFNγ覆盖／200|新NES|新P|新all41 BH q|旧all41 q|
|---|---:|---:|---:|---:|---:|---:|---:|
|GSE246315／8|1578／636|827→3447|31→81|−1.340283|0.0489289|**0.116206**|0.0270407|
|GSE314596／16|903／399|763→1159|28→38|−1.700460|0.00690449|**0.0182476**|0.00502884|

旧NES分别为−1.699292和−1.931536；两队列均向零衰减。新core17 q分别为0.0693160、0.00920598，也不会改变上述判读。本轮IFNγ统一解释所属all41家族q，不从旧、新或不同家族中挑最小值。这里“完整”指通过原表达过滤且排除定义基因后的全部可检验基因，不是把33538个输入feature全部塞进GSEA。

|队列|全拟合／非定义检验基因|基因BH q<0.05：AB较高／较低|all41计划／可检验／显著|core17计划／可检验／显著|
|---|---:|---:|---:|---:|
|GSE246315|3460／3447|3／6|41／38／13|17／17／10|
|GSE314596|1170／1159|119／131|41／37／15|17／16／14|

不可检验集合保留NA；不补成员或改变minSize。完整82行结果和所有成员覆盖均提供。**实际冻结41集合没有IFNα集合**；本轮没有新增IFNα检验，也没有把此前蛋白背景IFN拆解的结果移进这个家族。

IFNγ leading edge分别有32和15个成员，共同10个：CD74、GZMA、HLA-A、HLA-B、HLA-DRB1、IRF1、MT2A、PSMB9、PSME1、TNFAIP3。它们支持共同贡献成员的描述，不是10个新的独立阳性检验；单个成员仍须查看其各自完整基因BH结果。不能据此推断IFNγ分泌降低、受体功能缺陷、因果抑制或确认Tpex身份。

## 方法与一致性结论

原患者配对edgeR拟合函数未改；25定义基因中通过表达过滤者仍留在TMM与拟合中，之后排除于基因BH和排序。仅将输出从旧853目标限制扩到全部可检验非定义基因，保存完整拟合对象、患者logCPM和delta，再沿用原固定集合及fgsea参数。Cai等2022年作者代码的runGSEA接口是直接适配来源；muscat仅作为样本聚合和完整结果保存的方法参照，未以其默认模型替换原模型。详见[METHODS](METHODS.md)。

GSE246315原827个可评目标统计量全部通过预定一致性规则。GSE314596首次Windows拟合有微小平台相关差异，回到原Linux环境后，原763目标的最大绝对差异在约5×10⁻¹⁴以内。两个平台的1159个非定义基因排序、效应符号及P/q=0.05判定均未改变。这不是细胞或科学参数变化；两份模型及诊断均保留，正式结果使用原环境模型，没有放宽容差。

实际共3次研究DE拟合：P8一次，P16本地一次加原环境定向修复一次；正式采用2个模型。正式GSEA各队列一次，共2次。没有以反复重跑选择结果。环境合成预检及独立算术核验通过；451项检查没有新增拟合或重跑置换。独立算术路径由同一执行者完成，不冒称外部独立审计。

## 证据边界与下一步

- **已验证**：完整背景结果、旧统计量一致性、患者delta、覆盖/leading edge、基因与集合BH、160个受保护来源和25个暂存输入的SHA检查；两张最终PNG已目视检查，另附同源PDF/SVG。
- **待验证**：作者最终QC版本／注释仍待回复。GSE246315争议16条码（CEA7）依原授权保留；本轮没有替作者裁决。A/B依旧由RNA定义；结果存在同源选群与覆盖限制，且不构成独立功能实验。
- **计划，未启动**：正文应将结论收窄为“两个队列方向一致，GSE314596完整背景有校正支持，GSE246315仅有方向支持且受背景选择影响”。先结合作者QC回复审阅现有证据；若要再做IFNα拆解、调控或实验验证，另行冻结问题和家族，不自动扩展。

已完成蛋白背景和IFN12仍是各自比较与检验家族，本轮未重算。未开展新队列注释、临床关联、轨迹、TCR或调控推断；无邮件发送或非公开文件上传。本轮无剩余执行阻断。

## 交付

[IFNγ新旧对照表](../tables/IFNG_FULL_BACKGROUND_COMPARISON.csv) · [全部82行集合结果](../tables/ALL82_PROGRAM_RESULTS.csv) · [基因统计摘要](../tables/GENE_TEST_SUMMARY.csv) · [451项检查](../receipts/INDEPENDENT_ARITHMETIC_CHECKS.csv) · [数值差异影响](../receipts/P16_PLATFORM_IMPACT.json)

![IFNγ背景比较](../figures/IFNG_background_comparison.png)

![固定41集合完整展示](../figures/all41_background_comparison.png)
''')

write('reports/METHODS.md', '''# 方法复用、最小改动与实际执行

本任务经用户明确同意实施两个主分支的原模型重拟合和全背景GSEA，授权回执见`receipts/AUTHORIZATION.json`。原批准方案及PROJECT_CURRENT/STATUS执行前快照保存在`administrative_before/`。科学输入和行政说明分别记录。

## 复用来源和改动

|来源|实际使用|本轮改动／不引入的内容|
|---|---|---|
|本项目原paired replication v1b；code/original_paired_v1b.R|fit_base与qlfit函数体原样抽取到paired_core.R；预检AST一致|完整保存fit/test/y/design/mask；去掉结果导出阶段的853目标截取；保留原细胞、mask、TMM、QL参数|
|Cai et al., Nature Communications 2022，[论文](https://doi.org/10.1038/s41467-022-35281-7)，[作者归档7309628](https://zenodo.org/records/7309628)|已核实本地缓存的runGSEA函数；CC-BY-4.0；code/reference保留作者原脚本|fgsea调用行明确命名空间、原项目固定参数及SerialParam；外围负责唯一symbol、排序/seed、覆盖NA、原家族BH；不引入作者细胞级MAST、ELISpot分组或P/logFC预筛选|
|Crowell et al., muscat 2020，[作者实现](https://github.com/HelenaLC/muscat/blob/main/R/utils-pbDS.R)|仅参照样本/状态聚合、保留完整table/data/fit的组织方式|没有复制执行muscat，没有使用默认~group_id，也没有将其estimateDisp链替换到旧模型|

原作者代码与许可证出处由先前方法审阅保存，本轮复用这些已核实缓存，未重新下载完整归档。不能称为复跑Cai原图，也不能称整个paired edgeR脚本来自该论文。code/ATTRIBUTION.md是原样复制的历史说明，内含原目录相对路径；本任务有效路径与来源映射以code/README.md及CODE_PROVENANCE.json为准。

## 冻结模型与输出

两队列均为A+B减C+U，患者是统计单位；设计`~patient_unit + candidate_status`，reference为基线，检验`candidate_statuscandidate`。P8为16文库、rank9、残差df7；P16为32文库、rank17、df15。候选≥5、参考≥10细胞的冻结资格不变，所有原成员保留。

复用既有filter ledger，并核实其与原filterByExpr(group=arm,min.count=10,min.total.count=15,large.n=10,min.prop=.7)完全相同。TMM基于原完整过滤背景：3460／1170特征；25定义基因中通过过滤的13／11个保留于拟合，之后才从独立推断和排序排除。所有3447／1159非定义基因分别BH，无效应或P阈值预筛选。

edgeR4.8.2、limma3.66.0、statmod1.5.2；`glmQLFit(dispersion=NULL,robust=TRUE,legacy=FALSE,abundance.trend=TRUE,winsor.tail.p=c(.05,.10))`。top.proportion按原chooseLowessSpan公式，P8=0.14716307891321151、P16=0.18075293483159677。完整模型保存到各队列FULL_MODEL.rds；INPUT_BEFORE_FIT.rds保留输入/设计快照。logCPM使用TMM有效文库和prior.count=2；patient_deltas为同患者candidate-reference的logCPM差，纯描述性导出，不新增检验。

全部非定义唯一symbol按logFC降序、feature ID处理并列。fgsea1.36.2、BiocParallel1.44.0、seed25390341、nperm10000、minSize5、maxSize500、scoreType std、gseaParam1、SerialParam。依原方法保留fgseaSimple，未因软件建议改用Multilevel。<5覆盖保留NA；5–9标记LOW_COVERAGE。core17与all41名单不变，每队列每家族对eligible且有限的P做BH，保留完整计划条目。all41有效数38／37，core17有效数17／16。家族ID带FULLBACKGROUND，旧q只作历史对照。IFNγ解释使用all41 q。冻结41实际不含IFNα，不自动添加。

## 环境、预检和技术修复

首先复用Windows R4.6.1，任务已有私有库`results/HUMAN_CD8_MYC_VALIDATION_01_v1/R-library`和已有用户依赖库`C:/Users/CYZ20/AppData/Local/R/win-library/4.6`。没有安装或升级包。初次预检暴露继承C.UTF-8导致中文路径失效、已有Rcpp库未列入路径和Python GBK读取UTF-8回执的问题；修复编码/库路径后，实际包可加载、原函数AST、合成paired QL及fgsea链均通过，才读取研究counts。首次正式入口又在中文路径digest(file=...)处失败，发生在cohort目录创建、读取counts或拟合之前；改用已验证readBin(raw)+digest方式后续行，失败stdout/stderr保留。

P8本地拟合一次成功。P16首次本地拟合最大旧交集差异：logFC 2.2068×10⁻⁶，F 2.0943×10⁻⁴，P 7.1217×10⁻⁶，超过原1e-8缩放容差，停止GSEA并保留模型。核counts/design/mask/TMM一致后，回到原Linux R4.5.3（Ubuntu24.04，OpenBLAS0.3.26，LAPACK3.12.0）环境，关键包版本相同；先做实际合成预检，再仅对P16修复一次。原环境输入从服务器既有任务复制并与本地冻结SHA对照，仅上传代码/配置，无非公开研究数据上传。三次SSH均首次成功，未触发连接重试。

原环境模型恢复旧763目标：max abs logFC 4.8850×10⁻¹⁵、logCPM/F 4.9738×10⁻¹⁴、P 5.5511×10⁻¹⁶。P8旧827目标最大logFC差2.6986×10⁻¹⁰、F差9.0431×10⁻⁹、P差1.2364×10⁻⁹，也通过原规则`abs(new-old)<=1e-8*max(1,abs(old))`。没有放宽容差。

P16平台差异影响检查只读取已存两份fit：1159个非定义基因排序完全相同、logFC符号变化0、原P=0.05及基因BH q=0.05跨越均0，最大q差1.0192×10⁻⁵。common dispersion本地0.013071302354789229、原环境与原表均0.013070898288782369。差异定位于运行平台相关的数值拟合链；未独立隔离确切底层数学库原因，不断言仅由BLAS导致。正式P16采用原环境结果，未采纳本地差异模型；后者保存在GSE314596_local_numeric_difference/。两队列正式GSEA均用本地同版fgsea，基于各自已验收完整排序。

实际研究DE总3次，正式采用2模型；研究GSEA总2次。另有本地/服务器各一套合成DE与GSEA预检。计划并行2worker×1线程，输出隔离；原环境定向修复串行，避免重复加载。预算为总2CPU/4GiB，但本地监督器仅监测Rscript包装进程，**不能证明整个R子进程树的峰值RSS或硬4GiB上限**；不把约11MiB包装进程RSS冒充实际计算峰值。服务器实际R子进程ru_maxrss为317432KiB（约310MiB）。无运行中的后台科研任务。

## 核验及封存

451项独立Python算术检查全部通过：160受保护来源SHA、25暂存输入/原代码SHA、fit/test规模、定义排除、symbol/排序、基因BH和两个集合家族BH、全部覆盖、由累积权重重算ES与leading edge、由counts/TMM重算logCPM及患者delta、旧853统计量一致性、IFNα未额外引入。QA不拟合模型、不重复置换。同一执行者不同运算路径，不是外部审计。两张最终PNG已目视核查标签/裁切/图例，PDF/SVG来自同一绘图函数，未逐页另行渲染。输出SHA清单提供完整性追踪，行政更新另外记录前后hash。
''')

write('README.md', '''# HUMAN-CD8-FULLBACKGROUND-VALIDATION-01

已完成两个冻结RNA背景的AB vs C+U完整基因背景验证。GSE246315 IFNγ NES −1.340283、all41 q 0.116206；GSE314596 NES −1.700460、q 0.0182476。方向一致，显著性未在两队列稳健复现。

- [结果与图](reports/RESULTS.md)，[方法/修复/限制](reports/METHODS.md)，[离线图表入口](INDEX.html)。
- `GSE246315/`、`GSE314596/`是正式接受的模型、全部基因统计、完整排序、患者delta、集合/成员结果和sessionInfo。
- `GSE314596_local_numeric_difference/`仅为保留的初次平台数值差异证据，不能替换正式P16目录。
- `tables/ALL82_PROGRAM_RESULTS.csv`包含两个队列全部固定41集合，含NA与旧受限背景列。
- `inputs/CONFIG.json`冻结来源/参数；`code/`是实际脚本快照；`logs/`及`receipts/`保留失败、修复和核验。
- `DELIVERY_MANIFEST.csv`列出封存时文件SHA，清单自身除外；以后追加审阅材料需新版本回执。

本目录含研究counts与模型，仅本地交付，不作为公开网站发布。无需为查看报告重新运行。所有科学入口有完成/目录防重跑检查；如未来获准复现，须新隔离输出目录，保持原输入和关键环境，先通过合成预检。code/README.md说明入口和实际来源。当前任务已停止，不启动下一阶段。
''')

for p in sorted((BASE/'scripts').glob('fullbackground_validation01*')):
    if p.is_file(): shutil.copy2(p, R/'code'/p.name)
source = BASE/'reports/planning/HUMAN_CD8_IFN_FOLLOWUP_DESIGN_01_v1'
(R/'code/reference').mkdir(exist_ok=True)
provenance = []
for name in ['gsea_funcs.R', 'plot_GSEA_from_DGE_file.R']:
    p = source/'code/reference'/name
    q = R/'code/reference'/name
    shutil.copy2(p, q)
    provenance.append({'source': str(p.relative_to(BASE)), 'copy': str(q.relative_to(R)), 'sha256': sha(q), 'modified': False})
shutil.copy2(source/'CODE_PROVENANCE.json', R/'code/reference/ORIGINAL_CODE_PROVENANCE.json')
for p in sorted((BASE/'scripts').glob('fullbackground_validation01*')):
    if p.is_file(): provenance.append({'source': str(p.relative_to(BASE)), 'copy': 'code/'+p.name, 'sha256': sha(p), 'role': 'project adapter/execution or reporting; not author original'})
js('code/CODE_PROVENANCE.json', {'at':NOW, 'files':provenance, 'frozen_sources_and_hashes':'../inputs/CONFIG.json', 'license':'Cai author archive CC-BY-4.0; see README and reference/ORIGINAL_CODE_PROVENANCE.json'})
write('code/README.md', '''# 实际代码入口与来源

执行入口的权威快照保存在本目录；开发位置为项目scripts/。这些脚本已执行完毕，查看结果不需要重跑。

|脚本|用途|
|---|---|
|fullbackground_validation01_prepare.py|冻结/暂存输入及授权；有新目录保护，不能对本目录重复准备|
|fullbackground_validation01.R|参数为输出root、preflight/de/gsea、队列（后两阶段）；主入口；保留阶段完成保护|
|fullbackground_validation01_run.py|两独立DE worker监督器；本地内存监测仅包装进程，限制详见METHODS|
|fullbackground_validation01_remote.py|原环境只读诊断|
|fullbackground_validation01_remote_repair.py|仅P16原环境定向修复和完成后收集；launch/collect是历史执行命令，不自动恢复入口|
|remote_original_environment.R|本次服务器实际使用的入口：只适配Linux库路径/locale；科学函数未变|
|fullbackground_validation01_diagnose.R、fullbackground_validation01_numeric_impact.R|读取已存模型排查和量化差异，不新增拟合|
|fullbackground_validation01_verify.py|独立算术核验和汇总表；不重跑模型/置换|
|fullbackground_validation01_figures.R|仅读取结果表绘制PNG/PDF/SVG|
|fullbackground_validation01_finalize.py|写报告、状态更新和封存；完成后拒绝重复|

R正式入口沿用本项目固定edgeR和fgsea版本（inputs/CONFIG.json）。本地运行前设置OMP_NUM_THREADS、OPENBLAS_NUM_THREADS、MKL_NUM_THREADS为1，清除继承的LANG/LC_ALL并使用UTF-8路径；库路径见实际脚本/sessionInfo。正式阶段必须有本输出目录的preflight/PASS.json。P16精确复现需采用本次原Linux环境，不将Windows差异作为新生物学结果。

paired_core.R与original_paired_v1b.R是项目原模型代码；cai_runGSEA_adapted.R是先前核实并适配的Cai作者runGSEA接口。本任务没有改这三个冻结文件。作者原文：Cai et al. (2022), https://doi.org/10.1038/s41467-022-35281-7；归档：https://zenodo.org/records/7309628；许可CC-BY-4.0：https://creativecommons.org/licenses/by/4.0/ 。作者两个原脚本原样保存在reference/，其原缓存来源及hash见reference/ORIGINAL_CODE_PROVENANCE.json，本次复制映射见CODE_PROVENANCE.json。

adapted函数只改fgsea调用行以明确项目冻结参数和命名空间；调用方新增数据接口、完整排序/输出、覆盖与家族处理。未调用作者convert_to_entrez分支、MAST或原论文筛选。历史ATTRIBUTION.md和脚本注释里的旧相对路径保留为原样证据，当前路径以本README为准。muscat仅是方法组织参照，未复制执行它的模型。
''')

write('INDEX.html', '''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>完整背景验证</title><style>body{max-width:1250px;margin:40px auto;font:17px/1.7 system-ui;color:#17313c;padding:0 24px}img{width:100%;border:1px solid #ddd}a{color:#087d99}table{border-collapse:collapse}td,th{padding:10px 18px;border-bottom:1px solid #ddd}</style><h1>IFNγ：完整基因背景验证</h1><p>两个RNA队列方向均偏低；GSE314596保留校正支持，GSE246315未保留。比较均为A+B vs C+U，统计单位为患者。</p><table><tr><th>队列</th><th>配对</th><th>完整排序</th><th>IFNγ NES</th><th>all41 BH q</th></tr><tr><td>GSE246315</td><td>8</td><td>3447</td><td>−1.340283</td><td>0.116206</td></tr><tr><td>GSE314596</td><td>16</td><td>1159</td><td>−1.700460</td><td>0.0182476</td></tr></table><p><a href="reports/RESULTS.md">完整结果</a> · <a href="reports/METHODS.md">方法、复用及修复</a> · <a href="tables/ALL82_PROGRAM_RESULTS.csv">全部82行集合结果</a> · <a href="tables/IFNG_FULL_BACKGROUND_COMPARISON.csv">IFNγ对照表</a> · <a href="receipts/ARITHMETIC_QA.json">451项算术QC</a></p><img src="figures/IFNG_background_comparison.png" alt="两个队列受限853与完整背景的IFNγ NES比较"><p>原固定集合、fgsea1.36.2、10000置换；每队列预定家族内BH。完整背景是原表达过滤后的非定义基因。没有新增IFNα检验。</p><img src="figures/all41_background_comparison.png" alt="固定41集合的新旧NES与NA"><p>来源：本目录两个队列的full41_with_old_comparison.csv；患者配对edgeR4.8.2。作者最终QC待回复，争议16条码保留；不推断IFNγ产生、受体缺陷或因果机制。本地离线交付，2026-10-19。</p></html>''')
js('receipts/VISUAL_QA.json', {'at':NOW, 'status':'PASS', 'inspected':['figures/IFNG_background_comparison.png','figures/all41_background_comparison.png'], 'fixed':'shortened overflowing labels; regenerated then visually inspected', 'PDF_SVG':'same plotting function; not separately rendered', 'HTML':'static links and image paths checked; not browser-rendered'})

state = '''## 当前完成：2026-10-19 HUMAN-CD8-FULLBACKGROUND-VALIDATION-01

- 已验证：用户批准的GSE246315 P8、GSE314596 P16两个原RNA背景AB vs C+U主分支完整背景验证完成；8/16配对，AB1578/903、参考636/399；原拟合3460/1170，非定义检验及排序3447/1159。冻结细胞、25定义基因处理、filter/TMM/QL参数不变；争议16条码CEA7保留。
- 已验证：IFNγ全背景NES−1.340283/q(all41)0.116206、−1.700460/q0.0182476；旧受限背景q0.0270407/0.00502884。方向一致但只P16保留校正支持，不能继续声称两队列均显著复现。覆盖81/200、38/200，共同leading edge10。冻结41不含IFNα，未新增检验或家族。
- 已验证：P8旧827目标一致；P16首次Windows微小数值差异经原Linux环境一次定向修复恢复旧763统计量。两平台排序/符号/P与q=0.05判定均不变。实际研究DE3次（接受2模型，差异模型保留），正式GSEA2次；451项独立算术检查及2图目视QA通过，同一执行者非外部审计。160受保护来源、25暂存输入/原代码SHA保持；行政文件更新另记前后hash。
- 待验证：作者最终QC/注释回复；本结果不证明IFNγ分泌、受体缺陷或因果抑制。计划：收窄正文表述并等待统筹审阅，不自动启动拆解/调控或新队列。此前蛋白背景、IFN12、GSE234077准备均未重做。
- [结果](results/HUMAN_CD8_FULLBACKGROUND_VALIDATION_01_v1/reports/RESULTS.md) · [方法与修复](results/HUMAN_CD8_FULLBACKGROUND_VALIDATION_01_v1/reports/METHODS.md) · [离线图表](results/HUMAN_CD8_FULLBACKGROUND_VALIDATION_01_v1/INDEX.html)。EXECUTION COMPLETE / ARITHMETIC QC PASS / AWAITING CONTROLLER REVIEW / STOPPED；无剩余执行阻断。本地R子进程峰值监测不完整，未将包装进程RSS作为完整峰值；详见METHODS。

'''
changes=[]
for name in ['PROJECT_CURRENT.md','STATUS.md']:
    p=BASE/name
    old=p.read_bytes()
    assert 'HUMAN-CD8-FULLBACKGROUND-VALIDATION-01' not in old.decode('utf-8-sig')[:200], 'Already updated'
    before=sha(p)
    (R/'administrative_before'/('final_'+name)).write_bytes(old)
    text=old.decode('utf-8-sig')
    p.write_text(state+text if name=='PROJECT_CURRENT.md' else text+'\n\n'+state,encoding='utf-8')
    changes.append({'path':name,'before_sha256':before,'after_sha256':sha(p),'purpose':'authorized completion update; administrative change, not scientific input drift'})
js('receipts/ADMINISTRATIVE_CHANGES.json', {'at':NOW,'changes':changes})

# Check frozen sources once more without re-reading large research objects beyond hashing.
cfg=json.loads((R/'inputs/CONFIG.json').read_text(encoding='utf-8'))
for row in cfg['staged']:
    assert sha(R/row['path'])==row['sha256']
protected=list(csv.DictReader((R/'inputs/protected_sources.csv').open(encoding='utf-8-sig',newline='')))
for row in protected:
    key=next(k for k in ['path','source','source_path'] if k in row)
    p=Path(row[key]);p=p if p.is_absolute() else BASE/p
    assert sha(p)==row['sha256'], str(p)
js('receipts/FINAL_INTEGRITY.json',{'at':NOW,'status':'PASS','protected_sources':len(protected),'staged_sources':len(cfg['staged']),'administrative_changes_recorded_separately':True})
js('receipts/COMPLETE.json',{'at':NOW,'task':'HUMAN-CD8-FULLBACKGROUND-VALIDATION-01','status':'EXECUTION COMPLETE / ARITHMETIC QC PASS / AWAITING CONTROLLER REVIEW / STOPPED','accepted_models':2,'actual_research_DE_fits':3,'actual_research_GSEA_calls':2,'P8_fits':1,'P16_fits':2,'synthetic_DE_calls':2,'synthetic_GSEA_calls':2,'QA_checks':451,'original_scientific_inputs_unchanged':True,'formal_IFNalpha_added':False,'execution_blockers':[],'pending_evidence':['author final QC/annotation reply'],'resource_monitoring_limit':'local RSS covers wrapper, not entire R process tree'})
with (R/'DELIVERY_MANIFEST.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=['path','bytes','sha256']);w.writeheader()
    for p in sorted(R.rglob('*')):
        if p.is_file() and p.name!='DELIVERY_MANIFEST.csv':w.writerow({'path':p.relative_to(R).as_posix(),'bytes':p.stat().st_size,'sha256':sha(p)})
print(json.dumps({'status':'SEALED','root':str(R),'manifest_rows':sum(1 for _ in csv.DictReader((R/'DELIVERY_MANIFEST.csv').open(encoding='utf-8-sig')))},ensure_ascii=False))
