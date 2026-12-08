"""Package a design only. Does not load expression objects or run R/UMAP."""
from pathlib import Path
import csv
import hashlib
import json
from collections import Counter

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'reports/罗论文上游聚类与UMAP独立版_20261023_v1'
TABLE = ROOT / 'results/tables/LUO_UPSTREAM_DESIGN_20261023_v1'
REPAIR = Path('C:/Users/CYZ20/Documents/Codex/2026-10-11/task/review_snapshot_20261011_v4/repair')
if OUT.exists() or TABLE.exists():
    raise SystemExit('Existing design directory: refusing overwrite')
sources = [
    ROOT / 'PROJECT_CURRENT.md', ROOT / 'STATUS.md',
    ROOT / 'references/403007220014_罗仁飞_学位论文.pdf',
    ROOT / 'reports/罗论文全文重读与UMAP核查_20261023_v2/全文重读结论.md',
    ROOT / 'reports/罗论文与导师会议核查_20261023_v1/00_图与定义表入口.html',
    ROOT / 'reports/CD8-GATE-01_orchestrator_review_and_freeze.md',
    ROOT / 'scripts/atlas/07_cd8_only_atlas.R', ROOT / 'logs/CD8-ATLAS-01.log',
    ROOT / 'results/tables/atlas_CD8_entry_reviewed_v1.csv',
    ROOT / 'results/tables/atlas_CD8_only_provisional_v1_input_manifest.csv',
    REPAIR / 'scripts/cd8_graph.R', REPAIR / 'scripts/07_graph_partition_working.R',
    REPAIR / 'output/figures_v2/01_snn_groups_reused_umap.png',
]
def sha(p):
    h = hashlib.sha256()
    with p.open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()
before = {str(p): (p.stat().st_size, sha(p)) for p in sources}
with sources[8].open(encoding='utf-8-sig', newline='') as f:
    entries = list(csv.DictReader(f))
assert len(entries) == 49783
assert len({r['barcode'] for r in entries}) == 49783
entry_counts = Counter(r['CD8_entry_reviewed_v1'] for r in entries)
assert entry_counts == {'KEEP': 16323, 'HOLD': 8869, 'HOLD_MAIT': 2663, 'DROP': 21928}
cohorts = sorted({r['dataset'] for r in entries if r['CD8_entry_reviewed_v1'] == 'KEEP'})
assert len(cohorts) == 5
OUT.mkdir(parents=True)
TABLE.mkdir(parents=True)

# Each row distinguishes an observed statement from an unresolved decision.
rows = []
def row(i, topic, paper, current, proposal, owner, gate, source):
    rows.append(dict(ID=i, 环节=topic, 论文已写内容=paper, 旧版可核内容=current,
                     独立版处理或待补参数=proposal, 责任分类=owner, 启动影响=gate, 依据=source))
row('P01','比较层级与细胞入口','图3.3为小鼠T/NK；图3.11/3.12/3.18含人CD8重聚类','冻结KEEP 16323；上游49783为T层，不能直接称完整T/NK','主案A固定KEEP做CD8上游重算；B重新界定T/NK/DP入口仅设计，另定成员；请作者说明每图入口与重算层级','作者确认 + 我们科学适配','A入口需明确接受；B未开放','PDF39–40、48–51、58–59；CD8-GATE-01')
row('P02','QC原文歧义','每样本去除高UMI≥1000、nFeature<500、线粒体≥10%；基因≥3细胞','现有入口已完成历史QC和双细胞处理','问≥1000是否笔误、各人源队列是否同阈值；A保留既有QC并披露，不能称原始QC完整复刻；B先定人源规则','作者确认 + 我们科学适配','阻断B；A需接受QC边界','PDF30')
row('P03','双细胞','DoubleFinder V2.0.4','既有各队列处理结果；本设计未重新审计所有原始调用','问包名/版本/代码、每capture分组、pN/pK/nExp及同型校正；不在已筛CD8子集重新套预计双细胞率','作者确认 + 我们科学适配','阻断重做QC分支；A不重做','PDF30')
row('P04','counts与基因过滤','CellRanger6.0.0/GRCm38描述的是小鼠；基因≥3细胞','人源多队列已处理RNA对象','核RNA counts真实计数/层与基因并集来源；不把标准化值当counts；问min.cells在哪一层执行；A不从FASTQ重比对或二次筛细胞','我们适配，层级问作者','真实counts或特征来源不清则停止','PDF30；旧脚本输入清单')
row('P05','LogNormalize','明确使用LogNormalize','RNA scale.factor=10000','确定方法；scale.factor未报告，问作者；未回覆时1e4只是待批准的本地选择','作者确认；缺失时我们选择','scale.factor待绑定','PDF31；旧脚本223行附近')
row('P06','高变基因','前2000个HVG','vst；3000HVG','固定nfeatures=2000；selection.method及是否每层重选需确认；拟每次子集重新选择，不沿用旧3000列表','已写 + 作者确认','选择方法/层级待绑定','PDF31')
row('P07','ScaleData与回归','未报告详细调用','仅对variable_features ScaleData，未显式回归','问features、中心化/缩放、scale.max和vars.to.regress；不自行加入细胞周期/线粒体/深度回归','作者确认；缺失时我们选择','待绑定','PDF31–32；旧脚本')
row('P08','PCA','前30PC','计算50；Harmony/UMAP使用前30','下游dims=1:30；问实际npcs/approx/加权和种子；仅计算30为候选本地适配，不能称作者原调用','已写 + 作者确认','PCA完整调用待绑定','PDF32')
row('P09','Harmony分组与参数','RunHarmony按不同样本批次校正','sample_batch；max_iter=20；前30PC','问Harmony版本、分组列、theta/lambda/sigma/nclust/迭代/收敛参数；人源拟sample_batch，先核sample/library/donor映射与混杂','作者确认 + 我们科学适配','待绑定，不能机械按疾病校正','PDF32；旧脚本237行附近')
row('P10','聚类与Harmony先后','文字先FinCluster后Harmony；未给代码','当前分群用Harmony来源的SNN','索取代码确认聚类在PCA还是Harmony；拟PCA→Harmony→邻居/SNN→聚类，明确只是待确认顺序','作者确认；缺失时我们选择','核心阻断项','PDF32')
row('P11','邻居图','未写FindNeighbors参数','k=20；prune.SNN=1/15；现行正确图为SNN','问reduction/dims、k、nn.method、metric、trees/eps、l2.norm、SNN及prune；新建两个明确图名，不复制旧NN/SNN','作者确认；缺失时我们选择','核心阻断项','旧脚本及repair/scripts/cd8_graph.R')
row('P12','聚类','FinCluster可能为FindClusters文字误写；参数未给','现行resolution=.6 algorithm=1 modularity.fxn=1 n.start=10 n.iter=10 group.singletons=TRUE','问完整FindClusters调用及每层resolution；只绑定一套预先确认设置，不扫参选漂亮图，不强求15群或3群','作者确认；缺失时我们选择','核心阻断项','PDF32；repair/scripts/07_graph_partition_working.R')
row('P13','UMAP实现与环境','软件章写Python umap_learn；分析章写RunUMAP','运行日志R-native UWOT，sessionInfo含uwot0.2.4','按文意拟Seurat→reticulate→Python umap-learn；请作者确认各图真实backend及Python/umap-learn/numba/numpy版本','已写方向 + 作者确认','包版本和真实接口待绑定','PDF28/32；旧日志')
row('P14','UMAP输入','未报告reduction/graph/nn.name','cd8_harmony前30维','问传入Harmony坐标、PCA、graph还是邻居对象；拟用新Harmony前30维，不能复用旧坐标，需明确与聚类图的关系','作者确认；缺失时我们选择','核心阻断项','PDF32；旧脚本242行附近')
row('P15','UMAP几何参数','未报告','n.neighbors=30 min.dist=.3 metric=cosine','问n.neighbors/min.dist/spread/metric/n.components/metric.kwds；旧值仅为可比较的候选，不自动当作者值','作者确认；缺失时我们选择','核心阻断项','原文未列；旧脚本')
row('P16','UMAP优化参数','未报告','旧脚本未显式给epochs/init/learning.rate等','问n.epochs/init/learning.rate/repulsion/negative.sample.rate/local.connectivity/set.op.mix.ratio/a/b/densmap；记录包装器最终传入值与包默认展开值','作者确认；缺失时我们选择','待绑定，不挪用当前文档默认值倒推作者','PDF28/32；官方RunUMAP文档')
row('P17','随机性','未报告种子','旧PCA/Harmony上下文及UMAP/聚类seed=20260827','问R/Python种子；未给可提议继续20260827作为本地固定种子；分别记录各阶段，Python UMAP拟单线程','作者确认 + 我们技术适配','seed待绑定；单线程为复现设计','旧脚本与聚类修复脚本；UMAP官方复现文档')
row('P18','软件版本','R4.3.3；Seurat5.1.0；其他未充分写明','不同阶段环境不同；不能用一个sessionInfo替代全部','目标私有R4.3.3/Seurat5.1.0环境；索取sessionInfo、conda/pip导出；若旧对象不能读取，导出counts/metadata适配，不静默升降共享环境','已写 + 作者确认 + 我们技术适配','完整依赖锁和合成预检待完成','PDF27/30；各阶段实际日志')
row('P19','人源marker','表2.9主要小鼠写法，Cd8d存在歧义','人源RNA及多marker旧注释','问Cd8d是否Cd8b；核人源同源/符号；NK等不机械大写转写；缺测与0分开；基因清单是注释证据，不用来只选这几个基因聚类','作者确认 + 我们科学适配','注释面板待确认','PDF31表2.9')
row('P20','naive/TCF7hi/lo定义','表达组合及相对高低，无统一逐细胞数值门槛','现有15群与既有状态证据','新簇重新计算多marker证据；问hi/lo/naive相对参照、是否手工注释、各人源图是否同规则；允许混合/未定','作者确认 + 我们科学适配','阻断最终状态标签，不强制3类','PDF39–40、48–51、58–59')
row('P21','DP/MIX与doublet','有DP/MIX类，无清晰操作定义','当前CD8门控会排除CD4冲突；无法证明上游无DP','问RNA/ADT/TCR证据、群级或细胞级规则、双细胞排除依据；B必须重新定义，不能从旧16323反推或自动收回HOLD','作者确认 + 我们科学适配','仅B；当前不改成员','PDF31/39–40；CD8-GATE-01')
row('P22','cluster marker','FindMarker描述；具体检验和筛选未列','现有marker不是作者完整参数的复刻','新簇必须重新算marker，不搬旧群10标签；问test/assay/slot/min.pct/logfc/only.pos/downsample/背景及校正；counts可用时使用本次明确背景','作者确认；缺失时我们选择','阻断正式注释；非本次启动DE/GO授权','PDF32')
row('P23','供者与疾病分组','论文不同组织/小鼠与人源场景','本项目五来源和既有sample/donor映射','保留来源、sample_batch、donor状态与疾病原字段，未知仍NA；不把每细胞当独立患者，不合并论文的FH/HFD与ICM/NICM','我们科学适配','元数据身份不明则停止','现有入口及各队列元数据')
row('P24','资源与输出','未报告','现有RDS/标签/图需保全','一个R执行worker；总CPU上限4，BLAS最多4；Python UMAP/numba=1；内存拟16GiB，实际估算后冻结；新版本独立输出，旧文件只读','我们技术适配','实际环境及资源待预检','项目AGENTS规则；官方UMAP复现文档')

def csvwrite(path, data):
    with path.open('w', encoding='utf-8-sig', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(data[0]))
        w.writeheader(); w.writerows(data)
csvwrite(TABLE / '参数与责任分工.csv', rows)
head = '|ID|环节|论文已写内容|旧版可核内容|独立版处理或待补参数|责任分类|启动影响|依据|\n|---|---|---|---|---|---|---|---|\n'
(OUT / '01_参数逐项对照.md').write_text('# 参数与责任分工\n\n日期：2026-10-23。已写≠已确认作者完整代码；候选适配≠已批准数值。所有未知参数在配置中保持null。\n\n' + head + '\n'.join('|'+ '|'.join(str(v).replace('|',' / ') for v in r.values())+'|' for r in rows) + '\n', encoding='utf-8')

config = {
 'design_id':'LUO_UPSTREAM_DESIGN_20261023_v1', 'status':'DESIGN_ONLY_NOT_EXECUTABLE',
 'scientific_execution_authorized':False, 'environment_preflight_completed':False,
 'scope':{'proposed_branch':'A_FIXED_CD8_COUNTS_RECOMPUTE','entry_choice_confirmed':False,
          'expected_cells':16323,'expected_cohorts':cohorts,'reenter_hold_cells':False,
          'repeat_raw_qc_or_doublets':False,'claim_exact_end_to_end_author_replication':False},
 'input':{'preferred_remote_object':'/home/data/t130627/coronary_Tcell/atlas/objects/atlas_CD8_only_provisional_v1.rds',
          'live_existence_verified':False,'object_hash_to_bind':None,
          'entry_csv':str(sources[8]),'entry_sha256':before[str(sources[8])][1],
          'counts_assay':'RNA','counts_layer_mapping':None,'gene_universe_verified':False,
          'reuse_old_reductions_graphs_clusters':False},
 'pipeline_order_proposed':['counts_and_metadata_only','LogNormalize','FindVariableFeatures','ScaleData','RunPCA','RunHarmony','FindNeighbors_NN_and_SNN','FindClusters','RunUMAP_python','new_cluster_marker_evidence','state_annotation','old_new_crosswalk'],
 'pipeline_order_confirmed':False,
 'normalization':{'method':'LogNormalize','scale_factor':None},
 'hvg':{'nfeatures':2000,'selection_method':None,'subset_reselection_confirmed':False},
 'scale':{'features':'new_HVGs','do_center':None,'do_scale':None,'scale_max':None,'vars_to_regress':None},
 'pca':{'downstream_dims':list(range(1,31)),'npcs':None,'approx':None,'weight_by_var':None,'seed':None},
 'harmony':{'batch_column_proposal':'sample_batch','batch_column_confirmed':False,'version':None,'resolved_args':None,'seed':None},
 'neighbors':{'input_reduction':None,'dims':list(range(1,31)),'graph_names':['luo_v1_nn','luo_v1_snn'],'compute_SNN':True,'k':None,'prune_SNN':None,'nn_method':None,'nn_metric':None,'other_resolved_args':None},
 'clustering':{'selected_graph_proposal':'luo_v1_snn','graph_confirmed':False,'resolution':None,'algorithm':None,'other_resolved_args':None,'seed':None,'target_cluster_count':None,'parameter_scan':False},
 'umap':{'proposed_backend':'umap-learn','per_figure_backend_confirmed':False,'input_reduction_or_graph':None,'dims':list(range(1,31)),
         'n_neighbors':None,'min_dist':None,'spread':None,'metric':None,'n_components':2,
         'n_epochs':None,'init':None,'learning_rate':None,'other_resolved_args':None,'random_state':None,'numba_threads_proposal':1},
 'annotation':{'marker_panel_confirmed':False,'marker_test_args':None,'state_rules_confirmed':False,'inherit_old_group10_identity':False,'allow_unresolved':True},
 'environment':{'target_R':'4.3.3','target_Seurat':'5.1.0','python':None,'umap_learn':None,'reticulate':None,'lockfile':None,'synthetic_receipt':None},
 'resources_proposed':{'workers':1,'total_cpu_cap':4,'blas_threads_cap':4,'umap_threads':1,'memory_GiB':16,'actual_host_resource_check':False},
 'output':{'run_directory':'results/LUO_UPSTREAM_RECOMPUTE_v1/run01','tables_directory':'results/tables/LUO_UPSTREAM_RECOMPUTE_v1',
           'figures_directory':'results/figures/LUO_UPSTREAM_RECOMPUTE_v1','overwrite_existing':False,'new_cluster_prefix':'LUO_V1_C'},
 'author_response':None,'approved_local_adaptations':None,
 'note':'null means unresolved, never use an implicit package default to bypass it; this is a design manifest, not a launch config.'
}
(OUT / '03_独立版配置草案.json').write_text(json.dumps(config,ensure_ascii=False,indent=2)+'\n', encoding='utf-8')

plan = '''# 罗论文上游聚类与UMAP独立版：准备稿

2026-10-23 · LUO_UPSTREAM_DESIGN_20261023_v1 · **设计已完成，科学计算未启动，环境尚未预检。**

本版落实用户“上游聚类和UMAP都对齐”的最新要求，替代上次报告中“仅换UMAP实现”的下一步建议。旧报告保留其当时语境。独立版将从RNA counts重新标准化、选择2000HVG、缩放、PCA、Harmony、重建NN/SNN、重新聚类，再生成Python UMAP和新簇marker证据；不沿用旧PCA/Harmony/图/15群标签来冒充新计算。当前交付是参数、数据入口和执行顺序的可审阅设计包，不是已生成的新聚类结果。

## 一、先决定比较的是哪一层

**主案A：固定现有16323个KEEP细胞，从counts完整重算CD8层。** 与论文人CD8图3.11/3.12/3.18在分析层级上对齐，能回答同一批细胞换为论文可确认方法后结构如何变化。既有QC、双细胞处理、细胞门控和可用基因范围作为明确的继承边界；这不是从FASTQ起的完全复刻。采用这一入口是本设计建议，尚未将用户对“准备独立版本”的授权扩大成科学执行。

**扩展项B：对齐图3.3的T/NK→CD8层级及DP/MIX分类。** 需回到更宽入口，核实是否包含完整NK；现有49783对象是T层，不能改名当完整T/NK。必须另定人源T/NK/DP/MIX规则、原始QC适用性和成员表。B只列准备要求，不并入A运行，不自动回收HOLD/HOLD_MAIT/DROP，不新增队列或Mouse分析。作者方法与我们的人源适配都确定后，才能冻结B的独立输入。

如果要“从细胞入口到图3.3都一致”，只有A不够；必须先明确B。若要比较我们目前这张CD8图，则A是可解释的同细胞版本。两者不能混称“严格照搬论文”。

## 二、已经核实与尚未核实

- **已验证**：论文PDF28写Python UMAP，PDF31写LogNormalize和2000HVG，PDF32写前30PC及Harmony；原图与方法页已阅读。旧代码使用3000HVG，实际UMAP日志为UWOT；旧PCA虽计算50维，下游已用前30维。现行15群来自SNN修复，但仍用旧嵌入。
- **已验证**：本次只读核对入口CSV为49783条唯一barcode，其中KEEP16323、HOLD8869、HOLD_MAIT2663、DROP21928；5来源列表写入配置。
- **待验证**：作者实际命令、每图运行顺序、缺失参数、远端对象当前可读性及counts/基因层来源；是否因此变得更分开，必须等真正运行。作者未给出的设置没有填为“默认值”。
- **计划**：以下流程、资源和输出；未安装依赖、连接服务器、读取RDS或生成任何新UMAP/cluster。

## 三、完整重算顺序与实现要求

1. 在独立目录建立输入清单，先核barcode、counts、metadata和hash。A从既有对象仅取counts和必要metadata新建对象；旧reduction/graphs/active.ident不作为算法输入。Seurat层合并属于技术适配，须验证计数、基因和barcode未改变。禁止把归一化矩阵倒当counts。
2. 新做LogNormalize→2000HVG→ScaleData→PCA。下游固定前30PC；其余参数按作者答复或明确批准的适配绑定。2000HVG不足、30PC无法产生、基因空间来源不清则停，不静默少用维数或换特征。
3. 新做Harmony。拟按sample_batch，先核sample/library/donor映射；作者分组和校正参数待核。不同队列/疾病混杂要披露；Harmony运行成功不等于批次已完全消除。
4. 用新降维结果重做FindNeighbors。显式保存luo_v1_nn和luo_v1_snn，校验图语义、维度和细胞顺序。历史单graph.name把NN误称SNN的问题不带入新脚本。不能从旧保存NN补SNN就称上游重算。
5. 在确认的图上重新FindClusters，固定一套事前参数；不以“得到15群”“出现3岛”或“群10保留”为成功条件。论文文字把聚类写在Harmony之前，实际代码未给，拟定顺序必须由作者或本地适配决定。
6. RunUMAP显式选择Python umap-learn接口，基于新确认的输入；记录完整R调用、最终Python参数与版本。UMAP和SNN可以各自构邻居，它们的k不是一个参数；不能笼统写成“统一邻居数”。
7. 重新计算新簇marker及论文状态多marker证据，保留混合/未定。marker主要用于解释和注释，不把论文marker清单当成全部聚类特征，也不按TCF7单基因强分。统计检验和背景未确认前不执行marker检验。原群10标签只能作为旧新对应参考，不直接贴到新群。
8. 导出旧新barcode交叉表、全部新簇人数、逐样本/来源组成和同一套marker图。固定点大小/透明度等便于并排看；不平移簇、不删过渡细胞、不选随机种子求分离。图中标明版本、来源、细胞数、样本单位和方法。多步骤同时改变只能回答组合方法结果，不能将差异单独归因于Python UMAP。

## 四、待确认参数怎么处理

完整24项见[参数逐项对照](01_参数逐项对照.md)。最高优先级是作者原脚本、各图输入层级、Harmony与聚类顺序、邻居/SNN及resolution、UMAP完整调用和环境。

作者若只能提供代码，应优先复用代码并展开当年版本默认值；若代码/参数无法获得，记录UNKNOWN，再由我们事前选定数值。旧版scale.factor=10000、HVG=vst、k=20、prune=1/15、resolution=.6、seed=20260827、UMAP邻居30/min.dist=.3/cosine仅是有出处的候选，不是作者参数，也未在草案中自动启用。不为了图形效果补小min.dist、增大repulsion或挑resolution。

我们必做的适配包括人源基因/谱系证据、样本批次字段、counts接口和对象版本、输出命名及资源。目录/格式/依赖接口问题可自行处理；会改变入口、QC、谱系定义、校正变量、图/聚类参数或状态门槛的选择先列清依据。作者不能替我们决定人源疾病统计单位，也不能把小鼠QC直接当人源标准。

## 五、实际环境预检与资源

目标R4.3.3和Seurat5.1.0来自原文；Harmony、Python、umap-learn、reticulate及依赖版本待作者信息。优先复用可验证环境；需要时建立本任务私有环境，不修改共享库。依赖地址/版本/完整性及缓存先核实，再安装。

正式读取真实大对象之前，用合成counts和两个合成batch验证LogNormalize→HVG→ScaleData→PCA→Harmony→NN/SNN→FindClusters→Python UMAP及保存/读回；另核R到Python实际绑定解释器和包版本。合成规模应足以验证30维路径，避免以过小示例掩盖接口错误。保存实际回执，不把本JSON当环境成功证据。

拟一个R worker按依赖顺序执行，不并发加载多份对象；总CPU上限4、BLAS最多4，Python UMAP与numba固定1线程以控制随机性。内存拟16GiB，正式执行前按真实主机负载、矩阵形状/稀疏性及转换峰值复核预算；B须重新估算。线程数是任务适配，不是论文报告值。若连接服务器，遵守项目已有最多两次连接规则；本轮没有发起连接。

## 六、输出隔离与交付

未来脚本置于scripts/luo_upstream_v1/；独立运行目录results/LUO_UPSTREAM_RECOMPUTE_v1/run01/；正式表格results/tables/LUO_UPSTREAM_RECOMPUTE_v1/；正式图件results/figures/LUO_UPSTREAM_RECOMPUTE_v1/。这些计算目录本次尚未创建。输出目录已有内容则拒绝覆盖，恢复同run先查回执和进程；有配置变化新建版本，不重启健康任务。

拟交付新对象、2000HVG名单、30PC及Harmony坐标、NN/SNN图回执、新cluster表、UMAP坐标及图、新簇marker/状态证据表、旧新群对应表、来源/样本组成、完整配置与环境/执行日志。对象不纳入Git。新群使用LUO_V1_C前缀，原15群、群10、127/473名单和各条旧研究结果继续独立保留。

本版未扩展DE/GO/KEGG、UCell、拟时序、疾病比较或新队列。为了重注释而做的cluster marker证据须先绑定其方法，不能拿旧疾病/群10差异结果自动继承到新分群。

## 七、启动前还缺什么

1. 确认A的固定CD8入口与继承QC边界；若要图3.3级别的入口复刻，则先完成B定义。
2. 作者答复或明确记录无法取得，并对关键缺失参数给出事前本地选择；最终resolved配置不再含启动所需的UNKNOWN。
3. 实际环境预检通过，真实输入身份/计数层/资源核验通过，再进入独立计算。当前配置没有计算入口，不能通过把一个布尔值改成true就运行。

“图仍然紧密”“未形成独立TCF7hi岛”是允许结果，不构成换参数重试的理由。输入身份冲突、缺关键参数、counts不可信、NN/SNN语义错误、环境未通过或无法保证旧文件隔离才是停止条件。

建议下一步进行什么：先使用[作者询问草稿](02_给罗仁飞的参数询问草稿.md)获取实际分析脚本；随后把作者值与本地适配填入新版配置，确认入口，再做独立环境预检和计算。草稿未发送。

## 来源

- 本地原文：[罗仁飞学位论文](../../references/403007220014_罗仁飞_学位论文.pdf)，PDF28/30–32/39–40/48–51/58–59。原文和旧分析证据哈希见来源保全清单。
- [全文重读及原图核查](../罗论文全文重读与UMAP核查_20261023_v2/全文重读结论.md)；[冻结CD8入口](../CD8-GATE-01_orchestrator_review_and_freeze.md)；[旧分析脚本](../../scripts/atlas/07_cd8_only_atlas.R)。
- Seurat的Python后端调用和图构建接口依据：[RunUMAP](https://satijalab.org/seurat/reference/runumap)、[FindNeighbors](https://satijalab.org/seurat/reference/findneighbors)，本次2026-10-23核查。仅用作接口解释，不把当前默认值当作者2025年实际值。
- 单线程/随机性的准备依据：[UMAP reproducibility](https://umap-learn.readthedocs.io/en/latest/reproducibility.html)，本次2026-10-23核查；不同软件环境间不承诺坐标逐位相同。
'''
(OUT / '00_独立版准备说明.md').write_text(plan,encoding='utf-8')
draft = '''# 给罗仁飞的参数询问草稿（未发送）

核心请求是获取产生论文相关图的实际分析脚本及环境记录；不请求原始患者数据、账号或服务器权限。

罗老师您好，我们准备在人源血管疾病CD8数据中做一个独立的方法对齐版本，想从上游聚类到UMAP尽量按您的论文实施。请问能否提供产生图3.3、3.11、3.12、3.18的相关R脚本，以及sessionInfo和Python/conda环境版本？只需分析代码、参数与输入层级说明即可。

如果不便提供完整脚本，最希望确认下面六组信息：

1. **每图的入口和重算层级**：从全组织到T/NK再到CD8，各层是否重新NormalizeData/选2000HVG/ScaleData/PCA/Harmony/聚类/UMAP？人源CD8如何从上游选出？DP与MIX是群级还是逐细胞判定，如何排除doublet？
2. **标准化和降维**：LogNormalize的scale.factor、FindVariableFeatures方法、ScaleData的回归变量、实际npcs及使用维度；Harmony版本、分组字段及完整参数。方法文字先写聚类再写Harmony，实际FindNeighbors/FindClusters用的是PCA还是Harmony？
3. **图和分群**：FindNeighbors的k、距离、近邻算法、prune.SNN，以及FindClusters的algorithm、resolution、seed等完整调用；不同图是否用了不同设置？
4. **UMAP完整调用**：每图是否都经RunUMAP调用Python umap-learn？输入reduction/graph是什么？请提供n.neighbors、min.dist、spread、metric、n.epochs、初始化、随机种子及其他非默认项；若使用默认值，提供当时R/Seurat/reticulate/Python/umap-learn版本即可帮助追溯。
5. **QC两处文字核实**：论文“去除高UMI≥1000”是否为实际阈值，是否所有人源队列也使用该规则？DoubleFinder是否指DoubletFinder，实际包/版本、每样本pN/pK/nExp及同型校正如何设置？表2.9的Cd8d是否应为Cd8b？
6. **状态与marker**：naive/TCF7hi/TCF7lo是否依群marker作相对注释，还是有数值阈值？各人源图是否同一标准？识别cluster marker使用的函数、test、assay/slot、min.pct、logFC、校正和背景基因如何设定？

我们会明确区分您实际使用的参数与本项目的人源适配，不以图上分开的程度作为调参目标。谢谢！

---

内部优先级：如作者时间有限，先获得相应脚本+sessionInfo/环境导出，通常比逐项口述更准确。QC/DP问题主要决定更宽入口B；如果保留旧QC及16323入口A，可在披露边界后独立决策，不必把作者对小鼠QC的答复直接套在人源。所有答复先附原始来源，再填新配置；未回覆保持未知，不代作者推断。本文只是草稿，未对外发送。
'''
(OUT / '02_给罗仁飞的参数询问草稿.md').write_text(draft,encoding='utf-8')

after = {str(p): (p.stat().st_size, sha(p)) for p in sources}
assert before == after
csvwrite(OUT / '来源保全清单.csv', [dict(path=p,bytes_before=b[0],sha256_before=b[1],bytes_after=after[p][0],sha256_after=after[p][1],unchanged=True) for p,b in before.items()])
receipt = {'status':'DESIGN_PACKAGE_VALIDATED_NOT_SCIENTIFIC_RUN','parameter_rows':len(rows),
           'source_files_checked_unchanged':len(sources),'entry_rows':len(entries),
           'entry_counts':dict(entry_counts),'keep_cohorts':cohorts,
           'json_roundtrip_ok':json.loads((OUT/'03_独立版配置草案.json').read_text(encoding='utf-8'))==config,
           'RDS_read':False,'server_connected':False,'environment_preflight_run':False,
           'scientific_computation_run':False,'author_contacted':False,'project_current_or_status_modified':False}
(OUT / '准备包核验回执.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
csvwrite(OUT / '交付文件清单.csv', [dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(list(OUT.iterdir())+[TABLE/'参数与责任分工.csv',Path(__file__)]) if p.is_file()])
print(json.dumps({'output':str(OUT),**receipt},ensure_ascii=False,indent=2))
