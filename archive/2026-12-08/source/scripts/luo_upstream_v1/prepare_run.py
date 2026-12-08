from pathlib import Path
import json,csv,hashlib,shutil,datetime
from transport import ROOT,RUN
remote='/home/data/t130627/coronary_Tcell/atlas/results/LUO_UPSTREAM_RECOMPUTE_v1/run01'
inp=RUN/'inputs';inp.mkdir(exist_ok=False)
paths={
 'entry.csv':ROOT/'results/tables/atlas_CD8_entry_reviewed_v1.csv',
 'old_cell_context.csv':ROOT/'results/HUMAN_CD8_LUO_STATE_ANNOTATION_REPLICATION_01_v1/run01/remote/cell_scores.csv',
 'old_partition.csv':Path('C:/Users/CYZ20/Documents/Codex/2026-10-11/task/review_snapshot_20261011_v4/repair/output/graph_run01/working_partition.csv'),
 'old_original.png':Path('C:/Users/CYZ20/Documents/Codex/2026-10-11/task/review_snapshot_20261011_v4/repair/output/figures_v2/01_snn_groups_reused_umap.png')}
manifest=[]
for name,p in paths.items():
 b=p.read_bytes();(inp/name).write_bytes(b)
 manifest.append(dict(name=name,source=str(p),bytes=len(b),sha256=hashlib.sha256(b).hexdigest()))
(inp/'manifest.json').write_text(json.dumps(manifest,indent=2,ensure_ascii=False),encoding='utf-8')
cfg=dict(task='LUO_UPSTREAM_RECOMPUTE_v1',authorized=True,authorization_date='2026-10-23',
 version_policy='User explicitly requested current versions; paper-era versions abandoned before scientific execution',
 scope='Fixed 16323 KEEP CD8 cells; inherit existing QC and gene universe; recompute upstream and UMAP; no new lineage gate or disease tests',
 source='/home/data/t130627/coronary_Tcell/atlas/objects/atlas_CD8_only_provisional_v1.rds',
 source_sha256='52cf5371482f82c5d12d9af7dd782252395f3ef00e100611893b40808a134634',
 cells=16323,features=13777,seed=20260827,normalization='LogNormalize',scale_factor=10000,
 hvg={'nfeatures':2000,'selection_method':'vst','loess_span':.3,'clip_max':'sqrt(ncells)'},
 scale={'do_center':True,'do_scale':True,'scale_max':10,'vars_to_regress':None},
 pca={'npcs':30,'dims':list(range(1,31)),'approx':True,'weight_by_var':True,'seed':20260827},
 harmony={'batch':'sample_batch','theta':2,'sigma':.1,'lambda':1,'nclust':'min(round(ncells/30),100)','max_iter':20,'early_stop':True,'ncores':4,'project_dim':False,'options':{'alpha':.2,'tau':0,'block.size':.05,'max.iter.cluster':4,'epsilon.cluster':.001,'epsilon.harmony':.01,'batch.prop.cutoff':.00001}},
 neighbors={'reduction':'luo_harmony','k':20,'compute_SNN':True,'prune_SNN':1/15,'prune_exact':'1/15','nn_method':'annoy','annoy_metric':'euclidean','n_trees':50,'nn_eps':0,'l2_norm':False,'graphs':['luo_nn','luo_snn']},
 clusters={'graph':'luo_snn','resolution':.6,'algorithm':1,'modularity_fxn':1,'n_start':10,'n_iter':10,'group_singletons':True,'seed':20260827,'scan':False},
 umap={'backend':'umap-learn','reduction':'luo_harmony','dims':list(range(1,31)),'n_neighbors':30,'n_components':2,'metric':'cosine','n_epochs':500,'learning_rate':1,'min_dist':.3,'spread':1,'set_op_mix_ratio':1,'local_connectivity':1,'repulsion_strength':1,'negative_sample_rate':5,'seed':20260827,'a':None,'b':None,'metric_kwds':None,'angular_rp_forest':False,'densmap':False,'init':'spectral (Python constructor default)','numba_threads':1},
 versions={'Seurat':'5.6.0','harmony':'2.0.5','umap-learn':'0.5.12','R':'4.5.3','python':'3.12.3'},
 resources={'R_workers':1,'total_cpu_cap':4,'BLAS_threads':4,'Harmony_threads':4,'UMAP_threads':1,'memory_cap_GiB':24,'reason':'serial stage dependencies; bounded internal parallelism; no duplicate large object workers'},
 comparison={'primary':'same cells old/new own clusters plus fixed old labels on both embeddings','adjusted_rand':True,'old_new_crosswalk':True,'source_and_batch_composition':True,'knn_overlap_k':20,'marker_panels':'expression mean and detection fraction, no new biological labels','silhouette':'not used as tuning objective'},
 paper_confirmed=['LogNormalize','2000 HVGs','30 PCs','Harmony','Python UMAP direction'],
 locally_adapted=['fixed human CD8 entry and retained counts gene universe','vst/scale factor/scaling details','PCA then Harmony then SNN clustering','all Harmony/graph/clustering/UMAP numeric settings not stated in thesis','current software versions per user','same seed and common plot styles','500 epochs fixed for both synthetic and real run'],
 exclusions=['raw-QC/doublet rerun','HOLD reentry','new cohorts','Mouse','UCell rerun','DE/GO/KEGG','new state certification','parameter scan','overwriting prior results'])
(RUN/'resolved_config.json').write_text(json.dumps(cfg,indent=2,ensure_ascii=False),encoding='utf-8')
report=ROOT/'reports/罗论文独立重算_20261023_v1';report.mkdir(exist_ok=False)
(report/'运行前设置.md').write_text('''# 独立重算的运行前设置

2026-10-23。用户已授权不等待作者代码，采用合理且有记录的设置；随后明确软件采用新版本。该授权覆盖旧设计中的待批参数。本次固定现有16323个KEEP细胞，从RNA counts重算CD8层；原QC、细胞入口与13777基因范围继承，不扩大T/NK或恢复HOLD。

已核实当前发布的核心版本：CRAN Seurat5.6.0、Harmony2.0.5；PyPI umap-learn0.5.12。Seurat安装到任务私有库，其余复用现有可加载环境。R4.5.3/Python3.12.3作为现有运行时复用，不为运行时版本另建系统环境。科学执行前必须通过同环境合成链路。

论文明确：LogNormalize、2000HVG、30PC、Harmony及Python UMAP。适配：vst、scale.factor10000、只缩放新HVG、不回归；PCA→Harmony(sample_batch)→新NN/SNN→Louvain(resolution0.6)→Python UMAP。Harmony theta2/sigma0.1/lambda1/max_iter20，其他详见resolved_config.json。新旧均使用前30维，不把旧版算50PC误说成用了50维UMAP。

图参数预先固定：k20、SNN剪枝1/15、UMAP邻居30/min.dist0.3/spread1/cosine/500epochs，种子20260827，无扫描。UMAP采用Python实现，不能声称是作者原代码。Harmony2及依赖版本的改变是本次用户允许的软件适配，结果不能单独归因于HVG或UMAP backend。

资源：1个R执行worker，总CPU上限4，Harmony/BLAS最多4线程，Python UMAP/numba1线程；24GiB内存上限。阶段有依赖，避免多进程复制大对象。服务器已核实资源足够。独立环境阶段和科学阶段分别记录，不复用旧的科学结果来代替本次预检。

比较交付：新旧同细胞2×2图（各自分群，以及固定旧15群颜色对照）；来源/样本组成；新旧群对应；k20邻居重叠及样本邻居比例；论文相关多marker表达图与描述表。不同嵌入坐标轴没有跨图绝对距离意义。不因更分开就确证新细胞类型。范围不含新DE/富集/评分或正式生物学状态命名。

技术记录：第一次环境检查使用旧版本安装计划；依赖检查在安装前停止（leiden缺失，以及本地DESCRIPTION换行解析问题）。用户随后指定新版本，旧方案取消，无旧版包安装成功、无真实对象读取；失败日志保留。新版本依赖解析已修正。最初环境信息探针使用未导出的Harmony符号产生错误，已改为检查实际S3方法；属于接口检查错误，不是计算失败。

已验证：服务器身份/资源、输入路径存在、现有包可加载、当前官方核心版本。待验证：完整合成链路和真实输入。计划：预检通过后运行唯一固定配置并对比旧图，不覆盖旧结果。
''',encoding='utf-8')
old=(ROOT/'PROJECT_CURRENT.md').read_text(encoding='utf-8-sig')
prefix='''## 当前执行：2026-10-23 罗论文方法独立上游重算

用户已授权：不等作者代码，未报告参数合理固定并记录，先预检环境，再重跑上游聚类和Python UMAP；随后允许使用最新软件版本。本任务固定16323个既有KEEP CD8细胞、保留旧QC/成员/结果，新做2000HVG、30PC、Harmony、NN/SNN、聚类及UMAP，不扩展新队列、Mouse或疾病分析。

当前为环境准备，尚未读取科学RDS或运行正式计算。[运行前设置](reports/罗论文独立重算_20261023_v1/运行前设置.md)。原行政文件快照保存在results/LUO_UPSTREAM_RECOMPUTE_v1/run01/administrative_before；科学输入和旧结果保全。旧设计的未授权状态已被本次明确授权覆盖。

'''
(ROOT/'PROJECT_CURRENT.md').write_text(prefix+old,encoding='utf-8')
with (ROOT/'STATUS.md').open('a',encoding='utf-8') as f:f.write('\n\n## 2026-10-23 LUO_UPSTREAM_RECOMPUTE_v1 启动准备\n\n用户授权固定现有CD8入口独立重算，合理参数已记录；改用当前核心软件版本。环境准备中，正式计算未启动；旧行政文件已备份，旧科学结果不覆盖。运行前设置见reports/罗论文独立重算_20261023_v1/运行前设置.md。\n')
print(json.dumps({'config':str(RUN/'resolved_config.json'),'inputs':len(manifest),'report':str(report)},ensure_ascii=False))
