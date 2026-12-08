from pathlib import Path
import json,hashlib,shutil
ROOT=Path(__file__).resolve().parents[2];R=ROOT/'results/PROJECT_CD8_STABILITY_v1/run01';P=ROOT/'reports/项目CD8状态稳定性_20261114_v1'
R.mkdir(parents=True,exist_ok=True);P.mkdir(parents=True,exist_ok=True)
assert not (R/'config.json').exists()
E=ROOT/'results/LUO_ENTRY_FIXED_v1/run01'; old=json.loads((E/'config.json').read_text());done=json.loads((E/'remote/MINUS642_done.json').read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
for a,b in [('MINUS642_members.csv','fixed_cells.csv'),('selected_features.csv','selected_features.csv'),('h30_pipeline_source.R','h30_pipeline_source.R')]:shutil.copy2(E/a,R/b)
cfg={'task':'PROJECT_CD8_STABILITY_v1','authorization':'User: author has supplied everything; start our own project. Proceed with proposed fixed-cell fixed-PCA Harmony and graph clustering stability comparison; no formal annotation change.',
 'source':'/home/data/t130627/coronary_Tcell/atlas/results/LUO_ENTRY_FIXED_v1/run01/MINUS642_result.rds','source_sha':done['object_sha'],'genes':14275,'cells':12688,'seed':20260827,'seeds':[20260827,20260828,20260829],
 'arms':{'H0':20260827,'H1':20260828,'H2':20260829},'graph_only_seeds':[20260828,20260829],
 'panel':list(dict.fromkeys(old['panel']+['CD69','TNF'])),'fixed_pairs':old['fixed_pairs'],'pair_min_cells':10,'knn':20,
 'resource':{'workers':3,'cpu_each':4,'memory_GiB_each':32,'total_cpu':12,'total_memory_GiB':96,'umap_threads_each':1},
 'interpretation':'Sensitivity without seed selection. H0 same-seed replay; H1/H2 vary only Harmony seed, graph/UMAP seeds stay base. G1/G2 use frozen source SNN and vary only Louvain seed. All cells, genes, HVGs, PCA, normalization and nonseed scientific parameters fixed. No new cell/marker thresholds. Operational state interpretation only; source MINUS642 is an independent comparison, not certified purified or newly formal.'}
dump(R/'config.json',cfg)
inputs=[E/'remote/MINUS642_done.json',E/'MINUS642_members.csv',E/'selected_features.csv',E/'h30_pipeline_source.R',E/'remote/MINUS642_luo_pca.csv.gz',E/'remote/MINUS642_luo_harmony.csv.gz',E/'remote/MINUS642_umap.csv.gz',E/'delivery_QA.json']
dump(R/'input_manifest.json',[{'path':p.relative_to(ROOT).as_posix(),'sha256':sha(p),'bytes':p.stat().st_size} for p in inputs])
d=R/'administrative_before';d.mkdir()
for n in ['PROJECT_CURRENT.md','STATUS.md','AGENTS.md']:shutil.copy2(ROOT/n,d/n)
(P/'冻结设计与项目推进.md').write_text('''# 本项目CD8状态稳定性：固定设计

2026-11-14，PROJECT_CD8_STABILITY_v1/run01。用户说明作者已提供所有可得材料，授权启动我们自己的项目。后续不再以取得更多作者材料为必需前提；现有材料缺口如实写入方法局限。本轮接续上一轮提出的固定细胞/PCA稳定性检验，不启动新队列。

## 本轮科学范围

固定既有MINUS642比较对象：GSE314596 12,688细胞、14,275基因、2000HVG、归一化表达、PCA30及样本字段；它不是已正式批准替换的纯CD8名单，仍有身份未决者。正式注释和旧结果不变。

- BASE：复用上一轮对象、Harmony、真实SNN、聚类和UMAP。
- H0：在相同PCA上以原种子20260827重放Harmony及下游，作为同条件重复性对照；这次重复是必要的技术对照。
- H1/H2：只把Harmony种子改为20260828/20260829；邻居图、Louvain和UMAP均固定原种子/参数。
- G1/G2：直接复用BASE的SNN，只改变Louvain种子20260828/20260829；PCA、Harmony、图和UMAP坐标均不重算。

不择优挑种子，不因图空隙选择版本，不进行参数扫描。HVG与PCA不重算；所有分支验证counts、标准化数据、HVG、PCA、行列名单不变。Harmony和SNN/聚类函数段直接来自既有H30函数，保留版本与显式参数。

## 评价和交付

比较同细胞近邻重叠、分区ARI和逐簇匹配Jaccard、固定旧C1/C3、C2/C5、C7/C9在每样本内的高维跨界。旧簇和新簇只是内部参照；sample_batch未全部认证为独立供体。按样本重汇总固定marker表达和新分区，提供稳定程度与候选主要状态，不引入任意稳定性阈值或直接改正式名称。疾病差异的样本级统计、功能验证及全来源推广不属于此次计算。

本轮结果用于选择本项目可支持的注释粒度；不承诺每个计算簇都是独立状态，也不把TCF7高自动命名Tscm/Tpex。缺失作者方法不再阻止明确记录的项目适配。

## 环境与资源

复用R4.5.3、Seurat5.6.0、Harmony2.0.5、umap-learn0.5.12成功环境。先用合成数据验证固定PCA分段接口、SNN重聚类及导出，成功后读取真实对象。预检和基线导出各4CPU/32GiB；三个Harmony分支独立并行，每个4CPU/32GiB，合计12CPU/96GiB，UMAP各1线程。固定图两次Louvain在导出阶段串行，耗时小且避免重复加载。只由当前执行者连接，失败等待60秒后仅重试一次；不重复启动已有任务。
''',encoding='utf-8')
print('Prepared frozen project design',R)
