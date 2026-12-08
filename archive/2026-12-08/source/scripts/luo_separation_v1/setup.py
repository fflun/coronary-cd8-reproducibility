from pathlib import Path
import json,hashlib,shutil
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/LUO_SEPARATION_DIAG_v1/run01';RUN.mkdir(parents=True,exist_ok=False)
REPORT=ROOT/'reports/罗论文分离原因诊断_20261023_v1';REPORT.mkdir(exist_ok=False)
scripts=ROOT/'scripts/luo_separation_v1'
for name in ['transport.py','stage_job.py']:
 s=(ROOT/'scripts/luo_upstream_v1'/name).read_text(encoding='utf-8').replace('LUO_UPSTREAM_RECOMPUTE_v1/run01','LUO_SEPARATION_DIAG_v1/run01')
 (scripts/name).write_text(s,encoding='utf-8')
source=ROOT/'results/LUO_UPSTREAM_RECOMPUTE_v1/run01/remote'
names=['cell_comparison.csv','new_pca_coordinates.csv','new_harmony_coordinates.csv','new_umap_coordinates.csv','cell_marker_expression.csv','marker_expression_by_cluster.csv','new_HVGs.csv','numeric_complete.json','scientific_objects_manifest.json']
manifest=[dict(name=n,sha256=hashlib.sha256((source/n).read_bytes()).hexdigest(),bytes=(source/n).stat().st_size) for n in names]
(RUN/'parent_manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
cfg=dict(task='LUO_SEPARATION_DIAG_v1',date='2026-10-23',seed=20260827,parent='/home/data/t130627/coronary_Tcell/atlas/results/LUO_UPSTREAM_RECOMPUTE_v1/run01',cells=16323,frozen_labels='new_cluster,13 clusters; never refit for UMAP comparisons',
 resources=dict(cpu_total=4,umap_workers=2,threads_per_umap=1,metric_threads=4,memory_GiB=24),
 versions=dict(Seurat='5.6.0',harmony='2.0.5',umap_learn='0.5.12'),
 umap_common=dict(metric='cosine',n_components=2,n_epochs=500,learning_rate=1,spread=1,set_op_mix_ratio=1,local_connectivity=1,repulsion_strength=1,negative_sample_rate=5,init='spectral',a=None,b=None,angular_rp_forest=False,densmap=False,n_jobs=1),
 umap_runs=[dict(id='PCA_n30_d03',space='pca',n_neighbors=30,min_dist=.3),dict(id='Harmony_n30_d03',space='harmony',n_neighbors=30,min_dist=.3),dict(id='Harmony_n30_d01',space='harmony',n_neighbors=30,min_dist=.1),dict(id='Harmony_n30_d00',space='harmony',n_neighbors=30,min_dist=0),dict(id='Harmony_n15_d03',space='harmony',n_neighbors=15,min_dist=.3),dict(id='Harmony_n50_d03',space='harmony',n_neighbors=50,min_dist=.3)],
 high_dim=dict(k=20,metric='euclidean',silhouette_max_cells=4000,subgroup_min_cells_silhouette=50,cluster_min_cells_silhouette=5,source_and_sample_all=True),
 subset_embeddings=dict(source_min_cells=100,sample_min_cells=200,space='pca',n_neighbors=30,min_dist=.3,recompute_HVG_PCA=False,meaning='Restrict same pre-Harmony 30PC coordinates to each subset, re-embed without cross-sample Harmony; not an independent full sample pipeline'),
 adjacent_pairs=dict(select='top8 pairs by symmetric cross-neighbor fraction relative to smaller cluster, using fixed Harmony k20 graph',n=8),
 markers=dict(assay='RNA counts, no Harmony corrected expression',aggregate='sample_batch x cluster pseudobulk counts',normalization='log2(CPM+1)',min_cells_each_cluster_each_batch=10,min_matched_batches=3,effect_abs_log2CPM=.5,direction_fraction=.75,min_detection_either_cluster=.1,tests='No cell-level or donor-level significance claims; descriptive paired sample-batch effects and direction consistency',panel='37 inherited markers plus all measured genes; report ribosomal/mitochondrial separately'),
 exclusions=['new clustering labels','new cohorts','HOLD reentry','disease tests','GO/KEGG','changing old outputs','optimizing parameter grid after seeing output','claiming causal unique source or matching author unknowns'])
(RUN/'config.json').write_text(json.dumps(cfg,indent=2,ensure_ascii=False),encoding='utf-8')
snap=RUN/'administrative_before';snap.mkdir()
for n in ['PROJECT_CURRENT.md','STATUS.md']:shutil.copy2(ROOT/n,snap/n)
p=ROOT/'PROJECT_CURRENT.md';s=p.read_text(encoding='utf-8');p.write_text('''## 当前执行：2026-10-23 罗论文分离原因诊断

用户新授权：先预检环境，比较Harmony前后、各来源/样本内部和相邻簇marker，再做几组固定UMAP参数对照，参照其他论文并逐项核对罗论文。固定现有16323细胞及独立重算13簇标签，新输出LUO_SEPARATION_DIAG_v1；旧结果全部保留。当前为环境准备；配置与范围记录于results/LUO_SEPARATION_DIAG_v1/run01/config.json。允许本轮有限预定义UMAP敏感性检查，替代上一任务不扫参的范围，但不为图形效果追加组合或改变标签。

'''+s,encoding='utf-8')
with (ROOT/'STATUS.md').open('a',encoding='utf-8') as f:f.write('\n\n## 2026-10-23 LUO_SEPARATION_DIAG_v1 准备\n\n新授权诊断Harmony/来源/样本/marker及固定UMAP设置，输入和13簇标签固定。独立目录、父输入SHA与行政快照已建，环境预检待执行。\n')
print(str(RUN))
