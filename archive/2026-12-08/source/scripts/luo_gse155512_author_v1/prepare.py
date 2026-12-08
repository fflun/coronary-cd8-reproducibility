"""Freeze the authorized three-sample author-code replication inputs."""
from pathlib import Path
import hashlib
import json
import shutil
import re

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / 'results/LUO_GSE155512_AUTHOR_v1/run01'
REPORT = ROOT / 'reports/GSE155512三样本作者代码复现_20261113_v1'
TABLES = ROOT / 'results/tables/LUO_GSE155512_AUTHOR_v1'
for folder in (RUN, REPORT, TABLES):
    folder.mkdir(parents=True, exist_ok=True)
assert not (RUN / 'config.json').exists(), 'Existing configuration must be reused'

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

source = Path('C:/Users/CYZ20/Desktop/GSE155512.R')
archived = RUN / 'author_GSE155512.R'
if not archived.exists():
    shutil.copy2(source, archived)
assert sha(source) == sha(archived)
metadata = ROOT / 'results/HUMAN_ARTERY_SINGLECELL_INVENTORY_ROLE_AUDIT_01_v1/sources/GSE155512_metadata.txt'
shutil.copy2(metadata, RUN / 'GEO_metadata_cached.txt')
samples = []
for block in metadata.read_text(encoding='utf-8').split('^SAMPLE = ')[1:]:
    gsm = block.splitlines()[0]
    filename = re.search(r'!Sample_supplementary_file_1 = (.+)', block).group(1).split('/')[-1]
    sample = dict(gsm=gsm, author_id=re.search(r'_(RPE\d+)_', filename).group(1), filename=filename,
                  url=f'https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM4705nnn/{gsm}/suppl/{filename}')
    for name, pattern in [('age', 'age'), ('sex', 'Sex'), ('symptom', 'symptom presence')]:
        sample[name] = re.search(r'!Sample_characteristics_ch1 = ' + pattern + r': (.+)', block).group(1)
    samples.append(sample)
assert [s['gsm'] for s in samples] == ['GSM4705589', 'GSM4705590', 'GSM4705591']
author_panel = ['CD4','CD8A','ICOS','FAS','NKG7','RAG1','CD3E','CD3D','CD3G','CD79A','BANK1','PPARG','ACTA2','MYH11','FCGR1']
paper_panel = ['TCF7','CCR7','SELL','CD44','GZMK','GZMB','CCL5','NKG7']
extra_panel = ['CD8B','TRAC','LEF1','IL7R','PRF1','GNLY','KLRD1','TRDC','TRGC1','TRGC2','SLC4A10','ZBTB16','KLRB1','FOXP3','IL2RA','MKI67','TOP2A','STMN1','LST1','TYROBP','LYZ','FCER1G','CD68','MS4A1','CD79B','IGKC','JCHAIN','MZB1','FCGR1A','PECAM1','VWF','CLDN5','COL1A1','DCN','LUM','TAGLN','PDCD1','TOX','TPT1','AIF1']
cfg = dict(task='LUO_GSE155512_AUTHOR_v1', authorization_date='2026-11-13',
           base='/home/data/t130627/coronary_Tcell/atlas', samples=samples,
           author_source_sha256=sha(source), author_panel=author_panel, paper_3_11_panel=paper_panel,
           supplementary_panel=extra_panel, panel=list(dict.fromkeys(author_panel + paper_panel + extra_panel)),
           seed=20260827, versions=dict(Seurat='5.6.0', harmony='2.0.5', umap_learn='0.5.12'),
           scope='Three original human carotid plaque samples; original whole-tissue code endpoint and marker evidence',
           resources=dict(download_workers=2, compute_CPU=4, compute_GiB=64, UMAP_threads=1),
           scientific_settings=dict(HVG=1500,PCA=50,Harmony_batch='orig.ident',graph_reduction='harmony',graph_dims=10,graph_k=20,resolution=.5,UMAP_dims=10,UMAP_reduction='installed Seurat default; verify pca',UMAP_neighbors=50,UMAP_min_dist=.5,UMAP_epochs=200),
           QC=dict(nFeature_RNA_gt=200,gene_total_UMI_gt=10,selected_mito_applied=False,selected_ribo_applied=False,doublet_algorithm_present=False),
           cohort_thread='01a1d2ac-b3ae-7830-97c5-7b37319ad80c')
(RUN / 'config.json').write_text(json.dumps(cfg, ensure_ascii=False, indent=2), encoding='utf-8')
shutil.copy2(ROOT/'scripts/luo_tnk_parent_v1/pipeline.R', RUN/'evidence_methods.R')
for name in ('AGENTS.md','PROJECT_CURRENT.md','STATUS.md'):
    shutil.copy2(ROOT/name, RUN/('before_'+name))
manifest = [dict(path=str(p),sha256=sha(p)) for p in [source,metadata,ROOT/'references/403007220014_罗仁飞_学位论文.pdf',ROOT/'scripts/luo_tnk_parent_v1/pipeline.R']]
(RUN/'input_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
text = '''# GSE155512三样本执行设计

用户于2026-11-13授权从作者提供的人源GSE155512.R复跑三个样本，并核查论文、代码、marker与分离。独立队列对话01a1d2ac-b3ae-7830-97c5-7b37319ad80c登记授权，统筹对话为唯一科学执行者。

输入为GSM4705589/RPE004、GSM4705590/RPE005、GSM4705591/RPE006原始UMI矩阵。GEO缓存记录为三位颈动脉内膜切除患者，10x 3′ v3、CellRanger3.1.0/GRCh38。读取文件时核实非负整数、基因与条码唯一性。每文件记录官方地址、HTTP长度、压缩完整性、SHA和输入维度。

按收到脚本实际流程，合并三个样本，以nFeature_RNA>200和基因总UMI>10筛选。selected_mito与selected_ribo虽然生成，但原脚本未用于subset，主复跑保留这一行为。记录其候选数量和QC分布。双细胞检测在此脚本无算法调用，不新增删除规则。

归一化使用当前NormalizeData默认，vst1500HVG、全基因ScaleData、PCA50、Harmony(orig.ident)，Harmony10维/k20建图、Louvain resolution0.5。RunUMAP原调用只给dims1:10、umap-learn、200轮、50邻居、min.dist0.5，缺省reduction在实际环境捕获。预期为PCA而非图的Harmony，需要通过实际接口与RunUMAP参数记录确认。PCA/Harmony的高维证据分别交付。

原作者15基因面板原样展示。另展示图3.11的人源核心marker和项目补充谱系marker，逐基因标注用途。marker用于证据解释，HVG仍由数据选取。FCGR1按原名检索，FCGR1A单列，不静默重命名。论文通用段写2000HVG而此脚本明确1500，分别报告。图3.11原文三队列CD8重聚类与本脚本单队列全组织终点层级不同。

服务器先核资源，复用已验证私有R/Python环境。用合成三文件完整验证矩阵读取、QC、作者上游、UMAP、样本marker导出。预检通过后正式读取研究矩阵。下载两worker各独立partial与日志；科学阶段4CPU/64GiB，UMAP单线程，各阶段顺序运行以免重复加载和BLAS嵌套超配。固定seed20260827属于可重复性适配，作者原seed及历史版本缺失。网络首次失败等待60秒后唯一重试，第二次失败停止并保存证据。

验收包括原作者图、按样本着色、原面板和论文面板、每簇样本贡献/深度/QC、PCA/Harmony高维邻域、多marker及逐样本描述效应。与既有图比较时标清全组织、T/NK、CD8层级。终点为现有脚本全组织聚类及证据交付，新增T/NK或CD8入口另据证据制定。正式图表放独立任务目录。
'''
(REPORT/'设计与参数.md').write_text(text,encoding='utf-8')
print(json.dumps(dict(samples=3,author_sha=sha(source),panel=len(cfg['panel'])),ensure_ascii=False))
