"""Inspect author outputs, sample support, and their high-dimensional geometry."""
from pathlib import Path
import hashlib
import itertools
import json
import os
import sys
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'results/LUO_SINGLE_COHORT_v1/run01/local_site'))
os.environ.setdefault('OMP_NUM_THREADS','4')
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
from sklearn.metrics import silhouette_samples
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

RUN = ROOT/'results/LUO_GSE155512_AUTHOR_v1/run01'
EXPORTS = RUN/'exports'
TABLES = ROOT/'results/tables/LUO_GSE155512_AUTHOR_v1'
FIGURES = ROOT/'results/figures/LUO_GSE155512_AUTHOR_v1'
for folder in [TABLES,FIGURES]:
    folder.mkdir(parents=True,exist_ok=True)

def read(path):
    frame = pd.read_csv(path).set_index('barcode')
    assert frame.index.is_unique
    return frame

def knn(values,k=20):
    k = min(k,len(values)-1)
    candidates = cKDTree(values).query(values,k=k+1,workers=4)[1]
    return np.stack([row[row!=i][:k] for i,row in enumerate(candidates)])

test = np.random.default_rng(17).normal(size=(65,10))
distance = ((test[:,None]-test[None,:])**2).sum(2)
np.fill_diagonal(distance,np.inf)
assert np.array_equal(knn(test),distance.argsort(1)[:,:20])
(RUN/'diagnostic_preflight.json').write_text(json.dumps(dict(status='PASS',synthetic_only=True,real_data_read=False)))
assert json.loads((EXPORTS/'done.json').read_text())['status']=='COMPLETE'
cfg = json.loads((RUN/'config.json').read_text(encoding='utf-8'))
embedding = read(EXPORTS/'embedding.csv')
md = read(EXPORTS/'metadata.csv').loc[embedding.index]
raw = read(EXPORTS/'marker_counts.csv.gz').loc[embedding.index]
labels = embedding.cluster.astype(str)
samples = (md.orig_ident.astype(str) if 'orig_ident' in md else md['orig.ident'].astype(str)).str.zfill(3)
qc = read(EXPORTS/'cell_QC_flow.csv')
assert set(samples)=={'004','005','006'}
spaces = {'PCA10':read(EXPORTS/'PCA50.csv').loc[embedding.index].iloc[:,:10].to_numpy(),
          'Harmony10':read(EXPORTS/'Harmony50.csv').loc[embedding.index].iloc[:,:10].to_numpy(),
          'UMAP_PCA10':embedding.iloc[:,1:3].to_numpy()}
assert all(np.isfinite(value).all() for value in spaces.values())
summary_rows = []
depth_rows = []
neighbors = {}
label_array = labels.to_numpy()
sample_array = samples.to_numpy()
for name,values in spaces.items():
    index = knn(values)
    neighbors[name] = index
    summary_rows.append(dict(space=name,cells=len(values),clusters=labels.nunique(),same_cluster_neighbor_fraction=float((label_array[index]==label_array[:,None]).mean()),same_sample_neighbor_fraction=float((sample_array[index]==sample_array[:,None]).mean())))
    depth = np.log1p(md.nCount_RNA.to_numpy())
    depth_rows.append(dict(space=name,max_abs_depth_rho=float(max(abs(spearmanr(values[:,j],depth).statistic) for j in range(values.shape[1])))))
pd.DataFrame(summary_rows).to_csv(TABLES/'space_neighbor_summary.csv',index=False)
pd.DataFrame(depth_rows).to_csv(TABLES/'depth_association.csv',index=False)
overlap = float(np.mean([len(set(a)&set(b))/20 for a,b in zip(neighbors['PCA10'],neighbors['Harmony10'])]))
composition = []
for cluster in sorted(labels.unique(),key=int):
    group = md[labels==cluster]
    numbers = samples[labels==cluster].value_counts()
    composition.append(dict(cluster=cluster,cells=len(group),samples_ge10=int((numbers>=10).sum()),largest_sample=numbers.index[0],largest_sample_fraction=numbers.iloc[0]/len(group),median_UMI=group.nCount_RNA.median(),median_genes=group.nFeature_RNA.median(),median_mito=group.percent_mito.median()))
composition = pd.DataFrame(composition)
composition.to_csv(TABLES/'cluster_sample_QC.csv',index=False)
pd.crosstab(labels,samples).to_csv(TABLES/'cluster_by_sample.csv')
qc['sample'] = qc['orig.ident'].astype(str).str.zfill(3)
flow = qc.groupby('sample').agg(input_cells=('kept_author','size'),kept_cells=('kept_author','sum'),median_genes=('nFeature_RNA','median'),median_mito=('percent_mito','median'))
flow['excluded_cells'] = flow.input_cells-flow.kept_cells
flow.to_csv(TABLES/'sample_QC_flow.csv')
marker = pd.read_csv(EXPORTS/'author_panel_markers.csv')
marker.to_csv(TABLES/'sample_marker_evidence.csv',index=False)
contract = []
for group,key in [('author_15','author_panel'),('paper_human_3.11','paper_3_11_panel'),('project_supplement','supplementary_panel')]:
    for gene in cfg[key]:
        contract.append(dict(group=group,gene=gene,present=gene in raw,in_HVG=gene in set(pd.read_csv(EXPORTS/'HVG.csv').gene)))
pd.DataFrame(contract).to_csv(TABLES/'marker_provenance_coverage.csv',index=False)
# Check the existing R sample aggregation on marker genes relevant to the decision.
sample_evidence = pd.read_csv(EXPORTS/'author_panel_by_sample.csv.gz')
checks = 0
for row in sample_evidence[sample_evidence.gene.isin(['TCF7','CD3E','CD8A','ACTA2','CD79A'])].itertuples():
    selected = (labels==str(row.cluster)) & (samples==str(row.sample_batch).zfill(3))
    rest = (samples==str(row.sample_batch).zfill(3)) & ~selected
    effect = np.log2(1+raw.loc[selected,row.gene].sum()/raw.loc[selected,'library_size'].sum()*1e6)-np.log2(1+raw.loc[rest,row.gene].sum()/raw.loc[rest,'library_size'].sum()*1e6)
    assert abs(effect-row.delta)<1e-8,(row.cluster,row.gene)
    checks += 1

plt.rcParams.update({'font.family':'Microsoft YaHei','axes.unicode_minus':False,'font.size':10})
xy = spaces['UMAP_PCA10']
order = np.random.default_rng(cfg['seed']).permutation(len(xy))

def finish(figure,name):
    figure.text(.01,-.025,'GSE155512 · GSM4705589/90/91 · author whole-tissue endpoint · LUO_GSE155512_AUTHOR_v1 · 2026-11-13',fontsize=7,color='#555555')
    figure.savefig(FIGURES/(name+'.png'),dpi=170,bbox_inches='tight')
    figure.savefig(FIGURES/(name+'.pdf'),bbox_inches='tight')
    plt.close(figure)

def categories(axis,values,categories,title):
    colors = plt.get_cmap('tab20').colors
    palette = {key:colors[i%20] for i,key in enumerate(categories)}
    axis.scatter(xy[order,0],xy[order,1],s=3,c=[palette[value] for value in values[order]],alpha=.7,rasterized=True)
    for category in categories:
        axis.scatter([],[],s=12,c=[palette[category]],label=category)
    axis.set_title(title)
    axis.set_xlabel('UMAP1');axis.set_ylabel('UMAP2')
    axis.set_xticks([]);axis.set_yticks([])
    axis.set_aspect('equal',adjustable='datalim')

fig,axes = plt.subplots(1,2,figsize=(13,6))
categories(axes[0],label_array,sorted(labels.unique(),key=int),f'作者调用复跑 · {len(xy):,}细胞 / {labels.nunique()}簇')
for cluster in sorted(labels.unique(),key=int):
    center = np.median(xy[label_array==cluster],axis=0)
    axes[0].text(*center,str(cluster),ha='center',fontsize=9,bbox=dict(fc='white',alpha=.7,ec='none',pad=1))
categories(axes[1],sample_array,['004','005','006'],'三个患者样本贡献')
axes[1].legend(loc='upper left',bbox_to_anchor=(1.01,1))
fig.suptitle('图使用PCA10的UMAP坐标，颜色簇来自Harmony10邻居图',fontsize=13)
fig.tight_layout();finish(fig,'01_作者聚类与三样本')

fig,axes = plt.subplots(1,3,figsize=(15,5))
for axis,sample in zip(axes,['004','005','006']):
    categories(axis,label_array,sorted(labels.unique(),key=int),'同一合并坐标 · RPE'+sample)
    selected = sample_array==sample
    axis.collections[0].set_alpha(.10)
    palette = {key:plt.get_cmap('tab20').colors[i%20] for i,key in enumerate(sorted(labels.unique(),key=int))}
    selected_order = order[selected[order]]
    axis.scatter(xy[selected_order,0],xy[selected_order,1],s=4,c=[palette[value] for value in label_array[selected_order]],rasterized=True)
fig.tight_layout();finish(fig,'02_样本分面')

def features(genes,name,title):
    genes = [gene for gene in genes if gene in raw]
    columns = 5
    rows = int(np.ceil(len(genes)/columns))
    fig,axes = plt.subplots(rows,columns,figsize=(16,rows*3.2),squeeze=False)
    for axis,gene in zip(axes.flat,genes):
        values = np.log1p(raw[gene].to_numpy()/raw.library_size.to_numpy()*1e4)
        valid = np.ones(len(values),dtype=bool) if 'available_samples' not in globals() else samples.isin(available_samples[gene]).to_numpy()
        if not valid.all():axis.scatter(xy[~valid,0],xy[~valid,1],s=3,color='#cccccc',rasterized=True)
        positions = np.flatnonzero(valid)[np.argsort(values[valid])]
        artist = axis.scatter(xy[positions,0],xy[positions,1],s=3,c=values[positions],cmap='viridis',rasterized=True)
        axis.set_title(gene);axis.set_xticks([]);axis.set_yticks([]);axis.set_aspect('equal',adjustable='datalim')
        fig.colorbar(artist,ax=axis,shrink=.65,pad=.02)
    for axis in list(axes.flat)[len(genes):]:axis.set_visible(False)
    fig.suptitle(title+' · RNA log1p(CP10k) · 灰色=原样本矩阵无该基因行');fig.tight_layout();finish(fig,name)

features(cfg['author_panel'],'03_作者原marker','收到脚本的原15基因面板，缺失基因见清单')
features(list(dict.fromkeys(cfg['paper_3_11_panel']+['CD3E','CD8A','CD8B','LEF1','IL7R'])),'04_论文人源与CD8证据','人颈动脉图3.11定义及单列补充基因')
genes = ['CD3E','CD8A','CD8B','CD4','NKG7','KLRD1','TRDC','TCF7','CCR7','SELL','CD44','GZMK','GZMB','PRF1','CD79A','MS4A1','LST1','LYZ','ACTA2','MYH11','PECAM1','VWF','COL1A1','DCN','MKI67']
fig,axis = plt.subplots(figsize=(16,max(6,labels.nunique()*.34)))
clusters = sorted(labels.unique(),key=int)
for y,cluster in enumerate(clusters):
    evidence = marker[marker.cluster.astype(str)==cluster].set_index('gene')
    for x,gene in enumerate(genes):
        if gene in evidence.index:
            row = evidence.loc[gene]
            if pd.notna(row.median_delta):
                artist = axis.scatter(x,y,s=110*row.pct_detected,c=[row.median_delta],vmin=-4,vmax=4,cmap='coolwarm',edgecolors='black' if row.descriptive_positive else 'none',linewidths=.6)
            else:axis.scatter(x,y,marker='x',s=12,color='#999999')
axis.set_xticks(range(len(genes)),genes,rotation=70,ha='right');axis.set_yticks(range(len(clusters)),clusters);axis.invert_yaxis()
axis.set_title('多marker样本内支持 · 点面积=检出率 · 黑边=三样本描述标准 · ×=不可评估')
fig.subplots_adjust(bottom=.22,right=.88);cax=fig.add_axes([.91,.3,.012,.45]);fig.colorbar(artist,cax=cax,label='样本内log2(CPM+1)差值中位数')
finish(fig,'05_谱系与样本marker支持')

fig,axes = plt.subplots(1,2,figsize=(12,5))
for axis,field,title in [(axes[0],'nCount_RNA','RNA UMI深度（log1p）'),(axes[1],'percent_mito','线粒体比例%')]:
    values = np.log1p(md[field]) if field=='nCount_RNA' else md[field]
    artist = axis.scatter(xy[order,0],xy[order,1],s=3,c=values.iloc[order],cmap='viridis',rasterized=True)
    fig.colorbar(artist,ax=axis,shrink=.7);axis.set_title(title);axis.set_xticks([]);axis.set_yticks([]);axis.set_aspect('equal',adjustable='datalim')
fig.tight_layout();finish(fig,'06_QC空间分布')
result = dict(cells=len(md),clusters=int(labels.nunique()),sample_counts=samples.value_counts().to_dict(),PCA_Harmony_k20_overlap=overlap,local_R_marker_checks=checks,actual_UMAP_reduction=json.loads((EXPORTS/'actual_UMAP_params.json').read_text())['reduction'],figures=6)
(RUN/'assessment.json').write_text(json.dumps(result,indent=2))
print(json.dumps(result,indent=2))
