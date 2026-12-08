from pathlib import Path
import pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
root=Path(__file__).resolve().parents[2]; task='LUO_SIZE_MAPS_v1'
run=root/'results'/task/'run01'; fig=root/'results/figures'/task;tab=root/'results/tables'/task
fig.mkdir(parents=True,exist_ok=True)
plt.rcParams['font.sans-serif']=['Microsoft YaHei','SimHei','DejaVu Sans'];plt.rcParams['axes.unicode_minus']=False
colors=plt.get_cmap('tab20').colors
maps=pd.read_csv(run/'maps.csv.gz')
def plot(ax,d,lab,palette,title,idtext=False):
    d=d.sample(frac=1,random_state=123)
    ax.scatter(d.x,d.y,c=d[lab].map(palette),s=3,alpha=.72,linewidths=0,rasterized=True)
    if idtext:
        for k,v in d.groupby(lab):
            if len(v)<12:continue
            xy=v[['x','y']].median()
            ax.text(xy.x,xy.y,str(k),ha='center',fontsize=7,bbox=dict(facecolor='white',edgecolor='none',alpha=.72,pad=.4))
    ax.set_aspect('equal');ax.set_xticks([]);ax.set_yticks([]);ax.set_title(title,fontsize=12)
def legend(f,pal,n):
    f.legend([Line2D([],[],marker='o',markersize=5,linestyle='',color=c) for c in pal.values()],list(pal),loc='lower center',ncol=n,frameon=False,fontsize=8)
p={f'C{i}':colors[i] for i in range(13)}
f,axes=plt.subplots(2,3,figsize=(12.6,8.4))
for ax,(n,method,title) in zip(axes.flat,[(15681,'UMAP','15,681 个 · 重画 UMAP'),(4000,'UMAP','4,000 个 · 重画 UMAP'),(1000,'UMAP','1,000 个 · 重画 UMAP'),(4000,'original_map_fewer_points','4,000 个 · 只减少原图上的点'),(4000,'tSNE','同样 4,000 个 · t-SNE'),(4000,'Harmony1_2','同样 4,000 个 · 前两个 Harmony 维度')]):
    d=maps[(maps.n==n)&(maps.method==method)];assert len(d)==n;plot(ax,d,'old_cluster',p,title)
f.suptitle('减少细胞数与更换画法的对照　｜　五个血管队列，颜色固定为原 H30 簇')
legend(f,p,13);f.subplots_adjust(left=.025,right=.985,top=.91,bottom=.075,hspace=.26,wspace=.08);f.savefig(fig/'01_size_method.png',dpi=160);plt.close(f)
ext=root/'results/HUMAN_CD8_GSE196943_VALIDATION_01_v1/R3/remote'
m=pd.read_csv(ext/'cd8/cell_metadata.csv.gz').rename(columns={'UMAP1':'x','UMAP2':'y'});assert len(m)==9380 and m.patient.nunique()==10 and not m.known_Wirka_shared_expression.any()
f,axes=plt.subplots(1,3,figsize=(14,4.8))
for ax,lab,title in zip(axes.flat,['cluster','patient','assay'],['聚类编号','患者编号','10x 化学版本']):
    m[lab]=m[lab].astype(str);pal={k:colors[i] for i,k in enumerate(sorted(m[lab].unique()))}
    plot(ax,m,lab,pal,title,True)
f.suptitle('另一队列 GSE196943　｜　同一张 UMAP，9,380 个作者标注 CD8 的细胞，10 位患者')
f.text(.5,.018,'已排除已知重叠患者 H/I；无 Harmony；各面板颜色只在本面板内有含义。R3 已有坐标，v1。',ha='center',fontsize=9)
f.tight_layout(rect=(0,.065,1,.93));f.savefig(fig/'02_other_GSE.png',dpi=160);plt.close(f)
# Improve readability on the unchanged original embedding by showing interpretable layers and batch-level paired expression.
d=pd.read_csv(root/'results/LUO_CD4_BOUNDARY_v1/run01/exports/refit.csv').set_index('barcode')
mm=pd.read_csv(root/'results/LUO_UPSTREAM_RECOMPUTE_v1/run01/remote/cell_comparison.csv').set_index('barcode').loc[d.index]
d=d.rename(columns={d.columns[1]:'x',d.columns[2]:'y'})
layers={'C7':'C7 记忆归巢候选','C9':'C9 记忆伴效应边界','C8':'C8 强细胞毒','C11':'C11 增殖程序','C12':'C12 干扰素程序','C4':'C4/C10 待定','C10':'C4/C10 待定'}
d['state']=mm.new_cluster.str.replace('LUO_V1_','',regex=False).map(layers).fillna('其余效应相关簇')
pal=dict(zip(['其余效应相关簇','C4/C10 待定','C7 记忆归巢候选','C9 记忆伴效应边界','C8 强细胞毒','C11 增殖程序','C12 干扰素程序'],['#aab7c4','#d3ced0','#006f63','#d88226','#3e5da8','#af4268','#8675a8']))
f,axes=plt.subplots(1,2,figsize=(12,5.7));plot(axes[0],d,'state',pal,'主要状态预览 · 同一套 15,681 个细胞')
delta=pd.read_csv(root/'results/tables/LUO_CD4_BOUNDARY_v1/C7_C9_by_sample.csv').set_index('sample_batch')
g=['TCF7','LEF1','CCR7','SELL','GZMK','NKG7'];ax=axes[1];rng=np.random.default_rng(2)
for i,gene in enumerate(g):
    v=delta[gene];ax.scatter(i+rng.uniform(-.12,.12,len(v)),v,s=18,c=np.where(v>0,'#006f63','#d88226'),alpha=.85);ax.plot([i-.19,i+.19],[v.median()]*2,'k-',lw=1.6)
ax.axhline(0,color='.65',lw=1);ax.set_xticks(np.arange(len(g)),g);ax.set_ylabel('C7 减 C9，log2(CPM + 1)');ax.set_title('12 个同批次配对 · 每个点代表一个批次')
f.suptitle('C7 和 C9 的区分证据　｜　左：原标签映射到重跑坐标　右：GSE314596 原始计数聚合')
legend(f,pal,4);f.tight_layout(rect=(0,.12,1,.94));f.savefig(fig/'03_states.png',dpi=180);plt.close(f)

z=pd.read_csv(run/'fit4000.csv').set_index('barcode');b=pd.read_csv(root/'results/LUO_CD4_BOUNDARY_v1/run01/exports/refit.csv').set_index('barcode').loc[z.index]
labels=mm.loc[z.index,'new_cluster'].str.removeprefix('LUO_V1_');f,axes=plt.subplots(1,3,figsize=(13,4.7))
for ax,src,col,title in [(axes[0],b,labels,'全量拟合 · 取出同 4,000 个'),(axes[1],z,labels,'从 counts 重跑 · 原簇着色'),(axes[2],z,z.cluster.str.replace('LUO_V1_C','R',regex=False),'从 counts 重跑 · 新簇编号')]:
    pane=src.iloc[:,1:3].copy();pane.columns=['x','y'];pane['label']=col
    pal={k:colors[int(k[1:])] for k in pane.label.unique()};plot(ax,pane,'label',pal,title,True)
f.suptitle('同一批条码 · 从标准化、高变基因、PCA、Harmony 到聚类和 UMAP 全部重算')
f.text(.5,.035,'5 个队列按样本批次与原簇分层抽样；C 为旧编号，R 为本次拟合编号，各图坐标方向独立。',ha='center',fontsize=10)
f.subplots_adjust(left=.02,right=.98,bottom=.1,top=.85,wspace=.11);f.savefig(fig/'04_refit4000.png',dpi=170);plt.close(f)
