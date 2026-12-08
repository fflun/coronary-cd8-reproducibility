"""Render every predeclared branch; no visual winner selection."""
from pathlib import Path
import json,hashlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import patheffects
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/LUO_UPSTREAM_SENSITIVITY_v1/run01';D=RUN/'remote'
F=ROOT/'results/figures/LUO_UPSTREAM_SENSITIVITY_v1';T=ROOT/'results/tables/LUO_UPSTREAM_SENSITIVITY_v1'
R=ROOT/'reports/上游PC与SCT_RPCA对照_20261023_v1'
F.mkdir(exist_ok=False);T.mkdir(exist_ok=False)
for p in D.glob('*.csv'):(T/p.name).write_bytes(p.read_bytes())
for p in D.glob('*.csv.gz'):(T/p.name).write_bytes(p.read_bytes())
plt.rcParams.update({'font.family':'Microsoft YaHei','font.size':10,'axes.unicode_minus':False,'pdf.fonttype':42,'savefig.facecolor':'white'})
ctx=pd.read_csv(D/'cell_context.csv',keep_default_na=False)
cfg=json.loads((D/'config.json').read_text())
ids=pd.read_csv(D/'branch_summary.csv').branch.tolist()
titles=['原Harmony 30','重算Harmony 30','Harmony 40','Harmony 50','来源Harmony 30','LN＋来源RPCA 30','SCT＋来源RPCA 30','SCT＋来源RPCA 40','SCT＋来源RPCA 50']
short=dict(zip(ids,titles))
labels={k:pd.read_csv(D/'labels'/f'{k}.csv').cluster.to_numpy() for k in ids}
embs={k:pd.read_csv(D/'embeddings'/f'{k}.csv') for k in ids}
g=pd.read_csv(D/'global_metrics.csv').set_index('branch').loc[ids]
u=pd.read_csv(D/'umap_metrics.csv').set_index('branch').loc[ids]
within=pd.read_csv(D/'within_group_metrics.csv')
agreement=pd.read_csv(D/'marker_sample_profile_agreement.csv')
coh=pd.read_csv(D/'marker_coherence.csv')
support=pd.read_csv(D/'cluster_support.csv')
ms=pd.read_csv(D/'marker_cluster_summary.csv')
levels=sorted(ctx.new_cluster.unique(),key=lambda x:int(x.split('C')[-1]))
palette=['#356EAF','#DC8B39','#419A87','#B45281','#8B79B2','#A8A235','#68B3C7','#B85B45','#517A50','#BF94B8','#7B6345','#587B9E','#CF9E57']
oldcolors=dict(zip(levels,palette));sources=sorted(ctx.dataset.unique());sourcecolors=dict(zip(sources,palette))
foot='LUO_UPSTREAM_SENSITIVITY_v1 · 2026-10-23 · 16,323固定细胞 / 5来源 / 49 sample_batch（非49位供者）\nSeurat 5.6.0 / Harmony 2.0.5 / umap-learn 0.5.12；种子20260827；SCT/RPCA锚点固定30维，下游30/40/50维'
manifest=[]
def finish(fig,name,title,note='',bottom=.095):
 fig.suptitle(title,fontsize=18,y=.99)
 fig.text(.02,.012,note+'\n'+foot,fontsize=8.5,va='bottom',color='#444')
 fig.tight_layout(rect=(0,bottom,1,.96),h_pad=2.5,w_pad=1.6)
 for ext in ['png','pdf']:
  p=F/f'{name}.{ext}';fig.savefig(p,dpi=170);manifest.append(dict(name=name,title=title,path=str(p),sha256=hashlib.sha256(p.read_bytes()).hexdigest(),bytes=p.stat().st_size))
 plt.close(fig)
def scatter(ax,k,mode):
 z=embs[k];order=np.random.default_rng(cfg['seed']).permutation(len(z))
 arr=ctx.new_cluster.to_numpy() if mode=='old' else ctx.dataset.to_numpy() if mode=='source' else labels[k]
 lev=sorted(set(arr),key=lambda v:int(v.split('C')[-1])) if mode!='source' else sources
 colors=oldcolors if mode=='old' else sourcecolors if mode=='source' else dict(zip(lev,plt.colormaps['tab20'](np.linspace(0,1,len(lev)))))
 ax.scatter(z.UMAP1.iloc[order],z.UMAP2.iloc[order],c=[colors[a] for a in arr[order]],s=1.8,alpha=.72,linewidths=0,rasterized=True)
 if mode!='source':
  for cl in lev:
   zz=z.loc[arr==cl,['UMAP1','UMAP2']];x,y=zz.median()
   ax.text(x,y,cl.replace('LUO_V1_',''),fontsize=8,ha='center',weight='bold',path_effects=[patheffects.withStroke(linewidth=2.3,foreground='white')])
 ax.set(title=f'{short[k]} | {g.loc[k,"new_clusters"]:.0f}簇',xlabel='UMAP 1',ylabel='UMAP 2')
 ax.set_aspect('equal',adjustable='box');ax.spines[['top','right']].set_visible(False)
for mode,name,title in [('old','01_相同旧簇着色','九组上游对照：相同细胞、相同旧标签着色'),('source','02_数据来源着色','九组上游对照：查看空隙是否对应数据来源'),('new','03_各分支新簇着色','九组新聚类：簇编号只在各自面板内有效')]:
 fig,axs=plt.subplots(3,3,figsize=(17,17))
 for ax,k in zip(axs.flat,ids):scatter(ax,k,mode)
 bottom=.11 if mode=='source' else .085
 if mode=='source':
  handles=[plt.Line2D([],[],marker='o',linestyle='',color=sourcecolors[s],label=f'{s} (n={(ctx.dataset==s).sum():,})') for s in sources]
  fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.5,.07),ncol=3,frameon=False)
 finish(fig,name,title,'UMAP均为cosine / n_neighbors=30 / min.dist=.3 / 500 epochs；每图坐标独立，空隙不能直接作为生物学验证。',bottom)

summary=g.copy()
summary['umap_silhouette_original']=u.silhouette_original_labels
summary['umap_neighbor_retention']=u.cosine_highdim_neighbor_retention
summary['sample_profile_median']=agreement.groupby('branch').leave_one_batch_out_profile_spearman.median()
summary['RNA_neighbor_difference']=coh[coh.kind=='RNA_marker'].groupby('branch').mean_neighbor_absolute_z_difference.mean()
summary['median_within_batch_original_silhouette']=within[within.group_field=='sample_batch'].groupby('branch').silhouette_original_labels.median()
summary['clusters_source_ge90pct']=support.assign(dominated=support.max_source_fraction>=.9).groupby('branch').dominated.sum()
summary['clusters_marker_testable']=ms.assign(testable=ms.matched_batches>=3).groupby('branch').testable.sum()
summary['clusters_panel_positive']=ms.assign(has_panel=(ms.positive_panel>0)&(ms.matched_batches>=3)).groupby('branch').has_panel.sum()
summary.to_csv(T/'branch_summary_metrics.csv')
fig,axs=plt.subplots(2,3,figsize=(18,12))
specs=[('silhouette_original_labels','固定原标签：高维轮廓系数',False),('same_dataset','高维同来源近邻比例',True),('same_sample_batch','高维同样本批次近邻比例',True),('sample_profile_median','marker效应跨批次一致性中位数',False),('RNA_neighbor_difference','RNA marker邻域差异（小=更一致）',False),('umap_neighbor_retention','UMAP保留高维近邻比例',True)]
for ax,(col,title,pct) in zip(axs.flat,specs):
 vals=summary[col].to_numpy(float)*(100 if pct else 1)
 bars=ax.barh(titles,vals,color=['#667587']+['#356EAF']*3+['#8B79B2']+['#DC8B39']+['#419A87']*3)
 ax.invert_yaxis();ax.set_title(title);ax.bar_label(bars,fmt='%.1f%%' if pct else '%.3f',fontsize=8);ax.set_xlim(min(0,np.nanmin(vals)*1.2),np.nanmax(vals)*1.25);ax.spines[['top','right']].set_visible(False)
finish(fig,'04_多角度指标','不能只看是否分开：几何、来源结构和marker同时读','同来源/同批次比例越低并非无条件越好；旧标签源于原Harmony，有选择偏向。marker一致性为描述性批次指标。',.12)

batch=within[within.group_field=='sample_batch'].pivot(index='group',columns='branch',values='silhouette_original_labels').reindex(columns=ids)
meta=ctx.groupby('sample_batch').agg(dataset=('dataset','first'),cells=('barcode','size'))
batch=batch.loc[meta.sort_values(['dataset','cells'],ascending=[True,False]).index]
delta=batch.subtract(batch.iloc[:,0],axis=0)
delta.to_csv(T/'within_batch_silhouette_change.csv')
fig,ax=plt.subplots(figsize=(14,17));cmap=plt.colormaps['RdBu'].copy();cmap.set_bad('#dddddd')
lim=max(.04,float(np.nanmax(np.abs(delta.to_numpy()))))
im=ax.imshow(delta,aspect='auto',cmap=cmap,vmin=-lim,vmax=lim)
ax.set_xticks(range(9),titles,rotation=30,ha='right');ax.set_yticks(range(len(batch)),[f'{s} | n={meta.loc[s,"cells"]}' for s in batch.index],fontsize=8)
fig.colorbar(im,ax=ax,pad=.02,label='组内旧标签轮廓系数 − 原Harmony值')
finish(fig,'05_样本内部一致性','49个批次逐个检查：灰色代表样本太小等原因不可评估','每个批次取对应全局空间的子集；不是逐批次重新拟合。所有细胞保留；NA不当成零或失败。',.12)

panel=['TCF7','LEF1','SELL','CCR7','IL7R','NKG7','GZMK','GZMB','CCL5','PRF1','PDCD1','TOX','LAG3','MKI67','ISG15','HLA-DRA','TRDC','LYZ']
allfx=pd.read_csv(D/'all_gene_cluster_sample_effects.csv.gz')
paneldata=allfx[allfx.gene.isin(panel)].copy();paneldata.to_csv(T/'selected_marker_cluster_effects.csv',index=False)
fig,axs=plt.subplots(3,3,figsize=(19,18))
for ax,k in zip(axs.flat,ids):
 tb=paneldata[paneldata.branch==k];cl=sorted(set(labels[k]),key=lambda v:int(v.split('C')[-1]))
 p=tb.pivot(index='cluster',columns='gene',values='median_log2CPM_difference').reindex(index=cl,columns=panel)
 ok=tb.pivot(index='cluster',columns='gene',values='positive_consistent').reindex(index=cl,columns=panel).fillna(False).to_numpy(bool)
 im=ax.imshow(p,aspect='auto',cmap='RdBu_r',vmin=-3,vmax=3)
 yy,xx=np.where(ok);ax.scatter(xx,yy,s=8,color='black')
 ax.set_xticks(range(len(panel)),panel,rotation=90,fontsize=8);ax.set_yticks(range(len(cl)),[x.replace('LUO_V1_','') for x in cl],fontsize=8);ax.set_title(short[k])
fig.subplots_adjust(right=.91);cax=fig.add_axes([.935,.3,.012,.4]);fig.colorbar(im,cax=cax,label='同批次簇−其余细胞 log2(CPM+1)差的中位数')
# Keep colorbar out of tight_layout's managed region.
fig.suptitle('原始RNA marker：保留方向、效应和跨批次支持',fontsize=18,y=.99)
fig.text(.02,.012,'黑点：≥3批次、≥75%正向、中位差≥.5、目标簇检出≥10%；无p值；18个展示基因，完整45面板及全基因表另存。\n'+foot,fontsize=8.5)
fig.subplots_adjust(left=.06,right=.91,bottom=.14,top=.94,hspace=.45,wspace=.25)
for ext in ['png','pdf']:
 p=F/f'06_marker跨批次效应.{ext}';fig.savefig(p,dpi=170);manifest.append(dict(name='06_marker跨批次效应',title='原始RNA marker跨批次效应',path=str(p),sha256=hashlib.sha256(p.read_bytes()).hexdigest(),bytes=p.stat().st_size))
plt.close(fig)
(R/'figure_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
print(summary[['new_clusters','silhouette_original_labels','same_dataset','same_sample_batch','sample_profile_median','RNA_neighbor_difference','clusters_source_ge90pct','clusters_panel_positive']].round(4).to_string())
