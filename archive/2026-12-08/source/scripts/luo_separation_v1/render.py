"""Render fixed, fully enumerated diagnostic comparisons; never select a winning UMAP."""
from pathlib import Path
import json,hashlib,sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import patheffects,font_manager
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/LUO_SEPARATION_DIAG_v1/run01';D=RUN/'remote'
P=ROOT/'results/LUO_UPSTREAM_RECOMPUTE_v1/run01/remote'
F=ROOT/'results/figures/LUO_SEPARATION_DIAG_v1';T=ROOT/'results/tables/LUO_SEPARATION_DIAG_v1'
R=ROOT/'reports/罗论文分离原因诊断_20261023_v1'
refresh='--refresh-own-draft' in sys.argv
if refresh:
 assert (RUN/'figure_draft01/render.py').exists()
 for item in json.loads((R/'figure_manifest.json').read_text(encoding='utf-8')):assert hashlib.sha256(Path(item['path']).read_bytes()).hexdigest()==item['sha256']
F.mkdir(parents=True,exist_ok=refresh);T.mkdir(parents=True,exist_ok=refresh)
for p in D.glob('*.csv'):(T/p.name).write_bytes(p.read_bytes())
ctx=pd.read_csv(P/'cell_comparison.csv',keep_default_na=False).set_index('barcode',drop=False)
levels=sorted(ctx.new_cluster.unique(),key=lambda x:int(x.split('C')[-1]))
palette=['#356EAF','#DC8B39','#419A87','#B45281','#8B79B2','#A8A235','#68B3C7','#B85B45','#517A50','#BF94B8','#7B6345','#587B9E','#CF9E57']
colors=dict(zip(levels,palette));sources=sorted(ctx.dataset.unique());sourcecolors=dict(zip(sources,palette))
plt.rcParams.update({'font.family':'Microsoft YaHei','font.size':10,'axes.unicode_minus':False,'pdf.fonttype':42,'savefig.facecolor':'white'})
cfg=json.loads((D/'config.json').read_text());ums=pd.read_csv(D/'umap_metrics.csv')
globalm=pd.read_csv(D/'global_highdim_metrics.csv').set_index('space')
within=pd.read_csv(D/'within_group_highdim_metrics.csv');pairs=pd.read_csv(D/'adjacent_pairs.csv')
ms=pd.read_csv(D/'adjacent_marker_summary.csv');genes=pd.read_csv(D/'adjacent_marker_all_genes.csv')
foot='LUO_SEPARATION_DIAG_v1 · 2026-10-23 · 5来源 / 16,323个固定KEEP CD8细胞 / 13个固定簇\nSeurat 5.6.0 / Harmony 2.0.5 / umap-learn 0.5.12 · seed 20260827；sample_batch不等同独立供者'
manifest=[]
def short(x):return x.replace('LUO_V1_','')
def emb(name):return pd.read_csv(D/'embeddings'/f'{name}.csv').set_index('barcode')
def scatter(ax,z,title,field='new_cluster',annotate=True,background=None,limits=None):
 sub=ctx.loc[z.index]; cm=colors if field=='new_cluster' else sourcecolors
 if background is not None:ax.scatter(background.UMAP1,background.UMAP2,c='#ececec',s=1,linewidths=0,rasterized=True)
 order=np.random.default_rng(cfg['seed']).permutation(len(z))
 ax.scatter(z.UMAP1.iloc[order],z.UMAP2.iloc[order],s=2.2,alpha=.7,c=[cm[v] for v in sub[field].iloc[order]],linewidths=0,rasterized=True)
 if annotate:
  for lab in levels:
   a=z.loc[sub.new_cluster==lab]
   if len(a)>=max(5,.005*len(z)):
    x,y=a.median();ax.text(x,y,short(lab),fontsize=8,ha='center',va='center',weight='bold',path_effects=[patheffects.withStroke(linewidth=2.4,foreground='white')])
 ax.set(title=title,xlabel='UMAP 1',ylabel='UMAP 2');ax.set_aspect('equal',adjustable='box');ax.spines[['top','right']].set_visible(False);ax.tick_params(labelsize=8)
 if limits:ax.set_xlim(limits[0]);ax.set_ylim(limits[1])
def finish(fig,name,title,extra='',bottom=.09):
 fig.suptitle(title,fontsize=17,y=.985)
 fig.text(.025,.012,extra+'\n'+foot,fontsize=8.5,va='bottom',color='#424242')
 fig.tight_layout(rect=(0,bottom,1,.95),h_pad=3.2,w_pad=1.6)
 for suffix in ['png','pdf']:
  p=F/f'{name}.{suffix}';fig.savefig(p,dpi=175);manifest.append(dict(name=name,title=title,path=str(p),sha256=hashlib.sha256(p.read_bytes()).hexdigest(),bytes=p.stat().st_size))
 plt.close(fig)

fig,axs=plt.subplots(2,3,figsize=(17,11))
for ax,spec in zip(axs.flat,cfg['umap_runs']):
 row=ums.set_index('id').loc[spec['id']]
 title=f"{('Harmony前 PCA' if spec['space']=='pca' else 'Harmony后')} | n={spec['n_neighbors']}, min.dist={spec['min_dist']}\n2D轮廓系数 {row.cluster_silhouette:.3f}；同簇近邻 {row.same_new_cluster:.1%}"
 scatter(ax,emb(spec['id']),title)
finish(fig,'01_六组固定UMAP对照','六组固定参数：标签和细胞完全相同','各面板独立UMAP坐标，轴等比例；绝对空隙不可跨图直接量比。2D轮廓系数是几何描述，不能用来认定生物学真伪。')

fig,axs=plt.subplots(2,2,figsize=(14,12))
for j,name in enumerate(['PCA_n30_d03','Harmony_n30_d03']):
 scatter(axs[0,j],emb(name),'Harmony前' if j==0 else 'Harmony后')
 scatter(axs[1,j],emb(name),('Harmony前' if j==0 else 'Harmony后')+'：按来源着色','dataset',False)
handles=[plt.Line2D([],[],marker='o',linestyle='',color=sourcecolors[s],label=f'{s} (n={(ctx.dataset==s).sum():,})') for s in sources]
fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.5,.09),ncol=3,frameon=False)
finish(fig,'02_Harmony前后与来源','Harmony前后：外形分开，也可能对应数据来源','两图都使用 n_neighbors=30、min.dist=0.3、cosine、500 epochs；上排固定簇色，下排固定来源色。',bottom=.16)

fig,axs=plt.subplots(1,3,figsize=(17,6))
cols=['same_new_cluster','same_dataset','same_sample_batch'];names=['同簇近邻','同来源近邻','同sample_batch近邻'];x=np.arange(3)
for off,space,c in [(-.18,'pca','#7b8796'),(.18,'harmony','#356EAF')]:
 vals=globalm.loc[space,cols].to_numpy(float)*100;bars=axs[0].bar(x+off,vals,width=.35,color=c,label=space)
 axs[0].bar_label(bars,fmt='%.1f%%',fontsize=8)
axs[0].set_xticks(x,names,rotation=10);axs[0].set_ylim(0,112);axs[0].set_ylabel('30维空间 k20 邻居比例 (%)');axs[0].legend(frameon=False)
g=ums[ums.kind=='global'].iloc[1:];names2=['n30 / d0.3','n30 / d0.1','n30 / d0.0','n15 / d0.3','n50 / d0.3']
for ax,col,label in zip(axs[1:],['cluster_silhouette','cosine_highdim_k20_recall'],['2D轮廓系数','对Harmony cosine k20邻居的保留率']):
 vals=g[col].to_numpy();bars=ax.barh(names2,vals,color=['#356EAF','#419A87','#419A87','#7b8796','#7b8796']);ax.invert_yaxis();ax.set_xlabel(label);ax.set_xlim(0,max(vals)*1.3);ax.bar_label(bars,fmt='%.3f',fontsize=9)
for ax in axs:ax.spines[['top','right']].set_visible(False)
finish(fig,'03_高维与二维指标','指标分开读：高维邻居改变，二维紧致程度也改变','左图欧氏k20；右图cosine k20保留率与二维欧氏轮廓系数。13簇来自Harmony图，不能当作独立真值。',bottom=.18)

base=emb('Harmony_n30_d03');pad=.5;lims=((base.UMAP1.min()-pad,base.UMAP1.max()+pad),(base.UMAP2.min()-pad,base.UMAP2.max()+pad))
fig,axs=plt.subplots(2,3,figsize=(16,10))
for ax,s in zip(axs.flat,sources):
 z=base.loc[ctx.dataset==s];scatter(ax,z,f'{s} | n={len(z):,}',background=base,limits=lims)
axs.flat[-1].axis('off');axs.flat[-1].text(.04,.9,'每个来源使用同一全局坐标。\n灰色：其他来源；彩色：当前来源。\n\nGSE314596占全部细胞81.7%。\n小来源不足以单独验证所有簇。',va='top',fontsize=13)
finish(fig,'04_各来源在共同坐标中的分布','各来源覆盖了哪些簇？','同一坐标、相同坐标范围；未剔除任何来源或平衡下采样。')

fig,axs=plt.subplots(2,2,figsize=(13,11));ds=ums[ums.group_field=='dataset']
for ax,(_,row) in zip(axs.flat,ds.iterrows()):scatter(ax,emb(row.id),f'{row.group} | n={row.n_cells:,}\n来源内单独UMAP；2D轮廓系数 {row.cluster_silhouette:.3f}')
finish(fig,'05_来源内部独立UMAP','每个来源单独嵌入：不经过跨样本Harmony','仅限制同一全局30PC的细胞集合，没有重选HVG/重算PCA。GSE317680仅48细胞，低于预定100细胞门槛未画独立UMAP。')

s=within[within.group_field=='sample_batch'];wide=s.pivot(index='group',columns='space',values='cluster_silhouette');n=s.drop_duplicates('group').set_index('group').n_cells
wide=wide.join(n).sort_index();wide.to_csv(T/'sample_silhouette_paired.csv')
fig,axs=plt.subplots(1,2,figsize=(16,14),gridspec_kw={'width_ratios':[2.3,1]})
for i,(label,row) in enumerate(wide.iterrows()):
 if np.isfinite(row.pca) and np.isfinite(row.harmony):
  axs[0].plot([row.pca,row.harmony],[i,i],color='#c5c9cd',lw=1);axs[0].scatter([row.pca,row.harmony],[i,i],c=['#7b8796','#356EAF'],s=24)
 else:axs[0].text(0,i,'NA',fontsize=8,color='#999999',va='center')
axs[0].set_yticks(range(len(wide)),[f'{x}  n={int(row.n_cells)}' for x,row in wide.iterrows()],fontsize=8);axs[0].invert_yaxis();axs[0].set_xlabel('固定标签在样本内部的30维欧氏轮廓系数');axs[0].set_xlim(-.004,.14)
axs[0].legend(handles=[plt.Line2D([],[],marker='o',linestyle='',color=c,label=l) for c,l in [('#7b8796','PCA'),('#356EAF','Harmony')]],frameon=False)
paired=wide.dropna();axs[1].scatter(paired.pca,paired.harmony,c='#356EAF',s=30);axs[1].plot([0,.14],[0,.14],ls='--',c='#999');axs[1].set(xlim=(0,.14),ylim=(0,.14),xlabel='PCA：Harmony前',ylabel='Harmony后',title=f'可计算的 {len(paired)} 个sample_batch');axs[1].set_aspect('equal')
for ax in axs:ax.spines[['top','right']].set_visible(False)
finish(fig,'06_全部49个样本内部指标','样本内部的分离也有限，并非合并后才相邻','NA：过滤少于5细胞的簇后不足50细胞或不足两簇；单细胞样本无近邻。49个sample_batch不是49个已确认患者。',bottom=.075)

samples=ums[ums.group_field=='sample_batch']
for page in range((len(samples)+7)//8):
 fig,axs=plt.subplots(2,4,figsize=(18,10));part=samples.iloc[page*8:(page+1)*8]
 for ax,(_,row) in zip(axs.flat,part.iterrows()):scatter(ax,emb(row.id),f'{row.group}\nn={row.n_cells:,}；2D轮廓系数 {row.cluster_silhouette:.3f}')
 for ax in list(axs.flat)[len(part):]:ax.axis('off')
 finish(fig,f'07_{page+1:02d}_样本内部独立UMAP',f'样本内部独立UMAP：全部满足预定 n≥200 的样本（{page+1}/4）','固定全局PCA后按sample_batch取子集重嵌入，无跨样本Harmony；不等于每个样本独立重做全套上游流程。')

panel=pd.read_csv(P/'marker_coverage.csv').gene.tolist();a=genes[genes.panel_gene].pivot(index='pair_id',columns='gene',values='median_delta_log2CPM').reindex(index=pairs.pair_id,columns=panel)
passed=genes[genes.panel_gene].pivot(index='pair_id',columns='gene',values='descriptive_filter_pass').reindex(index=pairs.pair_id,columns=panel)
fig,ax=plt.subplots(figsize=(18,7));im=ax.imshow(a.to_numpy(),cmap='RdBu_r',vmin=-3,vmax=3,aspect='auto')
ax.set_xticks(range(len(panel)),panel,rotation=60,ha='right');ax.set_yticks(range(len(pairs)),[f'{p.pair_id} {short(p.cluster_a)}−{short(p.cluster_b)} | {int(ms.set_index("pair_id").loc[p.pair_id,"matched_batches"])}批次' for p in pairs.itertuples()])
for i in range(len(pairs)):
 for j in range(len(panel)):
  if passed.iloc[i,j]:ax.text(j,i,'●',ha='center',va='center',fontsize=6,color='black')
fig.colorbar(im,ax=ax,label='样本配对差值中位数：log2(CPM+1)，A−B；色阶截断±3')
finish(fig,'08_八对相邻簇marker差异','相邻簇并非没有表达差异，但经典状态marker并不总能区分','● 为通过预定描述筛选；不是显著性标记。每批次两簇均≥10细胞；≥3匹配批次、|中位差|≥0.5、同向≥75%、检出率≥10%。',bottom=.17)

co=pd.read_csv(D/'marker_neighbor_coherence.csv').pivot(index='gene',columns='space',values='neighbor_mean_absolute_z_difference').reindex(panel);finite=co.dropna();finite.to_csv(T/'marker_coherence_paired.csv')
fig,axs=plt.subplots(1,2,figsize=(15,10),gridspec_kw={'width_ratios':[1.4,1]})
for i,(name,row) in enumerate(finite.iterrows()):
 axs[0].plot([row.pca,row.harmony],[i,i],color='#aaa');axs[0].scatter([row.pca,row.harmony],[i,i],c=['#7b8796','#356EAF'],s=20)
axs[0].set_yticks(range(len(finite)),finite.index,fontsize=8);axs[0].invert_yaxis();axs[0].set_xlabel('邻居间平均绝对表达差 / 全体细胞基因标准差（越小越一致）')
axs[0].legend(handles=[plt.Line2D([],[],marker='o',linestyle='',color=c,label=l) for c,l in [('#7b8796','PCA'),('#356EAF','Harmony')]],frameon=False)
depth=pd.read_csv(D/'depth_coordinate_association.csv');q=depth[depth.qc=='nFeature_RNA'].pivot(index='dimension',columns='space',values='spearman')
axs[1].plot(q.index,q.pca,marker='.',color='#7b8796',label='PCA');axs[1].plot(q.index,q.harmony,marker='.',color='#356EAF',label='Harmony');axs[1].set(xlabel='维度',ylabel='Spearman相关',title='各维度与nFeature_RNA的关系');axs[1].axhline(0,color='#aaa',lw=.7);axs[1].legend(frameon=False)
finish(fig,'09_marker邻域一致性与测序深度','补充限制：混合增加不自动等于生物学保真','36个非恒定marker可计算（CD4在输入矩阵中全为0，标准差为0记NA）。深度关联不能单独证明样本质量差或Harmony过校正。',bottom=.105)
(R/'figure_manifest.json').write_text(json.dumps(manifest,indent=2,ensure_ascii=False),encoding='utf-8')
print(json.dumps(dict(figures=len(manifest)//2,png_pdf_files=len(manifest),tables=len(list(T.glob('*.csv'))))))
