"""Create reproducible scientific comparison figures from collected exports."""
from pathlib import Path
import json,hashlib,csv,sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager,patheffects
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/LUO_UPSTREAM_RECOMPUTE_v1/run01'
DATA=RUN/'remote'
FIG=ROOT/'results/figures/LUO_UPSTREAM_RECOMPUTE_v1'
TABLE=ROOT/'results/tables/LUO_UPSTREAM_RECOMPUTE_v1'
REPORT=ROOT/'reports/罗论文独立重算_20261023_v1'
refresh='--refresh-own-draft' in sys.argv
if refresh:
 assert (RUN/'figure_draft01/render_comparison.py').exists()
 for item in json.loads((REPORT/'figure_manifest.json').read_text(encoding='utf-8')):
  assert hashlib.sha256(Path(item['path']).read_bytes()).hexdigest()==item['sha256']
FIG.mkdir(parents=True,exist_ok=refresh);TABLE.mkdir(parents=True,exist_ok=refresh)
for p in DATA.glob('*.csv'):
 if p.name not in ['cell_marker_expression.csv']:(TABLE/p.name).write_bytes(p.read_bytes())
font='Microsoft YaHei' if any(f.name=='Microsoft YaHei' for f in font_manager.fontManager.ttflist) else 'DejaVu Sans'
plt.rcParams.update({'font.family':font,'font.size':11,'axes.unicode_minus':False,'pdf.fonttype':42,'savefig.facecolor':'white'})
ctx=pd.read_csv(DATA/'cell_comparison.csv',keep_default_na=False)
ou=pd.read_csv(DATA/'old_umap_coordinates.csv');nu=pd.read_csv(DATA/'new_umap_coordinates.csv')
assert ctx.barcode.equals(ou.barcode) and ctx.barcode.equals(nu.barcode)
xy=[ou[['UMAP1','UMAP2']].to_numpy(),nu[['UMAP1','UMAP2']].to_numpy()]
metrics=json.loads((DATA/'comparison_metrics.json').read_text());complete=json.loads((DATA/'numeric_complete.json').read_text())
palette=['#356EAF','#DC8B39','#419A87','#B45281','#8B79B2','#A8A235','#68B3C7','#B85B45','#517A50','#BF94B8','#7B6345','#587B9E','#CF9E57','#98847C','#D47089','#797D3E','#2E979B','#AA6775','#7378B5','#B8A377','#7EAC8E','#937150','#56949E','#BC6B3D']
old_levels=sorted(ctx.working_cluster.unique(),key=lambda x:int(x.rsplit('_',1)[1]))
new_levels=sorted(ctx.new_cluster.unique(),key=lambda x:int(x.split('C')[-1]))
assert len(new_levels)<=len(palette)
oldmap=dict(zip(old_levels,palette));newmap=dict(zip(new_levels,palette))
order=np.random.default_rng(20260827).permutation(len(ctx))
def scatter(ax,coords,labels,colors,title,annotate=True):
 ax.scatter(coords[order,0],coords[order,1],s=2,alpha=.65,c=[colors[v] for v in labels.iloc[order]],linewidths=0,rasterized=True)
 if annotate:
  for level in colors:
   mask=labels.to_numpy()==level
   if mask.any():
    loc=np.median(coords[mask],axis=0);txt=level.replace('SNN_WORK_','旧').replace('LUO_V1_C','新')
    offsets={}
    if labels.name=='working_cluster':
     offsets={'SNN_WORK_10':(-15,10),'SNN_WORK_14':(15,-8)} if coords is xy[0] else {'SNN_WORK_10':(0,-10),'SNN_WORK_13':(15,4),'SNN_WORK_14':(-10,14)}
    delta=offsets.get(level,(0,0))
    ax.annotate(txt,xy=loc,xytext=delta,textcoords='offset points',fontsize=10,weight='bold',ha='center',va='center',path_effects=[patheffects.withStroke(linewidth=2.5,foreground='white')],arrowprops=dict(arrowstyle='-',color='#555555',linewidth=.5) if delta!=(0,0) else None)
 ax.set(title=title,xlabel='UMAP 1',ylabel='UMAP 2');ax.set_aspect('equal',adjustable='box');ax.spines[['top','right']].set_visible(False)
 ax.tick_params(labelsize=8)
def finish(fig,name,foot,rect=(0,.06,1,.94)):
 # Wrap using actual font widths so the narrow standalone panel keeps its full provenance.
 renderer=fig.canvas.get_renderer();prop=font_manager.FontProperties(family=font,size=9)
 wrapped=[];maxpx=fig.get_figwidth()*fig.dpi*.94
 for original in foot.split('\n'):
  line=''
  for char in original:
   if renderer.get_text_width_height_descent(line+char,prop,ismath=False)[0]>maxpx:
    wrapped.append(line);line=char
   else:line+=char
  wrapped.append(line)
 fig.text(.03,.015,'\n'.join(wrapped),fontsize=9,va='bottom',color='#444444')
 fig.tight_layout(rect=rect);fig.savefig(FIG/(name+'.png'),dpi=190);fig.savefig(FIG/(name+'.pdf'));plt.close(fig)
foot='数据：五来源既有CD8入口；16,323个相同细胞。点大小/透明度相同，坐标轴等比例；两套UMAP坐标不可直接比较绝对距离。\n独立版 v1 · 2000HVG / 30PC / Harmony 2.0.5 / Louvain r=0.6 / Python UMAP 0.5.12 · 2026-10-23'
fig,axs=plt.subplots(2,2,figsize=(15,13))
scatter(axs[0,0],xy[0],ctx.working_cluster,oldmap,f'A  原坐标＋原{len(old_levels)}群')
scatter(axs[0,1],xy[1],ctx.new_cluster,newmap,f'B  新坐标＋新{len(new_levels)}群')
scatter(axs[1,0],xy[0],ctx.working_cluster,oldmap,'C  原坐标：固定原15群颜色')
scatter(axs[1,1],xy[1],ctx.working_cluster,oldmap,'D  新坐标：固定原15群颜色')
fig.suptitle('罗论文方法独立重算：同细胞的新旧聚类与UMAP',fontsize=18)
finish(fig,'01_新旧聚类与UMAP四图对照',foot)
fig,axs=plt.subplots(1,2,figsize=(15,7))
scatter(axs[0],xy[0],ctx.working_cluster,oldmap,f'原版本：{len(old_levels)}个SNN簇')
scatter(axs[1],xy[1],ctx.new_cluster,newmap,f'独立版本：{len(new_levels)}个新簇')
fig.suptitle('原图与独立重算结果（新旧编号不代表一一对应）',fontsize=18);finish(fig,'02_新旧主图',foot,rect=(0,.12,1,.93))
ds=sorted(ctx.dataset.unique());dsmap=dict(zip(ds,['#356EAF','#DC8B39','#419A87','#B45281','#8B79B2']))
fig,axs=plt.subplots(1,2,figsize=(15,7))
for ax,z,title in zip(axs,xy,['原UMAP：按数据来源','新UMAP：按数据来源']):scatter(ax,z,ctx.dataset,dsmap,title,False)
handles=[plt.Line2D([],[],marker='o',linestyle='',color=dsmap[d],label=f'{d}  n={(ctx.dataset==d).sum():,}') for d in ds]
fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.5,.075),ncol=3,frameon=False)
fig.suptitle('检查来源分布：分开的小岛是否伴随来源集中',fontsize=18)
finish(fig,'03_来源分布对照','单位：细胞；来源不是供者。相邻或混合不证明批次已经消除。\n'+foot.split('\n')[1],rect=(0,.18,1,.93))
cross=pd.crosstab(ctx.working_cluster,ctx.new_cluster).reindex(index=old_levels,columns=new_levels,fill_value=0)
frac=cross.div(cross.sum(axis=1),axis=0)
fig,ax=plt.subplots(figsize=(max(11,len(new_levels)*.65),9))
im=ax.imshow(frac.to_numpy(),vmin=0,vmax=1,cmap='Blues',aspect='auto')
ax.set_xticks(range(len(new_levels)),[x.replace('LUO_V1_','') for x in new_levels],rotation=45,ha='right')
ax.set_yticks(range(len(old_levels)),[x.replace('SNN_WORK_','旧')+f' (n={cross.loc[x].sum():,})' for x in old_levels])
for i in range(len(old_levels)):
 for j in range(len(new_levels)):
  if cross.iloc[i,j]:ax.text(j,i,str(cross.iloc[i,j]),ha='center',va='center',fontsize=8,color='white' if frac.iloc[i,j]>.55 else '#222222')
fig.colorbar(im,ax=ax,label='占该旧簇的比例');ax.set(xlabel='新计算簇',ylabel='旧SNN簇',title=f'旧新群对应（格内为细胞数）；ARI={metrics["adjusted_rand_index"]:.3f}')
finish(fig,'04_旧新群对应','每行比例合计100%；ARI只描述两套分群的一致性，不评判哪套生物学上更正确。\n'+foot.split('\n')[1],rect=(0,.10,1,.98))
expr=pd.read_csv(DATA/'cell_marker_expression.csv');assert expr.barcode.equals(ctx.barcode)
keygenes=['TCF7','SELL','CCR7','IL7R','CD44','NKG7']
fig,axs=plt.subplots(len(keygenes),2,figsize=(12,23))
for i,g in enumerate(keygenes):
 values=expr[g].to_numpy();vmax=max(float(np.quantile(values,.99)),.01)
 for j in range(2):
  ax=axs[i,j];ix=np.argsort(values,kind='stable')
  im=ax.scatter(xy[j][ix,0],xy[j][ix,1],c=values[ix],s=2,linewidths=0,cmap='viridis',vmin=0,vmax=vmax,rasterized=True)
  ax.set(title=f'{g} · '+('原UMAP' if j==0 else '新UMAP'),xlabel='UMAP 1',ylabel='UMAP 2');ax.set_aspect('equal',adjustable='box');ax.spines[['top','right']].set_visible(False)
  fig.colorbar(im,ax=ax,shrink=.65,label='log1p表达')
fig.suptitle('同一表达值投影到新旧坐标：六个论文相关marker',fontsize=17)
finish(fig,'05_六marker新旧表达对照','每个基因在左右两图使用相同颜色范围；上限为该基因第99百分位，仅影响颜色显示。\n'+foot,rect=(0,.045,1,.97))
summary=pd.read_csv(DATA/'marker_expression_by_cluster.csv');genes=['CD3D','CD3E','CD8A','CD8B','TCF7','LEF1','SELL','CCR7','IL7R','CD44','NKG7','GZMK','GZMB','CCL5','MKI67','ISG15','HLA-DRA','CD4','TRDC','KLRD1','LYZ','MS4A1']
data=summary[summary.version=='new_cluster'];genes=[g for g in genes if g in set(data.gene)]
mu=data.pivot(index='cluster',columns='gene',values='mean_log1p').reindex(index=new_levels,columns=genes)
pct=data.pivot(index='cluster',columns='gene',values='pct_expressing').reindex(index=new_levels,columns=genes)
scaled=(mu-mu.mean(axis=0))/mu.std(axis=0,ddof=0).replace(0,1)
fig,ax=plt.subplots(figsize=(16,max(7,len(new_levels)*.43)))
xx,yy=np.meshgrid(np.arange(len(genes)),np.arange(len(new_levels)))
im=ax.scatter(xx.flatten(),yy.flatten(),s=pct.to_numpy().flatten()*180,c=scaled.to_numpy().flatten(),cmap='coolwarm',vmin=-2,vmax=2,edgecolors='#888888',linewidth=.2)
ax.set_xticks(range(len(genes)),genes,rotation=55,ha='right');ax.set_yticks(range(len(new_levels)),[x.replace('LUO_V1_','') for x in new_levels]);ax.invert_yaxis();ax.set(xlabel='Marker',ylabel='新计算簇',title='新簇多marker表达证据（描述性，不作自动细胞类型认定）')
fig.colorbar(im,ax=ax,label='每基因跨簇均值Z分数')
handles=[ax.scatter([],[],s=q*180,color='#888888',label=f'{int(q*100)}%') for q in [.1,.5,1]]
ax.legend(handles=handles,title='表达细胞比例',loc='upper left',bbox_to_anchor=(1.16,1),frameon=False)
finish(fig,'06_新簇多marker概览','点大小：表达量>0的细胞比例；颜色：每基因跨簇平均log1p表达的Z分数，显示范围−2至2。\n'+foot.split('\n')[1],rect=(0,.11,.95,.98))
# Standalone new embedding, useful for zooming without losing comparison context.
fig,ax=plt.subplots(figsize=(9,8));scatter(ax,xy[1],ctx.new_cluster,newmap,f'独立重算 v1：{len(new_levels)}个计算簇')
finish(fig,'07_新UMAP单图',foot,rect=(0,.11,1,.98))
for name in ['comparison_metrics.json','numeric_complete.json','preflight.json']:(REPORT/name).write_bytes((DATA/name).read_bytes())
html='''<!doctype html><html lang="zh"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>罗论文独立重算对照</title><style>body{max-width:1250px;margin:35px auto;padding:0 20px;font:17px/1.65 system-ui;color:#243144}img{width:100%;height:auto;border:1px solid #ddd}h1{font-size:30px}section{margin:45px 0}a{color:#2368a4}</style><h1>罗论文方法独立重算：新旧图对照</h1>'''
html+=f'<p>相同16,323个CD8细胞；原{len(old_levels)}群 → 新{len(new_levels)}群。Seurat 5.6.0 / Harmony 2.0.5 / Python UMAP 0.5.12。所有旧结果保留。</p><p>本版按论文明确步骤及事前固定的适配参数重算。图形分离程度不等于生物学证据强度；不是作者原代码复现。</p>'
for p in sorted(FIG.glob('*.png')):html+=f'<section><h2>{p.stem[3:]}</h2><a href="../../results/figures/LUO_UPSTREAM_RECOMPUTE_v1/{p.name}"><img src="../../results/figures/LUO_UPSTREAM_RECOMPUTE_v1/{p.name}" loading="lazy"></a></section>'
html+='<p><a href="执行结果.md">执行结果、参数及限制</a> · <a href="参数与作者待确认项.md">参数与作者待确认项</a> · <a href="运行前设置.md">运行前设置</a> · <a href="../../results/LUO_UPSTREAM_RECOMPUTE_v1/run01/inputs/old_original.png">保留的历史原图</a></p></html>'
(REPORT/'00_新旧图对比.html').write_text(html,encoding='utf-8')
manifest=[dict(path=str(p),bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in FIG.iterdir()]
(REPORT/'figure_manifest.json').write_text(json.dumps(manifest,indent=2,ensure_ascii=False),encoding='utf-8')
print(json.dumps({'figures':len(manifest),'new_clusters':len(new_levels),'metrics':metrics,'entry':str(REPORT/'00_新旧图对比.html')},ensure_ascii=False))
