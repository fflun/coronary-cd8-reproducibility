from pathlib import Path
import json,sys,shutil
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager,patheffects
from matplotlib.lines import Line2D
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/LUO_SAMPLE_UPSTREAM_v1/run01';D=RUN/'remote'
FIG=ROOT/'results/figures/LUO_SAMPLE_UPSTREAM_v1';TAB=ROOT/'results/tables/LUO_SAMPLE_UPSTREAM_v1'
assert json.loads((D/'analysis_complete.json').read_text())['status']=='ANALYSIS_COMPLETE'
FIG.mkdir(exist_ok=True,parents=True);TAB.mkdir(exist_ok=True,parents=True)
font=Path('C:/Windows/Fonts/msyh.ttc');font_manager.fontManager.addfont(str(font))
plt.rcParams.update({'font.family':font_manager.FontProperties(fname=str(font)).get_name(),'axes.unicode_minus':False,'font.size':9,'pdf.fonttype':42})
fig,ax=plt.subplots();ax.scatter([0,1],[0,1]);ax.set_title('合成绘图预检');fig.savefig(RUN/'plot_preflight.png');plt.close(fig)
(RUN/'plot_preflight.json').write_text(json.dumps(dict(status='PASS',synthetic_only=True,python=sys.version,matplotlib=matplotlib.__version__)))
sel=pd.read_csv(D/'selected_samples.csv');arms=['LOCAL','GLOBAL_PCA','GLOBAL_HARMONY'];titles=['样本独立HVG / PCA','全局PCA的同样本子集','全局Harmony的同样本子集']
col={f'LUO_V1_C{i}':plt.get_cmap('tab20')(i) for i in range(13)};plots=[];cache={}
for _,row in sel.iterrows():
 w=D/'samples'/row.sample_id_run;ctx=pd.read_csv(w/'context.csv');labs=pd.read_csv(w/'labels.csv',dtype=str);expr=pd.read_csv(w/'marker_expression.csv');z={}
 for a in arms:
  v=pd.read_csv(w/(a+'_UMAP.csv'));assert v.barcode.equals(ctx.barcode);z[a]=v.iloc[:,1:].to_numpy(float)
 assert expr.barcode.equals(ctx.barcode) and labs.barcode.equals(ctx.barcode)
 cache[row.sample_id_run]=(ctx,labs,expr,z)
 for n in ['cluster_marker_panel.csv','cluster_top20_descriptive_markers.csv']:
  p=w/n;shutil.copy2(p,TAB/(row.sample_id_run+'_'+n))
for p in D.glob('*.csv'):shutil.copy2(p,TAB/p.name)
def style(ax):
 ax.set_aspect('equal',adjustable='datalim');ax.set_xticks([]);ax.set_yticks([]);ax.spines[['top','right']].set_visible(False)
def save(fig,name,note,bottom=.09,manual=False):
 fig.text(.015,.015,'8个sample_batch（非独立供体计数）/3来源/5595个既有CD8细胞｜2026-10-26 / v1\n'+note,fontsize=9,color='#4b5e67')
 if not manual:fig.tight_layout(rect=(0,bottom,1,.96))
 fig.savefig(FIG/(name+'.png'),dpi=160);fig.savefig(FIG/(name+'.pdf'));plt.close(fig);plots.append(name)
for part,ids in enumerate([sel.sample_id_run[:4],sel.sample_id_run[4:]],1):
 fig,axs=plt.subplots(4,3,figsize=(12,14));fig.suptitle('同一样本三条路线 · 固定旧C0–C12颜色（'+str(part)+'/2）',fontsize=16)
 for rr,sid in enumerate(ids):
  row=sel[sel.sample_id_run.eq(sid)].iloc[0];ctx,labs,expr,z=cache[sid];order=np.random.default_rng(20260827).permutation(len(ctx))
  for cc,a in enumerate(arms):
   ax=axs[rr,cc];xy=z[a];ax.scatter(xy[order,0],xy[order,1],c=[col[x] for x in ctx.new_cluster.iloc[order]],s=6,alpha=.8,linewidths=0,rasterized=True)
   for label in ['LUO_V1_C7','LUO_V1_C9']:
    m=ctx.new_cluster.eq(label).to_numpy()
    if m.sum()>=10:ax.text(*np.median(xy[m],axis=0),label.replace('LUO_V1_',''),fontsize=10,ha='center',path_effects=[patheffects.withStroke(linewidth=2.5,foreground='white')])
   ax.set_title(titles[cc]+f'｜临时{labs[a].nunique()}簇',fontsize=10);style(ax)
   if cc==0:ax.set_ylabel(sid+' '+row.sample_batch+'\nn='+str(len(ctx)),fontsize=9)
 fig.legend(handles=[Line2D([0],[0],marker='o',ls='',color=col[f'LUO_V1_C{i}'],label=f'C{i}') for i in range(13)],loc='lower center',bbox_to_anchor=(.5,.057),ncol=13,frameon=False,fontsize=8)
 save(fig,f'0{part}_三路线旧簇固定颜色','各面板独立坐标，不能比较轴间距离；固定30邻居/min.dist0.3/500轮；颜色不是新注释。')
fig,axs=plt.subplots(2,3,figsize=(13,9));fig.suptitle('记忆表达程序在两种代表样本中的位置',fontsize=16)
for rr,sid in enumerate(['S02','S05']):
 ctx,labs,expr,z=cache[sid];v=expr[['TCF7','LEF1','CCR7','SELL','IL7R']].mean(axis=1).to_numpy();order=np.argsort(v);vmax=max(np.quantile(v,.99),.1)
 for cc,a in enumerate(arms):
  ax=axs[rr,cc];xy=z[a];im=ax.scatter(xy[order,0],xy[order,1],c=v[order],cmap='viridis',vmin=0,vmax=vmax,s=9,linewidths=0,rasterized=True);style(ax)
  ax.set_title(sid+' '+titles[cc]);fig.colorbar(im,ax=ax,shrink=.7,label='五基因平均log1p(CP10K)')
save(fig,'03_记忆程序固定表达对照','TCF7/LEF1/CCR7/SELL/IL7R平均表达；同一样本三图同色标，99分位截顶仅为显示；不认证干细胞样身份。')
met=pd.read_csv(D/'highdim_and_UMAP_metrics.csv');dep=pd.read_csv(D/'depth_first10_correlations.csv');coh=pd.read_csv(D/'program_neighbor_coherence.csv')
fig,axs=plt.subplots(1,3,figsize=(14,5.8));fig.suptitle('看高维结构：记忆程序、应激程序与检测深度',fontsize=16)
series=[]
for prog in ['memory','stress']:
 series.append(coh[coh.program.eq(prog)].pivot(index='sample_id_run',columns='arm',values='relative_dispersion')[arms])
dd=dep[dep.qc.eq('nFeature_RNA')].copy();dd['abs_rho']=dd.spearman.abs();dp=dd.groupby(['sample_id_run','arm']).abs_rho.max().unstack()[arms];series.append(dp)
for ax,table,title in zip(axs,series,['记忆程序：近邻表达差异/随机配对差异','应激程序：近邻表达差异/随机配对差异','检测基因数与前10维：最大|ρ|']):
 for i,(sid,row) in enumerate(table.iterrows()):ax.plot(range(3),row,color=plt.get_cmap('tab10')(i),marker='o',alpha=.8,label=sid)
 ax.set_xticks(range(3),['独立PCA','全局PCA','全局Harmony']);ax.set_title(title,fontsize=11);ax.grid(axis='y',alpha=.2);ax.spines[['top','right']].set_visible(False)
axs[-1].legend(ncol=2,fontsize=8,frameon=False)
save(fig,'04_程序与深度的高维对照','前两图越低=相应表达程序近邻越一致；应激一致性不代表生物质量更好。深度相关不等于伪影；描述统计，无P值。')
# New local clusters only as temporary IDs, for reviewing marker boundaries.
genes=['TCF7','LEF1','CCR7','SELL','IL7R','NKG7','GZMK','GZMB','PRF1','CCL5','FOS','JUN','HSPA2','DDIT3','ISG15','IFIT1','MKI67','TOP2A']
rows=[]
for sid,(ctx,labs,expr,z) in cache.items():
 for cl in sorted(labs.LOCAL.unique(),key=int):
  mask=labs.LOCAL.eq(cl)
  for g in genes:
   if g in expr:rows.append(dict(sample_id_run=sid,cluster=cl,gene=g,n=int(mask.sum()),mean_log_expression=float(expr.loc[mask,g].mean()),pct_detected=float(expr.loc[mask,g].gt(0).mean())))
dot=pd.DataFrame(rows);dot.to_csv(TAB/'local_cluster_marker_dotplot_values.csv',index=False)
fig,axs=plt.subplots(2,4,figsize=(19,11));fig.suptitle('独立PCA路线：临时簇的marker表达（不新增注释）',fontsize=16)
for ax,sid in zip(axs.flat,sel.sample_id_run):
 dd=dot[dot.sample_id_run.eq(sid)];cls=sorted(dd.cluster.unique(),key=int);mapping={c:i for i,c in enumerate(cls)}
 im=ax.scatter(dd.gene.map({g:i for i,g in enumerate(genes)}),dd.cluster.map(mapping),s=dd.pct_detected*90,c=dd.mean_log_expression,cmap='viridis',vmin=0,vmax=3.5)
 ax.set_xticks(range(len(genes)),genes,rotation=90,fontsize=8);ax.set_yticks(range(len(cls)),['L'+str(c) for c in cls]);ax.set_title(sid+' '+sel.loc[sel.sample_id_run.eq(sid),'sample_batch'].iloc[0],fontsize=10);ax.grid(alpha=.12)
fig.subplots_adjust(left=.04,right=.92,top=.88,bottom=.17,hspace=.4,wspace=.3)
cax=fig.add_axes([.945,.32,.01,.36]);fig.colorbar(im,cax=cax,label='平均log1p(CP10K)')
handles=[plt.scatter([],[],s=v*90,color='#637887',label=str(int(v*100))+'%') for v in [.1,.5,1.]]
fig.legend(handles=handles,title='RNA检出比例',loc='lower center',bbox_to_anchor=(.5,.055),ncol=3,frameon=False)
save(fig,'05_独立簇marker','点大小=检出比例；颜色=平均log1p(CP10K)，固定0–3.5截顶；L编号仅在各样本内有效，不能横向对号。',manual=True)
(RUN/'render_complete.json').write_text(json.dumps(dict(status='COMPLETE',figures=plots),ensure_ascii=False,indent=2),encoding='utf-8')
print('RENDERED',len(plots))
