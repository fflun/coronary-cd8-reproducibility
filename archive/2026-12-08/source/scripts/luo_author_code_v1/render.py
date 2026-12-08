from pathlib import Path
import json,sys,hashlib
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager,patheffects
ROOT=Path(__file__).resolve().parents[2];TAG='LUO_AUTHOR_CODE_RUN_v1'
RUN=ROOT/'results'/TAG/'run01';D=RUN/'remote';F=ROOT/'results/figures'/TAG;T=ROOT/'results/tables'/TAG
F.mkdir(parents=True,exist_ok=False);T.mkdir(parents=True,exist_ok=False)
font=Path('C:/Windows/Fonts/msyh.ttc');font_manager.fontManager.addfont(str(font))
plt.rcParams.update({'font.family':font_manager.FontProperties(fname=str(font)).get_name(),'font.size':10,'axes.unicode_minus':False,'pdf.fonttype':42,'savefig.facecolor':'white'})
# Actual local plotting preflight, synthetic values only.
fig,ax=plt.subplots();ax.scatter([0,1],[1,0]);ax.set_title('绘图环境预检');fig.savefig(RUN/'local_plot_preflight.png');plt.close(fig)
(RUN/'local_plot_environment.json').write_text(json.dumps(dict(status='PASS',python=sys.version,pandas=pd.__version__,numpy=np.__version__,matplotlib=matplotlib.__version__,font=str(font),synthetic_only=True),ensure_ascii=False,indent=2),encoding='utf-8')
assert json.loads((D/'science_exit.json').read_text())['exit_code']==0
ctx=pd.read_csv(D/'cell_context.csv',keep_default_na=False);labs=pd.read_csv(D/'author_labels.csv',dtype={'author_r12':str,'author_r75':str});old=pd.read_csv(D/'baseline_labels.csv')
expr_path=ROOT/'results/LUO_UPSTREAM_RECOMPUTE_v1/run01/remote/cell_marker_expression.csv'
expr=pd.read_csv(expr_path)
assert len(ctx)==16323 and all(a.barcode.equals(ctx.barcode) for a in [labs,old,expr])
ids=['BASELINE','AUTHOR_n15_d02','AUTHOR_n30_d03']
titles=['旧主线：2000HVG / H30\n30邻居 · min.dist 0.3 · 500轮','代码参数：3000HVG / H25\n15邻居 · min.dist 0.2 · 200轮','代码参数：3000HVG / H25\n30邻居 · min.dist 0.3 · 200轮']
spaces={}
for name in ids:
 d=pd.read_csv(D/'embeddings'/f'{name}.csv');assert d.barcode.equals(ctx.barcode)
 spaces[name]=d[['UMAP1','UMAP2']].to_numpy(float);assert np.isfinite(spaces[name]).all()
ol=old.cluster.str.replace('LUO_V1_','',regex=False).to_numpy();levels=sorted(set(ol),key=lambda x:int(x[1:]));colors={c:plt.get_cmap('tab20')(i) for i,c in enumerate(levels)}
order=np.random.default_rng(20260827).permutation(len(ctx));figures=[]
def axes_style(ax,z):
 ax.set_aspect('equal',adjustable='datalim');ax.set_xlabel('UMAP 1');ax.set_ylabel('UMAP 2');ax.spines[['top','right']].set_visible(False);ax.tick_params(labelsize=8);ax.margins(.06)
def scat(ax,z,labels,cols,annot=True,prefix=''):
 ax.scatter(z[order,0],z[order,1],c=[cols[x] for x in labels[order]],s=2.0,alpha=.8,linewidths=0,rasterized=True)
 if annot:
  for label in sorted(set(labels)):
   xy=np.median(z[labels==label],axis=0);ax.text(*xy,prefix+label,ha='center',va='center',fontsize=9,path_effects=[patheffects.withStroke(linewidth=2.5,foreground='white')])
 axes_style(ax,z)
def savefig(fig,name,note):
 fig.text(.015,.015,'固定16,323个CD8细胞｜5来源 / 49 sample_batch（非供体计数）｜Seurat5.6.0 / Harmony2.0.5 / umap-learn0.5.12\n'+note,fontsize=9,color='#485d66')
 fig.tight_layout(rect=(0,.07,1,.95));fig.savefig(F/(name+'.png'),dpi=180);fig.savefig(F/(name+'.pdf'));plt.close(fig);figures.append(name)
fig,axs=plt.subplots(1,3,figsize=(16,5.8))
for ax,name,title in zip(axs,ids,titles):scat(ax,spaces[name],ol,colors);ax.set_title(title)
fig.suptitle('同一批细胞、同一套旧簇颜色：观察布局改变',fontsize=17)
savefig(fig,'01_旧簇固定颜色_三图对照','C0–C12始终表示旧H30簇；独立坐标范围，不比较绝对坐标距离。没有坐标筛细胞或手工移点。')
fig,axs=plt.subplots(2,2,figsize=(12,11))
for row,(field,prefix) in enumerate([('author_r12','A'),('author_r75','F')]):
 y=labs[field].to_numpy();lev=sorted(set(y),key=int);cols={c:plt.get_cmap('turbo')(i/max(1,len(lev)-1)) for i,c in enumerate(lev)}
 for col,name in enumerate(ids[1:]):
  scat(axs[row,col],spaces[name],y,cols,annot=row==0,prefix=prefix)
  axs[row,col].set_title(f'{titles[col+1]}\nresolution={1.2 if row==0 else 7.5}：{len(lev)}簇')
fig.suptitle('同一邻居图的两种分辨率：仅比较分群，不合并命名',fontsize=17)
savefig(fig,'02_作者分辨率12与75','A/F为本次新簇临时编号，不能与作者小鼠簇号或旧C编号互换。上下行坐标相同；高分辨率不移动点。')
fig,axs=plt.subplots(1,3,figsize=(16,5.8))
for ax,name,title in zip(axs,ids,titles):
 z=spaces[name];ax.scatter(z[:,0],z[:,1],c='#d5dcdf',s=1.6,linewidths=0,rasterized=True)
 for label,color in [('C7','#246aa2'),('C9','#df8a23')]:
  m=ol==label;ax.scatter(z[m,0],z[m,1],c=color,s=4,linewidths=0,rasterized=True,label=f'旧{label}（n={m.sum()}）')
 axes_style(ax,z);ax.set_title(title);ax.legend(markerscale=3,loc='best',fontsize=9,frameon=False)
fig.suptitle('旧C7与C9去向：成员固定，不按新图重新挑细胞',fontsize=17)
savefig(fig,'03_旧C7_C9_固定成员投影','旧C7=1108、旧C9=377；本图仅追踪原成员，不认定新群生物身份。')
fig,axs=plt.subplots(3,3,figsize=(15,13))
for row,gene in enumerate(['TCF7','LEF1','CCR7']):
 v=expr[gene].to_numpy();vmax=max(float(np.quantile(v,.99)),.1);ix=np.argsort(v)
 for col,name in enumerate(ids):
  z=spaces[name];im=axs[row,col].scatter(z[ix,0],z[ix,1],c=v[ix],s=2,cmap='viridis',vmin=0,vmax=vmax,linewidths=0,rasterized=True)
  axes_style(axs[row,col],z);axs[row,col].set_title(gene+'｜'+titles[col])
  fig.colorbar(im,ax=axs[row,col],shrink=.65,label='log1p(CP10K)')
fig.suptitle('同一份RNA表达映射到三组坐标：TCF7 / LEF1 / CCR7',fontsize=17)
savefig(fig,'04_TCF7_LEF1_CCR7_同表达色标','每个基因三图使用同一表达值与同一色标（上限为该基因99分位）；颜色截顶不删细胞，不是注释阈值。')
genes=['TCF7','LEF1','CCR7','SELL','IL7R','CD44','NKG7','GZMK','GZMB','PRF1','CCL5','CD3E','CD8A','CD8B']
y=labs.author_r12.to_numpy();lev=sorted(set(y),key=int);dot=[]
for c in lev:
 for g in genes:
  x=expr.loc[y==c,g];dot.append(dict(cluster=c,gene=g,cells=len(x),mean_lognorm=x.mean(),pct_detected=(x>0).mean()))
dot=pd.DataFrame(dot);dot.to_csv(T/'新r12簇_marker表达描述.csv',index=False,encoding='utf-8-sig')
fig,ax=plt.subplots(figsize=(12,max(6,len(lev)*.3+2)))
im=ax.scatter(dot.gene.map({g:i for i,g in enumerate(genes)}),dot.cluster.map({c:i for i,c in enumerate(lev)}),s=dot.pct_detected*110,c=dot.mean_lognorm,cmap='viridis',linewidths=.2,edgecolors='#ccc')
ax.set_xticks(range(len(genes)),genes,rotation=50,ha='right');ax.set_yticks(range(len(lev)),[f'A{c}  n={int((y==c).sum())}' for c in lev]);ax.invert_yaxis();ax.set_ylim(len(lev)-.5,-.5);ax.grid(alpha=.13);fig.colorbar(im,ax=ax,label='平均 log1p(CP10K)',shrink=.7)
fig.suptitle('新分群的记忆、效应与谱系marker（resolution 1.2）',fontsize=16)
savefig(fig,'05_新簇marker表达','点面积表示检出比例，颜色表示平均表达；细胞级描述，不是患者级显著性检验或最终注释。')
# Copy compact numeric evidence without altering remote exports.
for name in ['highdim_metrics','umap_metrics','cluster_crosswalk','cluster_support','marker_summary','marker_profile_agreement']:
 pd.read_csv(D/(name+'.csv')).to_csv(T/(name+'.csv'),index=False,encoding='utf-8-sig')
(RUN/'render_receipt.json').write_text(json.dumps(dict(status='RENDERED',cells=len(ctx),figures=figures,source_expression_sha256=hashlib.sha256(expr_path.read_bytes()).hexdigest(),coordinates_transformed=False,all_cell_points_included=True,original_C7=int((ol=='C7').sum()),original_C9=int((ol=='C9').sum()),new_clusters_r12=len(set(labs.author_r12)),new_clusters_r75=len(set(labs.author_r75))),ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(dict(status='RENDERED',figures=len(figures),r12=len(set(labs.author_r12)),r75=len(set(labs.author_r75))),ensure_ascii=False))
