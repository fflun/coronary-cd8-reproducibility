from pathlib import Path
import pandas as pd,numpy as np,json,sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/LUO_TNK_PARENT_v1/run01';D=RUN/sys.argv[1]
FIG=ROOT/'results/figures/LUO_TNK_PARENT_v1';FIG.mkdir(parents=True,exist_ok=True)
plt.rcParams.update({'font.sans-serif':['Microsoft YaHei','DejaVu Sans'],'axes.unicode_minus':False,'font.size':10,'savefig.facecolor':'white'})
md=pd.read_csv(D/'context_metadata.csv').set_index('barcode');rna=pd.read_csv(D/'context_raw_panel.csv.gz').set_index('barcode').loc[md.index]
emb={a:pd.read_csv(D/f'{a}_embedding.csv.gz').set_index('barcode').loc[md.index] for a in ['human','mouse']}
names={'human':'人源文字方法适配版 H','mouse':'小鼠 TNK 代码迁移版 M'}
palette=list(plt.get_cmap('tab20').colors)+list(plt.get_cmap('tab20b').colors)+list(plt.get_cmap('tab20c').colors)
display_labels={'Dendritic':'树突细胞','Endothelial':'内皮','Fibroblast':'成纤维','Glial':'胶质相关','Lymphatic_Endothelial':'淋巴内皮','Mast':'肥大细胞','Mixed_cycling_lineage_exclude':'增殖混合','Mixed_endothelial_myeloid_exclude':'内皮/髓系混合','Mixed_endothelial_stromal_exclude':'内皮/基质混合','Mixed_stromal_myeloid_exclude':'基质/髓系混合','Mixed_T_SMC_exclude':'T/平滑肌混合','Myeloid':'髓系','Plasma':'浆细胞','SMC_Pericyte':'平滑肌/周细胞'}
def scatter(ax,z,label,title,legend=False):
 lab=pd.Series(np.asarray(label),index=z.index).fillna('待定').astype(str);levels=sorted(lab.unique(),key=lambda s:(not s.isdigit(),int(s) if s.isdigit() else s));colors={k:palette[(int(k) if k.isdigit() else i)%len(palette)] for i,k in enumerate(levels)}
 if all(k.startswith('GSE') for k in levels):colors={k:plt.get_cmap('tab10')(i) for i,k in enumerate(levels)}
 order=np.random.default_rng(20260827).permutation(len(z));xy=z.iloc[:,-2:].to_numpy();ax.scatter(xy[order,0],xy[order,1],c=[colors[v] for v in lab.iloc[order]],s=.55 if len(z)>100000 else 1.3,alpha=.8,linewidths=0,rasterized=True)
 for k in levels:
  if legend:continue
  xy0=xy[lab.eq(k)];x,y=np.median(xy0,axis=0);ax.text(x,y,display_labels.get(k,k),fontsize=8,ha='center',bbox={'facecolor':'white','alpha':.75,'edgecolor':'none','pad':.8})
 ax.set_title(title);ax.set_aspect('equal',adjustable='datalim');ax.set_xticks([]);ax.set_yticks([]);ax.set_xlabel('UMAP 1');ax.set_ylabel('UMAP 2')
 if legend:ax.legend(handles=[Line2D([],[],color=colors[k],marker='o',linestyle='',label=k,markersize=4) for k in levels],loc='upper left',fontsize=9)
def finish(fig,name,foot):
 for ax in fig.axes:
  if not ax.axison:ax.set_aspect('equal',adjustable='datalim')
 fig.text(.02,.012,foot,fontsize=9,color='#445568');fig.tight_layout(rect=[0,.055,1,.97]);fig.savefig(FIG/name,dpi=180);plt.close(fig)
whole=pd.read_csv(D/'whole_existing_umap.csv.gz').set_index('barcode');old=pd.read_csv(D/'old_T_umap.csv.gz').set_index('barcode')
tmeta=pd.read_csv(ROOT/'results/LUO_LAYER_AUDIT_v1/run01/parent_tables/atlas_T_reviewed_v1_cell_labels.csv').set_index('barcode').loc[old.index]
fig,axs=plt.subplots(2,2,figsize=(16,13))
scatter(axs[0,0],whole,whole.major_type_reviewed,'现有全组织大类：262,773细胞｜当前复核标签')
scatter(axs[0,1],old,tmeta.cluster,'原 T 层：49,783细胞｜原数值簇')
for ax,a in zip(axs[1],['human','mouse']):scatter(ax,emb[a],emb[a].new_cluster,f'{names[a]}：55,719细胞｜新数值簇')
finish(fig,'01_父级到TNK两分支.png','现有五个人源队列；大类为四库，T层另含分选GSE184073。sample_batch非供体。原大类/T坐标复用，两TNK分支从counts重算。2026-11-05 v1')
fig,axs=plt.subplots(2,2,figsize=(16,12))
for j,a in enumerate(['human','mouse']):
 scatter(axs[0,j],emb[a],md.major_type_reviewed,names[a]+'｜原T/NK入口')
 scatter(axs[1,j],emb[a],md.dataset,names[a]+'｜数据来源',legend=True)
finish(fig,'02_相同入口与来源着色.png','同55,719细胞，两条固定方法分支；颜色为父级标签/来源，不是新CD8身份。来源集中不自动等于批次伪差。')
genes=['CD3E','CD8A','CD8B','CD4','TCF7','LEF1','CCR7','NKG7','GZMK','GZMB','TRDC','SLC4A10']
norm=np.log1p(rna.div(md.total_counts_shared,axis=0)*10000)
fig,axs=plt.subplots(4,6,figsize=(20,13))
for ai,a in enumerate(['human','mouse']):
 for j,g in enumerate(genes):
  ax=axs[ai*2+j//6,j%6];xy=emb[a].iloc[:,-2:].to_numpy();v=norm[g].to_numpy() if g in norm else np.full(len(md),np.nan);order=np.argsort(np.nan_to_num(v));vmax=max(float(np.nanquantile(v,.99)),.1) if np.isfinite(v).any() else 1
  sc=ax.scatter(xy[order,0],xy[order,1],c=v[order],s=.8,linewidths=0,cmap='viridis',vmin=0,vmax=vmax);ax.set_title(('H' if a=='human' else 'M')+' '+g);ax.axis('off');fig.colorbar(sc,ax=ax,fraction=.035,pad=.01)
finish(fig,'03_RNA身份与记忆效应.png','RNA counts按共同13,777基因库大小LogNormalize(10,000)显示；同基因两版共享色阶，色阶截于99%分位。检测是表达证据，不是身份门。')
adt=pd.read_csv(D/'ADT_cells.csv.gz').set_index('barcode');features=['CLR_CD3D.1','CLR_CD4.1','CLR_CD8A.1','CLR_CCR7.1','CLR_SELL.1','CLR_IL7R.1'];features=[f for f in features if f in adt]
fig,axs=plt.subplots(2,len(features),figsize=(3.4*len(features),8),squeeze=False)
for ai,a in enumerate(['human','mouse']):
 for j,f in enumerate(features):
  ax=axs[ai,j];xy=emb[a].iloc[:,-2:];ax.scatter(xy.iloc[:,0],xy.iloc[:,1],c='#dddddd',s=.7,linewidths=0);v=adt[f];ids=v.sort_values().index;xy1=xy.loc[ids];sc=ax.scatter(xy1.iloc[:,0],xy1.iloc[:,1],c=v.loc[ids],s=1,linewidths=0,cmap='magma',vmin=0,vmax=max(float(v.quantile(.99)),.1));ax.set_title(('H' if a=='human' else 'M')+' '+f[4:]);ax.axis('off');fig.colorbar(sc,ax=ax,fraction=.035,pad=.01)
finish(fig,'04_蛋白支持与CD4_CD8边界.png','GSE314596的45,820细胞有ADT；其他来源灰色为无匹配蛋白。270非同型抗体CLR；不同抗体绝对值不可直接比较。未设新蛋白阳性门。')
gs=['CD3D','CD3E','TRAC','CD4','CD8A','CD8B','TCF7','LEF1','CCR7','SELL','IL7R','CD44','GZMK','NKG7','GZMB','PRF1','GNLY','FGFBP2','TRDC','TRGC1','SLC4A10','KLRB1','FOXP3','IL2RA','MKI67','ISG15','TYROBP','LST1']
fig,axs=plt.subplots(1,2,figsize=(20,11))
for ax,a in zip(axs,['human','mouse']):
 p=pd.read_csv(D/f'{a}_panel_markers.csv');cl=sorted(p.cluster.unique());p=p.set_index(['cluster','gene']);
 for i,c in enumerate(cl):
  for j,g in enumerate(gs):
   if (c,g) not in p.index:continue
   v=p.loc[(c,g)];ax.scatter(j,i,s=90*v.pct_detected,c=[v.median_delta],vmin=-2,vmax=2,cmap='coolwarm',edgecolors='black' if v.descriptive_positive else 'none',linewidths=.55)
 ax.set_yticks(range(len(cl)),[str(c) for c in cl]);ax.set_xticks(range(len(gs)),gs,rotation=90,fontsize=8);ax.set_title(names[a]);ax.invert_yaxis();ax.set_ylabel('新计算簇');ax.grid(axis='y',alpha=.15)
 fig.colorbar(plt.cm.ScalarMappable(norm=plt.Normalize(-2,2),cmap='coolwarm'),ax=ax,fraction=.025,pad=.02,label='样本内表达差中位数')
finish(fig,'05_多marker样本内支持.png','点大小=该簇RNA检出比例；颜色=样本内簇对其余TNK的log2(CPM+1)差中位数（±2截色）。黑圈：每侧≥10、≥3批次、差≥0.5、同向≥75%、检出≥10%。描述性，无患者P值。')
o=pd.read_csv(ROOT/'results/LUO_UPSTREAM_RECOMPUTE_v1/run01/remote/cell_comparison.csv').set_index('barcode');oldnum=o.new_cluster.str.extract(r'^LUO_V1_C(\d+)$',expand=False);assert oldnum.notna().all() and len(oldnum)==16323;oldcol=oldnum.astype(int).reindex(md.index)
fig,axs=plt.subplots(3,2,figsize=(14,16))
for i,(a0,b0) in enumerate([(1,3),(2,5),(7,9)]):
 for j,a in enumerate(['human','mouse']):
  ax=axs[i,j];xy=emb[a].iloc[:,-2:];ax.scatter(xy.iloc[:,0],xy.iloc[:,1],s=.6,c='#dedede',linewidths=0)
  ids=oldcol.index[oldcol.isin([a0,b0])];ids=ids[np.random.default_rng(20260827).permutation(len(ids))];v=xy.loc[ids];cc=oldcol.loc[ids].map({a0:'#d84753',b0:'#287fb3'});ax.scatter(v.iloc[:,0],v.iloc[:,1],s=3,c=cc,linewidths=0,alpha=.8)
  ax.set_title(names[a]+f'｜旧C{a0}/C{b0}');ax.legend(handles=[Line2D([],[],marker='o',linestyle='',color=co,label=f'旧H30 C{k}，n={oldcol.eq(k).sum()}',markersize=5) for k,co in [(a0,'#d84753'),(b0,'#287fb3')]]);ax.axis('off')
finish(fig,'06_旧CD8边界在TNK新空间.png','颜色只追踪原固定16,323名单中的旧H30标签，所有55,719背景细胞都保留。没有新增CD8入口，也未在新CD8子集重新拟合。')
diag=D/'diagnostics';q=pd.read_csv(diag/'cluster_identity_QC_support.csv');fig,axs=plt.subplots(2,2,figsize=(16,10))
for j,a in enumerate(['human','mouse']):
 x=q[q.arm.eq(a)].sort_values('cluster');ids=np.arange(len(x));axs[0,j].bar(ids-.2,x.max_source_frac,width=.4,label='最高来源比例',color='#4288ae');axs[0,j].bar(ids+.2,x.max_batch_frac,width=.4,label='最高样本批次比例',color='#e39355');axs[0,j].set_ylim(0,1);axs[0,j].set_title(names[a]);axs[0,j].set_xticks(ids,x.cluster.astype(str),fontsize=8);axs[0,j].legend()
 s=pd.read_csv(diag/'protein_by_cluster.csv');s=s[s.arm.eq(a)];pivot=s.pivot(index='cluster',columns='protein',values='median');fs=[f for f in ['CLR_CD3D.1','CLR_CD4.1','CLR_CD8A.1'] if f in pivot];width=.8/len(fs)
 for k,f in enumerate(fs):axs[1,j].bar(np.arange(len(pivot))+k*width,pivot[f],width=width,label=f[4:])
 axs[1,j].set_xticks(np.arange(len(pivot))+.25,pivot.index.astype(str),fontsize=8);axs[1,j].set_ylabel('ADT CLR中位数');axs[1,j].set_xlabel('新计算簇');axs[1,j].legend()
finish(fig,'07_来源集中与蛋白分布.png','比例分母为各新簇全部细胞；蛋白中位数仅主来源GSE314596。抗体间仅并列展示，同一抗体跨簇比较；不以柱高直接设CD4/CD8门。')
sizes=md.groupby(['dataset','sample_batch']).size().reset_index(name='n');chosen=sizes.sort_values('n',ascending=False).groupby('dataset',sort=True).head(1).sample_batch.tolist()
for s in sizes[sizes.dataset.eq('GSE314596')].sort_values('n',ascending=False).sample_batch:
 if s not in chosen:chosen.append(s)
 if len(chosen)>=8:break
fig,axs=plt.subplots(4,4,figsize=(18,17))
for i,s in enumerate(chosen):
 ids=md.index[md.sample_batch.eq(s)]
 for j,a in enumerate(['human','mouse']):
  ax=axs[i//2,(i%2)*2+j];z=emb[a].loc[ids];scatter(ax,z,z.new_cluster,('H ' if a=='human' else 'M ')+s+f'\nn={len(ids)}')
  xy=emb[a].iloc[:,-2:];lo=xy.min();hi=xy.max();pad=(hi-lo)*.03;ax.set_xlim(lo.iloc[0]-pad.iloc[0],hi.iloc[0]+pad.iloc[0]);ax.set_ylim(lo.iloc[1]-pad.iloc[1],hi.iloc[1]+pad.iloc[1]);ax.set_aspect('equal',adjustable='box')
finish(fig,'08_各来源代表样本.png','每来源最大样本＋主来源补足8个，按细胞数预定选择。分样本显示全局坐标，不是样本独立重跑；54批次有流转表，44个≥30细胞批次有高维指标。')
fig,axs=plt.subplots(2,2,figsize=(13,11))
for ax,(a,c) in zip(axs.ravel(),[('human',3),('human',4),('mouse',5),('mouse',10)]):
 ids=emb[a].index[emb[a].new_cluster.eq(c)].intersection(adt.index);z=adt.loc[ids];k=oldcol.reindex(ids).eq(7)
 ax.scatter(z.loc[~k,'CLR_CD4.1'],z.loc[~k,'CLR_CD8A.1'],s=5,alpha=.4,linewidths=0,c='#a2b2be',label=f'其余细胞 n={(~k).sum()}')
 ax.scatter(z.loc[k,'CLR_CD4.1'],z.loc[k,'CLR_CD8A.1'],s=8,alpha=.6,linewidths=0,c='#c23b58',label=f'原C7 n={k.sum()}')
 ax.set_xlabel('CD4 抗体 CLR270');ax.set_ylabel('CD8A 抗体 CLR270');ax.set_xlim(-.1,adt['CLR_CD4.1'].max()+.1);ax.set_ylim(-.1,adt['CLR_CD8A.1'].max()+.1);ax.set_title(('H' if a=='human' else 'M')+str(c)+' 记忆归巢簇｜主来源ADT');ax.legend(fontsize=9)
finish(fig,'09_记忆群CD4_CD8蛋白.png','每点为单细胞，红色只追踪原C7；灰色不是新定义的CD4。两种抗体分别成轴，未设阳性阈值或进行删选；蛋白仅GSE314596。')
print('rendered',len(list(FIG.glob('*.png'))),'figures')
