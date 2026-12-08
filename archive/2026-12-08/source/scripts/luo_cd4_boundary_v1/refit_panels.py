from remote import root,transport
import pandas as pd,numpy as np
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
task='LUO_CD4_BOUNDARY_v1'
t=root/'results/tables'/task; f=root/'results/figures'/task
z=pd.read_csv(transport.RUN/'exports/refit.csv').set_index('barcode')
src=root/'results/LUO_UPSTREAM_RECOMPUTE_v1/run01/remote'
s=pd.read_csv(src/'cell_comparison.csv').set_index('barcode')
s=s.loc[z.index]; row=s.new_cluster.str.replace('LUO_V1_','',regex=False)
col=z.refit_cluster.str.replace('LUO_V1_C','R',regex=False)
tab=pd.crosstab(row,col)
rows=[]
for c,line in tab.iterrows():
    w=line.idxmax(); rows.append(dict(old=c,new=w,common=len(line),overlap=line[w],retention=line[w]/line.sum(),purity=line[w]/tab[w].sum(),reciprocal=tab[w].idxmax()==c))
frame=pd.DataFrame(rows).drop(columns='common');frame.to_csv(t/'cluster_correspondence.csv',index=False)
print(frame[frame.old.isin(['C1','C3','C2','C5','C7','C9'])].round(3).to_string(index=False))
uv=z.iloc[:,1:3].to_numpy();v=pd.read_csv(transport.RUN/'exports/marker_counts.csv').set_index('barcode').loc[z.index]
order=np.random.default_rng(20260827).permutation(len(z))
fig,axes=plt.subplots(2,3,figsize=(12,7.7)); ax=axes.flat[0]
palette=plt.get_cmap('tab20').colors
ax.scatter(*uv[order].T,s=1.5,c=[palette[int(k[1:])%20] for k in col.iloc[order]],alpha=.65,linewidths=0,rasterized=True)
for k in col.unique():
    x,y=np.median(uv[col==k],axis=0);ax.text(x,y,k,fontsize=7,ha='center',bbox=dict(facecolor='white',edgecolor='none',alpha=.7,pad=.3))
ax.set_title('Refit clusters')
for ax,g in zip(axes.flat[1:],['TCF7','LEF1','CCR7','GZMK','NKG7']):
    x=np.log1p(v[g]/v.library_size*10000).to_numpy();top=np.quantile(x,.99)
    ax.scatter(*uv.T,s=1.4,c='#d8dce0',linewidths=0,rasterized=True)
    pos=order[x[order]>0];h=ax.scatter(*uv[pos].T,s=2,c=x[pos],cmap='viridis',vmin=0,vmax=top,linewidths=0,rasterized=True);fig.colorbar(h,ax=ax,shrink=.6)
    ax.set_title(g)
for ax in axes.flat:ax.set_aspect('equal');ax.set_xticks([]);ax.set_yticks([])
fig.text(.5,.015,'15,681 cells from five human vascular datasets | H30 refit | RNA log1p(count / library x 10,000), color capped at each gene\'s 99th percentile | v1',ha='center',fontsize=8)
fig.tight_layout(rect=(0,.035,1,1));fig.savefig(f/'refit_markers.png',dpi=180);plt.close(fig)

