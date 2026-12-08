from remote import root,transport
import numpy as np, pandas as pd
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
t=root/'results/tables/LUO_CD4_BOUNDARY_v1'; exports=transport.RUN/'exports'
parent=root/'results/LUO_UPSTREAM_RECOMPUTE_v1/run01/remote'
fig=root/'results/figures/LUO_CD4_BOUNDARY_v1';fig.mkdir(parents=True,exist_ok=True)
def read(folder,name):
    df=pd.read_csv(folder/name).set_index('barcode')
    assert df.index.is_unique
    return df
meta=read(parent,'cell_comparison.csv'); cnt=read(exports,'marker_counts.csv')
ids=read(t,'candidate642.csv').index
keep=meta.index[~meta.index.isin(ids)]
assert meta.index.equals(cnt.index) and len(keep)==15681
clusters=meta.new_cluster.str.replace('LUO_V1_','',regex=False)
pairs=[('C1','C3'),('C2','C5'),('C7','C9')]
def batches(a,b):
    n=pd.crosstab(meta.loc[keep,'sample_batch'],clusters.loc[keep])
    return n.index[(n[a]>=10)&(n[b]>=10)]
genes=cnt.columns.drop('library_size')
markers=[]
for a,b in pairs:
    bs=batches(a,b)
    for name,ix in [('baseline',meta.index),('filtered',keep)]:
        columns=[]
        det=[]
        for c in [a,b]:
            m=cnt.loc[ix[clusters.loc[ix]==c]]
            ag=m.groupby(meta.sample_batch).sum().loc[bs]
            columns.append(np.log2(1+ag[genes].div(ag.library_size,axis=0)*1e6))
            det.append((m[genes]>0).mean())
        delta=columns[0]-columns[1]; med=delta.median(); direction=(np.sign(delta)==np.sign(med)).mean()
        ok=(med.abs()>=.5)&(direction>=.75)&(np.maximum(*det)>=.1)&(len(bs)>=3)
        markers.append(pd.DataFrame(dict(pair=a+'/'+b,arm=name,batches=len(bs),median_delta=med,direction=direction,passes=ok)))
markers=pd.concat(markers).rename_axis('gene').reset_index()
markers.to_csv(t/'matched_marker_effects.csv',index=False)
print(markers[markers.passes].groupby(['pair','arm']).gene.agg(','.join))
# Compare common barcodes and assign equal weight to each direction of a boundary.
x=read(parent,'new_harmony_coordinates.csv').loc[keep].to_numpy(); new=read(exports,'refit.csv')
assert new.index.equals(keep) and np.isfinite(new.iloc[:,1:].values).all()
y=new.iloc[:,3:].to_numpy();assert x.shape==y.shape==(15681,30)
def pair_cross(space,labels):
    k=min(20,len(labels)-1); norm=np.einsum('ij,ij->i',space,space)
    mixes=[]
    for start in range(0,len(space),256):
        sub=space[start:start+256]
        dist=norm[start:start+len(sub),None]+norm[None,:]-2*sub@space.T
        dist[np.arange(len(sub)),start+np.arange(len(sub))]=np.inf
        neighbors=dist.argpartition(k-1,axis=1)[:,:k]
        mixes.extend((labels[neighbors]!=labels[start:start+len(sub),None]).mean(axis=1))
    return np.mean([np.mean(np.asarray(mixes)[labels==c]) for c in np.unique(labels)])
rows=[]; lab=clusters.loc[keep].to_numpy(); s=meta.loc[keep,'sample_batch'].to_numpy()
for a,b in pairs:
    for batch in ['ALL',*batches(a,b)]:
        mask=np.isin(lab,[a,b])
        if batch!='ALL': mask &= s==batch
        z1,z2=[pair_cross(space[mask],lab[mask]) for space in [x,y]]
        rows.append(dict(pair=a+'/'+b,batch=batch,original=z1,refit=z2,change=z2-z1))
geo=pd.DataFrame(rows);geo.to_csv(t/'common_cell_boundary.csv',index=False)
print(geo[geo.batch=='ALL']); print(geo[geo.batch!='ALL'].groupby('pair').change.agg(['median',lambda v:(v<0).sum(),'size']))
newlab=new.refit_cluster.str.replace('LUO_V1_C','R',regex=False); cross=pd.crosstab(clusters.loc[keep],newlab)
cross.to_csv(t/'old_new_labels.csv');print(cross.loc[['C7','C9']])
u=read(parent,'new_umap_coordinates.csv').loc[keep].values; v=new.iloc[:,1:3].to_numpy()
labels=[f'C{i}' for i in range(13)]
colors=dict(zip(labels,plt.get_cmap('tab20').colors[:13])); order=np.random.default_rng(20260827).permutation(len(keep))
f,axes=plt.subplots(1,2,figsize=(11,5.7))
for ax,uv,title in zip(axes,[u,v],['Original fit | common cells','Refit after excluding 642 candidates']):
    ax.scatter(*uv[order].T,c=[colors[c] for c in lab[order]],s=2,alpha=.65,linewidths=0,rasterized=True)
    for c in ['C1','C3','C2','C5','C7','C9']:
        xx,yy=np.median(uv[lab==c],axis=0); ax.text(xx,yy,c,ha='center',fontsize=9,bbox=dict(facecolor='white',edgecolor='none',alpha=.75,pad=.6))
    ax.set_aspect('equal');ax.set_title(title);ax.set_xticks([]);ax.set_yticks([])
f.legend([plt.Line2D([],[],marker='o',linestyle='',color=colors[c]) for c in labels],labels,loc='lower center',ncol=7,frameon=False)
f.suptitle('Same 15,681 cells colored by original H30 labels')
f.text(.5,.125,'Five human vascular datasets | Harmony 30 PCs, fixed UMAP | CD4 boundary sensitivity v1',ha='center',fontsize=9)
f.tight_layout(rect=(0,.16,1,.94));f.savefig(fig/'common_cells.png',dpi=200);plt.close(f)
