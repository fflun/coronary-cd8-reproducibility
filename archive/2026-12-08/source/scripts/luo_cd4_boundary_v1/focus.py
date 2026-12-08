from remote import root,transport
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
t=root/'results/tables/LUO_CD4_BOUNDARY_v1'
f=root/'results/figures/LUO_CD4_BOUNDARY_v1'; f.mkdir(exist_ok=True)
a=pd.read_csv(t/'candidate642.csv')
e=pd.read_csv(root/'results/tables/atlas_CD8_gate01_cell_decisions.csv',usecols=['barcode','cluster','CD8_hits'])
z=a.merge(e,on='barcode',validate='one_to_one'); assert len(z)==642
z.groupby(['cluster','CD8_hits']).size().reset_index(name='n_suspect').to_csv(t/'candidate_entry_origin.csv',index=False)
parent=root/'results/LUO_UPSTREAM_RECOMPUTE_v1/run01/remote'
meta=pd.read_csv(parent/'cell_comparison.csv').set_index('barcode')
r=pd.read_csv(transport.RUN/'exports/marker_counts.csv').set_index('barcode')
r=r.loc[~r.index.isin(a.barcode)]
gs=['TCF7','LEF1','CCR7','SELL','GZMK','NKG7']
frames=[]
for cl in ['C7','C9']:
    m=r[meta.new_cluster.reindex(r.index).eq('LUO_V1_'+cl)]
    m=m.groupby(meta.sample_batch).filter(lambda g:len(g)>=10)
    ag=m.groupby(meta.sample_batch).sum()
    frames.append(np.log2(1+ag[gs].div(ag.library_size,axis=0)*1e6))
delta=(frames[0]-frames[1]).dropna()
assert len(delta)==12
delta.to_csv(t/'C7_C9_by_sample.csv');print(delta.index.to_list())
fig,ax=plt.subplots(figsize=(8,4.7));rng=np.random.default_rng(20260827)
for i,g in enumerate(gs):
    y=delta[g].to_numpy()
    ax.scatter(i+rng.uniform(-.15,.15,len(y)),y,c=np.where(y>0,'#386a99','#b16331'),s=24,alpha=.75)
    ax.plot([i-.22,i+.22],[np.median(y)]*2,'k-',linewidth=2)
ax.axhline(0,color='0.5',linewidth=1);ax.set_xticks(range(len(gs)),gs);ax.set_ylabel('C7 minus C9, log2(CPM + 1)')
ax.set_title('Memory and effector markers across 12 paired sample batches')
fig.text(.5,.015,'GSE314596 | Original H30 labels after 642 exclusions | One dot per batch, line = median | v1',ha='center',fontsize=9)
fig.tight_layout(rect=(0,.05,1,1));fig.savefig(f/'C7_C9_markers.png',dpi=180);plt.close(fig)
