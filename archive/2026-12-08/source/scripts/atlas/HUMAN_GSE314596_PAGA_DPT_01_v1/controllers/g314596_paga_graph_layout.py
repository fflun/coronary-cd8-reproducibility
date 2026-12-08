"""Improve clipping and labels only; original PNGs, coordinates, edges unchanged."""
from pathlib import Path
import json,itertools
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from g314596_paga_control import W,sha,put,progress
A=W/'remote/analysis';F=W/'figures';cfg=json.loads((W/'inputs/config.json').read_text());states=cfg['state_ids'];colors=['#4477AA','#228833','#CCBB44','#EE6677','#AA3377','#66CCEE','#888888','#DDAA33','#44AA99','#882255','#999933']
before={p.name:sha(p) for p in [A/'global_paga.png',A/'root_selection.png']}
plt.rcParams.update({'font.size':9,'pdf.fonttype':42})
m=pd.read_csv(W/'remote/export/cells.csv',dtype={'cluster':str}).set_index('cell_key');u=pd.read_csv(W/'remote/export/umap.csv',index_col=0).loc[m.index].to_numpy();cent=np.array([np.median(u[m.cluster==s],axis=0) for s in states])
fig,axs=plt.subplots(2,2,figsize=(11,10));offsets={0:(12,7),1:(4,-20),2:(-22,-12),3:(10,10),4:(-28,8),5:(-12,20),6:(12,8),7:(10,-12),8:(12,0),9:(-20,8),10:(10,-15)}
for row,k in enumerate([15,30]):
    w=pd.read_csv(A/f'k{k}/paga_matrix.csv',index_col=0).to_numpy()
    for col,thr in enumerate([.05,.1]):
        ax=axs[row,col]
        for i,j in itertools.combinations(range(11),2):
            if w[i,j]>=thr:ax.plot(cent[[i,j],0],cent[[i,j],1],lw=.5+3*w[i,j],color='#999',alpha=.7,zorder=0)
        ax.scatter(cent[:,0],cent[:,1],s=[50+(m.cluster==s).sum()/2 for s in states],c=colors,zorder=2)
        for i,s in enumerate(states):ax.annotate('C'+s,cent[i],xytext=offsets[i],textcoords='offset points',fontsize=10,weight='bold',zorder=3)
        dx=np.ptp(cent[:,0]);dy=np.ptp(cent[:,1]);ax.set(xlim=(cent[:,0].min()-.16*dx,cent[:,0].max()+.18*dx),ylim=(cent[:,1].min()-.10*dy,cent[:,1].max()+.16*dy),title=f'k{k}, display threshold {thr:.2f}',xlabel='Frozen UMAP node median 1',ylabel='Frozen UMAP node median 2')
fig.legend(handles=[Line2D([0],[0],color='#999',lw=.5+3*w,label=f'weight {w}') for w in [.1,.5,1]],loc='lower center',ncol=3,frameon=False)
fig.suptitle('GSE314596 | global PAGA, all 11 states | undirected connectivity, not transition probability',fontsize=12);fig.tight_layout(rect=[0,.06,1,.95]);fig.savefig(F/'global_paga_layout_v2.png',dpi=180);fig.savefig(F/'global_paga_layout_v2.pdf');plt.close(fig)
coords=pd.read_csv(A/'root_selection_coordinates.csv').set_index('cell_key');roots=pd.read_csv(A/'roots.csv');fig,axs=plt.subplots(1,2,figsize=(12,5))
for ax in axs:
    for s,color in zip(states,colors):
        keys=m.index[m.cluster==s];ax.scatter(coords.loc[keys,'DC1'],coords.loc[keys,'DC2'],s=3,c=color,label='C'+s,rasterized=True)
    ax.scatter(roots.DC1,roots.DC2,marker='*',s=110,c='black',zorder=10);ax.set(xlabel='Oriented nontrivial DC1',ylabel='Oriented DC2')
axs[0].set_title('Full diffusion-coordinate view');axs[0].legend(fontsize=7,ncol=2,loc='upper left');axs[0].margins(.1)
dx=max(np.ptp(roots.DC1),.00002);dy=np.ptp(roots.DC2);axs[1].set(xlim=(roots.DC1.min()-dx,roots.DC1.max()+dx),ylim=(roots.DC2.min()-.4*dy,roots.DC2.max()+.4*dy),title='Display zoom at the three fixed roots')
for r in roots.itertuples():axs[1].annotate(f'root{r.root} | {r.patient}',(r.DC1,r.DC2),xytext=(10,[-15,10,10][r.root-1]),textcoords='offset points',arrowprops={'arrowstyle':'-','color':'black'},fontsize=8)
fig.suptitle('GSE314596 | C6 exploratory anchor | same three barcodes in k15 and k30',fontsize=12);fig.tight_layout(rect=[0,0,1,.94]);fig.savefig(F/'root_selection_layout_v2.png',dpi=180);fig.savefig(F/'root_selection_layout_v2.pdf');plt.close(fig)
assert all(sha(A/n)==h for n,h in before.items());put(W/'receipts/graph_layout.json',dict(status='LAYOUT_ONLY_PASS',original_hashes=before,originals_unchanged=True,scientific_values_changed=False));progress('修复全局图节点裁切和根标签重叠；原图/坐标/边权保留。');print('GRAPH_LAYOUT_PASS')
