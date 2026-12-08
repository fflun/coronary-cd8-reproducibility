from protein_background01_control import *
import pandas as pd,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
T=W/'tables';F=W/'figures';s=pd.read_csv(T/'branch_summary.csv');target=pd.read_csv(T/'focus_targets.csv');bs=list(s.branch)
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
fig,axes=plt.subplots(1,2,figsize=(13,5.4))
for ax,e,title in zip(axes,['HLA-DRB1','IFNg_RESPONSE'],['HLA-DRB1 | log2FC','IFN-gamma response | NES']):
 q=target[target.endpoint==e].set_index('branch').loc[bs]
 for i,(b,r) in enumerate(q.iterrows()):
  if np.isfinite(r.effect):ax.scatter(r.effect,i,s=65,facecolor='#206e85' if r.q<.05 else 'white',edgecolor='#206e85');ax.text(r.effect+.07,i+.13,f'q={r.q:.4g}',fontsize=9)
  else:ax.text(-1.5,i,'Not fit: 4 pairs, df=3' if b=='Vallejo_Tcm' else 'Below expression filter',fontsize=9,va='center')
 ax.axvline(0,color='grey',ls=':');ax.set_yticks(range(len(bs)),bs);ax.set_ylim(4.5,-.6);ax.set_title(title);ax.set_xlabel('AB minus nonAB (negative = AB lower)');ax.set_xlim(-2.3,.8)
fig.suptitle('GSE314596 | patient-paired edgeR 4.8.2 / frozen41 fgsea 1.36.2\nFilled symbols: within-branch BH q < 0.05; unavailable is not a null effect',fontsize=12)
fig.tight_layout(rect=(0,0,1,.87));fig.savefig(F/'focus_results.png',dpi=160);fig.savefig(F/'focus_results.pdf');plt.close(fig)
pg=pd.read_csv(T/'all_branches_all41.csv');sets=json.loads((W/'inputs/gene_sets41.json').read_text());pv=pg.pivot(index='pathway',columns='branch',values='NES').reindex(index=list(sets),columns=bs);qv=pg.pivot(index='pathway',columns='branch',values='q_BH_all').reindex_like(pv)
fig,ax=plt.subplots(figsize=(12,14));cm=plt.get_cmap('RdBu_r').copy();cm.set_bad('#dedede');im=ax.imshow(np.ma.masked_invalid(pv.to_numpy()),cmap=cm,vmin=-2.5,vmax=2.5,aspect='auto');ax.set_yticks(range(41),[x.replace('HALLMARK_','') for x in pv.index],fontsize=8);ax.set_xticks(range(len(bs)),bs,rotation=35,ha='right');fig.colorbar(im,ax=ax,shrink=.5,label='NES: AB minus nonAB')
for i in range(41):
 for j in range(len(bs)):
  if np.isfinite(qv.iloc[i,j]) and qv.iloc[i,j]<.05:ax.text(j,i,'*',ha='center',va='center')
fig.suptitle('GSE314596 | complete frozen41; no P/FC prefilter\nfgsea 1.36.2, 10,000 permutations; * within-branch BH < .05; grey = unavailable',fontsize=11)
fig.tight_layout(rect=(0,0,1,.96));fig.savefig(F/'all41_results.png',dpi=150);fig.savefig(F/'all41_results.pdf');plt.close(fig)
put(W/'receipts/figure_layout_repair.json',dict(reason='Initial focus unavailable-label overflow and heatmap title clipping observed in direct image QA',changes='Shorter unavailable labels, explicit y margins, wider heatmap with figure title and grey NA',scientific_reruns=0))
