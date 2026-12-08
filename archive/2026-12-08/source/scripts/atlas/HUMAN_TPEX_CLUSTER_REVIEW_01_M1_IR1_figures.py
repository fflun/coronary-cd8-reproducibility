"""Two preregistered static original-readout figures; no scores or identity cutoffs."""
import os,json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from HUMAN_TPEX_CLUSTER_REVIEW_01_M1_IR1_summaries import ROOT,RUN,OLD,read,out,js,sha,now
def main():
 started=now();F=RUN/'figures';paths=[F/'01_fixed93_canonical_summary.png',F/'02_fixed8_pair_detection.png'];assert not any(p.exists() for p in paths)
 cfg=json.loads((OLD/'input_config.json').read_text(encoding='utf-8'));genes=cfg['fixed_genes']
 r=read(RUN/'summaries/canonical_cluster_summary.csv');d=r[r.layer=='data'].copy();out('tables','figure01_data',d)
 rev=read(ROOT/'results/tables/atlas_CD8_only_reviewed_partition_v1_cluster_decisions.csv').set_index('cluster')
 plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.titleweight':'bold'})
 fig,axes=plt.subplots(3,1,figsize=(24,17));fig.subplots_adjust(left=.08,right=.95,bottom=.24,top=.9,hspace=.6)
 norm=matplotlib.colors.Normalize(vmin=0,vmax=float(d['mean'].max()))
 for panel,ax in enumerate(axes):
  block=genes[panel*31:(panel+1)*31]
  for i,g in enumerate(block):
   part=d[d.gene==g].sort_values('cluster')
   for _,x in part.iterrows():
    if not x.feature_present:ax.scatter(i,x.cluster,marker='x',s=25,c='#aa5963',linewidths=1.1)
    elif x.detection_fraction==0:ax.scatter(i,x.cluster,s=8,facecolors='none',edgecolors='#999999',linewidths=.6)
    else:ax.scatter(i,x.cluster,s=160*x.detection_fraction,c=[x['mean']],cmap='viridis',norm=norm,linewidths=0)
  ax.set(xticks=range(31),xticklabels=block,yticks=range(11),yticklabels=[f'C{c} (n={int(rev.loc[c,"n_cells"])})' for c in range(11)],xlim=(-.6,30.6),ylim=(10.6,-.6))
  ax.tick_params(axis='x',labelrotation=60);ax.set_title(f'Fixed alphabetical block {panel+1}/3 (not selected by results)',loc='left',fontsize=13)
  ax.grid(color='#eceeef',linewidth=.4);ax.set_axisbelow(True)
 fig.suptitle('Canonical RNA: all 93 requested genes across frozen CD8 clusters',x=.08,ha='left',fontsize=23,y=.973)
 fig.text(.08,.935,'16,323 cells / 11 reviewed clusters. Dot area: counts-detection fraction; color: mean original RNA data (not scaled or reranked).',fontsize=13)
 cax=fig.add_axes([.08,.182,.25,.013]);cb=fig.colorbar(matplotlib.cm.ScalarMappable(norm=norm,cmap='viridis'),cax=cax,orientation='horizontal');cb.set_label('Mean original RNA data (same scale in all blocks)',fontsize=11)
 handles=[plt.scatter([],[],s=160*p,color='#63778b',label=f'{int(p*100)}% detected') for p in (.25,.5,1)]
 handles+=[plt.scatter([],[],marker='x',s=25,color='#aa5963',label='Feature absent: NA'),plt.scatter([],[],s=8,facecolors='none',edgecolors='#999999',label='Measured 0%')]
 fig.legend(handles=handles,loc='upper left',bbox_to_anchor=(.39,.2),ncol=3,frameon=False,fontsize=11)
 labels=[f'C{c}: {rev.loc[c,"broad_annotation_reviewed_v1"]} / {rev.loc[c,"state_reviewed_v1"]}' for c in range(11)]
 fig.text(.08,.123,'Reviewed labels retained:\n'+'\n'.join(labels[:6]),va='top',fontsize=9)
 fig.text(.54,.123,'\n'.join(labels[6:]),va='top',fontsize=9)
 fig.text(.08,.025,'CXCL13 and TRAV1-2 are absent from this RNA feature space, not observed biological negatives. Counts/data > 0 agreement verified for present genes.\nSource: sealed canonical_cell_values.csv.gz → summaries/canonical_cluster_summary.csv; HUMAN-TPEX-CLUSTER-REVIEW-01-M1-IR1. Detection is not Tpex positivity.',fontsize=10)
 fig.savefig(paths[0],dpi=140);plt.close(fig)
 p=read(RUN/'pairs/same_cell_pair_descriptions.csv');out('tables','figure02_data',p)
 fig,axes=plt.subplots(2,4,figsize=(25,12));fig.subplots_adjust(left=.075,right=.975,top=.82,bottom=.235,wspace=.4,hspace=.35)
 categories=['n_both_detected','n_a_only','n_b_only','n_neither_detected'];colors=['#67618a','#4b829c','#d2aa5d','#d6d9df'];names=['A and B detected','A only','B only','Neither detected'];hatches=['','//','..','']
 for ax,(ga,gb) in zip(axes.flat,cfg['pairs']):
  x=p[(p.gene_a==ga)&(p.gene_b==gb)].sort_values('cluster');left=np.zeros(11)
  assert x.n_pair_measured.notna().all()
  for col,color,name,hatch in zip(categories,colors,names,hatches):
   values=x[col].to_numpy()/x.n_pair_measured.to_numpy()*100;ax.barh(range(11),values,left=left,color=color,label=name,hatch=hatch,edgecolor='white',linewidth=.3);left+=values
  assert np.allclose(left,100)
  ax.set(yticks=range(11),yticklabels=[f'C{c} (n={int(rev.loc[c,"n_cells"])})' for c in range(11)],xlim=(0,100),xticks=[0,25,50,75,100],xlabel='Jointly measurable cells (%)')
  ax.invert_yaxis();ax.set_title(f'A: {ga}  /  B: {gb}',loc='left',fontsize=13);ax.grid(axis='x',color='#e8eaec',linewidth=.4);ax.set_axisbelow(True)
 fig.suptitle('Eight fixed pairs: same-cell technical RNA detection',x=.075,ha='left',fontsize=23,y=.98)
 fig.text(.075,.934,'All 8 pairs measurable in all 16,323 cells. Detection = original counts > 0; four cells-of-table categories sum to the measured denominator.',fontsize=13)
 handles,labels=axes.flat[0].get_legend_handles_labels();fig.legend(handles,labels,loc='upper left',bbox_to_anchor=(.07,.911),ncol=4,frameon=False,fontsize=12)
 fig.text(.075,.16,'Each cell is displayed in multiple fixed pairs; these are not independent pieces of identity evidence. No pair-AND filtering, p-values, new scores or thresholds.\nOriginal counts/data continuous values and mean/median/IQR are retained in the pair tables; this figure shows detection, not expression strength.\nCluster labels/backgrounds: same frozen reviewed partition shown in Figure 1. Units and datasets are not pooled into an independent-donor inference.\nSource: pairs/same_cell_pair_descriptions.csv; HUMAN-TPEX-CLUSTER-REVIEW-01-M1-IR1. Target identity is NOT upgraded.',fontsize=12,va='top')
 fig.savefig(paths[1],dpi=140);plt.close(fig)
 js(RUN/'logs/figures_receipt.json',dict(pid=os.getpid(),start=started,end=now(),figures=[dict(path=p.relative_to(RUN).as_posix(),sha256=sha(p),bytes=p.stat().st_size) for p in paths],new_figures=2,old_figures_redrawn=False,visual_QA='PENDING_MAIN_AGENT_INSPECTION'))
 print('Two original-value figures generated; visual QA pending.')
if __name__=='__main__':main()
