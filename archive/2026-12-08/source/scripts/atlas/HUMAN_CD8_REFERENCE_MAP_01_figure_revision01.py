"""Two authorized presentation-only repairs; preserve originals and table hashes."""
from pathlib import Path
import json, hashlib
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01'
F=RUN/'figures';T=RUN/'tables'
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def pct(p): return '0%' if p==0 else '<0.1%' if p<.001 else f'{p:.1%}'
def save(fig,name):
 for ext in ['png','pdf']:
  p=F/f'{name}.{ext}';assert not p.exists();fig.savefig(p,dpi=180,bbox_inches='tight',facecolor='white')
 plt.close(fig)
if __name__=='__main__':
 paths=list(T.glob('*.csv'));pre={str(p):sha(p) for p in paths}
 plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
 labels=json.loads((RUN/'mapping/support_semantics.json').read_text())['label_order']+['NA']
 order=list(map(str,range(11)))
 c=pd.read_csv(T/'cluster_label_summary.csv',keep_default_na=False,dtype={'group':str})
 counts=c.pivot(index='group',columns='author_label',values='n').reindex(index=order,columns=labels).astype(float)
 prop=counts.div(counts.sum(axis=1),axis=0)
 fig,axs=plt.subplots(1,2,figsize=(13,6.5))
 for ax,mat,title,fmt in [(axs[0],counts,'Cell count','n'),(axs[1],prop,'Fraction of all cluster cells','p')]:
  im=ax.imshow(mat,cmap='Blues',aspect='auto',vmin=0,vmax=(1 if fmt=='p' else None));ax.set_xticks(range(8),labels,rotation=45,ha='right');ax.set_yticks(range(11),[f'C{x} (n={int(counts.loc[x].sum())})' for x in order]);ax.set_title(title)
  for i in range(11):
   for j in range(8):
    v=mat.iloc[i,j];ax.text(j,i,str(int(v)) if fmt=='n' else pct(v),ha='center',va='center',fontsize=8,color='black' if v<mat.to_numpy().max()*.55 else 'white')
  fig.colorbar(im,ax=ax,shrink=.75,format=PercentFormatter(1) if fmt=='p' else None)
 fig.tight_layout();save(fig,'02_cluster_label_heatmap_v2')
 markers='TCF7 LEF1 CCR7 SELL IL7R GZMK PDCD1 TOX TIGIT HAVCR2 LAG3 CTLA4 GZMB GNLY PRF1 FOS JUN HLA-DRA MKI67 ISG15'.split()
 e=pd.read_csv(T/'expression_support_descriptive.csv',keep_default_na=False,dtype={'group':str});part=e[e.scope.eq('author_label')].copy()
 for col in ['mean_data','detection_fraction']:part[col]=pd.to_numeric(part[col],errors='coerce')
 fig=plt.figure(figsize=(14,5.2));ax=fig.add_axes([.13,.23,.72,.64]);cax=fig.add_axes([.89,.53,.016,.30]);lax=fig.add_axes([.875,.19,.10,.23]);lax.axis('off')
 for i,g in enumerate(labels):
  rows=part[part.group.eq(g)].set_index('gene').reindex(markers)
  sc=ax.scatter(np.arange(20),np.repeat(i,20),s=rows.detection_fraction.fillna(0)*180,c=rows.mean_data,cmap='viridis',vmin=0,vmax=pd.to_numeric(e.mean_data,errors='coerce').max(),edgecolors='#555555',linewidths=.25)
 ax.set_xticks(range(20),markers,rotation=45,ha='right');ax.set_yticks(range(len(labels)),labels);ax.set_ylim(len(labels)-.5,-.5)
 ax.set_title('Existing canonical RNA: mean normalized data / fraction counts > 0')
 fig.colorbar(sc,cax=cax,label='Mean original normalized RNA data')
 for size in [.25,.5,1.]:lax.scatter([],[],s=size*180,c='white',edgecolors='#555555',label=f'{size:.0%}')
 lax.legend(title='Detection',loc='center left',frameon=False)
 save(fig,'07_marker_by_reference_label_v2')
 assert all(sha(p)==pre[str(p)] for p in paths)
 old=json.loads((F/'figure_manifest.json').read_text());replacement={'02_cluster_label_heatmap':'02_cluster_label_heatmap_v2','07_marker_by_reference_label':'07_marker_by_reference_label_v2'}
 active=[]
 for item in old:
  row=dict(item);row['original_name']=row['name'];row['name']=replacement.get(row['name'],row['name']);row['visual_QA']='PENDING_FINAL_QA';active.append(row)
 (F/'figure_manifest_v2.json').write_text(json.dumps(active,indent=2))
 receipt={'status':'RENDERED_AWAITING_VISUAL_QA','table_hashes_unchanged':True,'table_sha256':pre,'replaced':replacement,'old_figures_preserved':True,'M2_recomputed':False,'RDS_reads':0,'SSH_calls':0,'color_scales_and_data_unchanged':True,'NA_empty_row_visible':True}
 (F/'figure_revision01_receipt.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt))
