"""Static descriptive scientific figures; no new embeddings, scores or inference."""
from pathlib import Path
import json
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01';T=RUN/'tables';F=RUN/'figures'
markers='TCF7 LEF1 CCR7 SELL IL7R GZMK PDCD1 TOX TIGIT HAVCR2 LAG3 CTLA4 GZMB GNLY PRF1 FOS JUN HLA-DRA MKI67 ISG15'.split()
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
figures=[]
def save(fig,name,source,note):
 for ext in ['png','pdf']:
  path=F/f'{name}.{ext}';assert not path.exists();fig.savefig(path,dpi=180,bbox_inches='tight',facecolor='white')
 figures.append({'name':name,'source':source,'legend':note,'visual_QA':'PENDING_MODEL_RENDER_INSPECTION'});plt.close(fig)
def stack(table,name,title,order=None):
 groups=order if order is not None else table['group'].drop_duplicates().tolist()
 for page,start in enumerate(range(0,len(groups),18),1):
  chosen=groups[start:start+18];pv=table.pivot(index='group',columns='author_label',values='proportion_all').reindex(index=chosen,columns=labels).fillna(0)
  ns=table.groupby('group').total_input_n.first();fig,ax=plt.subplots(figsize=(11,max(4,len(chosen)*.34+1.8)));left=np.zeros(len(chosen))
  for lab in labels:
   v=pv[lab].to_numpy();ax.barh(np.arange(len(chosen)),v,left=left,color=palette[lab],label=lab,height=.75);left+=v
  ax.set_yticks(range(len(chosen)),[f'{g} (n={int(ns[g])})' for g in chosen]);ax.invert_yaxis();ax.set_xlim(0,1);ax.xaxis.set_major_formatter(PercentFormatter(1));ax.set_xlabel('Fraction of all cells in row, including author NA');ax.set_title(title)
  ax.legend(ncol=4,bbox_to_anchor=(0,-.22),loc='upper left',frameon=False,fontsize=9);fig.tight_layout()
  save(fig,f'{name}_page{page}',name,'HUMAN-CD8-REFERENCE-MAP-01 v1; descriptive cell composition only; units are not assumed donors; unknown aggregates are not samples.')
if __name__=='__main__':
 cells=pd.read_csv(T/'cell_reference_predictions.csv',keep_default_na=False,dtype={'cluster':str})
 labels=json.loads((RUN/'mapping/support_semantics.json').read_text())['label_order']+['NA']
 raw=json.loads((RUN/'mapping/reference_palette.json').read_text());fallback=['#edbe2a','#A58AFF','#53B400','#F8766D','#00B6EB','#d1cfcc','#FF0000']
 if isinstance(raw,dict) and all(l in raw for l in labels[:-1]):palette={l:raw[l][0] if isinstance(raw[l],list) else raw[l] for l in labels[:-1]}
 elif isinstance(raw,list) and len(raw)==7:palette=dict(zip(labels[:-1],raw))
 else:palette=dict(zip(labels[:-1],fallback))
 palette['NA']='#777777';(F/'palette.json').write_text(json.dumps(palette,indent=2))
 coords=pd.read_csv(RUN/'mapping/query_umap.csv');ref=pd.read_csv(RUN/'mapping/reference_umap.csv');assert coords.barcode.tolist()==cells.barcode.tolist()
 cluster_colors=['#1f77b4','#ff7f0e','#2ca02c','#d62728','#9467bd','#8c564b','#e377c2','#7f7f7f','#bcbd22','#17becf','#183153']
 dataset_order=sorted(cells.dataset.unique());dataset_colors=dict(zip(dataset_order,['#31688e','#35b779','#fde725','#440154','#e76f51','#4d4d4d']))
 fig,axs=plt.subplots(1,3,figsize=(20,6))
 for ax,col,pal,title in zip(axs,['author_label','cluster','dataset'],[palette,dict(zip(map(str,range(11)),cluster_colors)),dataset_colors],['Author reference labels','Frozen 11 clusters','Dataset (not disease inference)']):
  ax.scatter(ref.iloc[:,-2],ref.iloc[:,-1],s=2,color='#dddddd',alpha=.5,rasterized=True)
  for key,color in pal.items():
   ix=cells[col].eq(key).to_numpy();ax.scatter(coords.loc[ix].iloc[:,-2],coords.loc[ix].iloc[:,-1],s=3,color=color,alpha=.6,label=f'{key} (n={ix.sum()})',rasterized=True)
  ax.set_title(title);ax.set_xlabel('Reference-space UMAP 1');ax.set_ylabel('Reference-space UMAP 2');ax.legend(loc='upper left',bbox_to_anchor=(1,1),markerscale=3,fontsize=8,frameon=False)
 fig.suptitle('All 16,323 query cells; author-projected coordinates, no new UMAP',fontsize=12);fig.tight_layout()
 save(fig,'01_reference_projection','mapping/query_umap.csv; mapping/reference_umap.csv; tables/cell_reference_predictions.csv','Reference CD8 TIL v1; reference background gray. Projection is not identity certification or proof of batch removal.')
 cluster=pd.read_csv(T/'cluster_label_summary.csv',keep_default_na=False,dtype={'group':str});order=list(map(str,range(11)))
 counts=cluster.pivot(index='group',columns='author_label',values='n').reindex(index=order,columns=labels).astype(float);prop=counts.div(counts.sum(axis=1),axis=0)
 fig,axs=plt.subplots(1,2,figsize=(13,6.5))
 for ax,mat,title,fmt in [(axs[0],counts,'Cell count','n'),(axs[1],prop,'Fraction of all cluster cells','p')]:
  im=ax.imshow(mat,cmap='Blues',aspect='auto',vmin=0,vmax=(1 if fmt=='p' else None));ax.set_xticks(range(8),labels,rotation=45,ha='right');ax.set_yticks(range(11),[f'C{x} (n={int(counts.loc[x].sum())})' for x in order]);ax.set_title(title)
  for i in range(11):
   for j in range(8):ax.text(j,i,str(int(mat.iloc[i,j])) if fmt=='n' else f'{mat.iloc[i,j]:.0%}',ha='center',va='center',fontsize=8,color='black' if mat.iloc[i,j]<(mat.to_numpy().max()*.55) else 'white')
  fig.colorbar(im,ax=ax,shrink=.75,format=PercentFormatter(1) if fmt=='p' else None)
 fig.tight_layout();save(fig,'02_cluster_label_heatmap','tables/cluster_label_summary.csv','All-cell denominator includes author NA; classes remain distinct from frozen annotations.')
 cu=pd.read_csv(T/'cohort_unit_label_summary.csv',keep_default_na=False)
 stack(cu[cu.scope.eq('cohort')],'03_cohort_distribution','Reference labels by dataset')
 stack(cu[cu.scope.eq('working_unit')],'04_unit_distribution','Reference labels by descriptive working unit')
 legacy=pd.read_csv(T/'legacy_membership_mapping.csv',keep_default_na=False);stack(legacy,'05_frozen_roles','Frozen roles mapped descriptively',['candidate127','supporting473','neither'])
 fig,axs=plt.subplots(1,2,figsize=(12,5))
 for ax,col in zip(axs,['author_confidence','margin']):
  vals=[pd.to_numeric(cells.loc[cells.dataset.eq(g),col],errors='coerce').dropna().to_numpy() for g in dataset_order];ax.boxplot(vals,tick_labels=dataset_order,showfliers=False);ax.tick_params(axis='x',labelrotation=30);ax.set_ylim(0,1);ax.set_title(col+' (median / IQR)');ax.set_ylabel('Support statistic, not calibrated probability')
 fig.tight_layout();save(fig,'06_prediction_distributions','tables/cell_reference_predictions.csv; tables/prediction_diagnostics.csv','Cell-level descriptive distributions; no inferential P values or donor replication implied. Author confidence omits its NA values; available n/NA/ties in diagnostic table.')
 e=pd.read_csv(T/'expression_support_descriptive.csv',keep_default_na=False,dtype={'group':str})
 for scope,groups,name in [('author_label',labels,'07_marker_by_reference_label'),('cluster',order,'08_marker_by_frozen_cluster')]:
  part=e[e.scope.eq(scope)].copy();part['mean_data']=pd.to_numeric(part.mean_data,errors='coerce');part['detection_fraction']=pd.to_numeric(part.detection_fraction,errors='coerce');fig,ax=plt.subplots(figsize=(14,max(5,len(groups)*.4+2)))
  for i,g in enumerate(groups):
   rows=part[part.group.eq(g)].set_index('gene').reindex(markers);sc=ax.scatter(np.arange(20),np.repeat(i,20),s=rows.detection_fraction.fillna(0)*180,c=rows.mean_data,cmap='viridis',vmin=0,vmax=pd.to_numeric(e.mean_data,errors='coerce').max(),edgecolors='#555555',linewidths=.25)
  ax.set_xticks(range(20),markers,rotation=45,ha='right');ax.set_yticks(range(len(groups)),groups);ax.invert_yaxis();ax.set_title('Existing canonical RNA: mean normalized data / fraction counts > 0');fig.colorbar(sc,ax=ax,label='Mean original normalized RNA data',shrink=.6)
  for size in [.25,.5,1.]:ax.scatter([],[],s=size*180,c='white',edgecolors='#555555',label=f'{size:.0%}')
  ax.legend(title='Detection',bbox_to_anchor=(1,0),loc='lower left',frameon=False);fig.tight_layout();save(fig,name,'tables/expression_support_descriptive.csv','Only 20 preregistered markers from accepted existing canonical values; no rescoring/DE. Empty NA label rows indicate no cells, not zero gene expression.')
 (F/'figure_manifest.json').write_text(json.dumps(figures,indent=2));print(json.dumps({'figures':len(figures),'formats':['png','pdf'],'visual_QA':'PENDING'}))
