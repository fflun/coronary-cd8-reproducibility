"""Descriptive rendering and read-back QA; no new scores, tests, or cell selection."""
import json,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_LUO_STATE_ANNOTATION_REPLICATION_01_v1/run01';D=RUN/'remote'
T=ROOT/'results/tables/HUMAN_CD8_LUO_STATE_ANNOTATION_REPLICATION_01';F=ROOT/'results/figures/HUMAN_CD8_LUO_STATE_ANNOTATION_REPLICATION_01'
T.mkdir(exist_ok=True);F.mkdir(exist_ok=True)
cfg=json.loads((RUN/'config.json').read_text());scores=pd.read_csv(D/'cell_scores.csv');gm=pd.read_csv(D/'group_markers.csv');gs=pd.read_csv(D/'group_scores.csv')
coords=pd.read_csv(RUN/'inputs/umap.csv');old=pd.read_csv(RUN/'inputs/old_group_annotations.csv')
groups=[f'SNN_WORK_{i}' for i in range(15)]
checks=[]
def ck(v,name):
 checks.append({'check':name,'pass':bool(v)})
 if not v:raise AssertionError(name)
ck(len(scores)==16323 and scores.barcode.is_unique,'16323 unique cells')
ck(scores.working_cluster.nunique()==15,'15 groups')
ck(scores.in_candidate127.sum()==127 and scores.in_supporting473.sum()==473,'127 and 473 retained')
ck(set(coords.barcode)==set(scores.barcode),'UMAP keys')
z=scores.merge(coords,on='barcode',suffixes=('','_coordinate'),validate='one_to_one')
ck((z.working_cluster==z.working_cluster_coordinate).all(),'UMAP group agreement')
vs=pd.read_csv(D/'cell_marker_values.csv.gz').merge(scores[['barcode','working_cluster','dataset','sample_id']],on='barcode',validate='many_to_one')
ng=vs.groupby(['working_cluster','gene'],sort=False).agg(n=('count','size'),n_detected=('count',lambda a: int((a>0).sum())),mean_log=('data','mean'),median_log=('data','median')).reset_index()
q=gm.merge(ng,on=['working_cluster','gene'],suffixes=('_r','_py'),validate='one_to_one')
ck(np.array_equal(q.n_r,q.n_py) and np.array_equal(q.n_detected_r,q.n_detected_py),'all marker denominators and detection')
ck(np.allclose(q.mean_log_r,q.mean_log_py,atol=1e-12) and np.allclose(q.median_log_r,q.median_log_py,atol=1e-12),'all marker summaries')
for p in cfg['programs']:
 col=p+'_UCell';sub=gs[gs.program==col].set_index('working_cluster')
 calc=scores.groupby('working_cluster')[col].median()
 ck(np.allclose(calc.loc[groups],sub.loc[groups,'median'],atol=1e-12),'score median '+p)
spot=pd.read_csv(D/'spotcheck_scores.csv');ck(np.allclose(spot.official,spot.recomputed,atol=1e-10),'60 score spotchecks')
for item in json.loads((RUN/'input_manifest.json').read_text(encoding='utf-8')):
 if not item['administrative']:ck(hashlib.sha256(Path(item['path']).read_bytes()).hexdigest()==item['sha256'],'input preserved '+item['copy'])
ck(hashlib.sha256((ROOT/'STATUS.md').read_bytes()).hexdigest()==next(x['sha256'] for x in json.loads((RUN/'input_manifest.json').read_text(encoding='utf-8')) if x['copy']=='STATUS_before.md'),'historical STATUS unchanged before closeout')
# Structural source availability: row presence is not expression or biological negativity.
avp=Path('C:/Users/CYZ20/Documents/Codex/2026-10-11/task/review_snapshot_20261011_v4/repair/output/feature_coverage_v2/all_feature_layer_presence.csv')
av=pd.read_csv(avp);genes=set(cfg['panel'])|set(sum(cfg['programs'].values(),[]));av[av.feature.isin(genes)].to_csv(T/'source_feature_availability.csv',index=False)
for name in ['program_coverage.csv','marker_coverage.csv','group_markers.csv','source_group_markers.csv','sample_group_markers.csv','group_scores.csv','source_group_scores.csv','sample_group_scores.csv','source_sample_coverage.csv','spotcheck_scores.csv']:
 (T/name).write_bytes((D/name).read_bytes())
summary=gs.pivot(index='working_cluster',columns='program',values='median').reindex(groups).join(scores.groupby('working_cluster').size().rename('cells'))
for gene in ['TCF7','CCR7','SELL','IL7R','CD44','NKG7','GZMK','GZMB','PDCD1','TOX']:
 summary[gene+'_pct']=gm[gm.gene==gene].set_index('working_cluster').fraction_detected*100
summary.to_csv(T/'state_evidence_summary.csv')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
def save(fig,name):
 fig.savefig(F/(name+'.png'),dpi=170,bbox_inches='tight');fig.savefig(F/(name+'.pdf'),bbox_inches='tight');plt.close(fig)
panel=['TCF7','SELL','CCR7','IL7R','CD44','NKG7','GZMK','GZMB','PRF1','CCL5','IFNG','PDCD1','TIGIT','CTLA4','LAG3','HAVCR2','TOX','CD3E','CD8A','CD8B']
fig,ax=plt.subplots(figsize=(14,7))
for i,g in enumerate(groups):
 rr=gm[gm.working_cluster==g].set_index('gene').reindex(panel)
 artist=ax.scatter(np.arange(len(panel)),np.repeat(i,len(panel)),s=rr.fraction_detected*180,c=rr.mean_log,cmap='Blues',vmin=0,vmax=gm[gm.gene.isin(panel)].mean_log.max(),edgecolors='#777777',linewidths=.2)
ax.set_xticks(np.arange(len(panel)),panel,rotation=60,ha='right');ax.set_yticks(range(15),[f'{i} (n={int(summary.loc[g,"cells"])})' for i,g in enumerate(groups)]);ax.invert_yaxis();ax.set_ylabel('Frozen SNN group');ax.set_title('Luo marker panel across all 15 frozen CD8 groups')
fig.colorbar(artist,ax=ax,label='Mean LogNormalize expression',pad=.02)
handles=[ax.scatter([],[],s=f*180,facecolor='none',edgecolor='#777777',label=f'{int(f*100)}%') for f in [.1,.5,1]]
ax.legend(handles=handles,title='RNA detected',loc='upper left',bbox_to_anchor=(1.22,1),frameon=False)
fig.text(.08,-.03,'Five human artery cohorts; 16,323 frozen CD8. Descriptive cells, not independent patient replicates.\nNo new clusters or target calling. Missing source rows are not biological-negative evidence.',fontsize=10)
save(fig,'01_Luo_marker_dotplot')
titles={'stem_related':'Stem / memory-related (4 genes)','cytotoxic':'Cytotoxic (6 genes)','exhaustion':'Exhaustion-associated (7 genes)','proliferation':'Proliferation (23 genes)'}
fig,axes=plt.subplots(2,2,figsize=(14,8))
for ax,(p,title) in zip(axes.flat,titles.items()):
 arr=[scores.loc[scores.working_cluster==g,p+'_UCell'].to_numpy() for g in groups]
 ax.boxplot(arr,tick_labels=range(15),showfliers=False,patch_artist=True,boxprops={'facecolor':'#d0dcea'},medianprops={'color':'#8d432b'})
 ax.set_ylim(0,1);ax.set_title(title);ax.set_xlabel('Frozen SNN group');ax.set_ylabel('UCell 2.14.0 score')
fig.suptitle('Original four signatures: cell-level distributions, no significance tests',y=1.01)
fig.tight_layout();fig.text(.06,-.03,'Scores are descriptive RNA programs, not function or Tpex identity. Boxes: median/IQR; whiskers: 1.5 IQR; outliers hidden, cells retained.',fontsize=10);save(fig,'02_four_UCell_distributions')
fig,axes=plt.subplots(2,2,figsize=(11,9))
for ax,(p,title) in zip(axes.flat,titles.items()):
 zt=z.sort_values(p+'_UCell');a=ax.scatter(zt.x,zt.y,c=zt[p+'_UCell'],cmap='Blues',vmin=0,vmax=1,s=2,rasterized=True,linewidths=0);ax.set_title(title);ax.set_xlabel('Original UMAP 1');ax.set_ylabel('Original UMAP 2');fig.colorbar(a,ax=ax,shrink=.75,label='UCell')
fig.suptitle('Existing UMAP reused; embedding not refit',y=1.01);fig.tight_layout();save(fig,'03_existing_UMAP_UCell')
fig,axes=plt.subplots(2,2,figsize=(11,9))
for ax,gene in zip(axes.flat,['TCF7','CD44','IL7R','NKG7']):
 zz=z[['barcode','x','y']].merge(vs.loc[vs.gene==gene,['barcode','data']],on='barcode',validate='one_to_one').sort_values('data')
 a=ax.scatter(zz.x,zz.y,c=zz.data,cmap='Blues',s=2,rasterized=True,linewidths=0);ax.set_title(gene);ax.set_xlabel('Original UMAP 1');ax.set_ylabel('Original UMAP 2');fig.colorbar(a,ax=ax,shrink=.75,label='LogNormalize')
fig.suptitle('Existing UMAP / original marker expression; gene-specific color ranges',y=1.01);fig.tight_layout();save(fig,'04_existing_UMAP_markers')
pd.DataFrame(checks).to_csv(T/'local_readback_QA.csv',index=False)
print(summary.round(4).to_string());print('QA',len(checks),'PASS')
