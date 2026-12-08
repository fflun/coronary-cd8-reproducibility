"""Summarize existing exports only; no model fitting and no cell definition."""
from pathlib import Path
import pandas as pd,numpy as np,sys,json
ROOT=Path(__file__).resolve().parents[2];D=ROOT/'results/LUO_TNK_PARENT_v1/run01'/sys.argv[1]
T=ROOT/'results/tables/LUO_TNK_PARENT_v1';T.mkdir(parents=True,exist_ok=True)
md=pd.read_csv(D/'diagnostics/cell_crosswalk.csv.gz').set_index('barcode')
rna=pd.read_csv(D/'context_raw_panel.csv.gz').set_index('barcode').loc[md.index]
qc=pd.read_csv(D/'parent_QC_fields.csv.gz').set_index('barcode').loc[md.index]
adt=pd.read_csv(D/'ADT_cells.csv.gz').set_index('barcode')
rows=[];qcrows=[];maps=[];batchrows=[]
for arm in ['human','mouse']:
 p=pd.read_csv(D/f'{arm}_panel_by_sample.csv.gz')
 for (cl,src,gene),g in p.groupby(['cluster','dataset','gene']):
  ids=md.index[(md[arm+'_cluster']==cl)&md.dataset.eq(src)]
  assert len(ids)>0
  det=rna.loc[ids,gene].gt(0).mean();med=g.delta.median();pos=g.delta.gt(0).mean()
  rows.append(dict(arm=arm,cluster=cl,dataset=src,gene=gene,n=len(ids),evaluable_batches=len(g),median_delta=med,positive_fraction=pos,pct_detected=det,descriptive_positive=len(g)>=3 and med>=.5 and pos>=.75 and det>=.1))
 for cl,g in md.groupby(arm+'_cluster'):
  q=qc.loc[g.index];r=dict(arm=arm,cluster=cl,n=len(g),shared_count_median=g.total_counts_shared.median(),shared_mt_median=g.percent_mt_shared.median(),original_mt_missing=int(q['percent.mt'].isna().sum()))
  for f in ['nCount_RNA','nFeature_RNA','percent.mt','scrublet_score']:
   r[f+'_available']=int(q[f].notna().sum());r[f+'_median']=q[f].median()
  r['doublet_call_observed_values']=json.dumps(q.doublet_call.dropna().astype(str).value_counts().to_dict())
  qcrows.append(r)
  b=g.groupby(['dataset','sample_batch']).size()
  for (src,s),n in b.items():batchrows.append(dict(arm=arm,cluster=cl,dataset=src,sample_batch=s,n=n))
 for old,g in md[md.H30.ge(0)].groupby('H30'):
  for new,k in g.groupby(arm+'_cluster'):
   maps.append(dict(arm=arm,old_H30=old,new_cluster=new,n=len(k),old_total=len(g),old_fraction=len(k)/len(g)))
pd.DataFrame(rows).to_csv(T/'marker_support_by_source.csv',index=False)
pd.DataFrame(qcrows).to_csv(T/'cluster_original_QC_evidence.csv',index=False)
pd.DataFrame(maps).to_csv(T/'old_H30_to_new_TNK_fraction.csv',index=False)
pd.DataFrame(batchrows).to_csv(T/'new_cluster_sample_counts.csv',index=False)
# Describe old C7/C9 marker and protein support in the matched parent context.
oldrows=[]
for cl,g in md[md.H30.isin([7,9])].groupby('H30'):
 for src,s in g.groupby('dataset'):
  r=dict(old_H30=cl,dataset=src,n=len(s),sample_batches=s.sample_batch.nunique())
  for gene in ['TCF7','LEF1','CCR7','CD8A','CD8B','CD4','CD44','SELL','NKG7','GZMK','GZMB','PDCD1','TOX','SLAMF6']:
   r['pct_'+gene]=rna.loc[s.index,gene].gt(0).mean()
  ids=s.index.intersection(adt.index);r['ADT_n']=len(ids)
  for f in ['CLR_CD3D.1','CLR_CD4.1','CLR_CD8A.1','CLR_CCR7.1','CLR_SELL.1']:
   if f in adt:r[f+'_median']=adt.loc[ids,f].median()
  oldrows.append(r)
pd.DataFrame(oldrows).to_csv(T/'old_C7_C9_multimarker_source_evidence.csv',index=False)
memory=[]
for arm,cs in [('human',[3,4]),('mouse',[5,10])]:
 for c in cs:
  z=md[md[arm+'_cluster'].eq(c)]
  groups={'all':z,'old_C7':z[z.H30.eq(7)],**{f'entry_{k}':v for k,v in z.groupby('old_entry')}}
  for label,g in groups.items():
   r=dict(arm=arm,cluster=c,subgroup=label,n=len(g),batches=g.sample_batch.nunique())
   for gene in ['TCF7','LEF1','CCR7','SELL','CD8A','CD8B','CD4','CD44','NKG7','GZMK','PDCD1','TOX']:
    r['pct_'+gene]=rna.loc[g.index,gene].gt(0).mean()
   ids=g.index.intersection(adt.index);r['ADT_n']=len(ids)
   for f in ['CLR_CD3D.1','CLR_CD4.1','CLR_CD8A.1','CLR_CCR7.1','CLR_SELL.1']:
    r[f+'_median']=adt.loc[ids,f].median()
   memory.append(r)
pd.DataFrame(memory).to_csv(T/'memory_cluster_entry_subgroups.csv',index=False)
# Outside-context mixed parent cells remain outside. Co-detection is not a gate.
m=pd.read_csv(D/'mixed_boundary_raw_panel.csv.gz');out=[]
for (src,s,cl,lab),g in m.groupby(['dataset','sample_batch','cluster','major_type_reviewed']):
 r=dict(dataset=src,sample_batch=s,parent_cluster=cl,parent_label=lab,n=len(g),action='outside_context_pending_no_automatic_recovery')
 for f in ['CD3D','CD3E','TRAC','CD8A','CD8B','CD4','LST1','TYROBP','MS4A1','CD79A']:
  r['pct_'+f]=g[f].gt(0).mean()
 r['T_three_co_detected']=int(g[['CD3D','CD3E','TRAC']].gt(0).all(axis=1).sum())
 r['CD8A_B_co_detected']=int(g[['CD8A','CD8B']].gt(0).all(axis=1).sum())
 out.append(r)
pd.DataFrame(out).to_csv(T/'outside_context_mixed_sample_evidence.csv',index=False)
w=pd.read_csv(D/'whole_existing_umap.csv.gz');w['context_decision']=np.where(w.major_type_reviewed.isin(['T','NK']),'selected_TNK',np.where(w.major_type_reviewed.str.endswith('_exclude'),'pending_outside_context','excluded_other_major'))
flow=w.groupby(['dataset','sample_batch','major_type_reviewed','context_decision']).size().reset_index(name='n')
extra=md[md.dataset.eq('GSE184073')].groupby(['dataset','sample_batch','major_type_reviewed']).size().reset_index(name='n');extra['context_decision']='selected_existing_sorted_T_original_QC_not_reproduced'
flow=pd.concat([flow,extra],ignore_index=True);flow.to_csv(T/'whole_parent_to_context_all_sample_flow.csv',index=False)
assert flow.loc[flow.context_decision.str.startswith('selected'),'n'].sum()==55719
print('supplement_complete',len(rows),'source-marker rows',len(qcrows),'clusters')
