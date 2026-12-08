"""Descriptive within-sample evidence, exact high-dimensional k20, no entry changes."""
from pathlib import Path
import json,os,time
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
from sklearn.metrics import adjusted_rand_score,normalized_mutual_info_score,silhouette_score
from threadpoolctl import threadpool_limits
threadpool_limits(4);d=Path.cwd();out=d/'diagnostics';out.mkdir(exist_ok=False)
cfg=json.loads((d/'config.json').read_text());md=pd.read_csv(d/'context_metadata.csv').set_index('barcode',verify_integrity=True);assert len(md)==cfg['cells']
rna=pd.read_csv(d/'context_raw_panel.csv.gz').set_index('barcode',verify_integrity=True).loc[md.index]
entry=pd.read_csv(d/'entry.csv').set_index('barcode');old=pd.read_csv(d/'old_H30.csv').set_index('barcode');adt=pd.read_csv(d/'ADT_cells.csv.gz').set_index('barcode',verify_integrity=True)
oldnum=old.new_cluster.str.extract(r'^LUO_V1_C(\d+)$',expand=False)
assert oldnum.notna().all() and len(oldnum)==16323 and set(oldnum.astype(int))==set(range(13)) and old.index.is_unique and old.index.isin(md.index).all()
md['old_entry']=entry.CD8_entry_reviewed_v1.reindex(md.index).fillna('OUTSIDE_OLD_T_NK');md['H30']=oldnum.reindex(md.index).fillna('-1')
oldclass={0:'CD8',2:'CD8',4:'CD8',11:'CD8',1:'CD4',3:'CD4',6:'CD4',7:'CD4',9:'CD4',10:'CD4',8:'MAIT_like',15:'innate_boundary',5:'mixed_memory',12:'mixed_memory',13:'cycling_boundary',14:'IFN_boundary'}
md['legacy_lineage_context']=md.original_T_cluster.map(oldclass).fillna('parent_NK')
def save(x,n):x.to_csv(out/n,index=False)
def knn(x):
 t=time.time();tree=cKDTree(x);_,nn=tree.query(x,k=21,workers=4);nn=np.vstack([v[v!=i][:20] for i,v in enumerate(nn)]);assert nn.shape==(len(x),20);print('knn',x.shape,time.time()-t,flush=True);return nn
def silhouette(x,y):
 ix=np.random.default_rng(20260827).choice(len(x),min(4000,len(x)),replace=False)
 return float(silhouette_score(x[ix],np.asarray(y)[ix]))
def metrics(x,nn,labels,arm,space):
 row=dict(arm=arm,space=space,n=len(x),dims=x.shape[1],k=20,method='exact Euclidean cKDTree',new_cluster_silhouette_sample4000=silhouette(x,labels))
 for field,l in [('cluster',labels),('source',md.dataset.to_numpy()),('batch',md.sample_batch.to_numpy()),('parent_lineage',md.major_type_reviewed.to_numpy())]:row['same_'+field]=float((l[nn]==l[:,None]).mean())
 return row
globalstats=[];changes=[];oldpair=[];depth=[];groupstats=[];candidatepairs=[];embs={};high={};labels={};fixed_metrics=[];lineage_metrics=[]
for arm,nd in [('human',30),('mouse',25)]:
 z=pd.read_csv(d/f'{arm}_embedding.csv.gz').set_index('barcode').loc[md.index];labs=z.new_cluster.astype(str).to_numpy();labels[arm]=labs;embs[arm]=z;md[arm+'_cluster']=labs
 spaces={s:pd.read_csv(d/f'{arm}_{s}.csv.gz').set_index('barcode').loc[md.index].iloc[:,:nd].to_numpy(float) for s in ['pca','harmony']}
 nne={}
 for space,x in spaces.items():
  assert np.isfinite(x).all();nn=knn(x);nne[space]=nn;globalstats.append(metrics(x,nn,labs,arm,space))
  ll=md.legacy_lineage_context.to_numpy()
  for target in sorted(set(ll)):
   for other in sorted(set(ll)):
    lineage_metrics.append(dict(arm=arm,space=space,source_context=target,target_context=other,n=int((ll==target).sum()),fraction=float((ll[nn[ll==target]]==other).mean())))
  np.savez_compressed(out/f'{arm}_{space}_knn.npz',nn=nn)
  for q in ['total_counts_shared','genes_detected_shared','percent_mt_shared']:
   v=md[q].to_numpy(float)
   for j in range(nd):depth.append(dict(arm=arm,space=space,dimension=j+1,variable=q,spearman=float(spearmanr(v,x[:,j],nan_policy='omit').statistic)))
  for typ in ['sample_batch','dataset']:
   for val,ii in md.groupby(typ).indices.items():
    if len(ii)<30:continue
    xx=x[ii];nsub=knn(xx);ll=labs[ii]
    groupstats.append(dict(arm=arm,space=space,group_type=typ,group=val,n=len(ii),same_new_cluster=float((ll[nsub]==ll[:,None]).mean())))
  oldlab=md.H30.to_numpy()
  mask_fixed=oldlab!='-1';xf=x[mask_fixed];lf=oldlab[mask_fixed];nf=knn(xf)
  fixed_metrics.append(dict(arm=arm,space=space,n=len(xf),same_H30=float((lf[nf]==lf[:,None]).mean()),description='fixed16323_neighbors_rebuilt_inside_parent_learned_space'))
  for a,b in [('1','3'),('2','5'),('7','9')]:
   for target,other in [(a,b),(b,a)]:
    take=lf==target;oldpair.append(dict(arm=arm,space=space+'_fixed16323',old_cluster=target,other_old_cluster=other,n=int(take.sum()),cross_neighbors_all_context=float((lf[nf[take]]==other).mean()),same_neighbors_all_context=float((lf[nf[take]]==target).mean())))
  for a,b in [('1','3'),('2','5'),('7','9')]:
   for target,other in [(a,b),(b,a)]:
    mask=oldlab==target;oldpair.append(dict(arm=arm,space=space,old_cluster=target,other_old_cluster=other,n=int(mask.sum()),cross_neighbors_all_context=float((oldlab[nn[mask]]==other).mean()),same_neighbors_all_context=float((oldlab[nn[mask]]==target).mean())))
  high[(arm,space)]=x
 changes.append(dict(arm=arm,mean_PCA_Harmony_k20_overlap=float(np.mean([len(set(a)&set(b))/20 for a,b in zip(nne['pca'],nne['harmony'])]))))
 nn=nne['harmony'];pairs=pd.DataFrame({'a':np.repeat(labs,20),'b':labs[nn].ravel()});ct=pd.crosstab(pairs.a,pairs.b);ct=ct.div(ct.sum(axis=1),axis=0)
 pp=[]
 for a in ct.index:
  for b in ct.columns:
   if int(a)>=int(b):continue
   pp.append((a,b,(ct.loc[a,b]+ct.loc[b,a])/2))
 for a,b,f in sorted(pp,key=lambda t:-t[2])[:6]:candidatepairs.append(dict(arm=arm,a=a,b=b,mutual_fraction=f))
 save(ct.reset_index(),f'{arm}_new_cluster_neighbor_fractions.csv')
save(pd.DataFrame(globalstats),'highdim_global.csv');save(pd.DataFrame(lineage_metrics),'legacy_lineage_neighbor_context.csv');save(pd.DataFrame(fixed_metrics),'fixed16323_parent_space_metrics.csv');save(pd.DataFrame(changes),'PCA_Harmony_change.csv');save(pd.DataFrame(groupstats),'within_sample_source.csv');save(pd.DataFrame(depth),'depth_associations.csv');save(pd.DataFrame(oldpair),'old_H30_boundary_context.csv');save(pd.DataFrame(candidatepairs),'top_adjacent_pairs.csv')
save(pd.crosstab(md.human_cluster,md.mouse_cluster).reset_index(),'cluster_crosswalk.csv')
(out/'arm_agreement.json').write_text(json.dumps(dict(ARI=adjusted_rand_score(labels['human'],labels['mouse']),NMI=normalized_mutual_info_score(labels['human'],labels['mouse']))))
summary=[];protein=[];prbatch=[];paired=[]
for arm in ['human','mouse']:
 col=arm+'_cluster'
 for cl,ii in md.groupby(col).indices.items():
  g=md.iloc[ii];src=g.dataset.value_counts();batch=g.sample_batch.value_counts();r=dict(arm=arm,cluster=cl,n=len(g),sources=g.dataset.nunique(),batches=g.sample_batch.nunique(),max_source=src.index[0],max_source_frac=src.iloc[0]/len(g),max_batch=batch.index[0],max_batch_frac=batch.iloc[0]/len(g),old_KEEP=int(g.old_entry.eq('KEEP').sum()),old_HOLD=int(g.old_entry.eq('HOLD').sum()),old_HOLD_MAIT=int(g.old_entry.eq('HOLD_MAIT').sum()),old_DROP=int(g.old_entry.eq('DROP').sum()),added_NK=int(g.old_entry.eq('OUTSIDE_OLD_T_NK').sum()),median_counts=float(g.total_counts_shared.median()),median_genes=float(g.genes_detected_shared.median()))
  for gene in ['CD3D','CD3E','TRAC','CD8A','CD8B','CD4','TCF7','LEF1','CCR7','NKG7','GZMK','GZMB','TRDC','TRGC1','SLC4A10','KLRB1','LST1','TYROBP']:
   if gene in rna:r['pct_'+gene]=float(rna.iloc[ii][gene].gt(0).mean())
  r['RNA_CD4_and_CD8_detected']=int((rna.iloc[ii].CD4.gt(0)&rna.iloc[ii][['CD8A','CD8B']].gt(0).any(axis=1)).sum())
  ids=g.index.intersection(adt.index);r['ADT_n']=len(ids)
  for field in [x for x in adt if x.startswith('CLR_')]:
   v=adt.loc[ids,field];protein.append(dict(arm=arm,cluster=cl,protein=field,n=len(v),median=v.median(),q25=v.quantile(.25),q75=v.quantile(.75)))
  summary.append(r)
  for s,gg in g.groupby('sample_batch'):
   ids=gg.index.intersection(adt.index)
   if len(ids)==0:continue
   for field in [x for x in adt if x.startswith('CLR_')]:prbatch.append(dict(arm=arm,cluster=cl,sample_batch=s,protein=field,n=len(ids),median=adt.loc[ids,field].median()))
  for ent,hg in g.groupby(['dataset','sample_batch','old_entry','H30'],dropna=False):paired.append(dict(arm=arm,cluster=cl,dataset=ent[0],sample_batch=ent[1],old_entry=ent[2],H30=ent[3],n=len(hg)))
save(pd.DataFrame(summary),'cluster_identity_QC_support.csv');save(pd.DataFrame(protein),'protein_by_cluster.csv');save(pd.DataFrame(prbatch),'protein_by_cluster_sample.csv');save(pd.DataFrame(paired),'cell_flow_by_cluster_sample_old_entry.csv');md.to_csv(out/'cell_crosswalk.csv.gz',compression='gzip')
# Paired sample aggregates for high-dimensional adjacent pairs. No cell-level P values.
details=[];ps=[]
for pair in candidatepairs:
 arm=pair['arm'];a=pair['a'];b=pair['b'];effects=[];dets=[]
 for sample,g in md.groupby('sample_batch'):
  ai=g.index[g[arm+'_cluster']==a];bi=g.index[g[arm+'_cluster']==b]
  if len(ai)<10 or len(bi)<10:continue
  av=np.log2(rna.loc[ai].sum()/md.loc[ai,'total_counts_shared'].sum()*1e6+1);bv=np.log2(rna.loc[bi].sum()/md.loc[bi,'total_counts_shared'].sum()*1e6+1)
  delta=av-bv;effects.append(delta);dets.append(rna.loc[ai].gt(0).mean())
  for gene,v in delta.items():details.append(dict(arm=arm,a=a,b=b,sample_batch=sample,dataset=g.dataset.iloc[0],gene=gene,delta=v,n_a=len(ai),n_b=len(bi)))
 if effects:
  ef=pd.DataFrame(effects);med=ef.median();pos=ef.gt(0).mean();freq=rna.loc[md.index[md[arm+'_cluster'].isin([a,b])]].gt(0).mean()
  for gene in ef:ps.append(dict(arm=arm,a=a,b=b,gene=gene,batches=len(ef),median_delta=med[gene],direction_consistency=max(pos[gene],1-pos[gene]),pct_either=freq[gene],passes=len(ef)>=3 and abs(med[gene])>=.5 and max(pos[gene],1-pos[gene])>=.75 and freq[gene]>=.1))
save(pd.DataFrame(details),'adjacent_pair_sample_marker_effects.csv');save(pd.DataFrame(ps),'adjacent_pair_marker_summary.csv')
(out/'complete.json').write_text(json.dumps(dict(status='DIAGNOSTICS_COMPLETE',cells=len(md),no_entry_changed=True,marker_unit='sample_batch',statistical_inference=False)))
