from pathlib import Path
import json,hashlib,itertools
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from sklearn.metrics import adjusted_rand_score,normalized_mutual_info_score
ROOT=Path('/home/data/t130627/coronary_Tcell/atlas');RUN=Path('/home/data/t130627/coronary_Tcell/atlas/results/LUO_CD8_ENTRY_REFIT_v1/run01');E=RUN;T=RUN/'review_tables';T.mkdir(exist_ok=True)
P=ROOT/'results/LUO_UPSTREAM_RECOMPUTE_v1/run01';B=ROOT/'results/LUO_CD4_BOUNDARY_v1/run01/attempt02';TN=ROOT/'results/LUO_TNK_PARENT_v1/run01'
def read(p):
 z=pd.read_csv(p).set_index('barcode');assert z.index.is_unique;return z
am=read(P/'cell_comparison.csv');bf=read(B/'refit.csv');cf=read(E/'refit.csv');md=read(E/'metadata.csv');common=bf.index;extra=cf.index.difference(common)
assert len(common)==15681 and len(extra)==6 and cf.index[:15681].equals(common)
assert json.loads((E/'done.json').read_text())['complete']
al=am.new_cluster.str.replace('LUO_V1_','',regex=False);bl=bf.refit_cluster.str.replace('LUO_V1_C','B',regex=False);cl=cf.refit_cluster.str.replace('LUO_V1_C','N',regex=False)
meta=read(TN/'context_metadata.csv');raw=read(TN/'context_raw_panel.csv.gz');raw['library_size']=meta.total_counts_shared
cnt=read(E/'marker_counts.csv');assert (raw.loc[cf.index,cnt.columns].values==cnt.values).all()
H={'A16323':read(P/'new_harmony_coordinates.csv').loc[common].values,'B15681':bf.loc[common].iloc[:,3:].values,'C15687':cf.loc[common].iloc[:,3:].values}
PC={'A16323':read(P/'new_pca_coordinates.csv').loc[common].values,'C15687':read(E/'pca.csv').loc[common].values}
U={'A16323':read(P/'new_umap_coordinates.csv').loc[common].values,'B15681':bf.loc[common].iloc[:,1:3].values,'C15687':cf.loc[common].iloc[:,1:3].values}
assert all(x.shape==(15681,30) and np.isfinite(x).all() for x in H.values())
def knn(x,k=20):
 k=min(k,len(x)-1);inds=cKDTree(x).query(x,k=k+1,workers=4)[1]
 return np.stack([row[row!=i][:k] for i,row in enumerate(inds)])
def crossing(x,lab):
 ix=knn(x);v=(lab[ix]!=lab[:,None]).mean(1)
 return float(np.mean([v[lab==c].mean() for c in np.unique(lab)]))
# Verify pair statistic independently on a deterministic synthetic example.
sx=np.random.default_rng(123).normal(size=(100,30));sl=np.repeat([0,1],50);dd=((sx[:,None]-sx[None,:])**2).sum(2);np.fill_diagonal(dd,np.inf);ii=dd.argsort(axis=1)[:,:20]
assert abs(crossing(sx,sl)-(sl[ii]!=sl[:,None]).mean())<1e-12
labels=al.loc[common].to_numpy(dtype=str);samples=am.loc[common,'sample_batch'].to_numpy(dtype=str);datasets=am.loc[common,'dataset'].to_numpy(dtype=str)
pairs=[('C1','C3'),('C2','C5'),('C7','C9')];rows=[]
for a,b in pairs:
 mask=np.isin(labels,[a,b]);tab=pd.crosstab(samples[mask],labels[mask]);eligible=tab.index[(tab[a]>=10)&(tab[b]>=10)].tolist()
 for batch in ['ALL',*eligible]:
  ix=mask if batch=='ALL' else mask&(samples==batch)
  for name,x in H.items():rows.append(dict(pair=a+'/'+b,batch=batch,version=name,space='Harmony30',crossing=crossing(x[ix],labels[ix]),cells=int(ix.sum())))
  for name,x in PC.items():rows.append(dict(pair=a+'/'+b,batch=batch,version=name,space='PCA30',crossing=crossing(x[ix],labels[ix]),cells=int(ix.sum())))
 print('finished boundary',a,b,flush=True)
boundary=pd.DataFrame(rows);boundary.to_csv(T/'common_cell_boundary.csv',index=False)
# Old boundary implementation must match reused A/B statistics, up to rounding/ties.
prior=pd.read_csv(RUN/'baseline_boundary.csv')
for arm,key in [('A16323','original'),('B15681','refit')]:
 z=boundary[(boundary.version==arm)&(boundary.space=='Harmony30')].merge(prior,on=['pair','batch']);assert np.max(abs(z.crossing-z[key]))<1e-6
globalrows=[];neighbors={}
for name,x in H.items():
 ix=knn(x);neighbors[name]=ix
 globalrows.append(dict(version=name,old_label_neighbor_purity=float((labels[ix]==labels[:,None]).mean()),sample_neighbor_purity=float((samples[ix]==samples[:,None]).mean()),source_neighbor_purity=float((datasets[ix]==datasets[:,None]).mean())))
pd.DataFrame(globalrows).to_csv(T/'common_neighbor_summary.csv',index=False)
overlap=float(np.mean([len(set(a)&set(b))/20 for a,b in zip(neighbors['B15681'],neighbors['C15687'])]))
cross=pd.crosstab(bl,cl.loc[common]);cross.to_csv(T/'B_C_cluster_crosswalk.csv');pd.crosstab(al.loc[common],cl.loc[common]).to_csv(T/'A_C_cluster_crosswalk.csv')
mapping=[]
for old in sorted(al.unique(),key=lambda s:int(s[1:])):
 for version,new in [('B15681',bl),('C15687',cl.loc[common])]:
  tab=pd.crosstab(al.loc[common],new);best=tab.loc[old].idxmax();n=int(tab.loc[old,best]);mapping.append(dict(old_cluster=old,version=version,best_cluster=best,overlap=n,old_n=int(tab.loc[old].sum()),new_n=int(tab[best].sum()),recall=n/tab.loc[old].sum(),precision=n/tab[best].sum(),jaccard=n/(tab.loc[old].sum()+tab[best].sum()-n)))
mapping=pd.DataFrame(mapping);mapping.to_csv(T/'old_cluster_correspondence.csv',index=False)
# Sample-level descriptive panel effects. sample_batch is not assumed to be verified donor.
panel=cnt.columns.drop('library_size').tolist();stats=[];sample_stats=[]
for version,lab in [('A16323',al),('B15681',bl),('C15687',cl)]:
 r=raw.loc[lab.index];mm=meta.loc[lab.index];keys=pd.DataFrame({'sample_batch':mm.sample_batch,'cluster':lab},index=lab.index)
 ag=r.groupby([keys.sample_batch,keys.cluster]).sum();ns=keys.groupby(['sample_batch','cluster']).size()
 for cluster in sorted(lab.unique()):
  effects=[];src=[];ix=lab==cluster;det=(r.loc[ix,panel]>0).mean()
  for sample in mm.loc[ix,'sample_batch'].unique():
   if (sample,cluster) not in ns or ns.loc[(sample,cluster)]<10:continue
   rest=ag.loc[sample].drop(index=cluster,errors='ignore');restn=ns.loc[sample].drop(index=cluster,errors='ignore').sum()
   if restn<10:continue
   target=ag.loc[(sample,cluster)];rs=rest.sum();delta=np.log2(1+target[panel]/target.library_size*1e6)-np.log2(1+rs[panel]/rs.library_size*1e6)
   effects.append(delta);source=mm.loc[mm.sample_batch==sample,'dataset'].iloc[0];src.append(source)
   sample_stats.extend(dict(version=version,cluster=cluster,sample_batch=sample,dataset=source,gene=g,delta=float(delta[g]),target_n=int(ns.loc[(sample,cluster)]),rest_n=int(restn)) for g in panel)
  e=pd.DataFrame(effects);med=e.median() if len(e) else pd.Series(np.nan,index=panel);positive=(e>0).mean() if len(e) else pd.Series(np.nan,index=panel)
  stats.extend(dict(version=version,cluster=cluster,gene=g,cells=int(ix.sum()),matched_batches=len(e),matched_sources=len(set(src)),pct_detected=float(det[g]),median_delta=float(med[g]),positive_fraction=float(positive[g]),descriptive_positive=bool(len(e)>=3 and med[g]>=.5 and positive[g]>=.75 and det[g]>=.1)) for g in panel)
stats=pd.DataFrame(stats);stats.to_csv(T/'panel_markers_all_versions.csv',index=False);pd.DataFrame(sample_stats).to_csv(T/'panel_by_sample_all_versions.csv.gz',index=False)
remote=pd.read_csv(E/'refit_panel_markers.csv');remote['cluster']=remote.cluster.str.replace('LUO_V1_C','N',regex=False)
z=stats[stats.version=='C15687'].merge(remote,on=['cluster','gene'],suffixes=('_local','_R'))
for field in ['pct_detected','median_delta','positive_fraction']:assert np.nanmax(abs(z[field+'_local']-z[field+'_R']))<1e-8
assert len(z)==len(remote)
composition=[]
for version,lab in [('A16323',al),('B15681',bl),('C15687',cl)]:
 for cluster in sorted(lab.unique()):
  mm=meta.loc[lab.index[lab==cluster]];sn=mm.sample_batch.value_counts();dn=mm.dataset.value_counts()
  composition.append(dict(version=version,cluster=cluster,cells=len(mm),samples=len(sn),sources=len(dn),samples_ge10=int((sn>=10).sum()),largest_sample=sn.index[0],largest_sample_fraction=float(sn.iloc[0]/len(mm)),largest_source=dn.index[0],largest_source_fraction=float(dn.iloc[0]/len(mm)),median_UMI=float(mm.total_counts_shared.median()),median_genes=float(mm.genes_detected_shared.median()),median_mt=float(mm.percent_mt_shared.median())))
pd.DataFrame(composition).to_csv(T/'cluster_sample_QC_support.csv',index=False)
six=read(RUN/'six_priority.csv').loc[extra];six['new_cluster']=cl.loc[extra];six['UMAP1']=cf.loc[extra].iloc[:,1];six['UMAP2']=cf.loc[extra].iloc[:,2]
_,ni=cKDTree(H['C15687']).query(cf.loc[extra].iloc[:,3:].values,k=20,workers=4)
for i,bc in enumerate(extra):
 vc=pd.Series(labels[ni[i]]).value_counts();six.loc[bc,'nearest_old_H30_label']=vc.index[0];six.loc[bc,'nearest_label_fraction']=vc.iloc[0]/20
six.to_csv(T/'six_candidates_new_placement.csv')
flow=pd.DataFrame({'A16323':am.groupby('sample_batch').size(),'B15681':am.loc[common].groupby('sample_batch').size(),'C15687':md.groupby('sample_batch').size()}).fillna(0).astype(int);flow['removed_A_to_B']=flow.A16323-flow.B15681;flow['added_B_to_C']=flow.C15687-flow.B15681;flow.to_csv(T/'sample_flow.csv')
hvg={k:set(pd.read_csv(p).iloc[:,0]) for k,p in [('A16323',P/'new_HVGs.csv'),('B15681',B/'refit_HVG.csv'),('C15687',E/'HVG.csv')]}
summary=dict(cells={k:len(v) for k,v in [('A16323',am),('B15681',bf),('C15687',cf)]},C_clusters=int(cl.nunique()),B_C_ARI=adjusted_rand_score(bl,cl.loc[common]),B_C_NMI=normalized_mutual_info_score(bl,cl.loc[common]),B_C_k20_overlap=overlap,B_C_HVG_overlap=len(hvg['B15681']&hvg['C15687']),sample_batches=int(md.sample_batch.nunique()),datasets=int(md.dataset.nunique()),all_common_counts_identical=True,local_marker_vs_R_verified=True,old_boundary_reproduced=True)
(T/'summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2),flush=True)
