"""Evaluate fixed-PCA seeds without selecting a preferred seed or changing labels."""
from pathlib import Path
import os,sys,json,itertools
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT/'results/LUO_SINGLE_COHORT_v1/run01/local_site'))
os.environ.update(OMP_NUM_THREADS='4',OPENBLAS_NUM_THREADS='4',MKL_NUM_THREADS='4')
import pandas as pd,numpy as np
from scipy.spatial import cKDTree
from scipy.optimize import linear_sum_assignment
from sklearn.metrics import adjusted_rand_score
R=ROOT/'results/PROJECT_CD8_STABILITY_v1/run01';N=R/'remote';T=ROOT/'results/tables/PROJECT_CD8_STABILITY_v1';T.mkdir(parents=True,exist_ok=True)
def read(p):return pd.read_csv(p).set_index('barcode')
def dump(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def knn(x):
 k=min(20,len(x)-1);ii=cKDTree(x).query(x,k=k+1,workers=4)[1]
 return np.stack([a[a!=i][:k] for i,a in enumerate(ii)])
def cross(x,y):
 ii=knn(x);v=(y[ii]!=y[:,None]).mean(1)
 return float(np.mean([v[y==k].mean() for k in np.unique(y)]))
assert json.loads((N/'complete.json').read_text())['status']=='COMPLETE'
cfg=json.loads((R/'config.json').read_text());md=read(R/'fixed_cells.csv');ids=md.index
lab={a:read(N/f'{a}_labels_umap.csv.gz').loc[ids,'new_cluster'] for a in ['BASE','H0','H1','H2']}
lab.update({a:read(N/f'{a}_labels.csv.gz').loc[ids,'new_cluster'] for a in ['G1','G2']})
assert all(len(a)==12688 and a.index.equals(ids) for a in lab.values())
coords={a:read(N/f'{a}_harmony.csv.gz').loc[ids].to_numpy(float) for a in ['BASE','H0','H1','H2']}
coords['PCA']=read(N/'BASE_pca.csv.gz').loc[ids].to_numpy(float)
assert all(x.shape==(12688,30) and np.isfinite(x).all() for x in coords.values())
neighbors={};metrics=[]
for a,x in coords.items():
 ii=knn(x);neighbors[a]=ii
 metrics.append({'arm':a,'cells':len(ids),'same_sample_neighbor_fraction':float((md.sample_batch.to_numpy()[ii]==md.sample_batch.to_numpy()[:,None]).mean()),'same_old_label_neighbor_fraction':float((md.old_cluster.to_numpy()[ii]==md.old_cluster.to_numpy()[:,None]).mean())})
pd.DataFrame(metrics).to_csv(T/'neighbor_composition.csv',index=False)
aris=[]
for a,b in itertools.combinations(lab,2):aris.append({'arm_a':a,'arm_b':b,'ARI':float(adjusted_rand_score(lab[a],lab[b]))})
pd.DataFrame(aris).to_csv(T/'all_partition_ARI.csv',index=False)
overs=[]
for a,b in [('BASE','H0'),('BASE','H1'),('BASE','H2'),('H1','H2'),('PCA','BASE')]:
 v=np.array([len(set(i)&set(j))/20 for i,j in zip(neighbors[a],neighbors[b])]);overs.append({'arm_a':a,'arm_b':b,'mean_k20_overlap':float(v.mean()),'median_k20_overlap':float(np.median(v))})
pd.DataFrame(overs).to_csv(T/'same_cell_neighbor_overlap.csv',index=False)

matched=[];crosswalk=md[['sample_batch','old_cluster']].copy()
for a in lab:crosswalk[a+'_cluster']=lab[a]
for a in ['H0','H1','H2','G1','G2']:
 tab=pd.crosstab(lab['BASE'],lab[a]);tab.to_csv(T/f'BASE_{a}_crosswalk.csv')
 arr=tab.to_numpy();rr,cc=linear_sum_assignment(-arr);mapping={int(i):int(j) for i,j in zip(rr,cc)}
 for i,c in enumerate(tab.index):
  j=mapping.get(i);n=int(arr[i].sum());ov=0 if j is None else int(arr[i,j]);nc=0 if j is None else int(arr[:,j].sum())
  matched.append({'arm':a,'BASE_cluster':c,'matched_cluster':None if j is None else tab.columns[j],'BASE_cells':n,'matched_cells':nc,'intersection':ov,'recall':ov/n,'precision':ov/nc if nc else 0.,'Jaccard':ov/(n+nc-ov)})
pd.DataFrame(matched).to_csv(T/'cluster_match_stability.csv',index=False)
crosswalk.to_csv(T/'fixed12688_all_partition_crosswalk.csv.gz',compression='gzip')

boundary=[]
for ca,cb in cfg['fixed_pairs']:
 for sample in md.sample_batch.unique():
  mask=md.sample_batch.eq(sample)&md.old_cluster.isin([ca,cb]);y=md.loc[mask,'old_cluster'].to_numpy();n1=int((y==ca).sum());n2=int((y==cb).sum())
  if min(n1,n2)<10:continue
  for a,x in coords.items():boundary.append({'arm':a,'pair':ca+'__'+cb,'sample_batch':sample,'n_a':n1,'n_b':n2,'cross_fraction':cross(x[mask],y)})
bd=pd.DataFrame(boundary);bd.to_csv(T/'boundary_by_sample.csv',index=False);paired=[];bs=[]
for a in ['H0','H1','H2']:
 z=bd[bd.arm.eq(a)].merge(bd[bd.arm.eq('BASE')],on=['pair','sample_batch'],suffixes=('_after','_before'),validate='one_to_one');z['arm']=a;z['raw_delta']=z.cross_fraction_after-z.cross_fraction_before;z['delta']=z.raw_delta.where(z.raw_delta.abs()>1e-12,0.);paired.append(z)
 for pair,q in z.groupby('pair'):bs.append({'arm':a,'pair':pair,'samples':len(q),'median_cross_delta_pp':float(100*q.delta.median()),'decreased':int(q.delta.lt(0).sum()),'increased':int(q.delta.gt(0).sum()),'ties':int(q.delta.eq(0).sum())})
pd.concat(paired).to_csv(T/'paired_boundary_changes.csv',index=False);pd.DataFrame(bs).to_csv(T/'boundary_seed_summary.csv',index=False)

panel=read(N/'fixed_panel_counts.csv.gz').loc[ids];log=read(N/'fixed_panel_log.csv.gz').loc[ids];gg=[g for g in panel if g!='library_size'];assert list(log.columns)==gg
profiles=[];support=[];oldsupport=[]
for a,y in lab.items():
 units=panel.assign(sample_batch=md.sample_batch,cluster=y).groupby(['sample_batch','cluster']);sums=units.sum();counts=units.size();det=(panel[gg]>0).assign(sample_batch=md.sample_batch,cluster=y).groupby(['sample_batch','cluster']).sum();means=log.assign(sample_batch=md.sample_batch,cluster=y).groupby(['sample_batch','cluster']).mean()
 for (sample,c),q in sums.iterrows():
  for gene in gg:profiles.append({'arm':a,'sample_batch':sample,'cluster':c,'gene':gene,'cells':int(counts.loc[(sample,c)]),'sum_counts':int(q[gene]),'detected_pct':float(100*det.loc[(sample,c),gene]/counts.loc[(sample,c)]),'mean_log_expression':float(means.loc[(sample,c),gene]),'log2_CPM_plus1':float(np.log2(1+q[gene]/q.library_size*1e6))})
 for c in y.unique():
  samples=md.loc[y.eq(c),'sample_batch'].value_counts();olds=md.loc[y.eq(c),'old_cluster'].value_counts()
  support.append({'arm':a,'cluster':c,'cells':int(y.eq(c).sum()),'samples_any':len(samples),'samples_ge10':int(samples.ge(10).sum()),'largest_sample':samples.index[0],'largest_sample_fraction':float(samples.iloc[0]/samples.sum()),'largest_old_label':olds.index[0],'largest_old_label_fraction':float(olds.iloc[0]/olds.sum())})
 for c in md.old_cluster.unique():
  q=y[md.old_cluster.eq(c)].value_counts();oldsupport.append({'arm':a,'old_H30':c,'cells':int(q.sum()),'dominant_new_cluster':q.index[0],'dominant_fraction':float(q.iloc[0]/q.sum()),'new_clusters_with_members':len(q)})
pd.DataFrame(profiles).to_csv(T/'fixed_expression_new_clusters_by_sample.csv.gz',index=False,compression='gzip');pd.DataFrame(support).to_csv(T/'new_cluster_sample_support.csv',index=False);pd.DataFrame(oldsupport).to_csv(T/'old_state_partition_distribution.csv',index=False)
# Link source-stage expression evidence without re-running identical comparisons.
src=ROOT/'results/tables/LUO_ENTRY_FIXED_v1/paper_marker_boundary_support.csv';e=pd.read_csv(src);e[e.arm.eq('MINUS642')].to_csv(T/'reused_fixed_old_marker_support.csv',index=False)
res={'status':'ASSESSMENT_COMPLETE','cells':12688,'genes':14275,'clusters':{a:int(y.nunique()) for a,y in lab.items()},'ARI':aris,'neighbor_overlap':overs,'boundary_summary':bs,'fixed_expression_unchanged':True,'formal_annotation_changes':False,'preferred_seed_selected':False,'marker_evidence_source':str(src.relative_to(ROOT))}
dump(R/'assessment.json',res);print(json.dumps(res,ensure_ascii=False,indent=2))
