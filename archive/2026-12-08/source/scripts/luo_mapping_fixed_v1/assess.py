"""Sample-aware comparison with a reused control; no parameter search or new gates."""
from pathlib import Path
import os,sys,json,hashlib
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'results/LUO_SINGLE_COHORT_v1/run01/local_site'))
os.environ.update(OMP_NUM_THREADS='4',OPENBLAS_NUM_THREADS='4',MKL_NUM_THREADS='4')
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
from sklearn.metrics import silhouette_score,adjusted_rand_score
R=ROOT/'results/LUO_MAPPING_FIXED_v1/run01';N=R/'remote';T=ROOT/'results/tables/LUO_MAPPING_FIXED_v1'
E=ROOT/'results/LUO_FEATURE_SPACE_AUDIT_v1/run01/collected_final';B=ROOT/'results/tables/LUO_FEATURE_SPACE_AUDIT_v1'
def dump(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def read(p):z=pd.read_csv(p).set_index('barcode');assert z.index.is_unique;return z
def knn(x,k=20):
 k=min(k,len(x)-1);ii=cKDTree(x).query(x,k=k+1,workers=4)[1]
 return np.stack([v[v!=i][:k] for i,v in enumerate(ii)])
def cross(x,y):
 ii=knn(x);v=(y[ii]!=y[:,None]).mean(1)
 return float(np.mean([v[y==k].mean() for k in np.unique(y)]))
# Verify local numerical interfaces before opening real arrays.
rng=np.random.default_rng(20260827);sx=rng.normal(size=(70,8));sy=np.repeat([0,1],[30,40]);ds=((sx[:,None]-sx[None])**2).sum(2);np.fill_diagonal(ds,np.inf)
ii=np.argsort(ds,axis=1)[:,:20];v=(sy[ii]!=sy[:,None]).mean(1)
assert abs(cross(sx,sy)-np.mean([v[sy==k].mean() for k in [0,1]]))<1e-12
assert np.isclose(np.log2(1+2/10*1e6),np.log2(200001))
dump(R/'assessment_preflight.json',{'status':'PASS','synthetic_only':True,'balanced_knn_verified':True,'logCPM_arithmetic':True})
assert json.loads((N/'MAPPED_done.json').read_text())['status']=='FIT_COMPLETE'
cfg=json.loads((R/'config.json').read_text());md=read(E/'fixed_cell_context.csv.gz');new=read(N/'MAPPED_umap.csv.gz').loc[md.index];old=read(E/'COMMON_umap.csv.gz').loc[md.index]
assert len(md)==13330 and np.array_equal(new.old_cluster,md.old_cluster) and np.array_equal(new.sample_batch,md.sample_batch)
features=pd.read_csv(R/'selected_features.csv').gene.tolist();common=pd.read_csv(R/'original_common.csv').gene.tolist();added=set(features)-set(common)
newh=set(pd.read_csv(N/'MAPPED_hvg.csv').gene);oldh=set(pd.read_csv(E/'COMMON_hvg.csv').gene)
metrics=[];boundary=[];depth=[];overlap={}
for sp in ['pca','harmony']:
 xx=read(N/f'MAPPED_luo_{sp}.csv.gz').loc[md.index].to_numpy(float);yy=read(E/f'COMMON_luo_{sp}.csv.gz').loc[md.index].to_numpy(float)
 assert xx.shape==yy.shape==(13330,30) and np.isfinite(xx).all()
 ni=knn(xx);oi=knn(yy);overlap[sp]=float(np.mean([len(set(i)&set(j))/20 for i,j in zip(ni,oi)]))
 labels=md.old_cluster.to_numpy();batch=md.sample_batch.to_numpy()
 metrics.append({'arm':'MAPPED','space':sp,'n':len(md),'clusters':new.new_cluster.nunique(),'same_oldlabel_fraction':float((labels[ni]==labels[:,None]).mean()),'same_sample_fraction':float((batch[ni]==batch[:,None]).mean())})
 for ca,cb in cfg['fixed_pairs']:
  for sample in ['ALL']+list(md.sample_batch.unique()):
   mask=md.old_cluster.isin([ca,cb])
   if sample!='ALL':mask&=md.sample_batch.eq(sample)
   y=md.loc[mask,'old_cluster'].eq(ca).to_numpy();na=int(y.sum());nb=len(y)-na
   if min(na,nb)<cfg['pair_min_cells']:continue
   x=xx[mask]
   boundary.append({'arm':'MAPPED','space':sp,'pair':ca+'__'+cb,'sample_batch':sample,'n_a':na,'n_b':nb,'cross_fraction':cross(x,y),'silhouette':float(silhouette_score(x,y,sample_size=min(2000,len(x)),random_state=cfg['seed'])),'silhouette_n':min(2000,len(x))})
 for sample in md.sample_batch.unique():
  mask=md.sample_batch.eq(sample)
  if mask.sum()<20:continue
  for qc in ['total_UMI_full','nFeature_full','lost_UMI_fraction']:
   v=md.loc[mask,qc].to_numpy();rs=[float(spearmanr(v,xx[mask,j]).statistic) if np.ptp(v)>0 else np.nan for j in range(10)]
   depth.append({'arm':'MAPPED','space':sp,'sample_batch':sample,'qc':qc,'max_abs_r':float(np.nanmax(np.abs(rs))) if np.isfinite(rs).any() else np.nan})
oldb=pd.read_csv(B/'boundary_by_sample.csv');bd=pd.concat([oldb[oldb.arm.eq('COMMON')],pd.DataFrame(boundary)],ignore_index=True)
bd.to_csv(T/'boundary_by_sample.csv',index=False)
p=bd[bd.sample_batch.ne('ALL')].pivot(index=['space','pair','sample_batch'],columns='arm',values=['cross_fraction','silhouette']);p.columns=['_'.join(v) for v in p.columns];p=p.reset_index()
p['delta_cross_MAPPED_minus_COMMON']=p.cross_fraction_MAPPED-p.cross_fraction_COMMON;p['delta_silhouette_MAPPED_minus_COMMON']=p.silhouette_MAPPED-p.silhouette_COMMON
p.to_csv(T/'paired_boundary_changes.csv',index=False)
bs=[]
for (sp,pair),z in p.groupby(['space','pair']):
 bs.append({'space':sp,'pair':pair,'samples':len(z),'median_cross_COMMON':float(z.cross_fraction_COMMON.median()),'median_cross_MAPPED':float(z.cross_fraction_MAPPED.median()),'median_paired_cross_delta':float(z.delta_cross_MAPPED_minus_COMMON.median()),'samples_cross_decreased':int(z.delta_cross_MAPPED_minus_COMMON.lt(0).sum()),'samples_cross_increased':int(z.delta_cross_MAPPED_minus_COMMON.gt(0).sum()),'samples_tied':int(z.delta_cross_MAPPED_minus_COMMON.eq(0).sum()),'median_paired_silhouette_delta':float(z.delta_silhouette_MAPPED_minus_COMMON.median())})
pd.DataFrame(bs).to_csv(T/'boundary_change_summary.csv',index=False)
baseline_metrics=pd.read_csv(B/'highdim_summary.csv');pd.concat([baseline_metrics[baseline_metrics.arm.eq('COMMON')],pd.DataFrame(metrics)],ignore_index=True).to_csv(T/'highdim_summary.csv',index=False)
baseline_depth=pd.read_csv(B/'depth_by_sample.csv');pd.concat([baseline_depth[baseline_depth.arm.eq('COMMON')],pd.DataFrame(depth)],ignore_index=True).to_csv(T/'depth_by_sample.csv',index=False)
pd.crosstab(old.new_cluster,new.new_cluster).to_csv(T/'COMMON_MAPPED_cluster_crosswalk.csv');pd.crosstab(md.old_cluster,new.new_cluster).to_csv(T/'old_H30_MAPPED_crosswalk.csv')
crosswalk=pd.DataFrame({'barcode':md.index,'old_H30':md.old_cluster.values,'COMMON_cluster':old.new_cluster.values,'MAPPED_cluster':new.new_cluster.values,'sample_batch':md.sample_batch.values});crosswalk.to_csv(T/'fixed_cell_cluster_crosswalk.csv.gz',index=False,compression='gzip')
hv=pd.DataFrame({'gene':features,'added_by_mapping':[g in added for g in features],'COMMON_HVG':[g in oldh for g in features],'MAPPED_HVG':[g in newh for g in features]})
hv.to_csv(T/'HVG_gene_space_effects.csv',index=False);hv[hv.gene.isin(cfg['panel'])].to_csv(T/'paper_panel_HVG_effects.csv',index=False)

# Counts and fixed memberships do not change. Reuse their full-source aggregate once.
units=pd.read_csv(E/'FULL_units.csv');ag=pd.read_csv(E/'FULL_aggregate.csv.gz').set_index('gene');de=pd.read_csv(E/'FULL_detected.csv.gz').set_index('gene')
assert list(ag.columns)==list(units.unit)==list(de.columns)
newcounts=pd.read_csv(N/'MAPPED_gene_counts.csv').set_index('gene')
assert np.array_equal(ag.loc[features].sum(axis=1),newcounts.loc[features,'total_UMI'])
assert np.array_equal(de.loc[features].sum(axis=1),newcounts.loc[features,'detected_cells'])
library=read(N/'MAPPED_library_sizes.csv').loc[md.index]
assert np.array_equal(library.common_UMI,md.total_UMI_common)
assert int(library.added_UMI.sum())==1162172
library['restored_fraction_of_mapped']=library.added_UMI/library.mapped_UMI;library['sample_batch']=md.sample_batch
library.groupby('sample_batch').agg(cells=('sample_batch','size'),median_restored_fraction=('restored_fraction_of_mapped','median'),total_restored_UMI=('added_UMI','sum')).to_csv(T/'restoration_by_sample.csv')
effects=[];panelrows=[]
for ca,cb in cfg['fixed_pairs']:
 diffs=[];control=[];samps=[]
 for sample in units.sample_batch.unique():
  a=units[units.sample_batch.eq(sample)&units.old_cluster.eq(ca)];b=units[units.sample_batch.eq(sample)&units.old_cluster.eq(cb)]
  if len(a)!=1 or len(b)!=1 or min(int(a.cells.iloc[0]),int(b.cells.iloc[0]))<10:continue
  ua,ub=a.unit.iloc[0],b.unit.iloc[0];aa=ag.loc[features,ua].to_numpy();bb=ag.loc[features,ub].to_numpy()
  d=np.log2(1+aa/aa.sum()*1e6)-np.log2(1+bb/bb.sum()*1e6)
  dc=np.log2(1+aa/ag.loc[common,ua].sum()*1e6)-np.log2(1+bb/ag.loc[common,ub].sum()*1e6)
  diffs.append(d);control.append(dc);samps.append(sample)
  for k,gene in enumerate(features):
   if gene in cfg['panel'] or gene in added:
    panelrows.append({'pair':ca+'__'+cb,'sample_batch':sample,'gene':gene,'added_by_mapping':gene in added,'n_a':int(a.cells.iloc[0]),'n_b':int(b.cells.iloc[0]),'delta_MAPPED':float(d[k]),'delta_COMMON':float(dc[k]) if gene in common else np.nan,'pct_a':float(de.loc[gene,ua]/a.cells.iloc[0]),'pct_b':float(de.loc[gene,ub]/b.cells.iloc[0])})
 arr=np.array(diffs);ac=np.array(control);med=np.median(arr,axis=0);mc=np.median(ac,axis=0)
 agree=np.where(med>0,(arr>0).mean(0),np.where(med<0,(arr<0).mean(0),0));agreec=np.where(mc>0,(ac>0).mean(0),np.where(mc<0,(ac<0).mean(0),0))
 ua=units.loc[units.old_cluster.eq(ca),'unit'];ub=units.loc[units.old_cluster.eq(cb),'unit']
 pa=de.loc[features,ua].sum(axis=1).to_numpy()/int(md.old_cluster.eq(ca).sum());pb=de.loc[features,ub].sum(axis=1).to_numpy()/int(md.old_cluster.eq(cb).sum())
 inc=np.array([g in common for g in features])
 # Reuse the previous descriptive support screen, not a new biological definition.
 passed=(abs(med)>=.5)&(agree>=.75)&(np.maximum(pa,pb)>=.1)
 pc=(abs(mc)>=.5)&(agreec>=.75)&(np.maximum(pa,pb)>=.1)&inc
 effects.append(pd.DataFrame({'pair':ca+'__'+cb,'gene':features,'samples':len(samps),'added_by_mapping':~inc,'median_delta_MAPPED':med,'direction_agreement_MAPPED':agree,'pct_a':pa,'pct_b':pb,'supported_MAPPED':passed,'median_delta_COMMON':np.where(inc,mc,np.nan),'supported_COMMON':pc}))
ef=pd.concat(effects,ignore_index=True);ef.to_csv(T/'all_gene_sample_boundary_support.csv.gz',index=False,compression='gzip')
ef[ef.gene.isin(cfg['panel'])].to_csv(T/'paper_panel_boundary_support.csv',index=False)
ef[ef.added_by_mapping&ef.supported_MAPPED].to_csv(T/'restored_genes_with_sample_support.csv',index=False)
pd.DataFrame(panelrows).to_csv(T/'paper_and_restored_genes_per_sample.csv.gz',index=False,compression='gzip')
# Reused COMMON effects must agree with the preceding validated experiment.
prior=pd.read_csv(B/'all_gene_fixed_boundary_support.csv.gz');check=ef[~ef.added_by_mapping].merge(prior[['pair','gene','median_delta_common','passes_common']],on=['pair','gene'],validate='one_to_one')
assert np.allclose(check.median_delta_COMMON,check.median_delta_common) and np.array_equal(check.supported_COMMON,check.passes_common)
summary={'status':'ASSESSMENT_COMPLETE','cells':len(md),'common_genes':len(common),'mapped_genes':len(features),'added_genes':len(added),'new_clusters':int(new.new_cluster.nunique()),'control_clusters':int(old.new_cluster.nunique()),'ARI_COMMON_MAPPED':float(adjusted_rand_score(old.new_cluster,new.new_cluster)),'HVG_shared':len(oldh&newh),'restored_genes_in_HVG':len(added&newh),'neighbor_overlap':overlap,'sample_boundaries':bs,'restored_supported_by_pair':ef[ef.added_by_mapping&ef.supported_MAPPED].groupby('pair').size().to_dict(),'median_restored_fraction_mapped':float(library.restored_fraction_of_mapped.median()),'identical_COMMON_marker_effects_reused':True,'new_cell_gates':False,'sample_unit':'sample_batch; independent donors not established','comparative_space':'Joint 26-sample fit; neighbors restricted within sample for boundary analysis, not 26 separate refits'}
dump(R/'assessment.json',summary);print(json.dumps(summary,ensure_ascii=False,indent=2))
