"""Decompose entry effects while evaluating the same retained cells."""
from pathlib import Path
import sys,os,json
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT/'results/LUO_SINGLE_COHORT_v1/run01/local_site'))
os.environ.update(OMP_NUM_THREADS='4',OPENBLAS_NUM_THREADS='4',MKL_NUM_THREADS='4')
import pandas as pd,numpy as np
from scipy.spatial import cKDTree
from sklearn.metrics import silhouette_score,adjusted_rand_score
R=ROOT/'results/LUO_ENTRY_FIXED_v1/run01';N=R/'remote';T=ROOT/'results/tables/LUO_ENTRY_FIXED_v1'
M=ROOT/'results/LUO_MAPPING_FIXED_v1/run01';E=ROOT/'results/LUO_FEATURE_SPACE_AUDIT_v1/run01/collected_final'
def read(p):z=pd.read_csv(p).set_index('barcode');assert z.index.is_unique;return z
def dump(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def knn(x,k=20):
 k=min(k,len(x)-1);ii=cKDTree(x).query(x,k=k+1,workers=4)[1]
 return np.stack([v[v!=i][:k] for i,v in enumerate(ii)])
def cross(x,y,anchors=None):
 ii=knn(x);v=(y[ii]!=y[:,None]).mean(1)
 if anchors is None:anchors=np.ones(len(y),bool)
 return float(np.mean([v[(y==k)&anchors].mean() for k in np.unique(y[anchors])]))
# Test kept anchors with an original neighbor pool separately from cropping.
rng=np.random.default_rng(20260827);syn=rng.normal(size=(80,7));lab=np.repeat([0,1],40);anchor=np.ones(80,bool);anchor[::8]=False
dist=((syn[:,None]-syn[None])**2).sum(2);np.fill_diagonal(dist,np.inf);ii=np.argsort(dist,axis=1)[:,:20];v=(lab[ii]!=lab[:,None]).mean(1)
assert abs(cross(syn,lab,anchor)-np.mean([v[(lab==k)&anchor].mean() for k in [0,1]]))<1e-12
dump(R/'assessment_preflight.json',{'status':'PASS','synthetic_only':True,'same_anchor_original_pool_verified':True})
cfg=json.loads((R/'config.json').read_text());assert json.loads((N/'complete.json').read_text())['status']=='COMPLETE'
base=read(R/'baseline_members.csv');keep=read(R/'MINUS642_members.csv');plus=read(R/'PLUS6_members.csv');six=plus.index.difference(keep.index)
assert len(base)==13330 and len(keep)==12688 and len(plus)==12694 and len(six)==6
labels={'BASE':read(M/'remote/MAPPED_umap.csv.gz'),'MINUS642':read(N/'MINUS642_umap.csv.gz'),'PLUS6':read(N/'PLUS6_umap.csv.gz')}
for arm,z in labels.items():assert np.array_equal(z.index,{'BASE':base,'MINUS642':keep,'PLUS6':plus}[arm].index)
spaces={};nn={};metrics=[];bd=[];eligible=[]
for sp in ['pca','harmony']:
 spaces['BASE',sp]=read(M/f'remote/MAPPED_luo_{sp}.csv.gz').loc[base.index].to_numpy(float)
 spaces['BASE_CROP',sp]=read(M/f'remote/MAPPED_luo_{sp}.csv.gz').loc[keep.index].to_numpy(float)
 spaces['MINUS642',sp]=read(N/f'MINUS642_luo_{sp}.csv.gz').loc[keep.index].to_numpy(float)
 spaces['PLUS6_COMMON',sp]=read(N/f'PLUS6_luo_{sp}.csv.gz').loc[keep.index].to_numpy(float)
 for arm in ['BASE_CROP','MINUS642','PLUS6_COMMON']:
  xx=spaces[arm,sp];assert xx.shape==(12688,30) and np.isfinite(xx).all();nn[arm,sp]=knn(xx)
  y=keep.old_cluster.to_numpy();batch=keep.sample_batch.to_numpy();ii=nn[arm,sp]
  metrics.append({'arm':arm,'space':sp,'same_old_label_fraction':float((y[ii]==y[:,None]).mean()),'same_sample_fraction':float((batch[ii]==batch[:,None]).mean()),'cells_evaluated':12688})
 for ca,cb in cfg['fixed_pairs']:
  for sample in ['ALL']+list(base.sample_batch.unique()):
   mask=keep.old_cluster.isin([ca,cb]);fullmask=base.old_cluster.isin([ca,cb])
   if sample!='ALL':mask&=keep.sample_batch.eq(sample);fullmask&=base.sample_batch.eq(sample)
   y=keep.loc[mask,'old_cluster'].eq(ca).to_numpy();na=int(y.sum());nb=len(y)-na;valid=min(na,nb)>=10
   if sp=='pca':eligible.append({'pair':ca+'__'+cb,'sample_batch':sample,'BASE_n_a':int((base.loc[fullmask,'old_cluster']==ca).sum()),'BASE_n_b':int((base.loc[fullmask,'old_cluster']==cb).sum()),'retained_n_a':na,'retained_n_b':nb,'eligible_all_comparisons':valid})
   if not valid:continue
   yfull=base.loc[fullmask,'old_cluster'].eq(ca).to_numpy();anchors=base.index[fullmask].isin(keep.index)
   bd.append({'arm':'BASE_ANCHORS','space':sp,'pair':ca+'__'+cb,'sample_batch':sample,'n_a':na,'n_b':nb,'pool_size':int(fullmask.sum()),'cross_fraction':cross(spaces['BASE',sp][fullmask],yfull,anchors),'silhouette':np.nan})
   for arm in ['BASE_CROP','MINUS642','PLUS6_COMMON']:
    xx=spaces[arm,sp][mask]
    bd.append({'arm':arm,'space':sp,'pair':ca+'__'+cb,'sample_batch':sample,'n_a':na,'n_b':nb,'pool_size':len(y),'cross_fraction':cross(xx,y),'silhouette':float(silhouette_score(xx,y,sample_size=min(2000,len(y)),random_state=cfg['seed']))})
bd=pd.DataFrame(bd);bd.to_csv(T/'boundary_by_sample.csv',index=False);pd.DataFrame(eligible).to_csv(T/'boundary_sample_eligibility.csv',index=False);pd.DataFrame(metrics).to_csv(T/'same_cells_highdim_metrics.csv',index=False)
comparisons=[('DIRECT_POOL_REMOVAL','BASE_ANCHORS','BASE_CROP'),('REFIT_AFTER_REMOVAL','BASE_CROP','MINUS642'),('TOTAL_REMOVAL_EFFECT','BASE_ANCHORS','MINUS642'),('ADD_APPROVED6','MINUS642','PLUS6_COMMON')]
paired=[];summary=[]
for name,a,b in comparisons:
 z=bd[bd.arm.eq(a)&bd.sample_batch.ne('ALL')].merge(bd[bd.arm.eq(b)&bd.sample_batch.ne('ALL')],on=['space','pair','sample_batch'],suffixes=('_before','_after'),validate='one_to_one')
 z['comparison']=name;z['raw_delta_cross']=z.cross_fraction_after-z.cross_fraction_before;z['raw_delta_silhouette']=z.silhouette_after-z.silhouette_before
 z['delta_cross']=z.raw_delta_cross.where(z.raw_delta_cross.abs()>1e-12,0.0)
 z['delta_silhouette']=z.raw_delta_silhouette.mask(z.raw_delta_silhouette.abs()<=1e-12,0.0);paired.append(z)
 for (sp,pair),q in z.groupby(['space','pair']):
  summary.append({'comparison':name,'space':sp,'pair':pair,'samples':len(q),'median_delta_cross':float(q.delta_cross.median()),'decreased':int(q.delta_cross.lt(0).sum()),'increased':int(q.delta_cross.gt(0).sum()),'ties':int(q.delta_cross.eq(0).sum()),'median_delta_silhouette':float(q.delta_silhouette.median()) if q.delta_silhouette.notna().any() else None})
pd.concat(paired,ignore_index=True).to_csv(T/'paired_boundary_changes.csv',index=False);pd.DataFrame(summary).to_csv(T/'boundary_change_summary.csv',index=False)
over=[]
for name,a,b in [('REFIT_AFTER_REMOVAL','BASE_CROP','MINUS642'),('ADD_APPROVED6','MINUS642','PLUS6_COMMON')]:
 for sp in ['pca','harmony']:over.append({'comparison':name,'space':sp,'mean_neighbor_overlap':float(np.mean([len(set(i)&set(j))/20 for i,j in zip(nn[a,sp],nn[b,sp])]))})
pd.DataFrame(over).to_csv(T/'same_cell_neighbor_overlap.csv',index=False)
hvgs={'BASE':set(pd.read_csv(M/'remote/MAPPED_hvg.csv').gene),'MINUS642':set(pd.read_csv(N/'MINUS642_hvg.csv').gene),'PLUS6':set(pd.read_csv(N/'PLUS6_hvg.csv').gene)}
genes=pd.read_csv(R/'selected_features.csv').gene.tolist();hv=pd.DataFrame({'gene':genes})
for arm,hh in hvgs.items():hv[arm+'_HVG']=hv.gene.isin(hh)
hv.to_csv(T/'HVG_entry_effects.csv',index=False);hv[hv.gene.isin(cfg['panel'])].to_csv(T/'paper_panel_HVG_entry_effects.csv',index=False)
crosswalk=keep[['sample_batch','old_cluster']].copy()
for arm in labels:crosswalk[arm+'_new_cluster']=labels[arm].loc[keep.index,'new_cluster']
crosswalk.to_csv(T/'common12688_cluster_crosswalk.csv.gz',compression='gzip')
aris={'BASE_crop_vs_MINUS642':float(adjusted_rand_score(crosswalk.BASE_new_cluster,crosswalk.MINUS642_new_cluster)),'MINUS642_vs_PLUS6':float(adjusted_rand_score(crosswalk.MINUS642_new_cluster,crosswalk.PLUS6_new_cluster))}
pd.crosstab(crosswalk.BASE_new_cluster,crosswalk.MINUS642_new_cluster).to_csv(T/'BASE_MINUS642_cluster_crosswalk.csv');pd.crosstab(crosswalk.MINUS642_new_cluster,crosswalk.PLUS6_new_cluster).to_csv(T/'MINUS642_PLUS6_cluster_crosswalk.csv')

# Expression changes by old label reflect removed members, not renormalized survivors.
baseunits=pd.read_csv(E/'FULL_units.csv').rename(columns={'old_cluster':'cluster'});baseag=pd.read_csv(E/'FULL_aggregate.csv.gz').set_index('gene').loc[genes];basedet=pd.read_csv(E/'FULL_detected.csv.gz').set_index('gene').loc[genes]
baseunits['library_size']=baseag.sum().to_numpy()
units=pd.read_csv(N/'MINUS642_fixed_units.csv');ag=pd.read_csv(N/'MINUS642_fixed_sum.csv.gz').set_index('gene').loc[genes];det=pd.read_csv(N/'MINUS642_fixed_detected.csv.gz').set_index('gene').loc[genes]
assert np.array_equal(ag.sum().to_numpy(),units.library_size.to_numpy())
basepanel=read(N/'BASE_panel_counts.csv.gz').loc[base.index];panel=basepanel.loc[keep.index];independent=panel.drop(columns='library_size').groupby([keep.sample_batch,keep.old_cluster]).sum()
for row in units.itertuples():assert np.array_equal(independent.loc[(row.sample_batch,row.cluster)].to_numpy(),ag.loc[independent.columns,row.unit].to_numpy())
effects=[];per_sample=[]
for ca,cb in cfg['fixed_pairs']:
 changes={}
 # Same sample set for before/after marker comparison.
 samps=[z['sample_batch'] for z in eligible if z['pair']==ca+'__'+cb and z['sample_batch']!='ALL' and z['eligible_all_comparisons']]
 for arm,un,aa,dd in [('BASE',baseunits,baseag,basedet),('MINUS642',units,ag,det)]:
  ar=[]
  for sample in samps:
   a=un[un.sample_batch.eq(sample)&un.cluster.eq(ca)].iloc[0];b=un[un.sample_batch.eq(sample)&un.cluster.eq(cb)].iloc[0]
   delta=np.log2(1+aa[a.unit].to_numpy()/a.library_size*1e6)-np.log2(1+aa[b.unit].to_numpy()/b.library_size*1e6);ar.append(delta)
   for gene in cfg['panel']:
    if gene not in aa.index:continue
    j=aa.index.get_loc(gene);per_sample.append({'arm':arm,'pair':ca+'__'+cb,'sample_batch':sample,'gene':gene,'n_a':int(a.cells),'n_b':int(b.cells),'delta':float(delta[j]),'pct_a':float(dd.loc[gene,a.unit]/a.cells),'pct_b':float(dd.loc[gene,b.unit]/b.cells)})
  ar=np.array(ar);med=np.median(ar,0);agree=np.where(med>0,(ar>0).mean(0),np.where(med<0,(ar<0).mean(0),0))
  changes[arm]=med
  for gene in cfg['panel']:
   if gene not in aa.index:continue
   j=aa.index.get_loc(gene);effects.append({'arm':arm,'pair':ca+'__'+cb,'gene':gene,'samples':len(samps),'median_delta':float(med[j]),'direction_agreement':float(agree[j])})
pd.DataFrame(effects).to_csv(T/'paper_marker_boundary_support.csv',index=False);pd.DataFrame(per_sample).to_csv(T/'paper_marker_by_sample.csv',index=False)

# New computational clusters: same gene panel, sample-resolved RNA support.
newprofiles=[]
for arm in ['MINUS642','PLUS6']:
 un=pd.read_csv(N/f'{arm}_panel_units.csv');raw=pd.read_csv(N/f'{arm}_panel_sum.csv.gz').set_index('gene');de=pd.read_csv(N/f'{arm}_panel_detected.csv.gz').set_index('gene');means=pd.read_csv(N/f'{arm}_panel_mean_log.csv.gz').set_index('gene')
 for row in un.itertuples():
  for gene in raw.index:newprofiles.append({'arm':arm,'sample_batch':row.sample_batch,'new_cluster':row.cluster,'gene':gene,'cells':row.cells,'sum_counts':raw.loc[gene,row.unit],'detected_pct':100*de.loc[gene,row.unit]/row.cells,'mean_log_expression':means.loc[gene,row.unit]})
pd.DataFrame(newprofiles).to_csv(T/'new_cluster_sample_marker_evidence.csv.gz',index=False,compression='gzip')
sixrec=labels['PLUS6'].loc[six].reset_index();sixrec.to_csv(T/'six_candidate_positions.csv',index=False)
result={'status':'ASSESSMENT_COMPLETE','arms':{arm:len(z) for arm,z in labels.items()},'clusters':{arm:int(z.new_cluster.nunique()) for arm,z in labels.items()},'same_cells_evaluated':12688,'ARI':aris,'HVG_overlap':{'BASE_MINUS642':len(hvgs['BASE']&hvgs['MINUS642']),'MINUS642_PLUS6':len(hvgs['MINUS642']&hvgs['PLUS6'])},'neighbors':over,'sample_boundaries':summary,'marker_aggregation_values_verified':int(len(units)*len(independent.columns)),'shared_normalized_expression_exact':True,'sample_unit':'sample_batch, not certified independent donors','formal_annotation_changes':False,'new_thresholds':False}
dump(R/'assessment.json',result);print(json.dumps(result,ensure_ascii=False,indent=2))
