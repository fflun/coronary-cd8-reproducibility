"""Same-cell feature-space contrasts; descriptive, sample-aware, no new gates."""
from pathlib import Path
import sys,os,json
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'results/LUO_SINGLE_COHORT_v1/run01/local_site'))
os.environ.update(OMP_NUM_THREADS='4',OPENBLAS_NUM_THREADS='4',MKL_NUM_THREADS='4')
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
from sklearn.metrics import silhouette_score,adjusted_rand_score
R=ROOT/'results/LUO_FEATURE_SPACE_AUDIT_v1/run01';E=R/'collected_final'
T=ROOT/'results/tables/LUO_FEATURE_SPACE_AUDIT_v1';T.mkdir(parents=True,exist_ok=True)
def knn(x,k=20):
 k=min(k,len(x)-1);ii=cKDTree(x).query(x,k=k+1,workers=4)[1]
 return np.stack([v[v!=i][:k] for i,v in enumerate(ii)])
def cross(x,y):
 ii=knn(x);v=(y[ii]!=y[:,None]).mean(1)
 return float(np.mean([v[y==k].mean() for k in np.unique(y)]))
def read(n):
 z=pd.read_csv(E/n).set_index('barcode');assert z.index.is_unique;return z
def dump(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
# Real arrays are not opened until this interface/arithmetic check passes.
rng=np.random.default_rng(20260827);sx=rng.normal(size=(70,8));sy=np.repeat([0,1],[30,40]);ds=((sx[:,None]-sx[None])**2).sum(2);np.fill_diagonal(ds,np.inf);ix=np.argsort(ds,axis=1)[:,:20]
v=(sy[ix]!=sy[:,None]).mean(1);assert abs(cross(sx,sy)-np.mean([v[sy==k].mean() for k in [0,1]]))<1e-12
assert np.allclose(np.log2(1+np.array([2,4])/10*1e6),np.log2(1+np.array([200000,400000])))
dump(R/'local_assessment_preflight.json',dict(status='PASS',synthetic_only=True,knn_equal_class_weight=True))
cfg=json.loads((R/'config.json').read_text());done=json.loads((E/'extract_done.json').read_text())
assert done['counts_exact'] and all(json.loads((E/(a+'_done.json')).read_text())['status']=='FIT_COMPLETE' for a in ['COMMON','FULL'])
md=read('fixed_cell_context.csv.gz');assert len(md)==13330
gene=pd.read_csv(E/'gene_retention.csv').set_index('gene');common=set(gene.index[gene.in_common]);panel=cfg['panel'];pairs=cfg['fixed_pairs']
units=pd.read_csv(E/'FULL_units.csv');agg=pd.read_csv(E/'FULL_aggregate.csv.gz').set_index('gene');det=pd.read_csv(E/'FULL_detected.csv.gz').set_index('gene')
assert list(agg.columns)==list(units.unit)==list(det.columns) and agg.index.equals(det.index)
assert np.array_equal(agg.sum().to_numpy(),units.library_size.to_numpy())
assert np.array_equal(agg.sum(axis=1).to_numpy(),gene.loc[agg.index,'total_UMI'].to_numpy())
assert np.array_equal(det.sum(axis=1).to_numpy(),gene.loc[det.index,'detected_cells'].to_numpy())
pc=read('panel_counts.csv.gz').loc[md.index]
pa=pc.groupby([md.sample_batch,md.old_cluster]).sum()
for row in units.itertuples():
 assert np.array_equal(pa.loc[(row.sample_batch,row.old_cluster)].to_numpy(),agg.loc[pc.columns,row.unit].to_numpy())
dump(R/'aggregation_QA.json',dict(status='PASS',all_gene_total_and_detection=True,panel_independent_cell_aggregation_values=int(len(units)*len(pc.columns))))
all_effect=[];sample_effect=[];support=[]
for ca,cb in pairs:
 eff=[];eff_common=[];pcta=[];pctb=[];valid=[]
 for sample in units.sample_batch.unique():
  a=units[(units.sample_batch==sample)&(units.old_cluster==ca)];b=units[(units.sample_batch==sample)&(units.old_cluster==cb)]
  if len(a)!=1 or len(b)!=1 or min(int(a.cells.iloc[0]),int(b.cells.iloc[0]))<10:continue
  ua,ub=a.unit.iloc[0],b.unit.iloc[0];aa=agg[ua].to_numpy();bb=agg[ub].to_numpy()
  d=np.log2(1+aa/aa.sum()*1e6)-np.log2(1+bb/bb.sum()*1e6)
  dc=np.log2(1+aa/agg.loc[agg.index.isin(common),ua].sum()*1e6)-np.log2(1+bb/agg.loc[agg.index.isin(common),ub].sum()*1e6)
  eff.append(d);eff_common.append(dc);valid.append(sample);pcta.append(det[ua].to_numpy()/a.cells.iloc[0]);pctb.append(det[ub].to_numpy()/b.cells.iloc[0])
  for g in panel:
   if g not in agg.index:continue
   j=agg.index.get_loc(g)
   sample_effect.append(dict(pair=ca+'__'+cb,sample_batch=sample,gene=g,n_a=int(a.cells.iloc[0]),n_b=int(b.cells.iloc[0]),delta_full=float(d[j]),delta_common=float(dc[j]) if g in common else np.nan,pct_a=float(pcta[-1][j]),pct_b=float(pctb[-1][j])))
 arr=np.array(eff);arrc=np.array(eff_common)
 assert len(valid)>=3
 maska=md.old_cluster==ca;maskb=md.old_cluster==cb
 # Detection fractions use all frozen members of the pair, with matched-sample direction separately.
 ua=units.loc[units.old_cluster==ca,'unit'];ub=units.loc[units.old_cluster==cb,'unit']
 pa=det[ua].sum(axis=1).to_numpy()/int(maska.sum());pb=det[ub].sum(axis=1).to_numpy()/int(maskb.sum())
 med=np.median(arr,axis=0);pos=(arr>0).mean(axis=0);same=np.where(med>0,pos,np.where(med<0,(arr<0).mean(axis=0),0.0))
 medc=np.median(arrc,axis=0);posc=(arrc>0).mean(axis=0);samec=np.where(medc>0,posc,np.where(medc<0,(arrc<0).mean(axis=0),0.0))
 ok=(abs(med)>=.5)&(same>=.75)&(np.maximum(pa,pb)>=.1)
 okc=(abs(medc)>=.5)&(samec>=.75)&(np.maximum(pa,pb)>=.1)&agg.index.isin(common)
 frame=pd.DataFrame(dict(pair=ca+'__'+cb,gene=agg.index,in_common=agg.index.isin(common),samples=len(valid),median_delta_full=med,direction_agreement_full=same,pct_a=pa,pct_b=pb,passes_full=ok,median_delta_common=np.where(agg.index.isin(common),medc,np.nan),passes_common=okc))
 all_effect.append(frame)
 for g in panel:
  if g in agg.index:support.append(frame.loc[frame.gene==g].iloc[0].to_dict())
pd.concat(all_effect,ignore_index=True).to_csv(T/'all_gene_fixed_boundary_support.csv.gz',index=False,compression='gzip')
pd.DataFrame(sample_effect).to_csv(T/'paper_panel_per_sample.csv',index=False)
pd.DataFrame(support).to_csv(T/'paper_panel_boundary_support.csv',index=False)
lost=pd.concat(all_effect,ignore_index=True);lost=lost[(~lost.in_common)&lost.passes_full].copy();lost['technical_family']=lost.gene.str.match(r'^(MT-|RPL|RPS|IG[HKL])')
lost['absolute_delta']=lost.median_delta_full.abs();lost.sort_values(['pair','technical_family','absolute_delta'],ascending=[True,True,False]).to_csv(T/'lost_genes_with_sample_support.csv',index=False)

metrics=[];bound=[];depth=[];neighbors={};labels={};spaces={};hvgs={}
for arm in ['COMMON','FULL']:
 emb=read(arm+'_umap.csv.gz').loc[md.index];assert np.array_equal(emb.old_cluster,md.old_cluster);labels[arm]=emb.new_cluster.to_numpy()
 hvgs[arm]=set(pd.read_csv(E/(arm+'_hvg.csv')).gene)
 pd.crosstab(md.old_cluster,emb.new_cluster).to_csv(T/(arm+'_old_new_mapping.csv'))
 for sp in ['pca','harmony']:
  xx=read(arm+'_luo_'+sp+'.csv.gz').loc[md.index].to_numpy(float);assert xx.shape==(13330,30) and np.isfinite(xx).all();spaces[(arm,sp)]=xx
  ii=knn(xx);neighbors[(arm,sp)]=ii;lab=md.old_cluster.to_numpy();batch=md.sample_batch.to_numpy()
  metrics.append(dict(arm=arm,space=sp,n=len(md),clusters=len(np.unique(labels[arm])),same_oldlabel_fraction=float((lab[ii]==lab[:,None]).mean()),same_sample_fraction=float((batch[ii]==batch[:,None]).mean())))
  for ca,cb in pairs:
   for sample in ['ALL']+list(md.sample_batch.unique()):
    mask=md.old_cluster.isin([ca,cb])
    if sample!='ALL':mask&=md.sample_batch==sample
    y=(md.loc[mask,'old_cluster']==ca).to_numpy();na=int(y.sum());nb=len(y)-na
    if min(na,nb)<10:continue
    x=xx[mask];bound.append(dict(arm=arm,space=sp,pair=ca+'__'+cb,sample_batch=sample,n_a=na,n_b=nb,cross_fraction=cross(x,y),silhouette=float(silhouette_score(x,y,sample_size=min(2000,len(x)),random_state=20260827)),silhouette_n=min(2000,len(x))))
  for sample in md.sample_batch.unique():
   mask=md.sample_batch==sample
   if mask.sum()<20:continue
   for qc in ['total_UMI_full','nFeature_full','lost_UMI_fraction']:
    v=md.loc[mask,qc].to_numpy();rs=[float(spearmanr(v,xx[mask,j]).statistic) if np.ptp(v)>0 else np.nan for j in range(10)]
    depth.append(dict(arm=arm,space=sp,sample_batch=sample,qc=qc,max_abs_r=float(np.nanmax(np.abs(rs))) if np.isfinite(rs).any() else np.nan))
pd.DataFrame(metrics).to_csv(T/'highdim_summary.csv',index=False);bd=pd.DataFrame(bound);bd.to_csv(T/'boundary_by_sample.csv',index=False);pd.DataFrame(depth).to_csv(T/'depth_by_sample.csv',index=False)
p=bd[bd.sample_batch!='ALL'].pivot(index=['space','pair','sample_batch'],columns='arm',values=['cross_fraction','silhouette']);p.columns=['_'.join(c) for c in p.columns];p=p.reset_index();p['delta_cross_FULL_minus_COMMON']=p.cross_fraction_FULL-p.cross_fraction_COMMON;p['delta_silhouette_FULL_minus_COMMON']=p.silhouette_FULL-p.silhouette_COMMON;p.to_csv(T/'paired_boundary_changes.csv',index=False)
bs=[]
for (sp,pair),z in p.groupby(['space','pair']):bs.append(dict(space=sp,pair=pair,samples=len(z),median_cross_COMMON=float(z.cross_fraction_COMMON.median()),median_cross_FULL=float(z.cross_fraction_FULL.median()),median_paired_cross_delta=float(z.delta_cross_FULL_minus_COMMON.median()),samples_cross_decreased=int((z.delta_cross_FULL_minus_COMMON<0).sum()),median_paired_silhouette_delta=float(z.delta_silhouette_FULL_minus_COMMON.median())))
pd.DataFrame(bs).to_csv(T/'boundary_change_summary.csv',index=False)
hs=pd.DataFrame(dict(gene=gene.index,in_common=gene.in_common,COMMON_HVG=gene.index.isin(hvgs['COMMON']),FULL_HVG=gene.index.isin(hvgs['FULL']),detected_cells=gene.detected_cells,total_UMI=gene.total_UMI));hs.to_csv(T/'feature_and_HVG_coverage.csv',index=False)
hs[hs.gene.isin(panel)].to_csv(T/'paper_panel_HVG_coverage.csv',index=False)
md.groupby('sample_batch').agg(cells=('old_cluster','size'),median_lost_UMI=('lost_UMI_fraction','median'),median_genes_full=('nFeature_full','median'),median_genes_common=('nFeature_common','median')).to_csv(T/'gene_loss_by_sample.csv')
sm=dict(status='ASSESSMENT_COMPLETE',extract=done,ARI_COMMON_FULL=float(adjusted_rand_score(labels['COMMON'],labels['FULL'])),HVG_shared=len(hvgs['COMMON']&hvgs['FULL']),FULL_HVG_outside_common=len(hvgs['FULL']-common),boundary_summary=bs,neighbors={sp:float(np.mean([len(set(i)&set(j))/20 for i,j in zip(neighbors[('COMMON',sp)],neighbors[('FULL',sp)])])) for sp in ['pca','harmony']},lost_supported_genes_by_pair={k:int(len(v)) for k,v in lost.groupby('pair')},sample_unit='sample_batch, not certified independent donors',new_cell_gates=False)
dump(R/'assessment_complete.json',sm);print(json.dumps(sm,ensure_ascii=False,indent=2))
