"""Fixed-input diagnostic functions; no relabeling or parameter selection."""
from pathlib import Path
import os,json,hashlib,sys,time,concurrent.futures,multiprocessing,subprocess
import numpy as np
import pandas as pd
from sklearn.neighbors import NearestNeighbors
from sklearn.metrics import silhouette_score
from scipy.stats import spearmanr
from scipy.spatial import procrustes
from threadpoolctl import threadpool_limits

def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def nearest(x,k=20,metric='euclidean'):
 k=min(k,len(x)-1)
 idx=NearestNeighbors(n_neighbors=k+1,metric=metric,n_jobs=1).fit(x).kneighbors(x,return_distance=False)
 return np.vstack([a[a!=i][:k] for i,a in enumerate(idx)])
def sil(x,y,seed=20260827,maxn=4000):
 y=np.asarray(y);u,c=np.unique(y,return_counts=True);ok=np.isin(y,u[c>=5])
 x=x[ok];y=y[ok]
 if len(x)<50 or len(np.unique(y))<2:return np.nan
 ix=np.random.default_rng(seed).choice(len(x),min(maxn,len(x)),replace=False)
 if len(np.unique(y[ix]))<2:return np.nan
 return float(silhouette_score(x[ix],y[ix],metric='euclidean'))
def metrics(x,ctx,nn=None):
 nn=nearest(x) if nn is None else nn
 result=dict(n_cells=len(x),k=nn.shape[1],n_clusters=ctx.new_cluster.nunique(),cluster_silhouette=sil(x,ctx.new_cluster))
 for col in ['new_cluster','dataset','sample_batch']:
  a=ctx[col].to_numpy();result['same_'+col]=float((a[nn]==a[:,None]).mean())
 return result
def embedding_job(job):
 import umap
 import numba
 assert numba.get_num_threads()==1
 name,x,common,nn,dist,seed=job
 start=time.time()
 # Equivalent constructor inputs to Seurat's official Python RunUMAP wrapper.
 estimator=umap.UMAP(**common,n_neighbors=nn,min_dist=dist,random_state=np.random.RandomState(seed),verbose=False)
 z=estimator.fit_transform(np.asfortranarray(x,dtype=np.float64))
 assert z.shape==(len(x),2) and np.isfinite(z).all()
 return name,z,dict(seconds=time.time()-start,actual_params={k:str(v) for k,v in estimator.get_params().items()},numba_threads=numba.get_num_threads())
def execute_jobs(jobs,workers=2):
 # Child processes get one BLAS thread each; parent metrics use threadpool_limits(4).
 for name in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[name]='1'
 with concurrent.futures.ProcessPoolExecutor(max_workers=workers,mp_context=multiprocessing.get_context('spawn')) as pool:
  for res in pool.map(embedding_job,jobs):yield res

def run(r):
 cfg=json.loads((r/'config.json').read_text());pre=json.loads((r/'preflight.json').read_text())
 assert pre['status']=='PREFLIGHT_PASS'
 for n,h in pre['code_hashes'].items():assert digest(r/n)==h,n
 parent=Path(cfg['parent']);assert not (r/'diagnostic_complete.json').exists()
 for item in json.loads((r/'parent_manifest.json').read_text()):assert digest(parent/item['name'])==item['sha256'],item['name']
 ctx=pd.read_csv(parent/'cell_comparison.csv',keep_default_na=False)
 assert len(ctx)==cfg['cells'] and ctx.barcode.is_unique
 spaces={}
 for name,file in [('pca','new_pca_coordinates.csv'),('harmony','new_harmony_coordinates.csv')]:
  d=pd.read_csv(parent/file);assert d.barcode.equals(ctx.barcode);spaces[name]=d.iloc[:,1:].to_numpy(float)
 expr=pd.read_csv(parent/'cell_marker_expression.csv');assert expr.barcode.equals(ctx.barcode)
 (r/'embeddings').mkdir(exist_ok=False)
 neighbors={};global_rows=[];coherence=[];depth=[]
 for name,x in spaces.items():
  print('SPACE',name,flush=True);nn=nearest(x);neighbors[name]=nn
  global_rows.append(dict(space=name,**metrics(x,ctx,nn),source_silhouette=sil(x,ctx.dataset)))
  for gene in expr.columns[1:]:
   a=expr[gene].to_numpy();sd=a.std()
   coherence.append(dict(space=name,gene=gene,neighbor_mean_absolute_z_difference=float(np.abs(a[nn]-a[:,None]).mean()/sd) if sd>0 else np.nan))
  for col in ['nCount_RNA','nFeature_RNA']:
   for dim in range(30):depth.append(dict(space=name,dimension=dim+1,qc=col,spearman=float(spearmanr(x[:,dim],pd.to_numeric(ctx[col])).statistic)))
 pd.DataFrame(global_rows).to_csv(r/'global_highdim_metrics.csv',index=False)
 pd.DataFrame(coherence).to_csv(r/'marker_neighbor_coherence.csv',index=False)
 pd.DataFrame(depth).to_csv(r/'depth_coordinate_association.csv',index=False)
 ov=np.array([len(set(a)&set(b))/20 for a,b in zip(neighbors['pca'],neighbors['harmony'])])
 pd.DataFrame(dict(barcode=ctx.barcode,neighbor_overlap=ov)).to_csv(r/'harmony_neighbor_change.csv',index=False)
 group_rows=[];group_manifest=[]
 for field in ['dataset','sample_batch']:
  for value,ii in ctx.groupby(field,sort=True).indices.items():
   sub=ctx.iloc[ii].reset_index(drop=True)
   for name,x in spaces.items():
    row=dict(group_field=field,group=value,space=name,dataset=';'.join(sorted(sub.dataset.unique())),**metrics(x[ii],sub))
    group_rows.append(row)
   group_manifest.append(dict(group_field=field,group=value,n_cells=len(ii),dataset=';'.join(sorted(sub.dataset.unique())),n_clusters=sub.new_cluster.nunique(),donor_status=';'.join(sorted(sub.donor_status.unique()))))
 pd.DataFrame(group_rows).to_csv(r/'within_group_highdim_metrics.csv',index=False)
 pd.DataFrame(group_manifest).to_csv(r/'group_manifest.csv',index=False)
 labs=ctx.new_cluster.to_numpy();levels=sorted(set(labs),key=lambda z:int(z.split('C')[-1]));nn=neighbors['harmony'];adj=[]
 sizes=ctx.new_cluster.value_counts()
 for i,a in enumerate(levels):
  for b in levels[i+1:]:
   ab=int((labs[nn[labs==a]]==b).sum());ba=int((labs[nn[labs==b]]==a).sum())
   adj.append(dict(cluster_a=a,cluster_b=b,n_a=int(sizes[a]),n_b=int(sizes[b]),edges_a_to_b=ab,edges_b_to_a=ba,bridge_fraction=.5*(ab/(20*sizes[a])+ba/(20*sizes[b]))))
 adj=pd.DataFrame(adj).sort_values(['bridge_fraction','cluster_a','cluster_b'],ascending=[False,True,True]);adj.to_csv(r/'all_cluster_adjacency.csv',index=False)
 pairs=adj.head(cfg['adjacent_pairs']['n']).copy();pairs.insert(0,'pair_id',[f'P{i+1:02d}' for i in range(len(pairs))]);pairs.to_csv(r/'adjacent_pairs.csv',index=False)
 (r/'structure_complete.json').write_text(json.dumps(dict(status='STRUCTURE_COMPLETE',cells=len(ctx),pairs=len(pairs))))
 subprocess.run(['/usr/local/bin/Rscript',str(r/'markers.R'),'run',str(r)],check=True,cwd=r)
 jobs=[];jobmeta={}
 for spec in cfg['umap_runs']:
  jobs.append((spec['id'],spaces[spec['space']],cfg['umap_common'],spec['n_neighbors'],spec['min_dist'],cfg['seed']))
  jobmeta[spec['id']]=dict(kind='global',space=spec['space'],group_field='all',group='all',n_neighbors=spec['n_neighbors'],min_dist=spec['min_dist'],indices=np.arange(len(ctx)))
 skipped=[]
 for field,minimum in [('dataset',cfg['subset_embeddings']['source_min_cells']),('sample_batch',cfg['subset_embeddings']['sample_min_cells'])]:
  for j,(value,ii) in enumerate(ctx.groupby(field,sort=True).indices.items()):
   name=f'{field}_{j:02d}'
   if len(ii)<minimum:skipped.append(dict(group_field=field,group=value,n_cells=len(ii),reason=f'below_fixed_embedding_minimum_{minimum}'));continue
   jobs.append((name,spaces['pca'][ii],cfg['umap_common'],30,.3,cfg['seed']))
   jobmeta[name]=dict(kind='subset',space='pca',group_field=field,group=value,n_neighbors=30,min_dist=.3,indices=ii)
 pd.DataFrame(skipped).to_csv(r/'subset_embedding_skips.csv',index=False)
 job_rows=[];um_rows=[];baseline=None
 # High-dimensional diagnostics and paired-batch marker contrasts precede visual comparisons.
 for name,z,receipt in execute_jobs(jobs,cfg['resources']['umap_workers']):
  meta=jobmeta[name];ii=meta.pop('indices');sub=ctx.iloc[ii].reset_index(drop=True)
  pd.DataFrame(dict(barcode=sub.barcode,UMAP1=z[:,0],UMAP2=z[:,1])).to_csv(r/'embeddings'/f'{name}.csv',index=False)
  low_nn=nearest(z);high_nn=nearest(spaces[meta['space']][ii],metric='cosine')
  recall=float(np.mean([len(set(a)&set(b))/len(a) for a,b in zip(low_nn,high_nn)]))
  row=dict(id=name,**meta,**metrics(z,sub,low_nn),cosine_highdim_k20_recall=recall)
  um_rows.append(row);job_rows.append(dict(id=name,**meta,n_cells=len(z),receipt=receipt))
  if name=='Harmony_n30_d03':baseline=z
  print('EMBEDDING_DONE',name,len(z),flush=True)
  pd.DataFrame(um_rows).to_csv(r/'umap_metrics.csv',index=False)
  (r/'embedding_receipts.json').write_text(json.dumps(job_rows,indent=2))
 old=pd.read_csv(parent/'new_umap_coordinates.csv');assert old.barcode.equals(ctx.barcode)
 _,_,disparity=procrustes(old[['UMAP1','UMAP2']].to_numpy(),baseline)
 info=dict(status='DIAGNOSTIC_COMPLETE',cells=len(ctx),labels_unchanged=True,harmony_neighbor_overlap_mean=float(ov.mean()),global_umaps=6,subset_umaps=len(jobs)-6,parent_baseline_procrustes_disparity=float(disparity),reason='CSV serialization may perturb approximate optimization; all controlled parameter comparisons use the freshly calculated baseline',no_parameter_selection=True)
 (r/'diagnostic_complete.json').write_text(json.dumps(info,indent=2));print(json.dumps(info),flush=True)

if __name__=='__main__':
 with threadpool_limits(limits=4):run(Path(sys.argv[1]))
