from pathlib import Path
import os,sys,json,hashlib,subprocess,concurrent.futures,multiprocessing
os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMBA_NUM_THREADS='1')
import numpy as np,pandas as pd
from sklearn.neighbors import NearestNeighbors
from sklearn.metrics import silhouette_score,adjusted_rand_score
from scipy.stats import spearmanr
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(p,z):p.write_text(json.dumps(z,indent=2,ensure_ascii=False),encoding='utf-8')
def embed(job):
 import umap,numba
 name,x,params,seed=job
 assert numba.get_num_threads()==1
 z=umap.UMAP(**params,n_components=2,random_state=seed,n_jobs=1,verbose=False).fit_transform(x)
 assert z.shape==(len(x),2) and np.isfinite(z).all()
 return name,z
def jobs_run(jobs):
 with concurrent.futures.ProcessPoolExecutor(max_workers=2,mp_context=multiprocessing.get_context('spawn')) as p:
  for z in p.map(embed,jobs):yield z
def nearest(x):
 ix=NearestNeighbors(n_neighbors=21,n_jobs=1,metric='euclidean').fit(x).kneighbors(x,return_distance=False)
 return np.array([a[a!=i][:20] for i,a in enumerate(ix)])
def sil(x,y,min_each=5):
 y=np.asarray(y);u,c=np.unique(y,return_counts=True);ok=np.isin(y,u[c>=min_each]);y=y[ok];x=x[ok]
 return float(silhouette_score(x,y)) if len(np.unique(y))>=2 and len(x)>len(np.unique(y)) else None
def preflight(r,cfg):
 subprocess.run(['/usr/local/bin/Rscript','pipeline.R','preflight',str(r)],cwd=r,check=True)
 jobs=[]
 for j in [1,2]:
  x=pd.read_csv(r/f'synthetic_{j}.csv').iloc[:,1:].to_numpy();jobs.append((f'SYN{j}',x,cfg['umap'],cfg['seed']))
 out=list(jobs_run(jobs));assert len(out)==2
 for name,z in out:np.savetxt(r/(name+'_umap.csv'),z,delimiter=',')
 # Exact-neighbor and program-coherence interfaces on synthetic input.
 x=jobs[0][1];nn=nearest(x);assert nn.shape==(240,20) and all(i not in row for i,row in enumerate(nn))
 assert sil(x,np.repeat([0,1,2],80)) is not None
 import importlib.metadata as md
 dump(r/'preflight.json',dict(status='PREFLIGHT_PASS',synthetic_only=True,parallel_workers=2,python=sys.version,executable=sys.executable,versions={p:md.version(p) for p in ['umap-learn','numpy','pandas','scipy','scikit-learn','numba']},hashes={n:sha(r/n) for n in ['pipeline.R','analyze.py','config.json','selected_samples.csv','parent_manifest.json','selected_QC.csv']}))
 print('PREFLIGHT_PASS',flush=True)
def analyze(r,cfg):
 assert json.loads((r/'upstream_complete.json').read_text())['status']=='UPSTREAM_COMPLETE'
 sel=pd.read_csv(r/'selected_samples.csv');metrics=[];pairs=[];depth=[];coherence=[];overlaps=[];jobs=[];cache={}
 for _,sample in sel.iterrows():
  sid=sample.sample_id_run;w=r/'samples'/sid;ctx=pd.read_csv(w/'context.csv');labs=pd.read_csv(w/'labels.csv',dtype=str);expr=pd.read_csv(w/'marker_expression.csv')
  assert ctx.barcode.equals(labs.barcode) and ctx.barcode.equals(expr.barcode)
  old=ctx.new_cluster.to_numpy();local=labs.LOCAL.to_numpy();nnmap={};spaces={}
  for arm in cfg['arms']:
   coords=pd.read_csv(w/(arm+'_coordinates.csv'));assert ctx.barcode.equals(coords.barcode)
   x=coords.iloc[:,1:].to_numpy(float);assert x.shape==(len(ctx),30) and np.isfinite(x).all()
   spaces[arm]=x;nn=nearest(x);nnmap[arm]=nn
   row=dict(sample_id_run=sid,sample_batch=sample.sample_batch,dataset=sample.dataset,arm=arm,n=len(ctx),n_new_clusters=labs[arm].nunique(),sil_old=sil(x,old),sil_local_labels=sil(x,local),sil_own_labels=sil(x,labs[arm]),same_old=float((old[nn]==old[:,None]).mean()),same_local=float((local[nn]==local[:,None]).mean()))
   metrics.append(row)
   for qc in ['nCount_RNA','nFeature_RNA','percent_mt_audit']:
    a=pd.to_numeric(ctx[qc],errors='coerce').to_numpy();valid=np.isfinite(a)
    for dim in range(10):depth.append(dict(sample_id_run=sid,arm=arm,qc=qc,PC=dim+1,spearman=float(spearmanr(a[valid],x[valid,dim]).statistic) if valid.sum()>10 and np.std(a[valid])>0 else None,n_available=int(valid.sum())))
   # Within-sample continuous programs; lower neighbor/random dispersion means greater local coherence.
   for prog,genes in cfg['programs'].items():
    present=[g for g in genes if g in expr];a=expr[present].mean(axis=1).to_numpy() if present else np.zeros(len(ctx))
    denom=np.mean(np.abs(a[:,None]-a[None,:]));delta=float(np.abs(a[nn]-a[:,None]).mean());coherence.append(dict(sample_id_run=sid,arm=arm,program=prog,available_genes=';'.join(present),n_genes=len(present),neighbor_abs_diff=delta,random_all_pairs_abs_diff=denom,relative_dispersion=delta/denom if denom>0 else None))
   fixed=cfg['fixed_label_pairs']+[['LUO_V1_C7','REST']]
   for ca,cb in fixed:
    mask=(old==ca)|(old==cb) if cb!='REST' else np.ones(len(old),dtype=bool)
    ya=(old[mask]==ca).astype(int);na=int(ya.sum());nb=len(ya)-na;ok=min(na,nb)>=cfg['pair_min_cells']
    pairs.append(dict(sample_id_run=sid,arm=arm,pair=ca+'__'+cb,n_a=na,n_b=nb,evaluable=ok,silhouette=float(silhouette_score(x[mask],ya)) if ok else None))
   jobs.append((sid+'__'+arm,x,cfg['umap'],cfg['seed']))
  for a,b in [('LOCAL','GLOBAL_PCA'),('GLOBAL_PCA','GLOBAL_HARMONY'),('LOCAL','GLOBAL_HARMONY')]:
   overlaps.append(dict(sample_id_run=sid,arm_a=a,arm_b=b,neighbor_overlap=float(np.mean([len(set(i)&set(j))/20 for i,j in zip(nnmap[a],nnmap[b])])),ARI=float(adjusted_rand_score(labs[a],labs[b]))))
  cache[sid]=(ctx,labs,spaces,nnmap)
 for name,z in jobs_run(jobs):
  sid,arm=name.split('__');ctx,labs,spaces,nnmap=cache[sid];w=r/'samples'/sid
  pd.DataFrame(dict(barcode=ctx.barcode,UMAP_1=z[:,0],UMAP_2=z[:,1])).to_csv(w/(arm+'_UMAP.csv'),index=False)
  ii=nearest(z);high=nnmap[arm]
  for row in metrics:
   if row['sample_id_run']==sid and row['arm']==arm:
    row.update(umap_sil_old=sil(z,ctx.new_cluster),umap_sil_local=sil(z,labs.LOCAL),umap_euclidean_highdim_k20_recall=float(np.mean([len(set(i)&set(j))/20 for i,j in zip(ii,high)])))
  print('UMAP_COMPLETE',name,flush=True)
 for name,rows in [('highdim_and_UMAP_metrics',metrics),('fixed_boundary_silhouettes',pairs),('depth_first10_correlations',depth),('program_neighbor_coherence',coherence),('neighbor_graph_changes',overlaps)]:pd.DataFrame(rows).to_csv(r/(name+'.csv'),index=False)
 dump(r/'analysis_complete.json',dict(status='ANALYSIS_COMPLETE',samples=len(sel),sample_cells=int(sel.n.sum()),arms=3,UMAPs=len(jobs),seed=cfg['seed'],scope='fixed input; no annotation changes'))
if __name__=='__main__':
 phase=sys.argv[1];r=Path(sys.argv[2]);cfg=json.loads((r/'config.json').read_text())
 if phase=='preflight':preflight(r,cfg)
 elif phase=='compute':
  pre=json.loads((r/'preflight.json').read_text());assert pre['status']=='PREFLIGHT_PASS'
  assert all(sha(r/n)==h for n,h in pre['hashes'].items())
  subprocess.run(['/usr/local/bin/Rscript','pipeline.R','compute',str(r)],cwd=r,check=True);analyze(r,cfg)
