from pathlib import Path
import sys,json,hashlib
import numpy as np,pandas as pd
from sklearn.metrics import adjusted_rand_score
from threadpoolctl import threadpool_limits
from common import nearest,sil,execute_jobs

def main(r):
 cfg=json.loads((r/'config.json').read_text());pre=json.loads((r/'preflight.json').read_text())
 assert pre['status']=='PREFLIGHT_PASS' and json.loads((r/'upstream_complete.json').read_text())['status']=='UPSTREAM_COMPLETE'
 assert not (r/'diagnostic_complete.json').exists()
 parent=Path(cfg['parent']);ctx=pd.read_csv(r/'cell_context.csv',keep_default_na=False)
 labs=pd.read_csv(r/'author_labels.csv',dtype={'author_r12':str,'author_r75':str});old=pd.read_csv(r/'baseline_labels.csv')
 assert len(ctx)==16323 and labs.barcode.equals(ctx.barcode) and old.barcode.equals(ctx.barcode)
 arrays={};a=pd.read_csv(r/'author_harmony50.csv');b=pd.read_csv(r/'baseline_harmony30.csv')
 assert a.barcode.equals(ctx.barcode) and b.barcode.equals(ctx.barcode)
 arrays['author_H25']=a.iloc[:,1:26].to_numpy(float);arrays['baseline_H30']=b.iloc[:,1:].to_numpy(float)
 labels={'baseline':old.cluster.to_numpy(),'author_r12':labs.author_r12.to_numpy(),'author_r75':labs.author_r75.to_numpy()}
 def metrics(x,nn):
  res=dict(cells=len(x))
  for name,y in labels.items():res.update({f'silhouette_{name}':sil(x,y),f'same_{name}':float((y[nn]==y[:,None]).mean())})
  for name in ['dataset','sample_batch']:
   y=ctx[name].to_numpy();res['same_'+name]=float((y[nn]==y[:,None]).mean())
  return res
 rows=[];neighbors={}
 for name,x in arrays.items():
  print('HIGH_DIM_METRICS',name,flush=True);nn=nearest(x);neighbors[name]=nn;rows.append(dict(space=name,**metrics(x,nn)))
 pd.DataFrame(rows).to_csv(r/'highdim_metrics.csv',index=False)
 overlap=float(np.mean([len(set(a)&set(b))/20 for a,b in zip(neighbors['author_H25'],neighbors['baseline_H30'])]))
 # Evaluate the two explicit author UMAP parameter sets on the SAME frozen cells/upstream.
 dest=r/'embeddings';dest.mkdir(exist_ok=False)
 oldumap=pd.read_csv(parent/'new_umap_coordinates.csv');assert oldumap.barcode.equals(ctx.barcode)
 oldumap.to_csv(dest/'BASELINE.csv',index=False)
 low_rows=[];receipts=[]
 oldz=oldumap[['UMAP1','UMAP2']].to_numpy(float)
 low_rows.append(dict(id='BASELINE',**metrics(oldz,nearest(oldz))))
 jobs=[(s['id'],arrays['author_H25'],cfg['umap_common'],s['n_neighbors'],s['min_dist'],cfg['seed']) for s in cfg['umap_runs']]
 cosinehigh=nearest(arrays['author_H25'],metric='cosine')
 for name,z,rec in execute_jobs(jobs,2):
  assert z.shape==(len(ctx),2) and np.isfinite(z).all()
  pd.DataFrame(dict(barcode=ctx.barcode,UMAP1=z[:,0],UMAP2=z[:,1])).to_csv(dest/(name+'.csv'),index=False)
  nn=nearest(z);row=dict(id=name,**metrics(z,nn),cosine_highdim_k20_recall=float(np.mean([len(set(a)&set(b))/20 for a,b in zip(nn,cosinehigh)])))
  low_rows.append(row);receipts.append(dict(id=name,**rec));print('UMAP_COMPLETE',name,flush=True)
  pd.DataFrame(low_rows).to_csv(r/'umap_metrics.csv',index=False)
  (r/'embedding_receipts.json').write_text(json.dumps(receipts,indent=2))
 cross=[];support=[];orig=labels['baseline']
 for branch in ['author_r12','author_r75']:
  new=labels[branch];tab=pd.crosstab(orig,new)
  for c in tab.index:
   for d in tab.columns:
    n=int(tab.loc[c,d])
    if n:cross.append(dict(branch=branch,original_cluster=c,author_cluster=d,intersection=n,original_size=int((orig==c).sum()),author_size=int((new==d).sum()),recall=n/int((orig==c).sum()),purity=n/int((new==d).sum())))
 for branch,y in labels.items():
  for c in sorted(set(y)):
   m=y==c;src=ctx.loc[m,'dataset'].value_counts();ba=ctx.loc[m,'sample_batch'].value_counts()
   support.append(dict(branch=branch,cluster=c,cells=int(m.sum()),sources=len(src),batches=len(ba),batches_ge10=int((ba>=10).sum()),dominant_source=src.index[0],dominant_source_fraction=float(src.max()/m.sum()),dominant_batch_fraction=float(ba.max()/m.sum())))
 pd.DataFrame(cross).to_csv(r/'cluster_crosswalk.csv',index=False);pd.DataFrame(support).to_csv(r/'cluster_support.csv',index=False)
 effects=pd.read_csv(r/'marker_batch_effects.csv');profile=[]
 for (branch,cl),x in effects.groupby(['branch','cluster']):
  pivot=x.pivot(index='gene',columns='sample_batch',values='delta')
  if pivot.shape[1]<3:continue
  for batch in pivot:
   rho=pivot[batch].corr(pivot.drop(columns=batch).median(axis=1),method='spearman')
   profile.append(dict(branch=branch,cluster=cl,sample_batch=batch,matched_batches=pivot.shape[1],profile_spearman=rho))
 pd.DataFrame(profile).to_csv(r/'marker_profile_agreement.csv',index=False)
 result=dict(status='DIAGNOSTIC_COMPLETE',cells=len(ctx),new_UMAPs=2,HVG3000=True,source_old_labels_unchanged=True,coordinate_filter_used=False,manual_merge_used=False,highdim_k20_overlap=overlap,ARI_r12_to_baseline=float(adjusted_rand_score(orig,labels['author_r12'])),ARI_r75_to_baseline=float(adjusted_rand_score(orig,labels['author_r75'])),parameter_selection='Both predefined author layouts retained; no winner selected by appearance')
 (r/'diagnostic_complete.json').write_text(json.dumps(result,indent=2));print(json.dumps(result),flush=True)
if __name__=='__main__':
 with threadpool_limits(limits=4):main(Path(sys.argv[1]))
