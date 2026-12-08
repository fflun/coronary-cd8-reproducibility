"""Descriptive comparison of fixed inputs. No parameter optimization."""
from pathlib import Path
import os,json,hashlib,sys
import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score,normalized_mutual_info_score
from sklearn.neighbors import NearestNeighbors
from threadpoolctl import threadpool_limits
r=Path(sys.argv[1]);os.chdir(r)
assert adjusted_rand_score([0,0,1,1],[1,1,0,0])==1
assert (r/'numeric_complete.json').exists()
assert not (r/'comparison_metrics.json').exists()
ctx=pd.read_csv('cell_comparison.csv',keep_default_na=False)
old=pd.read_csv('old_harmony_coordinates.csv');new=pd.read_csv('new_harmony_coordinates.csv')
assert old.barcode.equals(ctx.barcode) and new.barcode.equals(ctx.barcode)
assert len(ctx)==16323 and ctx.barcode.is_unique
with threadpool_limits(limits=4):
 neighbors=[]
 for df in [old,new]:
  x=df.iloc[:,1:].to_numpy(dtype=float)
  inds=NearestNeighbors(n_neighbors=21,metric='euclidean',n_jobs=4).fit(x).kneighbors(x,return_distance=False)
  inds=np.vstack([z[z!=i][:20] for i,z in enumerate(inds)])
  assert inds.shape==(len(ctx),20)
  neighbors.append(inds)
ov=np.array([len(set(a)&set(b))/20 for a,b in zip(*neighbors)])
detail=pd.DataFrame({'barcode':ctx.barcode,'old_cluster':ctx.working_cluster,'new_cluster':ctx.new_cluster,'neighbor_overlap_fraction':ov})
summary=[]
for ver,inds in zip(['old','new'],neighbors):
 for col in ['sample_batch','dataset']:
  labels=ctx[col].to_numpy();v=(labels[inds]==labels[:,None]).mean(axis=1)
  detail[ver+'_same_'+col+'_fraction']=v
  summary.append({'version':ver,'metric':'same_'+col+'_neighbor_fraction','k':20,'mean':float(v.mean()),'median':float(np.median(v)),'n_cells':len(ctx)})
detail.to_csv('neighbor_comparison_per_cell.csv',index=False)
pd.DataFrame(summary).to_csv('neighbor_comparison_summary.csv',index=False)
cross=pd.crosstab(ctx.working_cluster,ctx.new_cluster)
result={'status':'COMPARISON_COMPLETE','cells':len(ctx),'old_clusters':ctx.working_cluster.nunique(),'new_clusters':ctx.new_cluster.nunique(),
 'adjusted_rand_index':adjusted_rand_score(ctx.working_cluster,ctx.new_cluster),
 'normalized_mutual_information':normalized_mutual_info_score(ctx.working_cluster,ctx.new_cluster),
 'k20_harmony_neighbor_overlap_mean':float(ov.mean()),'k20_harmony_neighbor_overlap_median':float(np.median(ov)),
 'old_HVG_count':len(pd.read_csv('old_HVGs.csv')),'new_HVG_count':len(pd.read_csv('new_HVGs.csv')),
 'shared_HVGs':len(set(pd.read_csv('old_HVGs.csv').gene)&set(pd.read_csv('new_HVGs.csv').gene)),
 'old_group10_distribution':{k:int(v) for k,v in cross.loc['SNN_WORK_10'].items() if v>0},
 'limitations':'Metrics describe partitions and neighborhoods on the same fixed cells; not biological truth, batch removal proof or an isolated backend effect.'}
assert int(cross.to_numpy().sum())==16323
with open('comparison_metrics.json','x') as f:json.dump(result,f,indent=2)
print(json.dumps(result,indent=2))
