from pathlib import Path
import pandas as pd,numpy as np,json
from scipy.stats import spearmanr
R=Path('/home/data/t130627/coronary_Tcell/atlas');E=Path('/home/data/t130627/coronary_Tcell/atlas/results/LUO_CD8_ENTRY_REFIT_v1/run01');T=E/'review_tables';TN=R/'results/LUO_TNK_PARENT_v1/run01'
md=pd.read_csv(E/'metadata.csv').set_index('barcode');fit=pd.read_csv(E/'refit.csv').set_index('barcode');cl=fit.refit_cluster.str.replace('LUO_V1_C','N',regex=False)
adt=pd.read_csv(TN/'ADT_cells.csv.gz').set_index('barcode');ix=md.index.intersection(adt.index);ad=adt.loc[ix];ad['new_cluster']=cl.loc[ix]
genes=[c for c in ad if c.startswith('CLR_')];rows=[]
for level,keys in [('cluster',['new_cluster']),('sample',['new_cluster','sample_batch'])]:
 for key,z in ad.groupby(keys):
  key=key if isinstance(key,tuple) else (key,)
  for g in genes:rows.append(dict(level=level,cluster=key[0],sample_batch=key[1] if level=='sample' else 'ALL',gene=g,n=len(z),nonzero_fraction=(z[g]>0).mean(),median_CLR=z[g].median(),mean_CLR=z[g].mean()))
pd.DataFrame(rows).to_csv(T/'protein_support.csv',index=False)
old=pd.read_csv(R/'results/LUO_UPSTREAM_RECOMPUTE_v1/run01/cell_comparison.csv').set_index('barcode');common=fit.index.intersection(old.index);lab=old.loc[common,'new_cluster'].str.replace('LUO_V1_','',regex=False)
rows=[]
for a,b in [('C1','C3'),('C2','C5'),('C7','C9')]:
 subset=common[lab.isin([a,b])];mm=md.loc[subset]
 for sample,z in mm.groupby('sample_batch'):
  counts=lab.loc[z.index].value_counts()
  if counts.get(a,0)<10 or counts.get(b,0)<10:continue
  for field in ['total_counts_shared','genes_detected_shared','percent_mt_shared']:
   x=z.loc[lab.loc[z.index]==a,field];y=z.loc[lab.loc[z.index]==b,field]
   rows.append(dict(pair=a+'/'+b,sample_batch=sample,dataset=z.dataset.iloc[0],field=field,n_a=len(x),n_b=len(y),median_a=x.median(),median_b=y.median(),difference=x.median()-y.median()))
pd.DataFrame(rows).to_csv(T/'pair_sample_QC_differences.csv',index=False)
rows=[]
pc=pd.read_csv(E/'pca.csv').set_index('barcode')
for space,x in [('PCA30',pc),('Harmony30',fit.iloc[:,3:])]:
 for field in ['total_counts_shared','genes_detected_shared','percent_mt_shared']:
  rr=[spearmanr(x[c],md.loc[x.index,field]).statistic for c in x]
  k=int(np.argmax(np.abs(rr)));rows.append(dict(space=space,QC=field,largest_abs_spearman=float(abs(rr[k])),signed_spearman=float(rr[k]),dimension=x.columns[k]))
pd.DataFrame(rows).to_csv(T/'QC_embedding_associations.csv',index=False)
membership=pd.read_csv(R/'results/LUO_CD8_ENTRY_REFIT_v1/run01/approved_membership.csv').set_index('barcode')
pd.DataFrame({'new_cluster':cl,'old_H30':old.new_cluster.reindex(cl.index),'old_entry':membership.old_entry,'dataset':md.dataset,'sample_batch':md.sample_batch}).to_csv(T/'per_cell_crosswalk.csv.gz')
(T/'supplement_receipt.json').write_text(json.dumps(dict(protein_cells=len(ix),protein_sources=ad.dataset.nunique(),all_cells=len(md),new_scientific_gates=False),indent=2));print('protein matched',len(ix));print(pd.DataFrame(rows).to_string(index=False))
