from pathlib import Path
import json,math
import numpy as np,pandas as pd
from g314596_paga_control import W,put,progress
A=W/'remote/analysis';E=W/'remote/export';cfg=json.loads((W/'inputs/config.json').read_text());raw=pd.read_csv(A/'values_raw.csv',index_col=0);counts=pd.read_csv(E/'selected_counts.csv.gz',index_col=0).loc[raw.index];m=pd.read_csv(E/'cells.csv',index_col=0).loc[raw.index];f=pd.read_csv(W/'inputs/frozen_RNA_ADT_scores.csv.gz',index_col=0).loc[raw.index];rows=[]
def ck(n,error):
 rows.append(dict(check=n,max_abs_error=float(error),passed=float(error)<1e-11))
ln=np.log1p(counts.to_numpy()/m.full_gene_UMI.to_numpy()[:,None]*10000);log=pd.DataFrame(ln,index=raw.index,columns=counts.columns)
for name,c in cfg['programs'].items():
 if c['method']=='reuse_frozen_score':v=f['D_'+name].to_numpy()
 else:
  cols=[g for g in sorted(set(c['genes'])) if g in log];mat=log[cols].to_numpy();v=np.array([math.fsum(row)/len(cols) for row in mat])
 ck('raw_program:'+name,np.max(abs(raw['program:'+name].to_numpy()-v)))
for gene in cfg['contribution_genes']:ck('raw_gene:'+gene,np.max(abs(raw['gene:'+gene]-log[gene])))
for col in cfg['protein_columns']:ck('raw_protein:'+col,np.max(abs(raw['protein:'+col.removeprefix('ADT_CLR_')]-f[col])))
x=raw.to_numpy();mu=np.sum(x,axis=0)/len(x);sd=np.sqrt(np.sum((x-mu)**2,axis=0)/(len(x)-1));lo=np.min(x,axis=0);hi=np.max(x,axis=0)
for scale,expected in [('zscore',(x-mu)/sd),('minmax',(x-lo)/(hi-lo))]:
 got=pd.read_csv(A/f'values_{scale}.csv',index_col=0);assert list(got.index)==list(raw.index) and list(got)==list(raw)
 ck(scale+'_all13330_global_parameters',np.nanmax(abs(got.to_numpy()-expected)))
pd.DataFrame(rows).to_csv(W/'tables/independent_display_values_checks.csv',index=False)
put(W/'receipts/independent_display_values.json',dict(status='PASS' if all(z['passed'] for z in rows) else 'FAIL',checks=len(rows),cells=13330,variables=len(raw.columns),max_abs_error=max(z['max_abs_error'] for z in rows),new_model_fits=0))
assert all(z['passed'] for z in rows);print('DISPLAY_VALUES_PASS',len(rows),max(z['max_abs_error'] for z in rows));progress('独立展示值核验 '+str(len(rows))+' 项通过；六程序、61基因、四蛋白及全入口缩放。')
