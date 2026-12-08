from remote import root, call, transport
import pandas as pd, numpy as np, json
from pathlib import Path
t=root/'results/tables/LUO_CD4_BOUNDARY_v1'; t.mkdir(parents=True,exist_ok=True)
a=pd.read_csv(root/'results/LUO_MEMORY_ENTRY_AUDIT_v1/run01/ADT/ADT_cells.csv.gz').set_index('barcode',verify_integrity=True)
m=pd.read_csv(root/'results/LUO_UMAP_SEPARATION_v1/run01/inputs/cells.csv').set_index('barcode',verify_integrity=True)
g=m[m.dataset=='GSE314596']; assert len(g)==13330 and g.index.isin(a.index).all()
a=a.loc[g.index]; assert a.sample_batch.equals(g.sample_batch)
f=(a.ADT_UMI>=50)&(a['CLR_CD4.1']>=1.5)&(a['CLR_CD8A.1']<1)
assert f.sum()==642
a['flag']=f; a['old_cluster']=g.new_cluster
ref=pd.read_csv(root/'results/tables/LUO_MEMORY_ENTRY_AUDIT_v1/ADT_sample_reference_quantiles.csv').set_index('sample_batch')
summary=a.groupby('sample_batch').agg(n=('flag','size'),n_flag=('flag','sum'))
for protein in ['CD4.1','CD8A.1','CD3D.1']:
    summary['flag_median_'+protein]=a[f].groupby('sample_batch')['CLR_'+protein].median()
summary.join(ref).to_csv(t/'protein_reference_by_batch.csv')
a.loc[f,['sample_batch','old_cluster','ADT_UMI','CLR_CD3D.1','CLR_CD4.1','CLR_CD8A.1','author_cell_type']].to_csv(t/'candidate642.csv')
print(summary.to_string(),flush=True)
print(a[f].author_cell_type.value_counts().head(12))
print(call('preflight_check',"""print(json.dumps(dict(passfile=(d/'preflight.json').is_file(),tail=(d/'preflight.log').read_text()[-850:])))"""))
