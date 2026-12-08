"""Read completed graph objects only; no neighbors, PCA, PAGA or DPT recomputation."""
import sys,json,hashlib
from pathlib import Path
import numpy as np,pandas as pd,anndata as ad
root=Path(sys.argv[1]);out=Path.cwd();rows=[]
for k in [15,30]:
 p=root/'analysis'/f'k{k}/global_graph.h5ad'
 with p.open('rb') as h:before=hashlib.file_digest(h,'sha256').hexdigest()
 a=ad.read_h5ad(p);g=a.obsp['connectivities'].tocoo();pat=a.obs.patient_unit_id.astype(str).to_numpy();cl=a.obs.cluster.astype(str).to_numpy();same=pat[g.row]==pat[g.col]
 for state in sorted(set(cl),key=int):
  take=cl[g.row]==state;w=g.data[take];hit=same[take];rows.append(dict(k=k,state=state,directed_edges=int(take.sum()),same_patient_edge_fraction=float(hit.mean()),same_patient_weight_fraction=float(w[hit].sum()/w.sum())))
 with p.open('rb') as h:after=hashlib.file_digest(h,'sha256').hexdigest()
 assert before==after
pd.DataFrame(rows).to_csv(out/'state_neighbor_patient_mixing.csv',index=False)
(out/'receipt.json').write_text(json.dumps(dict(status='READONLY_GRAPH_DIAGNOSTICS_PASS',models_rerun=0)))
