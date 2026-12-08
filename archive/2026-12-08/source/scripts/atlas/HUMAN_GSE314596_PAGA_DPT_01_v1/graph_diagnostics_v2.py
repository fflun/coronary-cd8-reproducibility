"""Read-only graph summaries and final frozen source checks; no graph fitting."""
import os
for v in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[v]='1'
import sys,json,hashlib,itertools
from pathlib import Path
import numpy as np,pandas as pd,anndata as ad
root=Path(sys.argv[1]);out=Path.cwd();rows=[];pairs=[];patient_rows=[];hashes=[]
def sha(p):
    with Path(p).open('rb') as h:return hashlib.file_digest(h,'sha256').hexdigest()
for k in [15,30]:
    p=root/'analysis'/f'k{k}/global_graph.h5ad';before=sha(p)
    a=ad.read_h5ad(p);g=a.obsp['connectivities'].tocoo();pat=a.obs.patient_unit_id.astype(str).to_numpy();cl=a.obs.cluster.astype(str).to_numpy();same=pat[g.row]==pat[g.col]
    states=sorted(set(cl),key=int);patients=sorted(set(pat))
    for state in states:
        take=cl[g.row]==state;w=g.data[take];hit=same[take]
        rows.append(dict(k=k,state=state,directed_edges=int(take.sum()),same_patient_edge_fraction=float(hit.mean()),same_patient_weight_fraction=float(w[hit].sum()/w.sum())))
    take=g.row<g.col;ii=g.row[take];jj=g.col[take];ww=g.data[take]
    for s,t in itertools.combinations(states,2):
        z=((cl[ii]==s)&(cl[jj]==t))|((cl[ii]==t)&(cl[jj]==s));sp=pat[ii[z]]==pat[jj[z]];zpat=pat[ii[z]];zw=ww[z];ss=[]
        for patient in patients:
            ni=int(((cl==s)&(pat==patient)).sum());nj=int(((cl==t)&(pat==patient)).sum());n=int((sp&(zpat==patient)).sum());weight=float(zw[sp&(zpat==patient)].sum())
            patient_rows.append(dict(k=k,source=s,target=t,patient=patient,n_source=ni,n_target=nj,possible_pairs=ni*nj,edges=n,weight_sum=weight,density=n/(ni*nj) if ni*nj else np.nan))
            if n:ss.append(patient)
        pairs.append(dict(k=k,source=s,target=t,edges=int(z.sum()),weight_sum=float(zw.sum()),within_patient_edges=int(sp.sum()),within_patient_weight=float(zw[sp].sum()),patients_with_within_patient_edge=len(ss),supporting_patients=';'.join(ss)))
    after=sha(p);assert before==after;hashes.append(dict(path=str(p),before=before,after=after,unchanged=True))
    for component in sorted(p.parent.glob('component_*.h5ad')):
        expected=pd.read_csv(root/'analysis/output_manifest.csv').set_index('path').loc[str(component.relative_to(root/'analysis')),'sha256'];got=sha(component);assert got==expected
        hashes.append(dict(path=str(component),before=expected,after=got,unchanged=True))
cfg=json.loads((root/'inputs/config.json').read_text())
for key,hkey in [('source_object','source_sha256'),('RNA_counts','RNA_counts_sha256')]:
    got=sha(cfg[key]);assert got==cfg[hkey];hashes.append(dict(path=cfg[key],before=cfg[hkey],after=got,unchanged=True))
pd.DataFrame(rows).to_csv(out/'state_neighbor_patient_mixing.csv',index=False)
pd.DataFrame(pairs).to_csv(out/'state_pair_patient_support.csv',index=False)
pd.DataFrame(patient_rows).to_csv(out/'state_pair_by_patient.csv',index=False)
pd.DataFrame(hashes).to_csv(out/'frozen_graph_source_hashes.csv',index=False)
(out/'receipt.json').write_text(json.dumps(dict(status='READONLY_GRAPH_DIAGNOSTICS_PASS',models_rerun=0,graphs=2,states=11,state_pairs=110,patient_pair_rows=len(patient_rows),hashes=len(hashes))))
