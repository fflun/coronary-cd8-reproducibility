from common import *
import numpy as np,pandas as pd,scipy.io as sio,gzip
d=pd.read_csv(TAB/'T03_all2698_blind_predictions_and_markers.csv.gz');x=sio.mmread(gzip.open(RUN/'inputs/query_raw_all_feature_ids.mtx.gz','rb')).tocsc();f=pd.read_csv(RUN/'inputs/original_feature_routes.csv',keep_default_na=False)
assert x.shape==(len(f),2698);assert np.array_equal(np.asarray(x.sum(axis=0)).ravel(),d.RNA_UMI_original.to_numpy())
rows=[]
for pat in sorted(d.patient.unique()):
 for state in ['ALL_CORE','C2','GZMK']:
  ix=np.flatnonzero((d.patient==pat)&(True if state=='ALL_CORE' else ((d.state_primary==state))))
  det=np.asarray(x[:,ix].sum(axis=1)).ravel()>0
  rows.append(dict(patient=pat,state=state,n=len(ix),detected_original_feature_IDs=int(det.sum()),detected_original_symbols=int(f.loc[det,'symbol'].nunique()),original_UMI=int(d.iloc[ix].RNA_UMI_original.sum()),median_fraction_UMI_in_shared_genes=float((d.iloc[ix].RNA_UMI_common/d.iloc[ix].RNA_UMI_original).median()) if len(ix) else None))
pd.DataFrame(rows).to_csv(TAB/'T14_original_ID_and_symbol_gene_coverage.csv',index=False)
dump(RUN/'raw_coverage_verified.json',dict(time=now(),pass_=True,cells=2698,raw_feature_ids=len(f),raw_UMI_exact=True,disease_labels_loaded=False))
