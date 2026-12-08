from pathlib import Path
import pandas as pd,numpy as np,json
from scipy.io import mmread
ROOT=Path(__file__).resolve().parents[2];p=ROOT/'results/COSMX_REFERENCE_20261207_v1/run01'
genes=pd.read_csv(p/'inputs/reference_genes.csv').gene.tolist();md=pd.read_csv(p/'inputs/reference_metadata.csv');panel=pd.read_csv(ROOT/'results/LUO_PURE_ENTRY_v1/run01/remote/LUO_CD8AB_panel_counts.csv.gz').set_index('barcode');labs=pd.read_csv(ROOT/'results/tables/LUO_DISCOVERY_REFINEMENT_v1/M1_pure_cells_6state_DPT_and_FACS.csv.gz');panel=panel.loc[labs.barcode]
g=[x for x in genes if x in panel.columns]
with (p/'inputs/reference.mtx').open('rb') as h:m=mmread(h).tocsc()
sub=m[[genes.index(x) for x in g],:][:,md.set_index('barcode').index.get_indexer(panel.index)].toarray().T;delta=sub-panel[g].to_numpy()
r={'shared_panel_genes':len(g),'reference_cells_compared':len(panel),'differing_entries':int((delta!=0).sum()),'genes_differing':[g[i] for i in np.where((delta!=0).sum(axis=0)>0)[0]]}
(p/'reference_count_crosscheck.json').write_text(json.dumps(r,indent=2));print(r)
