"""Independent finite-enumeration check of the reported plate-only effects."""
from pathlib import Path
from itertools import combinations, product
import math,json
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'reports/GSE190570与修订汇报独立复核_20261203_v1'
d=pd.read_csv(ROOT/'results/CLINICAL_CAD_PBMC_CITESEQ_GSE190570_20261203_v1/tables/T2_Patient40_Clinical_Multimodal_Table.csv')
d=d.loc[d.is_mixed_plate.eq(1)].reset_index(drop=True)
groups=[np.flatnonzero(d.Plate_ID.eq(p)) for p in sorted(d.Plate_ID.unique())]
ks=[int(d.loc[g,'High_CVD'].sum()) for g in groups]
choices=[list(combinations(g,k)) for g,k in zip(groups,ks)]
N=math.prod(map(len,choices));x=np.zeros((N,len(d)))
for i,chosen in enumerate(product(*choices)):
    x[i,list(sum(chosen,()))]=1
for g,k in zip(groups,ks): x[:,g]-=k/len(g)
den=(x*x).sum(axis=1)
observed=d.High_CVD.to_numpy(dtype=float)
for g in groups: observed[g]-=observed[g].mean()
out=[]
for feature in ['EarlyRNA_CD127_minus_bg','pct_Surf_TSCM','pct_Surf_Early_CD95p']:
    y=d[feature].to_numpy();betas=x@y/den
    obs=float(observed@y/(observed@observed))
    p=float(np.mean(np.abs(betas)>=abs(obs)-1e-12))
    out.append({'feature':feature,'n':len(d),'model':'outcome ~ group + plate; no age/DM/statin','beta':obs,'all_label_allocations':N,'two_sided_abs_beta_permutation_p':p,'note':'observational exchangeability is an assumption; this is not proof of no effect'})
(OUT/'independent_exact_plate_permutation.json').write_text(json.dumps(out,indent=2),encoding='utf-8')
print(json.dumps(out,indent=2))
