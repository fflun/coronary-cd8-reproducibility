from pathlib import Path
from itertools import combinations,product
import json,hashlib
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parents[1]
out=root/'reports/GSE190570修复前后核对_20261205_v1';out.mkdir(parents=True,exist_ok=True)
b=root/'results/CLINICAL_CAD_PBMC_CITESEQ_GSE190570_20261205_v2/tables'
d=pd.read_csv(b/'T2_Patient40_Unified_Clinical_Table_v2.csv')
t3=pd.read_csv(b/'T3_AllNestedModels_ExactPerm_And_DM_Audit_v2.csv')
bio=pd.read_csv(b/'T1_Unified_CD8_Subsets_NonDefMarker_Audit.csv')
counts=[]
for _,r in bio.iterrows():
    col='n_'+r.Subset
    counts.append({'subset':r.Subset,'from_patient_table':int(d[col].sum()),'from_bio_table':int(r.n_cells),'patients':int(d[col].gt(0).sum())})
perms=[]
for _,r in t3.iterrows():
    s=d.loc[d.is_mixed_plate.eq(1)].dropna(subset=[r.feature]).reset_index(drop=True)
    groups=[np.flatnonzero(s.Plate_ID.eq(p)) for p in sorted(s.Plate_ID.unique())]
    ks=[int(s.loc[g,'High_CVD'].sum()) for g in groups]
    choices=[list(combinations(g,k)) for g,k in zip(groups,ks)]
    N=np.prod([len(c) for c in choices]);X=np.zeros((N,len(s)))
    for i,chosen in enumerate(product(*choices)):X[i,list(sum(chosen,()))]=1
    obs=s.High_CVD.to_numpy(dtype=float)
    for g,k in zip(groups,ks):X[:,g]-=k/len(g);obs[g]-=k/len(g)
    den=(X*X).sum(axis=1); y=s[r.feature].to_numpy();betas=X@y/den
    beta=float(obs@y/(obs@obs));p=float(np.mean(abs(betas)>=abs(beta)-1e-12))
    perms.append({'feature':r.feature,'n':len(s),'combinations':int(N),'p_independent':p,'p_saved':r.M1_ExactPerm_p,'absolute_error':abs(p-r.M1_ExactPerm_p)})
pd.DataFrame(counts).to_csv(out/'subset_count_checks.csv',index=False)
pd.DataFrame(perms).to_csv(out/'independent_31_exact_permutations.csv',index=False)
oldhash=json.loads((root/'reports/GSE190570与修订汇报独立复核_20261203_v1/reviewed_input_sha256.json').read_text(encoding='utf-8'))
changed=[k for k,h in oldhash.items() if hashlib.sha256((root/k).read_bytes()).hexdigest()!=h]
summary={'n_patients':len(d),'CD8_sum':int(d.n_PureCD8.sum()),'DM_nonmissing':int(t3.DM_PlateFE_1ptLeverage_p.notna().sum()),'endpoints':len(t3),'permutation_max_abs_error':max(x['absolute_error'] for x in perms),'subset_count_matches':all(x['from_patient_table']==x['from_bio_table'] for x in counts),'old_11_files_changed':changed,'new_result_note':'gate reconstruction was not independently rerun; counts checked between saved patient and subset tables'}
(out/'comparison_checks.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(summary,ensure_ascii=False,indent=2));print(pd.DataFrame(counts).to_string(index=False))
