import json
import pandas as pd,numpy as np
from g314596_paga_control import W,put,sha,progress
cfg=json.loads((W/'inputs/config.json').read_text());e=W/'remote/export'
f=pd.read_csv(W/'inputs/frozen_cells.csv').set_index('cell_key');m=pd.read_csv(e/'cells.csv').set_index('cell_key').loc[f.index]
rows=[]
def ck(n,c,d):rows.append(dict(check=n,PASS=bool(c),detail=str(d)));assert c,(n,d)
ck('all13330_members',len(m)==13330 and m.index.is_unique,len(m))
for col in ['sampleID','patient_unit','layer','cd8_partition_reviewed_v1','cd8_broad_annotation_reviewed_v1']:
 ck('unchanged_'+col,m[col].equals(f[col]),'exact')
p=pd.read_csv(e/'pca.csv',index_col=0);u=pd.read_csv(e/'umap.csv',index_col=0)
ck('pca30_finite_exact_order',p.index.equals(m.index) and p.shape==(13330,30) and np.isfinite(p).all().all(),p.shape)
ck('umap_finite_exact_order',u.index.equals(m.index) and u.shape==(13330,2) and np.isfinite(u).all().all(),u.shape)
raw=pd.read_csv(e/'selected_counts.csv.gz',index_col=0).loc[m.index];log=pd.read_csv(e/'selected_logdata.csv.gz',index_col=0).loc[m.index]
computed=np.log1p(raw.divide(m.full_gene_UMI,axis=0)*10000);err=float(np.abs(computed-log).to_numpy().max());ck('independent_full_UMI_lnCP10K',err<1e-12,err)
v=pd.read_csv(W/'inputs/frozen_RNA_ADT_scores.csv.gz',index_col=0).loc[m.index]
for n in ['memory_progenitor_associated','cytotoxic','exhaustion_associated']:
 er=float((m['score_'+n]-v['D_'+n]).abs().max());ck('frozen_score_'+n,er<1e-12,er)
for n in cfg['protein_columns']:
 er=float((m[n]-v[n]).abs().max());ck('frozen_protein_'+n,er<1e-12,er)
ck('no_exclusion',not m.is_excluded.any(),m.is_excluded.sum())
ck('new_anchor_members',m[m.cluster==6].cd8_broad_annotation_reviewed_v1.eq('naive_Tcm_like').all() and (m.cluster==6).sum()==1435,1435)
pd.DataFrame(rows).to_csv(W/'tables/independent_input_checks.csv',index=False)
meta=m.groupby(['cluster','cd8_broad_annotation_reviewed_v1']).agg(n=('sampleID','size'),patients=('patient_unit','nunique'),A=('is_A','sum'),B=('is_B','sum'),median_full_UMI=('full_gene_UMI','median'),median_full_features=('full_nFeature','median')).reset_index();meta.to_csv(W/'tables/frozen_state_patient_coverage.csv',index=False)
put(W/'receipts/independent_input_check.json',dict(status='PASS',checks=len(rows),max_log_error=err));progress('独立本地输入核验通过：'+str(len(rows))+'项；冻结成员/标签/评分不变，完整UMI归一化复算通过。');print('INPUT_CHECK_PASS',len(rows),err)
