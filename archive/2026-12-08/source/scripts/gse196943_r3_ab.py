"""Execute frozen A/B only after entry AND reference membership are locked."""
from pathlib import Path
import json,hashlib,ast,shutil
import pandas as pd,numpy as np
R=Path(__file__).resolve().parents[1];B=R/'results/HUMAN_CD8_GSE196943_VALIDATION_01_v1';D=B/'R3'
lock=json.loads((D/'receipts/ANNOTATION_LOCK.json').read_text(encoding='utf-8'))
assert lock['entry_resolved'] and lock['reference_resolved'] and lock['AB_previously_started']==False
assert not (D/'receipts/AB_COMPLETE.json').exists()
members=pd.read_csv(D/'tables/annotation_members.csv').set_index('cell_key');entry=members[members.entry_accepted]
assert len(entry)>0 and entry.reference_accepted.sum()>0
assert hashlib.sha256((D/'tables/annotation_members.csv').read_bytes()).hexdigest()==lock['membership_sha256']
source=B/'R2/code/frozen_ab_core.py';shutil.copy2(source,D/'code/frozen_ab_core.py');env={};exec(compile(source.read_text(encoding='utf-8'),str(source),'exec'),env)
old=ast.parse((R/'scripts/atlas/HUMAN_GSE246315_FROZEN_RULE_TRANSFER_01.py').read_text(encoding='utf-8'));new=ast.parse(source.read_text(encoding='utf-8'));names=['z_scores','assign_layers','independent_labels']
assert {x.name:ast.dump(x,include_attributes=False) for x in old.body if isinstance(x,ast.FunctionDef) and x.name in names}=={x.name:ast.dump(x,include_attributes=False) for x in new.body if isinstance(x,ast.FunctionDef)}
genes=env['GENES'];raw=pd.read_csv(D/'remote/cd8/marker_counts.csv.gz').set_index('cell_key').loc[entry.index,genes];expr=pd.read_csv(D/'remote/cd8/marker_logdata.csv.gz').set_index('cell_key').loc[entry.index,genes]
assert np.max(np.abs(np.log1p(raw.to_numpy()/entry.nCount_RNA.to_numpy()[:,None]*10000)-expr.to_numpy()))<1e-12
scores,mu,sd,q=env['assign_layers'](expr,raw,entry.patient.to_numpy());scalar=env['independent_labels'](expr,raw,entry.patient.to_numpy());assert np.array_equal(scores.layer,scalar)
result=entry.join(scores.drop(columns='patient_unit'));result.to_csv(D/'tables/frozen_AB_members.csv.gz');q.to_csv(D/'tables/patient_all_entry_quantiles.csv',index=False);pd.DataFrame(dict(gene=genes,mean=mu,sd_ddof1=sd)).to_csv(D/'tables/all_entry_standardization.csv',index=False)
rows=[]
for p in sorted(members.patient.unique()):
 a=result[result.patient==p];ref=a[a.reference_accepted];counts=ref.layer.value_counts();nA=int(counts.get('A',0));nB=int(counts.get('B',0));nC=int(counts.get('C',0));nU=int(counts.get('U',0))
 rows.append(dict(patient=p,entry=len(a),reference_background=len(ref),entry_A=int(a.layer.eq('A').sum()),entry_B=int(a.layer.eq('B').sum()),A=nA,B=nB,C=nC,U=nU,candidate_AB=nA+nB,reference_CU=nC+nU,eligible=nA+nB>=5 and nC+nU>=10))
cover=pd.DataFrame(rows);cover.to_csv(D/'tables/patient_pair_readiness.csv',index=False);n=int(cover.eligible.sum());df=n-1
receipt=dict(status='FROZEN_AB_READINESS_COMPLETE',research_AB_runs=1,entry=len(entry),reference_background=int(entry.reference_accepted.sum()),paired_patients=n,design_df=df,ready=n>=6 and df>=5,scalar_vector_identical=True,cell_weighted_ddof1=True,patient_quantile_scope='ALL_FINAL_ENTRY_NOT_REFERENCE_SUBSET',minimum_candidate=5,minimum_reference=10,minimum_pairs=6,minimum_df=5,edgeR=0,GSEA=0,membership_sha256=lock['membership_sha256'],code_sha256=hashlib.sha256(source.read_bytes()).hexdigest())
(D/'receipts/AB_COMPLETE.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt,indent=2))
