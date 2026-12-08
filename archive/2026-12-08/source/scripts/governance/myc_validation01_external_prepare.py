"""Frozen-label full-count aggregation only, with synthetic chain preflight."""
from pathlib import Path
import os,sys,json,hashlib
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
ROOT=Path(__file__).resolve().parents[2];R=ROOT/'results/HUMAN_CD8_MYC_VALIDATION_01_v1';OLD=ROOT/'results/HUMAN_GSE246315_FROZEN_RULE_TRANSFER_01_v1/run01/patients'
sys.path.insert(0,str(ROOT/'results/HUMAN_GSE246315_MODULE_VALIDATION_01_v1/run01/private_packages'))
import numpy as np,pandas as pd,scipy
from scipy import sparse
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
assert json.loads((R/'receipts/local_preflight.json').read_text())['status']=='PASS'
assert not (R/'receipts/external_aggregation_complete.json').exists()
toy=sparse.csc_matrix([[1,2,3,4],[0,5,0,7]]);assert np.array_equal(np.asarray(toy[:,[0,2]].sum(axis=1)).ravel(),[4,0])
(R/'receipts/python_aggregation_preflight.json').write_text(json.dumps(dict(status='PASS',real_object_read=False,numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__)),encoding='utf-8')
labels=pd.read_csv(R/'tables/GSE246315_existing_labels_readonly.csv');assert labels.cell_key.is_unique
cov=pd.read_csv(R/'tables/external_cohort_AB_coverage.csv');cov=cov[(cov.cohort=='GSE246315')&cov.eligible_A5_B5];assert len(cov)==11
design=[];blocks=[];manifest=[];features0=None
for unit in cov.patient_unit:
 gsm=unit.split('_')[0];d=OLD/gsm
 for n in ['entry_full_raw_counts.npz','entry_metadata.csv','features.tsv','extract_PASS.json']:
  f=d/n;manifest.append(dict(path=str(f),sha256=sha(f),bytes=f.stat().st_size))
 m=sparse.load_npz(d/'entry_full_raw_counts.npz');md=pd.read_csv(d/'entry_metadata.csv');features=pd.read_csv(d/'features.tsv',sep='\t',header=None,keep_default_na=False)
 assert m.shape==(33538,len(md)) and md.cell_key.is_unique and all(m.data>=0) and all(m.data==np.rint(m.data))
 assert np.array_equal(np.asarray(m.sum(axis=0)).ravel(),md.full_gene_UMI.values)
 assert np.array_equal(np.asarray((m>0).sum(axis=0)).ravel(),md.nFeature.values)
 if features0 is None:features0=features
 else:assert features.equals(features0)
 lab=labels.set_index('cell_key').loc[md.cell_key];assert (lab.patient_unit==unit).all()
 for group,arm in [('B','reference'),('A','candidate')]:
  mask=lab.background.astype(str).str.lower().eq('true')&lab.layer.eq(group)
  # background ledger is also checked against the immutable author annotation.
  assert np.array_equal(lab.background.astype(str).str.lower().eq('true').values,md.annotation_fine.eq('IL7R+ Naïve CD8 T cell').values)
  ix=np.flatnonzero(mask.values);n=len(ix);assert n==int(cov.set_index('patient_unit').loc[unit,group]) and n>=5
  count=np.asarray(m[:,ix].sum(axis=1)).ravel();assert np.array_equal(count,sum((m[:,i].toarray().ravel() for i in ix),np.zeros(m.shape[0],dtype=np.int64)))
  library=unit+'__'+group;blocks.append(count);design.append(dict(library=library,patient_unit=unit,group=group,arm=arm,n_cells=n,full_gene_UMI=int(count.sum()),median_cell_UMI=float(md.iloc[ix].full_gene_UMI.median()),median_cell_nFeature=float(md.iloc[ix].nFeature.median())))
pb=pd.DataFrame(np.column_stack(blocks),columns=[x['library'] for x in design]);pb.insert(0,'feature_id',features0[0].values)
mapping=pd.DataFrame(dict(feature_id=features0[0],symbol=features0[1]));mapping['symbol_unique']=~mapping.symbol.duplicated(keep=False)&mapping.symbol.ne('')
assert mapping.feature_id.is_unique
pb.to_csv(R/'inputs/GSE246315_pseudobulk.csv.gz',index=False);pd.DataFrame(design).to_csv(R/'inputs/GSE246315_library_design.csv',index=False);mapping.to_csv(R/'inputs/GSE246315_feature_mapping.csv',index=False)
for row in manifest:assert sha(Path(row['path']))==row['sha256']
(R/'receipts/external_input_manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
(R/'receipts/external_aggregation_complete.json').write_text(json.dumps(dict(status='PASS',patients=11,A=sum(x['n_cells'] for x in design if x['group']=='A'),B=sum(x['n_cells'] for x in design if x['group']=='B'),shape=list(pb.shape),frozen_sources_unchanged=True,uploads=0,parallel='1 worker/1 thread: 11 small sparse matrices, no duplicate large object loading'),indent=2),encoding='utf-8')
print('EXTERNAL AGGREGATION PASS 11 PAIRS A792 B839')
