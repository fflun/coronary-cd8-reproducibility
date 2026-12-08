"""Exact R4 label join, then gated integer pseudobulk aggregation. No AB scoring."""
from pathlib import Path
import pandas as pd,numpy as np,json,hashlib,datetime,sys,shutil
R=Path(__file__).resolve().parents[1];O=R/'results/HUMAN_CD8_GSE196943_MIXED_MEMORY_IFN_01_v1';B=R/'results/HUMAN_CD8_GSE196943_VALIDATION_01_v1'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for x in iter(lambda:f.read(8388608),b''):h.update(x)
 return h.hexdigest()
def save(p,d):p.write_text(json.dumps(d,indent=2,ensure_ascii=False),encoding='utf-8')
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
lock=json.loads((O/'receipts/BACKGROUND_FREEZE.json').read_text(encoding='utf-8'))
assert sha(O/'tables/frozen_background_M.csv')==lock['membership_sha256']
if sys.argv[1]=='coverage':
 assert not (O/'receipts/PAIR_FREEZE.json').exists()
 m=pd.read_csv(O/'tables/frozen_background_M.csv');ab=pd.read_csv(B/'R4/tables/frozen_AB_members.csv.gz')
 assert len(ab)==8571 and ab.cell_key.is_unique and ab.layer.value_counts().to_dict()==dict(U=4137,C=3482,B=724,A=228)
 m=m.merge(ab[['cell_key','layer','nCount_RNA','original_column_1based']],on='cell_key',validate='one_to_one')
 m['arm']=np.where(m.layer.isin(['A','B']),'candidate','reference')
 rows=[]
 ledger=pd.read_csv(O/'tables/all8571_background_ledger.csv')
 for p in list('ABCDEFGHIJKL'):
  z=m[m.patient==p];ct=z.layer.value_counts();a=int(ct.get('A',0));b=int(ct.get('B',0));c=int(ct.get('C',0));u=int(ct.get('U',0));ok=a+b>=5 and c+u>=10
  rows.append(dict(patient=p,entry=int((ab.patient==p).sum()),M=len(z),M_pending=int(((ledger.patient==p)&ledger.M_decision.eq('PENDING')).sum()),A=a,B=b,AB=a+b,C=c,U=u,CU=c+u,pair_eligible=ok,reason='PASS' if ok else 'NO_FROZEN_SOURCE_ENTRY' if not (ab.patient==p).any() else 'AB_LT5_AND_CU_LT10' if a+b<5 and c+u<10 else 'AB_LT5' if a+b<5 else 'CU_LT10'))
 t=pd.DataFrame(rows);t.to_csv(O/'tables/patient_pair_counts.csv',index=False,encoding='utf-8-sig');patients=t.loc[t.pair_eligible,'patient'].tolist();n=len(patients)
 m['formal_pair_included']=m.patient.isin(patients);m['library']=m.patient+'__'+m.arm
 m.to_csv(O/'tables/M_with_frozen_labels.csv',index=False,encoding='utf-8-sig')
 selected=m[m.formal_pair_included];selected.to_csv(O/'inputs/formal_members.csv',index=False)
 ds=selected.groupby(['patient','arm','library'],sort=True).agg(n_cells=('cell_key','size'),median_cell_UMI=('nCount_RNA','median')).reset_index().rename(columns={'patient':'patient_unit'})
 ds.to_csv(O/'inputs/library_design.csv',index=False)
 save(O/'receipts/PAIR_FREEZE.json',dict(time_UTC=now(),patients=patients,pairs=n,libraries=2*n,expected_rank=n+1 if n else 0,residual_df=n-1 if n else None,gate_pass=n>=6 and n-1>=5,AB=int((selected.arm=='candidate').sum()),CU=int((selected.arm=='reference').sum()),membership_sha256=sha(O/'inputs/formal_members.csv'),design_sha256=sha(O/'inputs/library_design.csv'),background_unchanged=True,AB_recomputed=False))
 print(t.to_string(index=False));print((O/'receipts/PAIR_FREEZE.json').read_text(encoding='utf-8'))
elif sys.argv[1]=='aggregate':
 import scipy,scipy.sparse as sp
 from scipy.io import mmread
 gate=json.loads((O/'receipts/PAIR_FREEZE.json').read_text());assert gate['gate_pass']
 assert json.loads((O/'preflight/PASS.json').read_text())['status']=='PASS'
 assert not (O/'receipts/AGGREGATION_START.json').exists()
 m=pd.read_csv(O/'inputs/formal_members.csv');ds=pd.read_csv(O/'inputs/library_design.csv');assert sha(O/'inputs/formal_members.csv')==gate['membership_sha256']
 cells=pd.read_csv(B/'R3/remote/merge_v3/cells.csv');genes=(B/'R3/remote/merge_v3/genes.txt').read_text().splitlines();assert cells.original_barcode.is_unique and len(set(genes))==len(genes)
 # Synthetic sparse adapter check: exact keys, integer sums and omitted columns.
 toy=sp.csr_matrix([[1,2,3],[4,5,6]]);a=sp.csr_matrix(([1,1],([0,2],[1,0])),shape=(3,2));assert (toy@a).toarray().tolist()==[[3,1],[6,4]]
 save(O/'preflight/AGGREGATION_INTERFACE.json',dict(status='PASS',python=sys.version,scipy=scipy.__version__,numpy=np.__version__,pandas=pd.__version__,real_matrix_reads=0))
 idx=pd.Index(cells.original_barcode).get_indexer(m.cell_key);assert (idx>=0).all();assert np.array_equal(cells.iloc[idx].original_column_1based.to_numpy(),m.original_column_1based.to_numpy())
 cols=pd.Index(ds.library).get_indexer(m.library);assert (cols>=0).all()
 save(O/'receipts/AGGREGATION_START.json',dict(time_UTC=now(),selected_cells=len(m),input='R3/local_retention/objects/merge_v3/counts.mtx',real_counts_reads=1))
 x=mmread(B/'R3/local_retention/objects/merge_v3/counts.mtx').tocsc();assert x.shape==(len(genes),len(cells)) and np.all(x.data>=0) and np.all(x.data==np.round(x.data))
 totals=np.asarray(x[:,idx].sum(axis=0)).ravel();assert np.array_equal(totals,m.nCount_RNA.to_numpy())
 a=sp.csr_matrix((np.ones(len(idx),dtype=np.int64),(idx,cols)),shape=(len(cells),len(ds)))
 pb=np.asarray((x@a).toarray(),dtype=np.int64);assert np.array_equal(pb.sum(axis=0),np.bincount(cols,weights=totals,minlength=len(ds)).astype(np.int64))
 pd.DataFrame(pb,index=pd.Index(genes,name='feature_id'),columns=ds.library).to_csv(O/'inputs/pseudobulk_counts.csv.gz')
 save(O/'receipts/AGGREGATION_COMPLETE.json',dict(time_UTC=now(),status='PASS',matrix_shape=list(x.shape),pseudobulk_shape=list(pb.shape),selected_cells=len(m),integer_counts=True,cell_UMI_match=True,library_UMI_conserved=True,counts_sha256=sha(O/'inputs/pseudobulk_counts.csv.gz')))
 print('AGGREGATION PASS',pb.shape)
else:raise ValueError('coverage or aggregate only')
shutil.copy2(Path(__file__),O/'code'/Path(__file__).name)
