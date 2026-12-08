from common import *
import pandas as pd,numpy as np,scipy.io as sio,scipy.sparse as sp,gzip,io,zipfile,shutil
assert json.loads((RUN/'environment_reuse_receipt.json').read_text())['pass_']
assert not (RUN/'prepared.json').exists()
corepath=ROOT/'results/tables/HUMAN-GSE253903-CD8-ENTRY-STATE-01_CD8_core_reviewed_v1.csv'
core=pd.read_csv(corepath,keep_default_na=False);assert len(core)==2698 and core.cell_key.nunique()==2698 and core.gsm.nunique()==12
freeze=json.loads((RUN/'source_snapshot/HUMAN-GSE253903-CD8-ENTRY-STATE-01_entry_reviewed_v1_freeze.json').read_text())
kp=ROOT/freeze['sets']['core']['ordered_keys']['path'];assert sha(kp)==freeze['sets']['core']['ordered_keys']['sha256'] and kp.read_text().splitlines()==core.cell_key.tolist()
samples=sorted(core.gsm.unique(),key=lambda s:hashlib.sha256(('20261208|'+s).encode()).hexdigest());anon={s:f'P{i+1:02d}' for i,s in enumerate(samples)}
pd.DataFrame(anon.items(),columns=['gsm','patient']).to_csv(RUN/'isolated_keys/patient_key.csv',index=False)
core.to_csv(RUN/'isolated_keys/core_original_snapshot.csv',index=False)
rp=RUN/'inputs/frozen_core_original_features.zip';rec=json.loads((RUN/'input_recovery_receipt.json').read_text());assert sha(rp)==rec['sha256']
rg=pd.read_csv(ROOT/'results/COSMX_REFERENCE_20261207_v1/run01/inputs/reference_all_genes.csv').gene.tolist();assert len(rg)==13777
mats=[];md=[];aud=[];ft0=None
with zipfile.ZipFile(rp) as z:
 for s in samples:
  ft=pd.read_csv(io.BytesIO(z.read(s+'/features.tsv')),sep='\t',header=None,dtype=str,keep_default_na=False)
  bc=z.read(s+'/barcodes.tsv').decode().splitlines();c=core[core.gsm==s].copy();original=c.cell_key.tolist();c['barcode']=[v.split('__',1)[1] for v in original]
  assert bc==c.barcode.tolist() and ft.shape[1]>=3
  if ft0 is None:ft0=ft.iloc[:,:3].copy()
  else:assert ft.iloc[:,:3].equals(ft0)
  x=sio.mmread(io.BytesIO(z.read(s+'/matrix.mtx'))).tocsc();assert x.shape==(len(ft),len(bc)) and np.all(x.data>=0) and np.all(x.data==np.rint(x.data))
  c['patient']=anon[s];c['original_cell_key']=original;c['cell_key']=[f'{anon[s]}_C{i+1:04d}' for i in range(len(c))]
  c['RNA_UMI_original']=np.asarray(x.sum(0)).ravel();c['RNA_nFeature_original']=np.asarray((x>0).sum(0)).ravel()
  prior=pd.read_csv(ROOT/f'results/HUMAN_GSE253903_INPUT_CD8_FEASIBILITY_01_v1/run01/resume01/remote/qc/{s}/barcode_qc.csv',usecols=['cell_key','nCount','nFeature']).set_index('cell_key').loc[original]
  assert np.array_equal(prior.nCount,c.RNA_UMI_original) and np.array_equal(prior.nFeature,c.RNA_nFeature_original)
  # Preserve original feature annotation including administrative duplicate mark per sample.
  ft.to_csv(RUN/'inputs'/f'{anon[s]}_original_features_all_columns.csv',index=False)
  mats.append(x);md.append(c);aud.append(dict(patient=anon[s],cells=len(c),features=len(ft),submitted_columns=ft.shape[1],duplicate_symbol_rows=int(ft[1].duplicated(False).sum()),prior_UMI_nFeature_exact=True))
  print('EXTRACTED',anon[s],len(c),flush=True)
x=sp.hstack(mats,format='csc');meta=pd.concat(md,ignore_index=True)
assert set(meta.original_cell_key)==set(core.cell_key) and len(meta)==2698
valid=~ft0[1].duplicated(False)&ft0[1].ne('');lookup={v:i for i,v in ft0.loc[valid,1].items()};genes=[g for g in rg if g in lookup];q=x[[lookup[g] for g in genes],:]
meta['RNA_UMI_common']=np.asarray(q.sum(0)).ravel();meta['RNA_nFeature_common']=np.asarray((q>0).sum(0)).ravel()
meta[['cell_key','patient','RNA_UMI_original','RNA_nFeature_original','RNA_UMI_common','RNA_nFeature_common']].to_csv(RUN/'inputs/query_blind_metadata.csv',index=False)
meta[['cell_key','patient','gsm','author_sample','barcode','original_cell_key']].to_csv(RUN/'isolated_keys/cell_key.csv',index=False)
for a,n in [(x,'query_raw_all_feature_ids.mtx.gz'),(q,'query_common.mtx.gz')]:
 with gzip.open(RUN/'inputs'/n,'wb') as f:sio.mmwrite(f,a,field='integer')
ft0.rename(columns={0:'feature_id',1:'symbol',2:'type'}).to_csv(RUN/'inputs/original_feature_routes.csv',index=False)
pd.DataFrame({'gene':genes}).to_csv(RUN/'inputs/shared_genes.csv',index=False)
pd.DataFrame({'gene':rg,'query_unique_measured':[g in lookup for g in rg]}).to_csv(TAB/'T01_reference_gene_coverage.csv',index=False)
pd.DataFrame(aud).to_csv(TAB/'T02_input_flow.csv',index=False)
panel='CD3D CD3E CD3G TRAC CD8A CD8B CD4 TCF7 CCR7 SELL CD44 LEF1 IL7R GZMK GZMB PRF1 NKG7 GNLY KLRD1 FCGR3A PDCD1 TOX SLAMF6 FOXP3 TRDC TRGC1 TRGC2 KLRB1 ZBTB16 SLC4A10 MS4A1 CD79A LYZ LST1 ACTA2 TAGLN COL1A1 PECAM1 VWF'.split()
mk=pd.DataFrame({'cell_key':meta.cell_key})
for g in panel:mk[g]=np.asarray(x[lookup[g],:].toarray()).ravel() if g in lookup else np.nan
mk.to_csv(RUN/'inputs/observed_RNA_markers.csv.gz',index=False)
dump(RUN/'input_manifest.json',rec['source_manifest'])
prev=ROOT/'results/GSE309462_C2_STAGE_B_20261208_v1/run01';same=(RUN/'inputs/shared_genes.csv').read_bytes()==(prev/'inputs/shared_genes.csv').read_bytes()
if same:
 for b in ['full_TNK','conditional_CD8']:
  (RUN/b).mkdir(exist_ok=True)
  for n in ['validation_predictions.csv','validation_truth.csv','validation_done.json']:shutil.copy2(prev/b/n,RUN/b/n)
dump(RUN/'validation_reuse_receipt.json',dict(time=now(),exact_shared_gene_bytes=same,reused=same,reason='Exact gene list and frozen reference, versions and method unchanged' if same else 'Different exact shared genes: fixed original holdout once per branch',source_sha256={str(p):sha(p) for b in ['full_TNK','conditional_CD8'] for p in [prev/b/'validation_predictions.csv',prev/b/'validation_truth.csv',prev/b/'validation_done.json']}))
dump(RUN/'prepared.json',dict(pass_=True,time=now(),cells=2698,patients=12,full_reference_genes=13777,shared_genes=len(genes),unique_query_symbols=len(lookup),exact_core_set=True,integer_counts=True,raw_UMI_nFeature_prior_exact=True,disease_columns_loaded=False,raw_matrix_sha256=sha(RUN/'inputs/query_raw_all_feature_ids.mtx.gz'),feature_mapping='Exact submitted symbol, exclude ALL duplicated symbols; preserve all IDs and per-sample administrative columns; no suffix stripping'))
print('PREPARED',len(genes),'shared genes; reuse validation',same,flush=True)
