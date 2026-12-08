from common import *
import pandas as pd,numpy as np,scipy.io as sio,scipy.sparse as sp,gzip,tarfile,io
assert json.loads((RUN/'r_preflight.json').read_text())['pass']
assert not (RUN/'prepared.json').exists()
core=pd.read_csv(ROOT/'results/tables/HUMAN-GSE309462-INDEPENDENT-QC-CD8-ENTRY-01_CD8_core_v1.csv',encoding='utf-8-sig')
assert len(core)==3999 and core.canonical_cell_key.nunique()==3999 and core['sample'].nunique()==12
samples=sorted(core['sample'].unique(),key=lambda s:hashlib.sha256(('20261208|'+s).encode()).hexdigest())
anon={s:f'P{i+1:02d}' for i,s in enumerate(samples)}
pd.DataFrame(anon.items(),columns=['sample','patient']).to_csv(RUN/'isolated_keys/patient_key.csv',index=False)
core.to_csv(RUN/'isolated_keys/core_original_snapshot.csv',index=False)
rg=pd.read_csv(ROOT/'results/COSMX_REFERENCE_20261207_v1/run01/inputs/reference_all_genes.csv').gene.tolist();assert len(rg)==13777
manifest=json.loads((ROOT/'results/HUMAN_GSE309462_INDEPENDENT_QC_CD8_ENTRY_01_v1/run01/input_transport_manifest.json').read_text())['files']
expected={Path(d['path']).name:d for d in manifest if d['path'].endswith('.tar.gz')}
mats=[];md=[];aud=[];source=[];first_ft=None
for s in samples:
 p=next((ROOT/'results/HUMAN_GSE309462_MINIMAL_CD8_COVERAGE_01_v1/sources').glob(f'*_{s}.tar.gz'))
 h=sha(p); assert h==expected[p.name]['sha256'] and p.stat().st_size==expected[p.name]['bytes'];source.append(dict(path=str(p),sha256=h,bytes=p.stat().st_size))
 with tarfile.open(p) as t:
  def member(suffix):
   ms=[m for m in t.getmembers() if m.isfile() and m.name.endswith('/'+suffix)];assert len(ms)==1
   return gzip.decompress(t.extractfile(ms[0]).read())
  ft=pd.read_csv(io.BytesIO(member('features.tsv.gz')),sep='\t',header=None,dtype=str,keep_default_na=False)
  bc=member('barcodes.tsv.gz').decode().splitlines(); assert len(set(bc))==len(bc)
  if first_ft is None:first_ft=ft
  else:assert ft.equals(first_ft)
  c=core.loc[core['sample']==s].copy(); c['patient']=anon[s]
  loc={b:i for i,b in enumerate(bc)};assert set(c.barcode)<=set(loc)
  x=sio.mmread(io.BytesIO(member('matrix.mtx.gz'))).tocsc();assert x.shape==(len(ft),len(bc)) and np.all(x.data>=0) and np.all(x.data==np.rint(x.data))
  x=x[:,[loc[b] for b in c.barcode]].astype(np.int32)
  c['cell_key']=[f'{anon[s]}_C{i+1:04d}' for i in range(len(c))]
  c['RNA_UMI_original']=np.asarray(x.sum(axis=0)).ravel();c['RNA_nFeature_original']=np.asarray((x>0).sum(axis=0)).ravel()
  mats.append(x);md.append(c);aud.append(dict(patient=anon[s],cells=len(c),published_barcodes=len(bc),features=len(ft),duplicate_symbols=int(ft[1].duplicated(False).sum()),empty_symbols=int((ft[1]=='').sum()),nested_zip_ignored=s=='Sample9'))
 print('EXTRACTED',anon[s],len(c),flush=True)
x=sp.hstack(mats,format='csc');meta=pd.concat(md,ignore_index=True)
assert set(meta.canonical_cell_key)==set(core.canonical_cell_key) and len(meta)==3999
valid=(~first_ft[1].duplicated(False)) & first_ft[1].ne('');lookup={v:i for i,v in first_ft.loc[valid,1].items()}
genes=[g for g in rg if g in lookup];ix=[lookup[g] for g in genes];q=x[ix,:]
meta['RNA_UMI_common']=np.asarray(q.sum(axis=0)).ravel();meta['RNA_nFeature_common']=np.asarray((q>0).sum(axis=0)).ravel()
blind=meta[['cell_key','patient','RNA_UMI_original','RNA_nFeature_original','RNA_UMI_common','RNA_nFeature_common','entry_route_v1','entry_reason_v1','old_entry','old_state','doublet_evaluable']]
blind.to_csv(RUN/'inputs/query_blind_metadata.csv',index=False)
meta[['cell_key','patient','sample','GSM','barcode','canonical_cell_key']].to_csv(RUN/'isolated_keys/cell_key.csv',index=False)
def wm(a,p):
 with gzip.open(p,'wb') as f:sio.mmwrite(f,a,field='integer')
wm(q,RUN/'inputs/query_common.mtx.gz');wm(x,RUN/'inputs/query_raw_all_feature_ids.mtx.gz')
first_ft.rename(columns={0:'feature_id',1:'symbol',2:'type'}).to_csv(RUN/'inputs/original_feature_routes.csv',index=False)
pd.DataFrame({'gene':genes}).to_csv(RUN/'inputs/shared_genes.csv',index=False)
pd.DataFrame({'gene':rg,'query_unique_measured':[g in lookup for g in rg]}).to_csv(TAB/'T01_reference_gene_coverage.csv',index=False)
pd.DataFrame(aud).to_csv(TAB/'T02_input_flow.csv',index=False)
panel='CD3D CD3E CD3G TRAC CD8A CD8B CD4 TCF7 CCR7 SELL CD44 LEF1 IL7R GZMK GZMB PRF1 NKG7 GNLY KLRD1 FCGR3A PDCD1 TOX SLAMF6 FOXP3 TRDC TRGC1 TRGC2 KLRB1 ZBTB16 SLC4A10 MS4A1 CD79A LYZ LST1 ACTA2 TAGLN COL1A1 PECAM1 VWF'.split()
marker=pd.DataFrame({'cell_key':meta.cell_key})
for g in panel:marker[g]=np.asarray(x[lookup[g],:].toarray()).ravel() if g in lookup else np.nan
marker.to_csv(RUN/'inputs/observed_RNA_markers.csv.gz',index=False)
dump(RUN/'input_manifest.json',source)
dump(RUN/'prepared.json',dict(pass_=True,time=now(),cells=3999,patients=12,full_reference_genes=len(rg),shared_genes=len(genes),unique_query_symbols=len(lookup),exact_core_set=True,integer_counts=True,disease_columns_loaded=False,raw_matrix_sha256=sha(RUN/'inputs/query_raw_all_feature_ids.mtx.gz')))
print('QUERY PREPARATION COMPLETE',len(genes),flush=True)
