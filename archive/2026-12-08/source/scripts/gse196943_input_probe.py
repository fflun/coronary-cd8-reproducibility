from pathlib import Path
import sys,json,shutil,hashlib,datetime
B=Path(__file__).resolve().parents[1];R=B/'results/HUMAN_CD8_GSE196943_INPUT_AUDIT_01_v1'
assert not R.exists()
for sub in ['sources','tables','reports','receipts','logs','code','administrative_before']:(R/sub).mkdir(parents=True,exist_ok=True)
for name in ['PROJECT_CURRENT.md','STATUS.md','AGENTS.md']:shutil.copy2(B/name,R/'administrative_before'/name)
for p in [B/'results/HUMAN_ARTERY_SINGLECELL_INVENTORY_ROLE_AUDIT_01_v1/sources/GSE196943_metadata.txt',B/'results/tables/archive/revision_v5/revision_v5_GSE196943_cluster_annotation.csv']:
 shutil.copy2(p,R/'sources'/p.name)
(R/'receipts/AUTHORIZATION.json').write_text(json.dumps({'at':datetime.datetime.now(datetime.timezone.utc).isoformat(),'user':'可以检查一下','task':'HUMAN-CD8-GSE196943-INPUT-AUDIT-01','scope':'existing counts/labels/keys/overlap/marker coverage only','no_new_AB_cluster_annotation_DE_GSEA':True}),encoding='utf-8')
sys.path.insert(0,str(B/'scripts/atlas'))
import HUMAN_GSE253903_feasibility_transport as t
t.RUN=R
payload=r'''
from pathlib import Path
import json,gzip,os,sys,hashlib
base=Path('/home/data/t130627/project_TLO/data_raw/ASCVD/unused/GSE196943_gz')
files=[];headers=[]
for p in base.rglob('*'):
 if p.is_file():
  files.append(dict(path=str(p),bytes=p.stat().st_size,mtime=p.stat().st_mtime))
  if 'counts_matrix' in p.name:
   op=gzip.open if p.suffix=='.gz' else open
   with op(p,'rt',encoding='utf-8') as f:
    for i in range(3):
     line=f.readline();tokens=line.split();headers.append(dict(path=str(p),line=i,characters=len(line),tokens=len(tokens),first=tokens[:6],last=tokens[-4:]))
objroot=Path('/home/data/t130627/coronary_Tcell/revision_v4')
objects=[dict(path=str(p),bytes=p.stat().st_size) for p in objroot.rglob('*196943*') if p.is_file()] if objroot.exists() else []
import numpy as np
a=np.fromstring('0 2 3 0',sep=' ');assert len(a)==4 and a.sum()==5
print(json.dumps(dict(files=files,headers=headers,objects=objects,python=sys.version,numpy=np.__version__,numpy_path=np.__file__,synthetic_stream_check='PASS',real_matrix_reads='first three lines only',load=os.getloadavg())))
'''
raw=t.request('ssh01_existing_counts_probe',payload)
(R/'receipts/REMOTE_ASSET_PROBE.json').write_text(raw,encoding='utf-8')
print(raw)
