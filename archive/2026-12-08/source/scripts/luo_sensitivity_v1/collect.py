"""Collect new-task exports only; large Seurat objects remain hashed on server."""
from pathlib import Path
import json,base64,io,tarfile,hashlib
from transport import RUN,request
code="""import os,socket,json,base64,io,tarfile,hashlib
from pathlib import Path
assert socket.gethostname()=='staru06-server' and os.getuid()==1280
r=Path('/home/data/t130627/coronary_Tcell/atlas/results/LUO_UPSTREAM_SENSITIVITY_v1/run01')
assert json.loads((r/'compute_exit.json').read_text())['exit_code']==0
assert json.loads((r/'analysis_exit.json').read_text())['exit_code']==0
assert json.loads((r/'feature_audit_exit.json').read_text())['exit_code']==0
assert json.loads((r/'diagnostic_complete.json').read_text())['status']=='DIAGNOSTIC_COMPLETE'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(8*1024**2),b''):h.update(b)
 return h.hexdigest()
parent=Path(json.loads((r/'config.json').read_text())['parent'])
for x in json.loads((r/'parent_manifest.json').read_text()):assert sha(parent/x['name'])==x['sha256']
objects=[dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)) for p in r.glob('*.rds')]
(r/'scientific_objects_manifest.json').write_text(json.dumps(objects,indent=2))
files=sorted(p for p in r.rglob('*') if p.is_file() and p.suffix in ['.csv','.gz','.json','.txt','.log','.R','.py'] and '__pycache__' not in p.parts)
manifest=[dict(name=str(p.relative_to(r)),bytes=p.stat().st_size,sha256=sha(p)) for p in files]
buf=io.BytesIO()
with tarfile.open(fileobj=buf,mode='w:gz') as tar:
 for p in files:tar.add(p,arcname=str(p.relative_to(r)),recursive=False)
print(json.dumps(dict(manifest=manifest,parent_exports_unchanged=True,archive=base64.b64encode(buf.getvalue()).decode())))
"""
dest=RUN/'remote';assert not dest.exists()
res=json.loads(request('collect_complete01',code,240));archive=base64.b64decode(res.pop('archive'))
(RUN/'collected_exports.tar.gz').write_bytes(archive);dest.mkdir()
with tarfile.open(fileobj=io.BytesIO(archive),mode='r:gz') as t:
 for member in t.getmembers():
  rel=Path(member.name)
  assert member.isfile() and not rel.is_absolute() and '..' not in rel.parts
  p=dest/rel;assert p.resolve().is_relative_to(dest.resolve())
  p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(t.extractfile(member).read())
for x in res['manifest']:
 p=dest/x['name'];assert p.stat().st_size==x['bytes'] and hashlib.sha256(p.read_bytes()).hexdigest()==x['sha256']
res.update(status='COLLECT_HASH_PASS',archive_bytes=len(archive),files=len(res['manifest']))
(RUN/'collection_receipt.json').write_text(json.dumps(res,indent=2),encoding='utf-8')
print(json.dumps({'status':res['status'],'files':res['files'],'archive_bytes':len(archive)}))
