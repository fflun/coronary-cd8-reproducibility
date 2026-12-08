"""Collect bounded run exports after success; leave large scientific objects on server."""
from pathlib import Path
import json,base64,io,tarfile,hashlib
from transport import RUN,request
code="""import os,socket,json,base64,io,tarfile,hashlib
from pathlib import Path
assert socket.gethostname()=='staru06-server' and os.getuid()==1280
r=Path('/home/data/t130627/coronary_Tcell/atlas/results/LUO_UPSTREAM_RECOMPUTE_v1/run01')
assert json.loads((r/'numeric_complete.json').read_text())['status']=='NUMERIC_COMPLETE'
assert json.loads((r/'compute_exit.json').read_text())['exit_code']==0
assert json.loads((r/'comparison_exit.json').read_text())['exit_code']==0
assert json.loads((r/'comparison_metrics.json').read_text())['status']=='COMPARISON_COMPLETE'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(8*1024**2),b''):h.update(b)
 return h.hexdigest()
objs=[dict(path=str(r/n),bytes=(r/n).stat().st_size,sha256=sha(r/n)) for n in ['checkpoint_after_graph.rds','luo_upstream_v1.rds']]
(r/'scientific_objects_manifest.json').write_text(json.dumps(objs,indent=2))
files=[p for p in r.iterdir() if p.is_file() and p.suffix in ['.csv','.json','.txt','.log','.R','.py']]
manifest=[dict(name=p.name,bytes=p.stat().st_size,sha256=sha(p)) for p in files]
buf=io.BytesIO()
with tarfile.open(fileobj=buf,mode='w:gz') as tar:
 for p in files:tar.add(p,arcname=p.name,recursive=False)
print(json.dumps(dict(manifest=manifest,archive=base64.b64encode(buf.getvalue()).decode())))
"""
dest=RUN/'remote';assert not dest.exists()
out=request('collect_complete01',code,180)
res=json.loads(out);archive=base64.b64decode(res.pop('archive'))
(RUN/'collected_exports.tar.gz').write_bytes(archive)
dest.mkdir()
with tarfile.open(fileobj=io.BytesIO(archive),mode='r:gz') as t:
 for member in t.getmembers():
  assert member.isfile() and Path(member.name).name==member.name
  (dest/member.name).write_bytes(t.extractfile(member).read())
for x in res['manifest']:
 p=dest/x['name'];assert p.stat().st_size==x['bytes'] and hashlib.sha256(p.read_bytes()).hexdigest()==x['sha256']
res.update(status='COLLECT_HASH_PASS',archive_bytes=len(archive),files=len(res['manifest']))
(RUN/'collection_receipt.json').write_text(json.dumps(res,indent=2),encoding='utf-8')
print(json.dumps({'status':res['status'],'files':res['files'],'archive_bytes':len(archive)}))
