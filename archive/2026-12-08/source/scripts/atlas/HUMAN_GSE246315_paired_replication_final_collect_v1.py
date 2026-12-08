import HUMAN_GSE246315_paired_replication_control_v1a as c
import json,base64,hashlib,tarfile,io
payload='root='+repr(c.REMOTE)+'\n'+r'''
from pathlib import Path
import json,base64,hashlib,io,tarfile
r=Path(root);result=dict(exit=json.loads((r/'exit.json').read_text()) if (r/'exit.json').exists() else None,stdout=(r/'analysis.stdout').read_text()[-3000:],stderr=(r/'analysis.stderr').read_text()[-5000:],complete=(r/'analysis/numeric_complete.json').exists())
active=[]
for p in Path('/proc').glob('[0-9]*/cmdline'):
 try:
  cmd=p.read_bytes().replace(b'\0',b' ').decode(errors='replace')
  if root in cmd and ('Rscript' in cmd or '/bin/exec/R' in cmd or 'supervisor.py' in cmd):active.append(dict(pid=p.parent.name,command=cmd))
 except (FileNotFoundError,PermissionError):pass
result['active']=active
if result['exit'] is not None:
 b=io.BytesIO();files=[]
 with tarfile.open(fileobj=b,mode='w:gz') as a:
  for p in r.rglob('*'):
   if p.is_file() and 'input' not in p.relative_to(r).parts:
    a.add(p,arcname=str(p.relative_to(r)),recursive=False);files.append(dict(path=str(p.relative_to(r)),bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
 data=b.getvalue();result['archive_sha256']=hashlib.sha256(data).hexdigest();result['archive']=base64.b64encode(data).decode();result['files']=files
print(json.dumps(result))
'''
r=json.loads(c.t.request('ssh05_final_collect',payload));b=r.pop('archive',None)
if b:
 b=base64.b64decode(b);assert hashlib.sha256(b).hexdigest()==r['archive_sha256'];(c.RUN/'remote_final.tar.gz').write_bytes(b)
 dest=c.RUN/'remote_final';dest.mkdir()
 with tarfile.open(fileobj=io.BytesIO(b),mode='r:gz') as a:
  for m in a.getmembers():
   p=(dest/m.name).resolve();assert p.is_relative_to(dest.resolve()) and m.isfile();p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(a.extractfile(m).read())
 for x in r['files']:p=dest/x['path'];assert p.stat().st_size==x['bytes'] and c.sha(p)==x['sha256']
c.put(c.RUN/'numeric_return_v1a.json',r);print(json.dumps({k:v for k,v in r.items() if k!='files'},indent=2))
