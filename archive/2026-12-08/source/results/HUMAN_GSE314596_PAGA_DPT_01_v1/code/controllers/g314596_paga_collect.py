import sys,json,base64
from g314596_paga_control import W,REMOTE,t,put,progress
label=sys.argv[1];patterns=sys.argv[2:]
payload='root='+repr(REMOTE)+'\npatterns='+repr(patterns)+'\n'+r'''
from pathlib import Path
import json,base64,hashlib
r=Path(root);files=[];seen=set()
for pat in patterns:
 for p in r.glob(pat):
  if p.is_file() and p.suffix not in ['.h5ad','.rds'] and p not in seen:
   seen.add(p);b=p.read_bytes();files.append(dict(path=str(p.relative_to(r)),data=base64.b64encode(b).decode(),sha256=hashlib.sha256(b).hexdigest()))
print(json.dumps(dict(files=files)))
'''
z=json.loads(t.request(label,payload));rows=[]
for x in z['files']:
 b=base64.b64decode(x['data']);import hashlib
 assert hashlib.sha256(b).hexdigest()==x['sha256'];p=W/'remote'/x['path'];p.parent.mkdir(parents=True,exist_ok=True)
 if p.exists():assert p.read_bytes()==b,'Changed finalized file '+str(p)
 else:p.write_bytes(b)
 rows.append(dict(path=x['path'],sha256=x['sha256'],bytes=len(b)))
put(W/'receipts'/(label+'.json'),rows);progress('已收取稳定输出 '+str(len(rows))+'个文件：'+','.join(patterns));print('COLLECTED',len(rows),sum(x['bytes'] for x in rows))
