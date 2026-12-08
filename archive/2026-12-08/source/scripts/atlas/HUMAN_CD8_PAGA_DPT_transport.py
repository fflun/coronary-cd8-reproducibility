"""Bounded transport for approved HUMAN-CD8-PAGA-DPT-01; reuses retry/log policy."""
import sys,json,base64
from pathlib import Path
import HUMAN_GSE253903_feasibility_transport as t
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_CD8_PAGA_DPT_01_v1'
REMOTE='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_PAGA_DPT_01_v1'
RUN.mkdir(exist_ok=True);t.RUN=RUN;t.REMOTE=REMOTE
if __name__=='__main__':
 action=sys.argv[1]
 if action=='probe':
  payload='remote='+repr(REMOTE)+'\n'+r'''
import os,json,subprocess
from pathlib import Path
base=Path('/home/data/t130627/coronary_Tcell/atlas/results')
envs=['/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE253903_INPUT_CD8_FEASIBILITY_01_v1/run01/private_env/bin/python','/usr/bin/python3']
probe=[]
for py in envs:
 if not Path(py).exists():continue
 code='import sys,importlib.util,json;print(json.dumps(dict(executable=sys.executable,version=sys.version,packages={x:bool(importlib.util.find_spec(x)) for x in ["scanpy","anndata","igraph","numpy","scipy","pandas","matplotlib","statsmodels","skmisc"]})))'
 r=subprocess.run([py,'-c',code],capture_output=True,text=True,timeout=15)
 probe.append(dict(py=py,exit=r.returncode,stdout=r.stdout,stderr=r.stderr))
procs=subprocess.check_output(['ps','-u',str(os.getuid()),'-o','pid=,lstart=,args='],text=True)
print(json.dumps(dict(existing_task=[str(p) for p in base.glob('*PAGA*')],matching_processes=[s for s in procs.splitlines() if 'PAGA_DPT' in s or 'PAGA-DPT' in s],env=probe,load=os.getloadavg(),memory_available=[s for s in Path('/proc/meminfo').read_text().splitlines() if s.startswith('MemAvailable:')],real_expression_read=False)))
'''
  r=t.request('ssh01_probe',payload);t.save(RUN/'probe.json',json.loads(r));print(r)
 elif action=='phase':t.phase(*sys.argv[2:])
 elif action=='status':t.status(sys.argv[2],sys.argv[3],len(sys.argv)>4 and sys.argv[4]=='collect')
 elif action=='snapshot':
  assert not (RUN/'CONNECTION_STOP.json').exists()
  t.RUN=RUN/'checks'/sys.argv[3];t.RUN.mkdir(parents=True,exist_ok=False)
  try:t.status(sys.argv[2],sys.argv[3],len(sys.argv)>4 and sys.argv[4]=='collect')
  except Exception:
   if (t.RUN/'CONNECTION_STOP.json').exists():(RUN/'CONNECTION_STOP.json').write_bytes((t.RUN/'CONNECTION_STOP.json').read_bytes())
   raise
 elif action=='stage':
  files=list((RUN/'inputs').glob('*'))
  rows=[dict(path='inputs/'+p.name,sha256=t.sha(p),data=base64.b64encode(p.read_bytes()).decode()) for p in files]
  payload='rootpath='+repr(REMOTE)+'\nrows='+repr(rows)+'\n'+r'''
import json,hashlib,base64
from pathlib import Path
root=Path(rootpath);out=[]
for x in rows:
 p=root/x['path'];p.parent.mkdir(parents=True,exist_ok=True);b=base64.b64decode(x['data']);assert hashlib.sha256(b).hexdigest()==x['sha256']
 if p.exists():assert p.read_bytes()==b
 else:p.write_bytes(b)
 out.append(dict(path=x['path'],bytes=len(b),sha256=x['sha256']))
print(json.dumps(out))
'''
  r=t.request('ssh02_stage',payload);t.save(RUN/'staging.json',json.loads(r));print('staged',len(rows))
 elif action=='inspect':
  label=sys.argv[2]
  payload='rootpath='+repr(REMOTE)+'\n'+r'''
import json,os,time
from pathlib import Path
root=Path(rootpath);rows=[]
for p in root.glob('*/pid.json'):
 w=p.parent;pid=json.loads(p.read_text())['pid'];proc=Path('/proc')/str(pid);cmd=(proc/'cmdline').read_bytes().decode().replace('\x00',' ') if (proc/'cmdline').exists() else ''
 rows.append(dict(phase=w.name,pid=pid,matching_process=str(w) in cmd,command=cmd if str(w) in cmd else None,stat=(proc/'stat').read_text() if str(w) in cmd else None,exit=json.loads((w/'exit.json').read_text()) if (w/'exit.json').exists() else None))
print(json.dumps(dict(time=time.time(),processes=rows,connection_stop=json.loads((root/'CONNECTION_STOP.json').read_text()) if (root/'CONNECTION_STOP.json').exists() else None,receipts=[str(p.relative_to(root)) for p in root.glob('**/receipt.json') if 'site-packages' not in str(p)])))
'''
  r=json.loads(t.request(label,payload));t.save(RUN/(label+'.json'),r)
  if r['connection_stop'] and not (RUN/'CONNECTION_STOP.json').exists():t.save(RUN/'CONNECTION_STOP.json',r['connection_stop'])
  print(json.dumps(r,indent=2))
 elif action=='fetch':
  rel,label=sys.argv[2:4]
  payload='rootpath='+repr(REMOTE)+'\nrel='+repr(rel)+'\n'+r'''
import json,base64,hashlib
from pathlib import Path
root=Path(rootpath);p=(root/rel).resolve();assert p.is_relative_to(root) and p.is_file();b=p.read_bytes();assert len(b)<24000000
print(json.dumps(dict(path=rel,sha256=hashlib.sha256(b).hexdigest(),bytes=len(b),data=base64.b64encode(b).decode())))
'''
  r=json.loads(t.request(label,payload));b=base64.b64decode(r.pop('data'))
  import hashlib
  assert hashlib.sha256(b).hexdigest()==r['sha256'];p=RUN/'remote'/rel;p.parent.mkdir(parents=True,exist_ok=True)
  if p.exists():assert p.read_bytes()==b
  else:p.write_bytes(b)
  t.save(RUN/(label+'.json'),r);print(json.dumps(r))
 elif action=='api':
  payload='rootpath='+repr(REMOTE)+'\n'+r'''
import subprocess,json
code='import scanpy as sc,inspect;print(inspect.getsource(sc.pl.paga_path)[-5500:])'
p=subprocess.run([rootpath+'/private_env/bin/python','-c',code],text=True,capture_output=True,timeout=40)
print(json.dumps(dict(exit=p.returncode,stdout=p.stdout,stderr=p.stderr)))
'''
  r=json.loads(t.request(sys.argv[2],payload));t.save(RUN/(sys.argv[2]+'.json'),r);print(r['stdout'])
 elif action=='top':
  rel,label=sys.argv[2:4]
  payload='rootpath='+repr(REMOTE)+'\nrel='+repr(rel)+'\n'+r'''
import json,base64,hashlib
from pathlib import Path
root=Path(rootpath);w=(root/rel).resolve();assert w.is_relative_to(root);rows=[]
for p in sorted(w.glob('*')):
 if p.is_file() and p.suffix not in ['.h5ad','.npz'] and p.stat().st_size<24000000:
  b=p.read_bytes();rows.append(dict(path=str(p.relative_to(root)),sha256=hashlib.sha256(b).hexdigest(),bytes=len(b),data=base64.b64encode(b).decode()))
print(json.dumps(rows))
'''
  import hashlib
  rows=json.loads(t.request(label,payload))
  for r in rows:
   b=base64.b64decode(r.pop('data'));assert hashlib.sha256(b).hexdigest()==r['sha256'];p=RUN/'remote'/r['path'];p.parent.mkdir(parents=True,exist_ok=True)
   if p.exists():assert p.read_bytes()==b,'Do not overwrite mutable progress; collect only sealed completed stage'
   else:p.write_bytes(b)
  t.save(RUN/(label+'.json'),rows);print('verified collected',len(rows))
 elif action=='finalproof':
  label=sys.argv[2]
  payload='rootpath='+repr(REMOTE)+'\n'+r'''
import json,csv,hashlib
from pathlib import Path
root=Path(rootpath);a=root/'analysis';rows=[]
assert json.loads((a/'exit.json').read_text())['exit']==0
for x in csv.DictReader((a/'output_manifest.csv').open()):
 p=a/x['path']
 with p.open('rb') as f:h=hashlib.file_digest(f,'sha256').hexdigest()
 rows.append(dict(path=x['path'],same=h==x['sha256'] and p.stat().st_size==int(x['bytes']),sha256=h,bytes=p.stat().st_size))
fr=json.loads((root/'inputs/phaseB_freeze.json').read_text())['remote_RDS'];p=Path(fr['path'])
with p.open('rb') as f:h=hashlib.file_digest(f,'sha256').hexdigest()
result=dict(output_checks=rows,output_pass=sum(r['same'] for r in rows),output_total=len(rows),source_rds_sha256=h,source_rds_same=h==fr['sha256'],analysis_exit=0)
assert result['output_pass']==len(rows) and result['source_rds_same']
print(json.dumps(result))
'''
  r=json.loads(t.request(label,payload));t.save(RUN/(label+'.json'),r);print({k:v for k,v in r.items() if k!='output_checks'})
