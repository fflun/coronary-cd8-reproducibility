from pathlib import Path
import sys,json,base64,hashlib,shutil
R=Path(__file__).resolve().parents[1];W=R/'results/HUMAN_CD8_STATE_DEPTH_01_v1'
sys.path.insert(0,str(R/'scripts/atlas'));import HUMAN_GSE253903_feasibility_transport as t
t.RUN=W;t.REMOTE='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_STATE_DEPTH_01_v1'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
if sys.argv[1] in ['launch','retry_once']:
 files={}
 for name,p in [('targets.csv',W/'inputs/ADT_TARGET_UNION.csv'),('config.json',W/'inputs/RUN_CONFIG.json'),('export.R',R/'scripts/state_depth01_fas_export.R')]:files[name]=dict(data=base64.b64encode(p.read_bytes()).decode(),sha256=sha(p))
 payload='rootpath='+repr(t.REMOTE)+'\nfiles='+repr(files)+'\n'+r'''
from pathlib import Path
import os,json,base64,hashlib,subprocess,time
w=Path(rootpath)/'FAS_export';assert not w.exists(),'Existing phase: inspect, do not relaunch'
w.mkdir(parents=True)
for n,v in files.items():
 b=base64.b64decode(v['data']);assert hashlib.sha256(b).hexdigest()==v['sha256'];(w/n).write_bytes(b)
supervisor="import os,json,subprocess,time\nfrom pathlib import Path\nw=Path(__file__).resolve().parent\nenv=os.environ.copy();env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')\nwith (w/'stdout.txt').open('wb') as o,(w/'stderr.txt').open('wb') as e:\n p=subprocess.Popen(['/usr/local/bin/Rscript',str(w/'export.R'),str(w)],stdout=o,stderr=e,env=env)\n (w/'pid.json').write_text(json.dumps(dict(pid=p.pid,time=time.time())))\n rc=p.wait()\n(w/'exit.json').write_text(json.dumps(dict(exit=rc,time=time.time())))\n"
(w/'supervisor.py').write_text(supervisor)
with (w/'supervisor.stdout').open('xb') as o,(w/'supervisor.stderr').open('xb') as e:p=subprocess.Popen(['python3',str(w/'supervisor.py')],stdout=o,stderr=e,start_new_session=True,cwd=w)
(w/'launch.json').write_text(json.dumps(dict(pid=p.pid,time=time.time())))
print(json.dumps(dict(status='LAUNCHED',remote=str(w),supervisor_pid=p.pid)))
'''
 if sys.argv[1]=='retry_once':
  import subprocess,datetime,time
  d=W/'ssh01_FAS_launch';first=json.loads((d/'attempt1.json').read_text(encoding='utf-8'))
  assert first['exit']==255 and b'Could not resolve hostname' in (d/'attempt1.stderr').read_bytes()
  assert not (d/'attempt2.json').exists() and hashlib.sha256(payload.encode()).hexdigest()==first['payload_sha256']
  elapsed=(datetime.datetime.now(datetime.timezone.utc)-datetime.datetime.fromisoformat(first['end'])).total_seconds()
  assert elapsed>=60, 'Do not retry before fixed60 seconds'
  start=t.now();timeout=False
  try:
   proc=subprocess.run(t.SSH,input=payload.encode(),capture_output=True,timeout=55);out,err,rc=proc.stdout,proc.stderr,proc.returncode
  except subprocess.TimeoutExpired as e:out,err,rc=e.stdout or b'',e.stderr or b'',None;timeout=True
  (d/'attempt2.stdout').write_bytes(out);(d/'attempt2.stderr').write_bytes(err)
  rec=dict(start=start,end=t.now(),argv=t.SSH,exit=rc,timeout=timeout,stage='REMOTE_EXEC' if b'Sending command:' in err else 'DNS_OR_TRANSPORT',payload_sha256=first['payload_sha256'],retry_budget_used=1)
  (d/'attempt2.json').write_text(json.dumps(rec,ensure_ascii=False,indent=2),encoding='utf-8')
  if rc!=0:
   (W/'CONNECTION_STOP_FINAL.json').write_text(json.dumps(rec,indent=2),encoding='utf-8')
   print(json.dumps(rec));raise RuntimeError('Second attempt failed: all connection/transport stopped; user check required')
  # Legacy helper prematurely stopped on DNS failure1. Preserve it and record the sole authorized retry.
  (W/'CONNECTION_STOP.json').rename(W/'CONNECTION_STOP_FIRST_DNS.json')
  (W/'receipts/CONNECTION_RECOVERED.json').write_text(json.dumps(rec,indent=2),encoding='utf-8')
  z=json.loads(out.decode())
 else:z=json.loads(t.request('ssh01_FAS_launch',payload))
 (W/'receipts/ADT_LAUNCH.json').write_text(json.dumps(z,indent=2),encoding='utf-8');print(z)
else:
 payload='rootpath='+repr(t.REMOTE)+'\n'+r'''
from pathlib import Path
import json,base64,hashlib
w=Path(rootpath)/'FAS_export';out=dict(exists=w.exists(),files=[])
for p in w.iterdir():
 if p.is_file() and p.name not in ['targets.csv','config.json','export.R','supervisor.py']:
  b=p.read_bytes();out['files'].append(dict(name=p.name,data=base64.b64encode(b).decode(),sha256=hashlib.sha256(b).hexdigest()))
print(json.dumps(out))
'''
 n=len(list(W.glob('ssh*_FAS_status')))+2;z=json.loads(t.request(f'ssh{n:02d}_FAS_status',payload))
 for x in z['files']:
  b=base64.b64decode(x['data']);assert hashlib.sha256(b).hexdigest()==x['sha256'];p=W/'adt'/x['name']
  if p.exists() and p.read_bytes()!=b:
   # Status logs may grow; keep the earlier bytes as a numbered snapshot.
   k=len(list((W/'adt').glob(x['name']+'.snapshot*')))+1;shutil.copyfile(p,W/'adt'/(x['name']+f'.snapshot{k}'))
  p.write_bytes(b)
 print(json.dumps(dict(files=[x['name'] for x in z['files']],complete=(W/'adt/COMPLETE.json').exists()),ensure_ascii=False))
for p in [Path(__file__),R/'scripts/state_depth01_fas_export.R']:shutil.copyfile(p,W/'code'/p.name)
