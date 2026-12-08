"""Prepared transport, dependency-injected mockable state machine. No CLI auto-start."""
from pathlib import Path,PurePosixPath
import json,subprocess,time,base64,hashlib,datetime,os
from MOUSE_CD8_REFERENCE_MAP_01_M0_toy_mask_completion01_core import REMOTE,save,digest_file
class Stop(Exception):pass
class Transport:
 def __init__(self,root,backend,sleep=time.sleep):self.root=Path(root);self.backend=backend;self.sleep=sleep;self.root.mkdir(parents=True,exist_ok=True)
 def request(self,action,payload=None):
  assert action in ('START','INSPECT_EXISTING','COLLECT')
  if (self.root/'STOP.json').exists():raise Stop('persistent STOP')
  if action=='START':
   if (self.root/'start_intent.json').exists():raise Stop('START already attempted; INSPECT required')
   save(self.root/'start_intent.json',{'action':'START','time':time.time()})
  original=action
  for attempt in (1,2):
   result=self.backend(action,payload if action=='START' else None)
   save(self.root/f'{original}_{time.time_ns()}_attempt{attempt}.json',result)
   if result.get('hard_conflict') or result.get('remote_program_error'):
    save(self.root/'STOP.json',result);raise Stop('hard conflict or remote error, no retry')
   if result.get('ok'):return result
   if attempt==2:
    save(self.root/'STOP.json',result);raise Stop('two connection failures')
   self.sleep(30)
   # START is NEVER retransmitted after uncertainty, including timeout/disconnect.
   if action=='START':action='INSPECT_EXISTING'
  raise AssertionError('unreachable')
class SSHBackend:
 def __init__(self,logs,authorization):
  grant=json.loads(Path(authorization).read_text())
  assert grant['status']=='CONTROLLER_AUTHORIZED_REMOTE_RESUME' and grant['remote_root']==REMOTE
  self.logs=Path(logs);self.logs.mkdir(parents=True,exist_ok=True);self.grant=grant
 def __call__(self,action,payload):
  d=self.logs/str(time.time_ns());d.mkdir()
  # Entire upload payload is hash bound; stdout transport is separately bounded.
  if action=='START':assert payload['script_freeze_sha256']==self.grant['script_freeze_sha256']
  code=bootstrap(action,payload)
  cmd=['ssh','-vv','-p','8061','-o','BatchMode=yes','-o','ConnectionAttempts=1','-o','ConnectTimeout=12','-o','StrictHostKeyChecking=yes','-o','UpdateHostKeys=no','t130627@biotrainee.cn','python3','-']
  receipt={'action':action,'argv':cmd,'start':datetime.datetime.now(datetime.timezone.utc).isoformat()}
  with (d/'stdout.jsonl').open('xb') as so,(d/'stderr.log').open('xb') as se:
   try:p=subprocess.run(cmd,input=code.encode(),stdout=so,stderr=se,timeout=90);receipt.update(exit_code=p.returncode,timeout=False)
   except subprocess.TimeoutExpired:receipt.update(exit_code=None,timeout=True)
  err=(d/'stderr.log').read_text(errors='replace');receipt.update(end=datetime.datetime.now(datetime.timezone.utc).isoformat(),stage='exec' if 'Sending command:' in err else 'handshake')
  hard=any(s in err for s in ('IDENTITY_HARD_CONFLICT','Host key verification failed','REMOTE HOST IDENTIFICATION','INPUT_CONFLICT','ROOT_OCCUPIED'))
  lines=[]
  with (d/'stdout.jsonl').open(encoding='utf-8') as f:
   for line in f:
    try:lines.append(json.loads(line))
    except ValueError:pass
  result=dict(receipt,ok=receipt['exit_code']==0,hard_conflict=hard,remote_program_error=receipt['exit_code'] not in (None,0,255),events=lines)
  save(d/'receipt.json',result);return result
def bootstrap(action,payload):
 return '''import pathlib,os,socket,json,subprocess,base64,hashlib
assert socket.gethostname()=='staru06-server' and os.getuid()==1280,'IDENTITY_HARD_CONFLICT'
run=pathlib.Path(%r)
action=%r
payload=json.loads(%r)
if action=='START':
 assert not run.exists(),'ROOT_OCCUPIED'
 for pid in (3365737,3365738):
  assert not (pathlib.Path('/proc')/str(pid)).exists(),'INPUT_CONFLICT_OLD_PID'
 old=run.parent/'logs/env_exit.json'
 assert json.loads(old.read_text())['exit_code']==1,'INPUT_CONFLICT_OLD_EXIT'
 run.mkdir();(run/'logs').mkdir()
 for item in payload['files']:
  rel=pathlib.PurePosixPath(item['path']);assert not rel.is_absolute() and '..' not in rel.parts,'INPUT_CONFLICT_PATH'
  b=base64.b64decode(item['b64']);assert hashlib.sha256(b).hexdigest()==item['sha256'],'INPUT_CONFLICT_HASH'
  p=run/str(rel);p.parent.mkdir(parents=True,exist_ok=True)
  with p.open('xb') as f:f.write(b)
 with (run/'logs/supervisor_stdout.log').open('xb') as so,(run/'logs/supervisor_stderr.log').open('xb') as se:
  p=subprocess.Popen(['python3',str(run/'code/MOUSE_CD8_REFERENCE_MAP_01_M0_toy_mask_completion01_worker.py'),'supervise',str(run)],stdout=so,stderr=se,start_new_session=True,env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1'))
 (run/'logs/supervisor_start.json').write_text(json.dumps({'pid':p.pid}))
 print(json.dumps({'event':'STARTED','pid':p.pid}))
else:
 exists=run.exists();result={'event':'INSPECTION','exists':exists}
 if exists:
  p=run/'logs/worker_exit.json';result['exit']=json.loads(p.read_text()) if p.exists() else None
  p=run/'logs/worker_start.json';start=json.loads(p.read_text()) if p.exists() else None
  result['start']=start;result['alive']=bool(start and (pathlib.Path('/proc')/str(start['pid'])).exists())
  result['errors']=[str(p.relative_to(run)) for p in run.rglob('*error*.json')]
 print(json.dumps(result))
 if action=='COLLECT' and exists:
  for p in sorted(run.rglob('*')):
   if not p.is_file():continue
   size=p.stat().st_size
   h=hashlib.sha256()
   with p.open('rb') as f:
    for b in iter(lambda:f.read(1048576),b''):h.update(b)
   item={'event':'FILE','path':str(p.relative_to(run)),'bytes':size,'sha256':h.hexdigest(),'collected':size<=20000000}
   if item['collected']:item['b64']=base64.b64encode(p.read_bytes()).decode()
   print(json.dumps(item))
''' % (REMOTE,action,json.dumps(payload))
def decode_collection(events,destination,required):
 dest=Path(destination);seen=set();missing=[]
 for x in events:
  if x.get('event')!='FILE':continue
  rel=PurePosixPath(x['path']);assert not rel.is_absolute() and '..' not in rel.parts
  assert str(rel) not in seen;seen.add(str(rel))
  if not x['collected']:missing.append(str(rel));continue
  b=base64.b64decode(x['b64']);assert len(b)==x['bytes'] and hashlib.sha256(b).hexdigest()==x['sha256']
  p=dest/str(rel);p.parent.mkdir(parents=True,exist_ok=True)
  if p.exists():assert p.read_bytes()==b,'existing snapshot differs; use a new collection snapshot'
  else:
   with p.open('xb') as f:f.write(b)
 if set(required)-seen or set(required)&set(missing):raise Stop('required files missing/uncollected')
 return {'seen':len(seen),'uncollected':missing}
