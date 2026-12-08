"""IR1 only, strict host, single 30-second retry, persistent stop."""
from pathlib import Path,PurePosixPath
import json,subprocess,time,datetime,base64,hashlib,sys
from MOUSE_CD8_REFERENCE_MAP_01_M0_ir1_local import ROOT,BASE,D,save,sha
REMOTE='/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1/results/MOUSE_CD8_REFERENCE_MAP_01_v1/run01/m0_ir1_01'
OLD='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01'
def common():return "import pathlib,os,socket,json,subprocess,hashlib,base64,time,datetime\nassert socket.gethostname()=='staru06-server' and os.getuid()==1280,'IDENTITY_HARD_CONFLICT'\nrun=pathlib.Path("+repr(REMOTE)+")\n"
def collect():return "\nfor p in sorted(run.rglob('*')):\n if p.is_file() and p.stat().st_size<20000000 and not p.name.endswith('.partial'):\n  b=p.read_bytes();print(json.dumps({'event':'FILE','path':str(p.relative_to(run)),'sha256':hashlib.sha256(b).hexdigest(),'b64':base64.b64encode(b).decode()}),flush=True)\n"
def connect(op,probe):
 assert not (D/'logs/STOP.json').exists(),'IR1_STOP_REQUIRES_AUTHORIZATION'
 d=D/'logs'/op;d.mkdir(parents=True,exist_ok=False)
 for i in (1,2):
  a=d/f'attempt{i}';a.mkdir();cmd=['ssh','-vv','-p','8061','-o','BatchMode=yes','-o','ConnectionAttempts=1','-o','ConnectTimeout=12','-o','StrictHostKeyChecking=yes','-o','UpdateHostKeys=no','t130627@biotrainee.cn','python3','-']
  rec={'attempt':i,'start':datetime.datetime.now(datetime.timezone.utc).isoformat(),'argv':cmd};t=time.monotonic()
  with (a/'stdout.jsonl').open('xb') as so,(a/'stderr.log').open('xb') as se:
   try:p=subprocess.run(cmd,input=probe.encode(),stdout=so,stderr=se,timeout=180);rec.update(exit_code=p.returncode,timeout=False)
   except subprocess.TimeoutExpired:rec.update(exit_code=None,timeout=True)
  err=(a/'stderr.log').read_text(errors='replace');rec.update(end=datetime.datetime.now(datetime.timezone.utc).isoformat(),elapsed=time.monotonic()-t,stage='exec' if 'Sending command:' in err else 'handshake')
  save(a/'receipt.json',rec)
  for line in (a/'stdout.jsonl').read_text(errors='replace').splitlines():
   try:x=json.loads(line)
   except ValueError:continue
   if x.get('event')=='FILE':
    k=PurePosixPath(x['path']);assert not k.is_absolute() and '..' not in k.parts
    b=base64.b64decode(x['b64']);assert hashlib.sha256(b).hexdigest()==x['sha256'];dest=D/str(k);dest.parent.mkdir(parents=True,exist_ok=True)
    if dest.exists():
     if dest.read_bytes()!=b:
      snap=a/'snapshot'/str(k);snap.parent.mkdir(parents=True,exist_ok=True);snap.write_bytes(b)
      print(json.dumps({'event':'CHANGED_REMOTE_FILE_SNAPSHOT','path':str(k)}),flush=True)
    else:dest.write_bytes(b)
   else:print(json.dumps(x),flush=True)
  print(json.dumps(rec),flush=True)
  if rec['exit_code']==0:return
  hard=any(s in err for s in ['IDENTITY_HARD_CONFLICT','Host key verification failed','REMOTE HOST IDENTIFICATION','Permission denied ('])
  if hard or rec['exit_code'] not in (255,None) or i==2:save(D/'logs/STOP.json',rec);raise SystemExit(1)
  start=time.monotonic();time.sleep(30);save(d/'backoff.json',{'required_seconds':30,'elapsed':time.monotonic()-start})
if __name__=='__main__':
 op=sys.argv[1]
 if op=='env':
  source=ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/sources/ProjecTILs_source/ProjecTILs-1159e1778820180fd0233bbfc0d7f296e35bd25f/R/main.R'
  assert sha(source)=='fec5a767354c91ab2ef209b0aa63af734d82ba44cb13e6ff80c96517352ec139'
  rcode=ROOT/'scripts/governance/MOUSE_CD8_REFERENCE_MAP_01_M0_ir1_env.R'
  probe=common()+f'''
parent=run.parent
prior=json.loads((parent/'logs/env_exit.json').read_text());assert prior['exit_code']==1
processes=[]
for pid in (3365737,3365738):
 p=pathlib.Path('/proc')/str(pid);processes.append({{'pid':pid,'exists':p.exists()}})
 assert not p.exists(),'PRIOR_PID_STILL_EXISTS'
assert not run.exists(),'IR1_RUN_OCCUPIED'
run.mkdir();[(run/x).mkdir() for x in ('logs','preflight','sources','input','tables')]
(run/'logs/prior_run_receipt.json').write_text(json.dumps({{'prior_exit':prior,'processes':processes,'host':socket.gethostname(),'uid':os.getuid()}}))
alias=pathlib.Path({OLD!r})/'sources/pinned_main.R';expected='fec5a767354c91ab2ef209b0aa63af734d82ba44cb13e6ff80c96517352ec139'
exists=alias.exists()
if exists:
 b=alias.read_bytes();assert hashlib.sha256(b).hexdigest()==expected,'SOURCE_ALIAS_HASH_CONFLICT'
else:b=base64.b64decode({base64.b64encode(source.read_bytes()).decode()!r})
assert hashlib.sha256(b).hexdigest()==expected
(run/'sources/main.R').write_bytes(b)
(run/'input/source_file_receipt.json').write_text(json.dumps({{'alias_path':str(alias),'alias_exists':exists,'action':'verified_alias_copy' if exists else 'frozen_local_stage','bytes':len(b),'sha256':hashlib.sha256(b).hexdigest()}}))
s=run/'preflight/M0_ir1_env.R';s.write_bytes(base64.b64decode({base64.b64encode(rcode.read_bytes()).decode()!r}))
env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
with (run/'logs/env_stdout.log').open('xb') as so,(run/'logs/env_stderr.log').open('xb') as se:
 p=subprocess.Popen(['/usr/bin/time','-v','/usr/local/bin/Rscript',str(s),str(run)],stdout=so,stderr=se,env=env)
 (run/'logs/env_start.json').write_text(json.dumps({{'pid':p.pid,'start':datetime.datetime.now(datetime.timezone.utc).isoformat(),'query_reads':0,'reference_reads':0}}))
 code=p.wait()
(run/'logs/env_exit.json').write_text(json.dumps({{'pid':p.pid,'exit_code':code,'end':datetime.datetime.now(datetime.timezone.utc).isoformat()}}))
print(json.dumps({{'event':'ENV_EXIT','code':code,'pid':p.pid}}),flush=True)
'''+collect()
  connect('env01',probe)
  assert json.loads((D/'logs/env_exit.json').read_text())['exit_code']==0,'ENV_FAILED_RETURN_NO_RETRY'
