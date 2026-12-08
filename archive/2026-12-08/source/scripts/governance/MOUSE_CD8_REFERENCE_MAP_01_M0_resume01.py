"""Explicit user recovery 2026-09-12; preserves original STOP and artifacts."""
from MOUSE_CD8_REFERENCE_MAP_01_M0_transport import ROOT,RUN,REMOTE,save,sha,inputs,common,collect
import json,subprocess,time,datetime,base64,sys
D=RUN/'resume01'
def connect(op,probe,timeout=180):
 assert not (D/'STOP.json').exists(),'RESUME01_STOP_REQUIRES_AUTHORIZATION'
 out=D/'logs'/op;out.mkdir(parents=True,exist_ok=False)
 for i in (1,2):
  a=out/f'attempt{i}';a.mkdir();cmd=['ssh','-vv','-p','8061','-o','BatchMode=yes','-o','ConnectionAttempts=1','-o','ConnectTimeout=12','-o','StrictHostKeyChecking=yes','-o','UpdateHostKeys=no','t130627@biotrainee.cn','python3','-']
  rec={'start':datetime.datetime.now(datetime.timezone.utc).isoformat(),'attempt':i,'argv':cmd};t=time.monotonic()
  with (a/'stdout.jsonl').open('xb') as so,(a/'stderr.log').open('xb') as se:
   try:p=subprocess.run(cmd,input=probe.encode(),stdout=so,stderr=se,timeout=timeout);rec.update(exit_code=p.returncode,timeout=False)
   except subprocess.TimeoutExpired:rec.update(exit_code=None,timeout=True)
  err=(a/'stderr.log').read_text(errors='replace');rec.update(end=datetime.datetime.now(datetime.timezone.utc).isoformat(),elapsed=time.monotonic()-t,stage='exec' if 'Sending command:' in err else 'handshake')
  save(a/'receipt.json',rec)
  for line in (a/'stdout.jsonl').read_text(errors='replace').splitlines():
   try:x=json.loads(line)
   except ValueError:continue
   if x.get('event')=='FILE':
    from pathlib import PurePosixPath
    k=PurePosixPath(x['path']);assert not k.is_absolute() and '..' not in k.parts
    b=base64.b64decode(x['b64']);import hashlib
    assert hashlib.sha256(b).hexdigest()==x['sha256'];dest=RUN/str(k);dest.parent.mkdir(parents=True,exist_ok=True)
    if dest.exists():assert dest.read_bytes()==b,'OUTPUT_COLLISION'
    else:dest.write_bytes(b)
   else:print(json.dumps(x),flush=True)
  print(json.dumps(rec),flush=True)
  if rec['exit_code']==0:return
  hard=any(v in err for v in ['IDENTITY_HARD_CONFLICT','Host key verification failed','REMOTE HOST IDENTIFICATION','Permission denied ('])
  if hard or rec['exit_code'] not in (255,None) or i==2:
   save(D/'STOP.json',rec);raise SystemExit(1)
  time.sleep(10)
if __name__=='__main__':
 op=sys.argv[1]
 if op=='env':
  D.mkdir(exist_ok=False);inputs('resume01_pre')
  save(D/'authorization.json',{'user':'可以开始任务，网络已恢复。','scope':'resume original full M0 only','previous_STOP_preserved':True,'time':datetime.datetime.now(datetime.timezone.utc).isoformat()})
  code=(ROOT/'scripts/governance/MOUSE_CD8_REFERENCE_MAP_01_M0_env.R').read_bytes()
  probe=common()+f'''
print(json.dumps({{'event':'run_precheck','exists':run.exists()}}),flush=True)
assert not run.exists(),'REMOTE_RUN_OCCUPIED_REQUIRE_INSPECTION'
active=[]
for p in pathlib.Path('/proc').iterdir():
 if p.name.isdigit():
  try:
   if p.stat().st_uid==1280 and b'MOUSE_CD8_REFERENCE_MAP_01' in (p/'cmdline').read_bytes():active.append(p.name)
  except OSError:pass
assert not active,'RELATED_PROCESS_ACTIVE'
run.mkdir(parents=True);(run/'logs').mkdir();(run/'preflight').mkdir()
s=run/'preflight/M0_env.R';s.write_bytes(base64.b64decode({base64.b64encode(code).decode()!r}))
env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
with (run/'logs/env_stdout.log').open('xb') as so,(run/'logs/env_stderr.log').open('xb') as se:
 p=subprocess.Popen(['/usr/bin/time','-v','/usr/local/bin/Rscript',str(s),str(run)],stdout=so,stderr=se,env=env)
 (run/'logs/env_start.json').write_text(json.dumps({{'pid':p.pid,'start':datetime.datetime.now(datetime.timezone.utc).isoformat(),'RDS_reads':0}}))
 code=p.wait()
(run/'logs/env_exit.json').write_text(json.dumps({{'pid':p.pid,'exit_code':code,'end':datetime.datetime.now(datetime.timezone.utc).isoformat()}}))
print(json.dumps({{'event':'ENV_EXIT','exit_code':code,'pid':p.pid}}),flush=True)
'''+collect()
  connect('env',probe)
  rec=json.loads((RUN/'logs/env_exit.json').read_text());assert rec['exit_code']==0,'ENV_RETURN_NO_RDS_READ'
