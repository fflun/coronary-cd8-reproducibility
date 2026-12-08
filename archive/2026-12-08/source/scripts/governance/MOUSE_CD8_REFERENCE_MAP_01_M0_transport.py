"""M0 scoped transport and immutable receipts. Never run scientific mapping."""
from pathlib import Path
import json,hashlib,subprocess,datetime,time,base64,sys,csv
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/MOUSE_CD8_REFERENCE_MAP_01_v1/run01'
REMOTE='/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1/results/MOUSE_CD8_REFERENCE_MAP_01_v1/run01'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,x):p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
def inputs(stage):
 f=ROOT/'results/tables/MOUSE-CD8-REFERENCE-MAP-01_authorization_freeze_v1.json'
 assert sha(f)=='3be10283d6bdba0530937dabd0a0cfa8da2f7ec65c0636484a2b1fffcf61dd93'
 rows=[]
 for x in json.loads(f.read_text())['inputs']:
  p=ROOT/x['path'];h=sha(p);rows.append(dict(x,actual_sha256=h,actual_bytes=p.stat().st_size,match=h==x['sha256'] and p.stat().st_size==x['bytes']))
 save(RUN/f'input/local_{stage}.json',rows);assert all(x['match'] for x in rows),'FROZEN_INPUT_CONFLICT'
 return rows
def connect(op,probe):
 assert not (RUN/'logs/STOP.json').exists(),'STOP requires user/controller recovery'
 d=RUN/'logs'/op;d.mkdir(parents=True,exist_ok=False)
 for attempt in (1,2):
  a=d/f'attempt{attempt}';a.mkdir();start=time.monotonic()
  cmd=['ssh','-vv','-p','8061','-o','BatchMode=yes','-o','ConnectionAttempts=1','-o','ConnectTimeout=12','-o','StrictHostKeyChecking=yes','-o','UpdateHostKeys=no','t130627@biotrainee.cn','python3','-']
  rec={'start':datetime.datetime.now(datetime.timezone.utc).isoformat(),'argv':cmd,'attempt':attempt}
  with (a/'stdout.jsonl').open('xb') as so,(a/'stderr.log').open('xb') as se:
   try:
    p=subprocess.run(cmd,input=probe.encode(),stdout=so,stderr=se,timeout=180);rec.update(exit_code=p.returncode,timeout=False)
   except subprocess.TimeoutExpired:rec.update(exit_code=None,timeout=True)
  err=(a/'stderr.log').read_text(errors='replace');rec.update(end=datetime.datetime.now(datetime.timezone.utc).isoformat(),elapsed=time.monotonic()-start,stage='exec' if 'Sending command:' in err else 'handshake')
  save(a/'receipt.json',rec)
  for line in (a/'stdout.jsonl').read_text(errors='replace').splitlines():
   try:x=json.loads(line)
   except ValueError:continue
   if x.get('event')=='FILE':
    k=Path(x['path']);assert not k.is_absolute() and '..' not in k.parts
    b=base64.b64decode(x['b64']);assert hashlib.sha256(b).hexdigest()==x['sha256'];dest=RUN/k
    dest.parent.mkdir(parents=True,exist_ok=True)
    if dest.exists():assert dest.read_bytes()==b,'OUTPUT_COLLISION'
    else:dest.write_bytes(b)
   else:print(json.dumps(x),flush=True)
  print(json.dumps(rec),flush=True)
  if rec['exit_code']==0:return
  hard=any(v in err for v in ['IDENTITY_HARD_CONFLICT','Host key verification failed','REMOTE HOST IDENTIFICATION','Permission denied ('])
  if hard or rec['exit_code'] not in (255,None) or attempt==2:
   save(RUN/'logs/STOP.json',rec);raise SystemExit(1)
def common():return "import pathlib,os,socket,json,subprocess,hashlib,base64,time,datetime\nassert socket.gethostname()=='staru06-server' and os.getuid()==1280,'IDENTITY_HARD_CONFLICT'\nrun=pathlib.Path("+repr(REMOTE)+")\n"
def collect():return "\nfor p in sorted(run.rglob('*')):\n if p.is_file() and p.stat().st_size<10000000:\n  b=p.read_bytes();print(json.dumps({'event':'FILE','path':str(p.relative_to(run)),'sha256':hashlib.sha256(b).hexdigest(),'b64':base64.b64encode(b).decode()}),flush=True)\n"
if __name__=='__main__':
 op=sys.argv[1]
 if op=='env':
  RUN.mkdir(parents=True,exist_ok=False);inputs('pre')
  save(RUN/'progress.json',{'active':'M0 complete scope','stage':'ENV_PENDING','query_RDS_reads':0,'reference_RDS_reads':0,'next':'actual remote env toy then reference then package; not reconnect-only'})
  code=(ROOT/'scripts/governance/MOUSE_CD8_REFERENCE_MAP_01_M0_env.R').read_bytes()
  probe=common()+f"""
print(json.dumps({{'event':'run_precheck','exists':run.exists()}}),flush=True)
assert not run.exists(),'REMOTE_RUN_OCCUPIED'
active=[]
for p in pathlib.Path('/proc').iterdir():
 if p.name.isdigit():
  try:
   if p.stat().st_uid==1280 and b'MOUSE_CD8_REFERENCE_MAP_01' in (p/'cmdline').read_bytes():active.append(p.name)
  except (OSError,PermissionError):pass
assert not active, 'RELATED_PROCESS_ACTIVE'
run.mkdir(parents=True);(run/'logs').mkdir();(run/'preflight').mkdir()
s=run/'preflight/M0_env.R';s.write_bytes(base64.b64decode({base64.b64encode(code).decode()!r}))
env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
with (run/'logs/env_stdout.log').open('xb') as so,(run/'logs/env_stderr.log').open('xb') as se:
 p=subprocess.Popen(['/usr/bin/time','-v','/usr/local/bin/Rscript',str(s),str(run)],stdout=so,stderr=se,env=env)
 (run/'logs/env_start.json').write_text(json.dumps({{'pid':p.pid,'start':datetime.datetime.now(datetime.timezone.utc).isoformat(),'query_reads':0,'reference_reads':0}}))
 code=p.wait()
(run/'logs/env_exit.json').write_text(json.dumps({{'pid':p.pid,'exit_code':code,'end':datetime.datetime.now(datetime.timezone.utc).isoformat()}}))
print(json.dumps({{'event':'ENV_EXIT','exit_code':code,'pid':p.pid}}),flush=True)
"""+collect()
  connect('env01',probe)
  rec=json.loads((RUN/'logs/env_exit.json').read_text());assert rec['exit_code']==0,'ENV_RETURN_NO_RDS_READ'
