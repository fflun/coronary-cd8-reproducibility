"""One SSH operation per invocation; stage once, thereafter collect only."""
import base64,json,subprocess,time,datetime,sys,hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_STATE_REFERENCE_01_v1/run01'
mode=sys.argv[1]; assert mode in ['launch','collect']
logs=RUN/'logs'; prior=list(logs.glob('transport*/receipt.json'))
index=len(prior)+2
assert index<=3,'Current connection cycle exhausted; preserve and report'
OUT=logs/('transport%02d'%index);OUT.mkdir(exist_ok=False)
payload={}
if mode=='launch':
 for source,target in [('HUMAN_CD8_STATE_REFERENCE_01_inspect.R','inspect.R'),('HUMAN_CD8_STATE_REFERENCE_01_remote.py','remote.py')]:
  p=ROOT/'scripts/atlas'/source;payload[target]=base64.b64encode(p.read_bytes()).decode()
probe="""
import pathlib,json,base64,subprocess,time,os,hashlib
run=pathlib.Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_STATE_REFERENCE_01_v1/run01')
payload=PAYLOAD
mode=MODE
if mode=='launch':
 assert not run.exists(),'Existing remote run; no duplicate launch'
 (run/'scripts').mkdir(parents=True)
 for name,b in payload.items(): (run/'scripts'/name).write_bytes(base64.b64decode(b))
 with (run/'supervisor.stdout.log').open('xb') as so,(run/'supervisor.stderr.log').open('xb') as se:
  p=subprocess.Popen(['python3',str(run/'scripts/remote.py')],stdout=so,stderr=se,start_new_session=True)
 (run/'launch.json').write_text(json.dumps({'pid':p.pid,'mode':'single detached B worker'}))
 print(json.dumps({'event':'LAUNCHED','pid':p.pid}),flush=True)
 for i in range(90):
  if (run/'B/sealed.json').exists() or (run/'B/supervisor_error.json').exists():break
  time.sleep(1)
else: assert run.exists()
files=[]
for p in sorted(run.rglob('*')):
 if p.is_file():
  assert p.stat().st_size<32*1024**2,'Unexpected large audit sidecar'
  b=p.read_bytes();files.append({'path':str(p.relative_to(run)),'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest(),'base64':base64.b64encode(b).decode()})
print(json.dumps({'event':'COLLECTION','files':files}),flush=True)
""".replace('PAYLOAD',repr(payload)).replace('MODE',repr(mode))
cmd=['ssh','-vvv','-p','8061','-o','BatchMode=yes','-o','ConnectionAttempts=1','-o','ConnectTimeout=12','-o','StrictHostKeyChecking=yes','-o','UpdateHostKeys=no','t130627@biotrainee.cn','python3','-']
t=time.monotonic();rec=dict(start=datetime.datetime.now(datetime.timezone.utc).isoformat(),attempt=index,mode=mode,cmd=cmd)
with (OUT/'stdout.jsonl').open('xb') as so,(OUT/'ssh_protocol.log').open('xb') as se:
 try:
  p=subprocess.run(cmd,input=probe.encode(),stdout=so,stderr=se,timeout=180);rec.update(ssh_exit=p.returncode,timeout=False)
 except subprocess.TimeoutExpired:rec.update(ssh_exit=None,timeout=True)
rec.update(elapsed=time.monotonic()-t,end=datetime.datetime.now(datetime.timezone.utc).isoformat())
(OUT/'receipt.json').write_text(json.dumps(rec,indent=2),encoding='utf-8')
for line in (OUT/'stdout.jsonl').read_text(encoding='utf-8',errors='replace').splitlines():
 try: item=json.loads(line)
 except json.JSONDecodeError:continue
 if item['event']=='COLLECTION':
  dest=OUT/'snapshot';dest.mkdir()
  for x in item['files']:
   b=base64.b64decode(x['base64']);assert hashlib.sha256(b).hexdigest()==x['sha256']
   pp=dest/x['path'];pp.parent.mkdir(parents=True,exist_ok=True);pp.write_bytes(b)
  print(json.dumps({'collected':len(item['files']),'paths':[x['path'] for x in item['files']]}))
 else:print(json.dumps(item))
print(json.dumps(rec))
