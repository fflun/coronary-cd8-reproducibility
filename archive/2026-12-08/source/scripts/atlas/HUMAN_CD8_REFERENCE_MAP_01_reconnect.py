"""Third bounded SSH attempt: read-only original-run inspection, no restart."""
from pathlib import Path
import subprocess,json,time,datetime,base64,hashlib
root=Path(__file__).resolve().parents[2]
out=root/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/logs/ssh03'
out.mkdir(exist_ok=False)
probe=r'''
import pathlib,os,socket,json,hashlib,base64
run=pathlib.Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01')
assert socket.gethostname()=='staru06-server' and os.getuid()==1280
processes=[]
for pid in [2180575,2180576]:
 p=pathlib.Path('/proc')/str(pid)
 row={'pid':pid,'exists':p.exists()}
 if p.exists():
  row.update(status=p.joinpath('status').read_text(),stat=p.joinpath('stat').read_text(),cmdline=p.joinpath('cmdline').read_bytes().replace(b'\0',b' ').decode())
 processes.append(row)
print(json.dumps({'event':'STATUS','host':socket.gethostname(),'processes':processes}),flush=True)
for d in ['logs','environment','preflight','mapping']:
 for p in sorted((run/d).glob('*')):
  if p.is_file() and p.stat().st_size<64000000:
   b=p.read_bytes();print(json.dumps({'event':'FILE','path':str(p.relative_to(run)),'sha256':hashlib.sha256(b).hexdigest(),'b64':base64.b64encode(b).decode()}),flush=True)
print(json.dumps({'event':'INVENTORY','files':[str(p.relative_to(run)) for p in run.glob('*')]}),flush=True)
'''
cmd=['ssh','-vvv','-p','8061','-o','BatchMode=yes','-o','ConnectionAttempts=1','-o','ConnectTimeout=12','-o','StrictHostKeyChecking=yes','-o','UpdateHostKeys=no','t130627@biotrainee.cn','python3','-']
t=time.monotonic();rec={'attempt':3,'start':datetime.datetime.now(datetime.timezone.utc).isoformat(),'argv':cmd,'read_only':True,'restart':False}
with (out/'stdout.jsonl').open('xb') as so,(out/'ssh_protocol.log').open('xb') as se:
 try:
  p=subprocess.run(cmd,input=probe.encode(),stdout=so,stderr=se,timeout=180);rec.update(ssh_exit=p.returncode,timeout=False)
 except subprocess.TimeoutExpired:rec.update(ssh_exit=None,timeout=True)
rec.update(elapsed=time.monotonic()-t,end=datetime.datetime.now(datetime.timezone.utc).isoformat())
(out/'receipt.json').write_text(json.dumps(rec,indent=2))
for line in (out/'stdout.jsonl').read_text(encoding='utf-8').splitlines():
 x=json.loads(line)
 if x['event']=='FILE':
  b=base64.b64decode(x['b64']);assert hashlib.sha256(b).hexdigest()==x['sha256']
  dest=out/'snapshot'/x['path'];dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(b)
 else:print(json.dumps(x))
print(json.dumps(rec))
