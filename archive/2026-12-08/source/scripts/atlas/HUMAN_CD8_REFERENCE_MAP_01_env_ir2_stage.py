from pathlib import Path
import json,hashlib,base64,subprocess,time,datetime
ROOT=Path(__file__).resolve().parents[2];D=ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/env_ir2';OUT=D/'logs/ssh01';OUT.mkdir()
sources={str(p.relative_to(D)):p for p in (D/'sources').iterdir() if p.is_file()}
sources['scripts/audit.R']=ROOT/'scripts/atlas/HUMAN_CD8_REFERENCE_MAP_01_env_ir2_audit.R'
payload={k:{'b64':base64.b64encode(p.read_bytes()).decode(),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for k,p in sources.items()}
probe=r'''
import pathlib,json,os,socket,base64,hashlib,subprocess
run=pathlib.Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01');d=run/'env_ir2'
assert socket.gethostname()=='staru06-server' and os.getuid()==1280
assert not pathlib.Path('/proc/2180576').exists() and not pathlib.Path('/proc/2180575').exists()
assert json.loads((run/'logs/pipeline_exit.json').read_text())['exit']==1
assert json.loads((run/'logs/pipeline_error.json').read_text())['phase']=='environment'
assert not (run/'preflight/read_receipt.json').exists() and not (run/'implementation_and_input_lock.json').exists()
active=[]
for p in pathlib.Path('/proc').glob('[0-9]*'):
 try:
  if p.stat().st_uid!=os.getuid() or int(p.name) in [os.getpid(),os.getppid()]:continue
  cmd=p.joinpath('cmdline').read_bytes().replace(b'\0',b' ').decode()
  if str(run) in cmd:active.append({'pid':int(p.name),'cmd':cmd})
 except (OSError,UnicodeError):pass
assert not active,active
d.mkdir();[(d/n).mkdir() for n in ['sources','scripts','logs','preflight']]
for name,x in PAYLOAD.items():
 b=base64.b64decode(x['b64']);assert hashlib.sha256(b).hexdigest()==x['sha256'];(d/name).write_bytes(b)
(d/'preflight/staged_hashes.json').write_text(json.dumps({k:v['sha256'] for k,v in PAYLOAD.items()}))
with (d/'logs/audit.stdout').open('xb') as so,(d/'logs/audit.stderr').open('xb') as se:
 p=subprocess.run(['/usr/local/bin/Rscript',str(d/'scripts/audit.R'),str(run)],stdout=so,stderr=se,timeout=100)
(d/'logs/audit_exit.json').write_text(json.dumps({'actual_exit':p.returncode,'RDS_reads':0,'old_workers_exited':True,'duplicate_workers':active}))
for folder in ['preflight','logs']:
 for p in (d/folder).glob('*'):
  if p.is_file():
   b=p.read_bytes();print(json.dumps({'path':str(p.relative_to(d)),'sha256':hashlib.sha256(b).hexdigest(),'b64':base64.b64encode(b).decode()}),flush=True)
'''.replace('PAYLOAD',repr(payload))
cmd=['ssh','-vvv','-p','8061','-o','BatchMode=yes','-o','ConnectionAttempts=1','-o','ConnectTimeout=12','-o','StrictHostKeyChecking=yes','-o','UpdateHostKeys=no','t130627@biotrainee.cn','python3','-']
t=time.monotonic();rec={'attempt':1,'cycle':'ENV-IR2','start':datetime.datetime.now(datetime.timezone.utc).isoformat(),'argv':cmd}
with (OUT/'stdout.jsonl').open('xb') as so,(OUT/'ssh_protocol.log').open('xb') as se:
 try:p=subprocess.run(cmd,input=probe.encode(),stdout=so,stderr=se,timeout=180);rec.update(ssh_exit=p.returncode,timeout=False)
 except subprocess.TimeoutExpired:rec.update(ssh_exit=None,timeout=True)
rec.update(elapsed=time.monotonic()-t,end=datetime.datetime.now(datetime.timezone.utc).isoformat());(OUT/'receipt.json').write_text(json.dumps(rec,indent=2))
for line in (OUT/'stdout.jsonl').read_text().splitlines():
 x=json.loads(line);b=base64.b64decode(x['b64']);assert hashlib.sha256(b).hexdigest()==x['sha256'];p=OUT/'snapshot'/x['path'];p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(b)
print(json.dumps(rec))
