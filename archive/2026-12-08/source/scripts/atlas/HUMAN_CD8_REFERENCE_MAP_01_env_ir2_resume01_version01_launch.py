from pathlib import Path
import json,hashlib,base64,difflib
from HUMAN_CD8_REFERENCE_MAP_01_env_ir2_resume01_transport import run_operation,valid_key
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01';P=RUN/'env_ir2/resume01';D=P/'version01'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
fr=json.loads((ROOT/'results/tables/HUMAN-CD8-REFERENCE-MAP-01_resume01_version01_freeze_v1.json').read_text())
for x in [fr['taskbook']]+fr['evidence']:
 p=ROOT/x['path'];assert sha(p)==x['sha256'] and p.stat().st_size==x['bytes']
D.mkdir()
for n in ['scripts','logs','preflight']:(D/n).mkdir()
(D/'preflight/input_pre.json').write_text(json.dumps(fr,indent=2))
(D/'scripts/audit.R').write_bytes((ROOT/'scripts/atlas/HUMAN_CD8_REFERENCE_MAP_01_env_ir2_resume01_version01_audit.R').read_bytes())
for n in ['driver.R','science.R','supervise.py']:
 old=(P/'dcf01/scripts'/n).read_text(encoding='utf-8');new=old.replace('env_ir2/resume01/dcf01','env_ir2/resume01/version01')
 if n=='driver.R':new=new.replace("stopifnot(as.character(packageVersion(pkg))==m[[pkg]]$version)","stopifnot(packageDescription(pkg)$Package==pkg,version_ok(packageDescription(pkg)$Version,as.character(packageVersion(pkg)),m[[pkg]]$version),startsWith(find.package(pkg),lib))")
 (D/'scripts'/n).write_text(new,encoding='utf-8');(D/'preflight'/f'{n}.diff').write_text(''.join(difflib.unified_diff(old.splitlines(True),new.splitlines(True))),encoding='utf-8')
payload={p.relative_to(D).as_posix():{'b64':base64.b64encode(p.read_bytes()).decode(),'sha256':sha(p)} for p in list((D/'scripts').glob('*'))+list((D/'preflight').glob('*'))};assert all(valid_key(k) for k in payload)
probe=r'''
import pathlib,json,hashlib,base64,subprocess,time,os,socket
run=pathlib.Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01');prior=run/'env_ir2/resume01/dcf01';d=run/'env_ir2/resume01/version01'
assert socket.gethostname()=='staru06-server' and os.getuid()==1280
assert not pathlib.Path('/proc/2472482').exists() and not pathlib.Path('/proc/2472481').exists()
assert json.loads((prior/'logs/pipeline_exit.json').read_text())['exit']==1
assert not (run/'input/read_receipt.json').exists() and not (run/'input/query_read_receipt.json').exists() and not list((run/'mapping').glob('*'))
d.mkdir(exist_ok=True);assert not (d/'launch.json').exists()
for name,x in PAYLOAD.items():
 k=pathlib.PurePosixPath(name);assert '\\' not in name and not k.is_absolute() and '..' not in k.parts
 b=base64.b64decode(x['b64']);assert hashlib.sha256(b).hexdigest()==x['sha256'];p=d/name;p.parent.mkdir(parents=True,exist_ok=True)
 if p.exists():assert hashlib.sha256(p.read_bytes()).hexdigest()==x['sha256']
 else:p.write_bytes(b)
(d/'logs').mkdir(exist_ok=True)
(d/'preflight/implementation_lock.json').write_text(json.dumps({k:v['sha256'] for k,v in PAYLOAD.items()}))
with (d/'logs/supervisor.stdout').open('xb') as so,(d/'logs/supervisor.stderr').open('xb') as se:
 p=subprocess.Popen(['python3',str(d/'scripts/supervise.py'),str(run)],stdout=so,stderr=se,start_new_session=True)
(d/'launch.json').write_text(json.dumps({'supervisor_pid':p.pid}));print(json.dumps({'event':'LAUNCHED','supervisor_pid':p.pid}),flush=True)
for i in range(55):
 if (d/'logs/pipeline_exit.json').exists():break
 time.sleep(1)
for folder in ['preflight','logs']:
 for p in (d/folder).glob('*'):
  if p.is_file() and p.stat().st_size<16000000:
   b=p.read_bytes();print(json.dumps({'event':'FILE','path':'version01/'+str(p.relative_to(d)),'sha256':hashlib.sha256(b).hexdigest(),'b64':base64.b64encode(b).decode()}),flush=True)
'''.replace('PAYLOAD',repr(payload))
(D/'scripts/launch_remote.py').write_text(probe,encoding='utf-8');run_operation('version01_launch',probe)
