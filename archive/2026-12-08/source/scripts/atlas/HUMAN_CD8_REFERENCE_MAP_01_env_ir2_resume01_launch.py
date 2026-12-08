from pathlib import Path
import json,hashlib,base64,difflib
from HUMAN_CD8_REFERENCE_MAP_01_env_ir2_resume01_transport import run_operation,valid_key
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01';D=RUN/'env_ir2/resume01'
assert json.loads((D/'fixture/receipt.json').read_text())['producer_transport_consumer_pass']
driver=ROOT/'scripts/atlas/HUMAN_CD8_REFERENCE_MAP_01_env_ir2_resume01_driver.R'
(D/'scripts/driver.R').write_bytes(driver.read_bytes())
old=(ROOT/'scripts/atlas/HUMAN_CD8_REFERENCE_MAP_01_supervise.py').read_text(encoding='utf-8')
sup=old.replace("LOG=RUN/'logs'","LOG=RUN/'env_ir2/resume01/logs'").replace("RUN/'scripts/pipeline.R'","RUN/'env_ir2/resume01/scripts/driver.R'")
(D/'scripts/supervise.py').write_text(sup,encoding='utf-8')
(D/'preflight/supervisor.diff').write_text(''.join(difflib.unified_diff(old.splitlines(True),sup.splitlines(True))),encoding='utf-8')
files=list((D/'scripts').glob('*'))+list((D/'preflight').glob('*'))+list((D/'fixture').rglob('*'))
payload={p.relative_to(D).as_posix():{'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'b64':base64.b64encode(p.read_bytes()).decode()} for p in files if p.is_file()}
assert all(valid_key(k) for k in payload)
probe=r'''
import pathlib,os,socket,json,hashlib,base64,subprocess,time
run=pathlib.Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01');parent=run/'env_ir2';d=parent/'resume01'
assert socket.gethostname()=='staru06-server' and os.getuid()==1280
assert not pathlib.Path('/proc/2180575').exists() and not pathlib.Path('/proc/2180576').exists()
assert not (run/'input/read_receipt.json').exists() and not (run/'input/query_read_receipt.json').exists() and not (run/'implementation_and_input_lock.json').exists()
assert not list((run/'mapping').glob('*'))
active=[]
for p in pathlib.Path('/proc').glob('[0-9]*'):
 try:
  if p.stat().st_uid!=os.getuid() or int(p.name) in [os.getpid(),os.getppid()]:continue
  cmd=p.joinpath('cmdline').read_bytes().replace(b'\0',b' ').decode()
  if str(run) in cmd:active.append({'pid':int(p.name),'cmd':cmd})
 except (OSError,UnicodeError):pass
assert not active,active
d.mkdir(exist_ok=True)
assert not (d/'launch.json').exists(),'Already launched: query existing job; never launch twice'
for name,x in PAYLOAD.items():
 k=pathlib.PurePosixPath(name);assert '\\' not in name and not k.is_absolute() and '..' not in k.parts
 b=base64.b64decode(x['b64']);assert hashlib.sha256(b).hexdigest()==x['sha256'];p=d/name;p.parent.mkdir(parents=True,exist_ok=True)
 if p.exists():assert hashlib.sha256(p.read_bytes()).hexdigest()==x['sha256']
 else:p.write_bytes(b)
(d/'logs').mkdir(exist_ok=True)
fixes=[]
for old,h in json.loads((parent/'preflight/staged_hashes.json').read_text()).items():
 if '\\' not in old:continue
 p=parent/old;b=p.read_bytes();assert hashlib.sha256(b).hexdigest()==h
 key=old.replace('\\','/');dest=parent/key
 if dest.exists():assert hashlib.sha256(dest.read_bytes()).hexdigest()==h
 else:dest.write_bytes(b)
 fixes.append({'old':old,'consumer_path':key,'sha256':h,'old_preserved':True})
(d/'preflight/path_repair.json').write_text(json.dumps(fixes))
manifest=json.loads((parent/'sources/package_manifest.json').read_text())
for x in manifest:
 p=parent/'sources'/(x['package']+'_'+x['version']+'.tar.gz');assert hashlib.sha256(p.read_bytes()).hexdigest()==x['sha256']
(d/'preflight/launch_lock.json').write_text(json.dumps({'scripts':{k:v['sha256'] for k,v in PAYLOAD.items()},'old_workers_exited':True,'duplicate_workers':active,'RDS_reads_before':0,'path_manifest_consumer_pass':True}))
with (d/'logs/supervisor.stdout').open('xb') as so,(d/'logs/supervisor.stderr').open('xb') as se:
 p=subprocess.Popen(['python3',str(d/'scripts/supervise.py'),str(run)],stdout=so,stderr=se,start_new_session=True)
(d/'launch.json').write_text(json.dumps({'supervisor_pid':p.pid}));print(json.dumps({'event':'LAUNCHED','supervisor_pid':p.pid}),flush=True)
for i in range(55):
 if (d/'logs/pipeline_exit.json').exists():break
 time.sleep(1)
for folder in ['preflight','logs']:
 for p in (d/folder).glob('*'):
  if p.is_file() and p.stat().st_size<16000000:
   b=p.read_bytes();print(json.dumps({'event':'FILE','path':str(p.relative_to(d)),'sha256':hashlib.sha256(b).hexdigest(),'b64':base64.b64encode(b).decode()}),flush=True)
'''.replace('PAYLOAD',repr(payload))
(D/'scripts/launch_remote.py').write_text(probe,encoding='utf-8')
run_operation('launch01',probe)
