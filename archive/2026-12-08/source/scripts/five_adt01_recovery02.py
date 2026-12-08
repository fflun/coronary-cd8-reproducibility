"""Reuse CD95 SSH/staging pattern; one retry only, no security-setting changes."""
from pathlib import Path
import sys,json,hashlib,base64,subprocess,datetime,time,shutil
R=Path(__file__).resolve().parents[1];W=R/'results/HUMAN_CD8_FIVE_ADT_DESCRIPTIVE_01_v1'
sys.path.insert(0,str(R/'scripts/atlas'));import HUMAN_GSE253903_feasibility_transport as legacy
SSH=legacy.SSH;REMOTE='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_FIVE_ADT_DESCRIPTIVE_01_v1/export01'
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def request(label,payload):
 assert (W/'receipts/RECOVERY02_AUTHORIZATION.json').exists(); assert not (W/'RECOVERY02_CONNECTION_STOP.json').exists(),'Recovery stopped: no further attempt authorized'
 d=W/label;d.mkdir(exist_ok=False)
 for attempt in [1]:
  start=now();timeout=False
  try:p=subprocess.run(SSH,input=payload.encode(),capture_output=True,timeout=55);out,err,rc=p.stdout,p.stderr,p.returncode
  except subprocess.TimeoutExpired as e:out,err,rc=e.stdout or b'',e.stderr or b'',None;timeout=True
  s=err.decode(errors='replace');stage='REMOTE_EXEC' if 'Sending command:' in s else 'AUTH' if 'Authenticated to ' in s else 'TCP' if 'Connection established' in s else 'DNS_OR_TRANSPORT'
  rec={'start':start,'end':now(),'target':'t130627@biotrainee.cn:8061','command':SSH,'payload_sha256':hashlib.sha256(payload.encode()).hexdigest(),'exit_code':rc,'timeout':timeout,'stage':stage,'attempt':attempt}
  (d/f'attempt{attempt}.stdout').write_bytes(out);(d/f'attempt{attempt}.stderr').write_bytes(err);(d/f'attempt{attempt}.json').write_text(json.dumps(rec,indent=2),encoding='utf-8')
  print(json.dumps(rec),flush=True)
  if rc==0:return json.loads(out.decode())
  if stage=='REMOTE_EXEC' and rc not in [None,255]:raise RuntimeError('Remote program error; inspect saved stderr; no automatic scientific rerun')
  hard=any(x in s for x in ['Permission denied','Host key verification failed','REMOTE HOST IDENTIFICATION HAS CHANGED'])
  temporary=timeout or any(x in s.lower() for x in ['could not resolve hostname','connection closed','connection reset','connection timed out','maxstartups'])
  if hard or not temporary or attempt==1:
   (W/'RECOVERY02_CONNECTION_STOP.json').write_text(json.dumps(rec,indent=2),encoding='utf-8');raise RuntimeError('Connection/transport stopped; user check required')
  # A launched operation with uncertain completion must not be resent.
  if stage=='REMOTE_EXEC':
   (W/'CONNECTION_UNCERTAIN.json').write_text(json.dumps(rec,indent=2),encoding='utf-8');raise RuntimeError('Uncertain remote outcome; inspect existing run before any relaunch')
  print('FIRST_TEMPORARY_FAILURE_WAIT_60_SECONDS_ONE_RETRY_ONLY',flush=True);time.sleep(60)
def collect(z):
 for x in z.get('files',[]):
  b=base64.b64decode(x['data']);assert hashlib.sha256(b).hexdigest()==x['sha256'];p=W/'adt'/x['name']
  if p.exists() and p.read_bytes()!=b:shutil.copyfile(p,p.with_name(p.name+'.snapshot'+str(len(list((W/'adt').glob(p.name+'.snapshot*')))+1)))
  p.write_bytes(b)
mode=sys.argv[1]
if mode=='prepare':
 files={}
 for name,p in [('targets.csv',W/'inputs/ADT_TARGET_UNION.csv'),('config.json',W/'inputs/RUN_CONFIG.json'),('export.R',R/'scripts/five_adt01_export.R'),('preflight.R',R/'scripts/five_adt01_preflight.R')]:
  b=p.read_bytes();files[name]={'data':base64.b64encode(b).decode(),'sha256':hashlib.sha256(b).hexdigest()}
 payload='rootpath='+repr(REMOTE)+'\nfiles='+repr(files)+'\n'+r'''
from pathlib import Path
import json,base64,hashlib,subprocess,os
w=Path(rootpath);assert not w.exists(),'Existing run: inspect, do not overwrite';w.mkdir(parents=True)
for n,v in files.items():
 b=base64.b64decode(v['data']);assert hashlib.sha256(b).hexdigest()==v['sha256'];(w/n).write_bytes(b)
env=os.environ.copy();env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
p=subprocess.run(['/usr/local/bin/Rscript',str(w/'preflight.R'),str(w)],capture_output=True,env=env,timeout=40)
(w/'preflight.stdout').write_bytes(p.stdout);(w/'preflight.stderr').write_bytes(p.stderr)
r={'preflight_exit':p.returncode,'load':os.getloadavg(),'memory':Path('/proc/meminfo').read_text(),'source_exists':Path(json.loads((w/'config.json').read_text())['ADT_source']).is_file(),'files':[]}
for n in ['ENVIRONMENT_PREFLIGHT.json','preflight.stdout','preflight.stderr']:
 f=w/n
 if f.exists():
  b=f.read_bytes();r['files'].append(dict(name=n,data=base64.b64encode(b).decode(),sha256=hashlib.sha256(b).hexdigest()))
print(json.dumps(r))
'''
 z=request('recovery02_prepare',payload);collect(z);(W/'receipts/REMOTE_PREFLIGHT.json').write_text(json.dumps({k:v for k,v in z.items() if k!='files'},indent=2),encoding='utf-8');assert z['preflight_exit']==0 and z['source_exists'];print('REMOTE_PREFLIGHT_PASS')
elif mode=='repair_preflight':
 b=(R/'scripts/five_adt01_preflight.R').read_bytes()
 payload='rootpath='+repr(REMOTE)+'\nfixed='+repr(base64.b64encode(b).decode())+'\n'+r'''
from pathlib import Path
import json,base64,hashlib,subprocess,os,shutil
w=Path(rootpath);assert w.exists();assert not (w/'launch.json').exists();assert not (w/'ENVIRONMENT_PREFLIGHT.json').exists()
for n in ['preflight.R','preflight.stdout','preflight.stderr']:
 p=w/n;backup=w/(n+'.failed01');assert not backup.exists();shutil.copyfile(p,backup)
(w/'preflight.R').write_bytes(base64.b64decode(fixed))
env=os.environ.copy();env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
p=subprocess.run(['/usr/local/bin/Rscript',str(w/'preflight.R'),str(w)],capture_output=True,env=env,timeout=40)
(w/'preflight.stdout').write_bytes(p.stdout);(w/'preflight.stderr').write_bytes(p.stderr)
r={'preflight_exit':p.returncode,'source_exists':Path(json.loads((w/'config.json').read_text())['ADT_source']).is_file(),'load':os.getloadavg(),'files':[]}
for n in ['ENVIRONMENT_PREFLIGHT.json','preflight.stdout','preflight.stderr']:
 f=w/n
 if f.exists():
  data=f.read_bytes();r['files'].append(dict(name=n,data=base64.b64encode(data).decode(),sha256=hashlib.sha256(data).hexdigest()))
print(json.dumps(r))
'''
 z=request('recovery02_preflight_fix01',payload);collect(z);(W/'receipts/REMOTE_PREFLIGHT_FIXED01.json').write_text(json.dumps({k:v for k,v in z.items() if k!='files'},indent=2),encoding='utf-8');assert z['preflight_exit']==0 and z['source_exists'];print('REMOTE_PREFLIGHT_PASS_AFTER_SYNTHETIC_INDEX_FIX')
elif mode=='launch':
 assert json.loads((W/'adt/ENVIRONMENT_PREFLIGHT.json').read_text())['status']=='PASS'
 payload='rootpath='+repr(REMOTE)+'\n'+r'''
from pathlib import Path
import json,subprocess,os,time
w=Path(rootpath);assert json.loads((w/'ENVIRONMENT_PREFLIGHT.json').read_text())['status']=='PASS';assert not (w/'launch.json').exists(),'Existing launch; inspect only'
code="from pathlib import Path\nimport os,subprocess,json,time\nw=Path(__file__).resolve().parent\nenv=os.environ.copy();env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')\nwith (w/'stdout.txt').open('wb') as o,(w/'stderr.txt').open('wb') as e:\n p=subprocess.Popen(['/usr/local/bin/Rscript',str(w/'export.R'),str(w)],stdout=o,stderr=e,env=env)\n (w/'pid.json').write_text(json.dumps(dict(pid=p.pid,time=time.time())))\n rc=p.wait()\n(w/'exit.json').write_text(json.dumps(dict(exit=rc,time=time.time())))\n"
(w/'supervisor.py').write_text(code)
with (w/'supervisor.stdout').open('xb') as o,(w/'supervisor.stderr').open('xb') as e:p=subprocess.Popen(['python3',str(w/'supervisor.py')],stdout=o,stderr=e,start_new_session=True,cwd=w)
r=dict(status='LAUNCHED',supervisor_pid=p.pid,time=time.time(),remote=str(w));(w/'launch.json').write_text(json.dumps(r));print(json.dumps(r))
'''
 z=request('recovery02_launch',payload);(W/'receipts/REMOTE_LAUNCH.json').write_text(json.dumps(z,indent=2),encoding='utf-8');print(z)
elif mode=='status':
 payload='rootpath='+repr(REMOTE)+'\n'+r'''
from pathlib import Path
import json,base64,hashlib
w=Path(rootpath);r={'exists':w.exists(),'files':[]}
for n in ['ENVIRONMENT_PREFLIGHT.json','EXPORT_STARTED.json','COMPLETE.json','FIVE_ADT_EXACT_UNION.csv','pid.json','exit.json','launch.json','stdout.txt','stderr.txt','supervisor.stderr']:
 p=w/n
 if p.is_file():
  if n=='FIVE_ADT_EXACT_UNION.csv' and not (w/'COMPLETE.json').exists():continue
  b=p.read_bytes();r['files'].append(dict(name=n,data=base64.b64encode(b).decode(),sha256=hashlib.sha256(b).hexdigest()))
print(json.dumps(r))
'''
 n=3+len(list(W.glob('ssh*_status')));z=request(f'recovery02_status_{len(list(W.glob("recovery02_status_*")))+1:02d}',payload);collect(z);(W/'receipts'/f'RECOVERY02_STATUS_{len(list(W.glob("recovery02_status_*"))):02d}.json').write_text(json.dumps({'exists':z['exists'],'files':[x['name'] for x in z['files']]},indent=2),encoding='utf-8');print({'exists':z['exists'],'files':[x['name'] for x in z['files']],'complete':(W/'adt/COMPLETE.json').exists()})
else:raise ValueError(mode)
shutil.copyfile(Path(__file__),W/'code'/Path(__file__).name)
