"""User-authorized reconnect only; no scientific execution or object reads."""
from pathlib import Path
import datetime,json,subprocess,time

ROOT=Path(__file__).resolve().parents[2]
stamp=datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')
out=ROOT/'logs'/'readonly_reconnect'/stamp
out.mkdir(parents=True,exist_ok=False)
probe=r'''
import os,socket,json,pathlib
host=socket.gethostname();uid=os.getuid()
print(json.dumps({'event':'identity','host':host,'uid':uid}),flush=True)
assert host=='staru06-server' and uid==1280,'IDENTITY_HARD_CONFLICT'
run=pathlib.Path('/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1/results/MOUSE_CD8_REFERENCE_MAP_01_v1/run01')
files=[]
if run.exists():
 for p in run.rglob('*'):
  if p.is_file():files.append({'path':str(p.relative_to(run)),'bytes':p.stat().st_size})
print(json.dumps({'event':'run_inventory','path':str(run),'exists':run.exists(),'files':files}),flush=True)
processes=[]
for p in pathlib.Path('/proc').iterdir():
 if not p.name.isdigit():continue
 try:
  if p.stat().st_uid!=uid:continue
  cmd=(p/'cmdline').read_bytes().replace(b'\0',b' ').decode(errors='replace')
  if 'MOUSE_CD8_REFERENCE_MAP' not in cmd and 'MOUSE-CD8-REFERENCE-MAP' not in cmd:continue
  s=(p/'status').read_text(); fields={x.split(':',1)[0]:x.split(':',1)[1].strip() for x in s.splitlines() if ':' in x}
  processes.append({'pid':int(p.name),'name':fields.get('Name'),'state':fields.get('State'),'rss':fields.get('VmRSS'),'cpu_ticks':(p/'stat').read_text().split()[13:15]})
 except (FileNotFoundError,ProcessLookupError,PermissionError):pass
print(json.dumps({'event':'related_processes','processes':processes,'loadavg':os.getloadavg(),'restart':False,'RDS_reads':0}),flush=True)
'''
cmd=['ssh','-vv','-p','8061','-o','BatchMode=yes','-o','ConnectionAttempts=1','-o','ConnectTimeout=12','-o','StrictHostKeyChecking=yes','-o','UpdateHostKeys=no','t130627@biotrainee.cn','python3','-']
for attempt in (1,2):
 a=out/f'attempt{attempt}';a.mkdir()
 rec={'attempt':attempt,'start':datetime.datetime.now(datetime.timezone.utc).isoformat(),'argv':cmd,'read_only':True,'restart':False}
 t=time.monotonic()
 with (a/'stdout.jsonl').open('xb') as so,(a/'stderr.log').open('xb') as se:
  try:
   p=subprocess.run(cmd,input=probe.encode(),stdout=so,stderr=se,timeout=35)
   rec.update(exit_code=p.returncode,timeout=False)
  except subprocess.TimeoutExpired:rec.update(exit_code=None,timeout=True)
 rec.update(end=datetime.datetime.now(datetime.timezone.utc).isoformat(),elapsed_seconds=time.monotonic()-t)
 err=(a/'stderr.log').read_text(errors='replace')
 rec['stage']='remote_exec' if 'Sending command:' in err else ('authentication' if 'Authentications that can continue' in err else 'connection_handshake')
 hard=any(x in err for x in ['REMOTE HOST IDENTIFICATION HAS CHANGED','Host key verification failed','Permission denied (']) or 'IDENTITY_HARD_CONFLICT' in err
 rec['hard_conflict']=hard
 (a/'receipt.json').write_text(json.dumps(rec,indent=2),encoding='utf-8')
 print(json.dumps(rec),flush=True)
 print((a/'stdout.jsonl').read_text(errors='replace'),flush=True)
 if rec['exit_code']==0:
  print('RECONNECTED '+str(out),flush=True);break
 if hard or rec['exit_code'] not in (255,None) or attempt==2:
  (out/'STOP.json').write_text(json.dumps(rec,indent=2),encoding='utf-8')
  print('STOP '+str(out),flush=True);raise SystemExit(1)
