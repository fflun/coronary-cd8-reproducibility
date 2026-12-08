"""Third connection in existing cycle; verified official body transfer, one body read."""
import base64,json,subprocess,time,datetime,hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_STATE_REFERENCE_01_v1/run01'
OUT=RUN/'logs/transport03';OUT.mkdir(exist_ok=False)
body=ROOT/'data/references/HUMAN_CD8_STATE_REFERENCE_01_v1/R1/CD8T_human_ref_v1.rds'
expected='03516ffdb30b6a217cae28e7988be433169731b2e1169f610bbe12b8384aee99'
assert body.stat().st_size==257797783 and hashlib.sha256(body.read_bytes()).hexdigest()==expected
inspector=base64.b64encode((ROOT/'scripts/atlas/HUMAN_CD8_STATE_REFERENCE_01_inspect_v2.R').read_bytes()).decode()
remote=r'''
import sys,pathlib,json,hashlib,base64,subprocess,time,os
run=pathlib.Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_STATE_REFERENCE_01_v1/run01')
assert json.loads((run/'B/toy/toy_receipt.json').read_text())['status']=='PASS'
assert not (run/'B/body').exists()
rec=run/'B/recovery01';rec.mkdir()
cache=pathlib.Path('/home/data/t130627/coronary_Tcell/atlas/data/references/HUMAN_CD8_STATE_REFERENCE_01_v1/R1')
partial=cache/'CD8T_human_ref_v1.rds.transfer01.partial';final=cache/'CD8T_human_ref_v1.rds';assert not final.exists()
h=hashlib.sha256();m=hashlib.md5();n=0
with partial.open('xb') as f:
 while True:
  b=sys.stdin.buffer.read(1048576)
  if not b:break
  f.write(b);h.update(b);m.update(b);n+=len(b)
receipt={'bytes':n,'sha256':h.hexdigest(),'md5':m.hexdigest(),'method':'exact official download transferred from local; not another public download'}
(rec/'transfer_receipt.json').write_text(json.dumps(receipt))
assert n==257797783 and h.hexdigest()=='03516ffdb30b6a217cae28e7988be433169731b2e1169f610bbe12b8384aee99' and m.hexdigest()=='524d9a554241f18ad3bb976c88c6a179'
partial.rename(final)
(rec/'inspect_v2.R').write_bytes(base64.b64decode('INSPECTOR'))
worker="""import sys,pathlib,json,hashlib,subprocess,time,os
run=pathlib.Path('RUNPATH');rec=run/'B/recovery01';body=pathlib.Path('BODYPATH')
sys.path.insert(0,str(run/'scripts'))
import remote
remote.OUT=rec
# Same inspected rrun but independent recovery writer and versioned inspector.
src=(run/'scripts/remote.py').read_text().replace("RUN/'scripts/inspect.R'","OUT/'inspect_v2.R'")
ns={'__name__':'recovery_support'};exec(compile(src,'remote_recovery_adapter','exec'),ns);ns['OUT']=rec
try:
 ns['save'](rec/'reference_pre.json',ns['hashes'](body))
 ns['rrun']('body',body)
 ns['save'](rec/'reference_post.json',ns['hashes'](body))
 assert json.loads((rec/'reference_pre.json').read_text())==json.loads((rec/'reference_post.json').read_text())
 ns['save'](rec/'sealed.json',{'status':'REFERENCE_BODY_AUDIT_COMPLETE','reference_reads':1,'project_reads':0,'pre_post_equal':True})
except Exception as e:
 import traceback
 ns['save'](rec/'recovery_error.json',{'error':repr(e),'traceback':traceback.format_exc()});sys.exit(1)
""".replace('RUNPATH',str(run)).replace('BODYPATH',str(final))
(rec/'worker.py').write_text(worker)
with (rec/'worker.stdout.log').open('xb') as so,(rec/'worker.stderr.log').open('xb') as se:
 p=subprocess.Popen(['python3',str(rec/'worker.py')],stdout=so,stderr=se,start_new_session=True)
(rec/'launch.json').write_text(json.dumps({'pid':p.pid,'body_reads_before':0}))
print(json.dumps({'event':'LAUNCHED','pid':p.pid}),flush=True)
for i in range(70):
 if (rec/'sealed.json').exists() or (rec/'recovery_error.json').exists():break
 time.sleep(1)
files=[]
for x in rec.rglob('*'):
 if x.is_file():
  b=x.read_bytes();files.append({'path':str(x.relative_to(rec)),'sha256':hashlib.sha256(b).hexdigest(),'base64':base64.b64encode(b).decode()})
print(json.dumps({'event':'COLLECTION','files':files}),flush=True)
'''.replace('INSPECTOR',inspector)
# Script encoded in argv; stdin is only the exact already-verified public RDS bytes.
code=base64.b64encode(remote.encode()).decode()
command='python3 -c "import base64;exec(base64.b64decode(\''+code+'\'))"'
argv=['ssh','-vvv','-p','8061','-o','BatchMode=yes','-o','ConnectionAttempts=1','-o','ConnectTimeout=12','-o','StrictHostKeyChecking=yes','-o','UpdateHostKeys=no','t130627@biotrainee.cn',command]
start=time.monotonic();receipt={'attempt':3,'start':datetime.datetime.now(datetime.timezone.utc).isoformat(),'mode':'verified body transfer and once-read','project_data_upload':False}
with body.open('rb') as inp,(OUT/'stdout.jsonl').open('xb') as so,(OUT/'ssh_protocol.log').open('xb') as se:
 try:
  p=subprocess.run(argv,stdin=inp,stdout=so,stderr=se,timeout=180);receipt.update(ssh_exit=p.returncode,timeout=False)
 except subprocess.TimeoutExpired:receipt.update(ssh_exit=None,timeout=True)
receipt.update(elapsed=time.monotonic()-start,end=datetime.datetime.now(datetime.timezone.utc).isoformat())
(OUT/'receipt.json').write_text(json.dumps(receipt,indent=2))
for line in (OUT/'stdout.jsonl').read_text(encoding='utf-8',errors='replace').splitlines():
 try:x=json.loads(line)
 except json.JSONDecodeError:continue
 if x['event']=='COLLECTION':
  dest=OUT/'snapshot';dest.mkdir()
  for item in x['files']:
   b=base64.b64decode(item['base64']);assert hashlib.sha256(b).hexdigest()==item['sha256'];p=dest/item['path'];p.parent.mkdir(exist_ok=True,parents=True);p.write_bytes(b)
  print(json.dumps({'collected':len(x['files']),'paths':[z['path'] for z in x['files']]}))
 else:print(json.dumps(x))
print(json.dumps(receipt))
