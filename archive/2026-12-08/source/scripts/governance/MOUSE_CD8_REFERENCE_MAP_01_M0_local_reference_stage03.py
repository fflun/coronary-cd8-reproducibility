"""User-downloaded fixed reference: stream upload, hash, unchanged M0 schema."""
from pathlib import Path
import ast,base64,json,subprocess,sys,threading,zlib,time
import MOUSE_CD8_REFERENCE_MAP_01_M0_fixed_reference_resume02_remote as m
ROOT=Path(__file__).resolve().parents[2];D=ROOT/'results/MOUSE_CD8_REFERENCE_MAP_01_v1/run01/m0_local_reference_stage03'
SOURCE=Path('C:/Users/CYZ20/Downloads/ref_TILAtlas_mouse_v1.rds')
SHA='545f070648425fc40ac056f4f625ebffff440301f585ab3463447aed082cee03'
REMOTE='/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1/results/MOUSE_CD8_REFERENCE_MAP_01_v1/run01/m0_local_reference_stage03'
def row(p):return {'path':str(p),'bytes':p.stat().st_size,'sha256':m.digest(p)}
def main():
 D.mkdir(exist_ok=False)
 pre=m.check(SOURCE,m.RSIZE,m.RMD5,SHA);m.save(D/'local_reference_pre.json',pre)
 schema=ROOT/'scripts/governance/MOUSE_CD8_REFERENCE_MAP_01_M0_toy_mask_completion01_schema.R';assert m.digest(schema)==m.SCHEMA_SHA
 controls=[ROOT/'reports/tasks/MOUSE-CD8-REFERENCE-MAP-01_M0_local_reference_stage03.md',ROOT/'STATUS.md',ROOT/'AGENTS.md',schema,Path(__file__),Path(m.__file__)]
 original=ROOT/'results/tables/MOUSE-CD8-REFERENCE-MAP-01_authorization_freeze_v1.json'
 for r in json.loads(original.read_text())['inputs']:
  if r['path']!='AGENTS.md':assert m.digest(ROOT/r['path'])==r['sha256'];controls.append(ROOT/r['path'])
 before=[row(p) for p in controls];m.save(D/'controls_pre.json',before)
 # Reuse worker logic; only isolated run-root and acquisition binding change.
 code=Path(m.__file__).read_text().replace("'m0_fixed_reference_resume02'","'m0_local_reference_stage03'")
 code=code[:code.index("if __name__=='__main__':")]
 code+='''
def obtain(target,partial,size,md5):
 result=check(target,size,md5,STAGED_SHA)
 return result,{'status':'PASS','source':'USER_LOCAL_VERIFIED_UPLOAD','GET_attempts':0,'cache_exists':True,'cache_reused':True,'time':now()}
'''
 ast.parse(code)
 payload={'worker':base64.b64encode(code.encode()).decode(),'schema':base64.b64encode(schema.read_bytes()).decode()}
 boot='''import os,sys,pathlib,socket,json,base64,hashlib,subprocess,datetime,traceback
P=__PAYLOAD__
RUN=__RUN__
SHA=__SHA__
def emit(x):print(json.dumps(x),flush=True)
def save(p,x):
 with p.open('x') as f:json.dump(x,f,indent=2)
assert socket.gethostname()=='staru06-server' and os.getuid()==1280,'IDENTITY_CONFLICT'
run=pathlib.Path(RUN);run.mkdir(exist_ok=False)
for d in ('code','logs'): (run/d).mkdir()
ns={'__name__':'stage03_worker'};worker=base64.b64decode(P['worker']);exec(compile(worker,'stage03_worker','exec'),ns);ns['STAGED_SHA']=SHA
ref=ns['REF'];partial=ref.with_name(ref.name+'.stage03.partial');rc=1
save(run/'logs/session_start.json',{'pid':os.getpid(),'host':socket.gethostname(),'uid':os.getuid(),'time':ns['now']()})
try:
 if ref.exists():
  receipt=ns['check'](ref,495696162,'679c7fe3cb1737e43cc2f84350331253',SHA);emit({'event':'CACHE_VERIFIED'})
 else:
  assert not partial.exists(),'PARTIAL_CONFLICT'
  ref.parent.mkdir(parents=True,exist_ok=True);emit({'event':'UPLOAD_READY','bytes':495696162})
  start=ns['now']();total=0
  with partial.open('xb') as f:
   while total<495696162:
    b=sys.stdin.buffer.read(min(1048576,495696162-total))
    if not b:raise IOError('UPLOAD_EOF')
    f.write(b);total+=len(b)
  receipt=ns['check'](partial,495696162,'679c7fe3cb1737e43cc2f84350331253',SHA)
  os.link(partial,ref);save(run/'logs/upload_receipt.json',{'start':start,'end':ns['now'](),'bytes':total,'verified':receipt,'promotion':'no-overwrite-hardlink'})
 emit({'event':'REFERENCE_HASH_PASS','sha256':SHA})
 with (run/'code/worker.py').open('xb') as f:f.write(worker)
 with (run/'code/schema.R').open('xb') as f:f.write(base64.b64decode(P['schema']))
 with (run/'logs/worker_stdout.log').open('x') as so,(run/'logs/worker_stderr.log').open('x') as se:
  oldout,olderr=sys.stdout,sys.stderr;sys.stdout,sys.stderr=so,se
  try:ns['execute'](RUN);rc=0
  finally:sys.stdout,sys.stderr=oldout,olderr
except Exception:
 save(run/'logs/stage_error.json',{'traceback':traceback.format_exc(),'time':ns['now']()})
finally:
 save(run/'logs/session_exit.json',{'pid':os.getpid(),'exit_code':rc,'time':ns['now']()})
 for f in sorted(run.rglob('*')):
  if f.is_file():
   assert f.stat().st_size<20000000
   b=f.read_bytes();emit({'event':'FILE','path':str(f.relative_to(run)),'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest(),'data':base64.b64encode(b).decode()})
 emit({'event':'COLLECTION_END','exit_code':rc})
sys.exit(rc)
'''.replace('__RUN__',repr(REMOTE)).replace('__SHA__',repr(SHA)).replace('__PAYLOAD__',repr(payload))
 ast.parse(boot);assert '\\' not in REMOTE and REMOTE.startswith('/')
 with (D/'bootstrap.py').open('x',encoding='utf-8') as f:f.write(boot)
 m.save(D/'bootstrap_freeze.json',row(D/'bootstrap.py'))
 encoded=base64.b64encode(zlib.compress(boot.encode())).decode()
 command="python3 -c \"import base64,zlib;exec(zlib.decompress(base64.b64decode('"+encoded+"')))\""
 cmd=['ssh','-p','8061','-o','BatchMode=yes','-o','ConnectionAttempts=1','-o','ConnectTimeout=12','-o','StrictHostKeyChecking=yes','-o','UpdateHostKeys=no','t130627@biotrainee.cn',command]
 events=[]
 with (D/'ssh_stderr.log').open('xb') as se,(D/'ssh_stdout.log').open('xb') as out:
  p=subprocess.Popen(cmd,stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=se)
  m.save(D/'ssh_start.json',{'pid':p.pid,'start':m.now(),'target':'t130627@biotrainee.cn:8061','bootstrap_sha':m.digest(D/'bootstrap.py')})
  first=p.stdout.readline();out.write(first);x=json.loads(first);events.append(x);print(json.dumps(x),flush=True)
  def collect():
   for line in p.stdout:
    out.write(line);out.flush()
    try:e=json.loads(line);events.append(e)
    except ValueError:continue
    if e.get('event')!='FILE':print(json.dumps(e),flush=True)
  t=threading.Thread(target=collect);t.start()
  if x['event']=='UPLOAD_READY':
   sent=0
   with SOURCE.open('rb') as f:
    for b in iter(lambda:f.read(1048576),b''):
     p.stdin.write(b);sent+=len(b)
     if sent//(50*1048576)!=(sent-len(b))//(50*1048576):print('UPLOADED_BYTES',sent,flush=True)
   m.save(D/'upload_sender.json',{'bytes':sent,'end':m.now()})
  else:assert x['event']=='CACHE_VERIFIED'
  p.stdin.close();rc=p.wait(timeout=1500);t.join()
 m.save(D/'ssh_exit.json',{'pid':p.pid,'exit_code':rc,'end':m.now()})
 for x in events:
  if x.get('event')=='FILE':
   rel=Path(x['path']);assert not rel.is_absolute() and '..' not in rel.parts
   b=base64.b64decode(x['data']);assert len(b)==x['bytes'] and m.hashlib.sha256(b).hexdigest()==x['sha256']
   dest=D/'remote'/rel;dest.parent.mkdir(parents=True,exist_ok=True)
   with dest.open('xb') as f:f.write(b)
 for r in before:
  if Path(r['path']).name!='AGENTS.md':assert m.digest(r['path'])==r['sha256']
 m.save(D/'controls_post.json',[row(p) for p in controls]);m.save(D/'local_reference_post.json',m.check(SOURCE,m.RSIZE,m.RMD5,SHA))
 complete=rc==0 and any(e.get('event')=='COLLECTION_END' for e in events)
 if complete:
  for rel in ('tables/reference_contract.json','input/query_file_hash_receipt.json','input/remote_pre_post.json'):assert (D/'remote'/rel).exists()
  assert json.loads((D/'remote/tables/reference_contract.json').read_text())['status']=='PASS'
 status='M0 COMPLETE / AWAITING CONTROLLER REFERENCE LOCK' if complete else 'RETURN / M0 INCOMPLETE'
 m.save(D/'execution_summary.json',{'status':status,'ssh_exit':rc,'HTTP_requests':0,'query_RDS_reads':0,'environment_reruns':0,'local_source_unchanged':True,'reference_sha256':SHA})
 with (D/'executor_evidence.md').open('x',encoding='utf-8') as f:f.write('# Stage03 executor evidence\n\n'+status+'\n\nUser-downloaded identical fixed file retained and pre/post verified. No HTTP requests. Accepted environment reused, unchanged schema executed only after remote bytes/MD5/SHA verification; query file hash only. Actual structure, PID/exit and resource metrics in remote/tables and remote/logs. No mapping/downstream. Original scientific controls unchanged; administrative AGENTS recorded separately.\n')
 m.save(D/'output_manifest.json',{'status':status,'files':[row(p) for p in sorted(D.rglob('*')) if p.is_file()],'helpers':[row(Path(__file__))],'self_excluded':True})
 print(status,flush=True)
if __name__=='__main__':main()
