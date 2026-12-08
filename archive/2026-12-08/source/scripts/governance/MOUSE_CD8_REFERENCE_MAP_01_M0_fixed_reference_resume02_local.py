"""Frozen single-session runner; offline tests, acquisition, collection, closeout."""
from pathlib import Path
import ast,base64,hashlib,io,json,subprocess,sys,tempfile,time,traceback,urllib.error
import MOUSE_CD8_REFERENCE_MAP_01_M0_fixed_reference_resume02_remote as m
ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/MOUSE_CD8_REFERENCE_MAP_01_v1/run01'
D=BASE/'m0_fixed_reference_resume02/local_attempt03'
PREFIX='MOUSE_CD8_REFERENCE_MAP_01_M0_fixed_reference_resume02_'
def record(p):return {'path':str(p.relative_to(ROOT)).replace('\\','/'),'bytes':p.stat().st_size,'sha256':m.digest(p)}
def verify(rows,base=ROOT):
 for r in rows:assert m.digest(base/r['path'])==r['sha256'],r['path']
def tests():
 results=[]
 with tempfile.TemporaryDirectory() as td:
  p=Path(td);data=b'synthetic-only';md5=hashlib.md5(data).hexdigest();calls=[]
  class Response(io.BytesIO):
   status=200;headers={}
  def success(url,timeout):calls.append(url);return Response(data)
  def fail(url,timeout):calls.append(url);raise urllib.error.HTTPError(url,403,'Forbidden',{},io.BytesIO(b'bounded synthetic failure'))
  def schema(x):results.append('schema');return True
  try:m.ordered(lambda:m.obtain(p/'fail',p/'fail.partial',len(data),md5,fail),schema,lambda:True)
  except RuntimeError as e:assert e.receipt['GET_attempts']==1
  else:raise AssertionError('failure did not stop')
  assert len(calls)==1 and not results
  m.ordered(lambda:m.obtain(p/'ok',p/'ok.partial',len(data),md5,success),schema,lambda:True)
  assert len(calls)==2 and results==['schema']
  m.ordered(lambda:m.obtain(p/'ok',p/'unused.partial',len(data),md5,fail),schema,lambda:True)
  assert len(calls)==2 and results==['schema','schema']
  try:m.obtain(p/'ok',p/'unused.partial',len(data),'0'*32,fail)
  except AssertionError:pass
  else:raise AssertionError('hash conflict accepted')
  assert len(calls)==2
 return {'status':'PASS','tests':['single_HTTP_failure_stops_before_schema','single_acquisition_success_to_schema','cache_success_no_GET_to_schema','cache_hash_conflict_stops_no_GET'],'real_network_attempts':0}
def main():
 D.mkdir(parents=True,exist_ok=False)
 task=ROOT/'reports/tasks/MOUSE-CD8-REFERENCE-MAP-01_M0_fixed_reference_resume02.md'
 assert m.digest(task)=='d6bdf51f54a55dc646c6ebcd9054e4faafcd9cc2bbdc0bf9edc05e902f31483a'
 original=ROOT/'results/tables/MOUSE-CD8-REFERENCE-MAP-01_authorization_freeze_v1.json'
 runtime=BASE/'m0_toy_mask_completion01_local/runtime_freeze_pre.json'
 parent=BASE/'m0_toy_mask_completion01_remote/output_manifest_toy_mask_remote_RETURN.json'
 assert m.digest(parent)=='62cac5df16a34d401f9ef4b95fa885b89768e916cc0610002d44b033613d2f70'
 assert m.digest(runtime)=='c81b6988d0da9f8a69154d59af56425ffdb9604d2f29f715b38dcf55f48b0395'
 rows=json.loads(original.read_text())['inputs'];verify([r for r in rows if r['path']!='AGENTS.md'])
 verify(json.loads(runtime.read_text())['scripts'])
 verify(json.loads(parent.read_text())['files'],parent.parent)
 remote=Path(m.__file__);schema=ROOT/'scripts/governance/MOUSE_CD8_REFERENCE_MAP_01_M0_toy_mask_completion01_schema.R'
 assert m.digest(schema)==m.SCHEMA_SHA and schema.stat().st_size==4249
 for p in (remote,Path(__file__)):ast.parse(p.read_text(encoding='utf-8'))
 assert m.URL=='https://ndownloader.figshare.com/files/41398167'
 m.save(D/'offline_tests.json',tests())
 paths=[task,original,runtime,parent,remote,Path(__file__),schema,ROOT/'STATUS.md',ROOT/'AGENTS.md',ROOT/'reports/tasks/ACTIVE-EXECUTOR-TECHNICAL-AUTONOMY-2026-09-12.md']
 frozen=[record(p) for p in paths]+[record(ROOT/r['path']) for r in rows]+[record(ROOT/r['path']) for r in json.loads(runtime.read_text())['scripts']]
 m.save(D/'freeze_pre.json',{'files':frozen,'original_AGENTS':next(r for r in rows if r['path']=='AGENTS.md'),'current_AGENTS':record(ROOT/'AGENTS.md'),'SSH_budget':1,'GET_budget':1,'retries':0,'scope':'acquisition-only; existing schema unchanged; environment reused'})
 payload={n:{'data':base64.b64encode(p.read_bytes()).decode(),'sha256':m.digest(p)} for n,p in [('remote.py',remote),('schema.R',schema)]}
 bootstrap='''import os,sys,json,base64,hashlib,pathlib,subprocess,socket,datetime,traceback
P=__PAYLOAD_PLACEHOLDER__
run=pathlib.Path(__RUN_PLACEHOLDER__)
def emit(x):print(json.dumps(x),flush=True)
def save(p,x):
 with p.open('x') as f:json.dump(x,f,indent=2)
assert socket.gethostname()=='staru06-server' and os.getuid()==1280,'IDENTITY_CONFLICT'
run.mkdir(exist_ok=False)
(run/'code').mkdir();(run/'logs').mkdir()
rc=1
try:
 for n,v in P.items():
  b=base64.b64decode(v['data']);assert hashlib.sha256(b).hexdigest()==v['sha256']
  with (run/'code'/n).open('xb') as f:f.write(b)
 with (run/'logs/worker_stdout.log').open('xb') as so,(run/'logs/worker_stderr.log').open('xb') as se:
  p=subprocess.Popen(['python3',str(run/'code/remote.py'),str(run)],stdout=so,stderr=se)
  start={'event':'START','pid':p.pid,'supervisor_pid':os.getpid(),'host':socket.gethostname(),'uid':os.getuid(),'time':datetime.datetime.now(datetime.timezone.utc).isoformat()}
  save(run/'logs/worker_start.json',start);emit(start)
  rc=p.wait(timeout=1400)
  end={'event':'EXIT','pid':p.pid,'exit_code':rc,'time':datetime.datetime.now(datetime.timezone.utc).isoformat()}
  save(run/'logs/worker_exit.json',end);emit(end)
except Exception:
 save(run/'logs/supervisor_error.json',{'traceback':traceback.format_exc()})
finally:
 for f in sorted(run.rglob('*')):
  if f.is_file():
   assert f.stat().st_size<20000000,'NON_SMALL_COLLECTION'
   b=f.read_bytes();emit({'event':'FILE','path':str(f.relative_to(run)),'sha256':hashlib.sha256(b).hexdigest(),'bytes':len(b),'data':base64.b64encode(b).decode()})
 emit({'event':'COLLECTION_END','exit_code':rc})
sys.exit(rc)
'''.replace('__RUN_PLACEHOLDER__',repr((m.ROOT/'m0_fixed_reference_resume02').as_posix())).replace('__PAYLOAD_PLACEHOLDER__',repr(payload))
 ast.parse(bootstrap)
 expected='/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1/results/MOUSE_CD8_REFERENCE_MAP_01_v1/run01/m0_fixed_reference_resume02'
 injected=next(n.value.args[0].value for n in ast.parse(bootstrap).body if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='run' for t in n.targets))
 assert injected==expected and injected.startswith('/') and '\\' not in injected
 remote_root=next(n.value.args[0].value for n in ast.parse(remote.read_text()).body if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='ROOT' for t in n.targets))
 assert injected==remote_root+'/m0_fixed_reference_resume02'
 assert "str(run/'code/schema.R'),str(run),str(REF)" in remote.read_text()
 m.save(D/'posix_payload_tests.json',{'status':'PASS','actual_injected_run':injected,'remote_ROOT':remote_root,'no_backslash':True,'absolute':True,'schema_run_binding_verified':True,'network_attempts':0})
 with (D/'bootstrap.py').open('x',encoding='utf-8') as f:f.write(bootstrap)
 m.save(D/'bootstrap_freeze.json',record(D/'bootstrap.py'))
 cmd=['ssh','-p','8061','-o','BatchMode=yes','-o','ConnectionAttempts=1','-o','ConnectTimeout=12','-o','StrictHostKeyChecking=yes','-o','UpdateHostKeys=no','t130627@biotrainee.cn','python3','-']
 start=m.now();events=[];timedout=False
 with (D/'ssh_stdout.log').open('xb') as so,(D/'ssh_stderr.log').open('xb') as se:
  p=subprocess.Popen(cmd,stdin=subprocess.PIPE,stdout=so,stderr=se)
  m.save(D/'ssh_start.json',{'pid':p.pid,'start':start,'command':cmd,'attempt':1,'retry_budget':0,'outer_timeout_seconds':1500})
  print('ACTUAL_SINGLE_SSH_STARTED',p.pid,flush=True)
  try:p.communicate(bootstrap.encode(),timeout=1500)
  except subprocess.TimeoutExpired:timedout=True;p.kill();p.communicate()
 m.save(D/'ssh_exit.json',{'pid':p.pid,'exit_code':p.returncode,'end':m.now(),'timeout':timedout,'no_retry':True})
 for line in (D/'ssh_stdout.log').read_text(errors='replace').splitlines():
  try:x=json.loads(line)
  except ValueError:continue
  events.append(x)
  if x.get('event')=='FILE':
   rel=Path(x['path']);assert not rel.is_absolute() and '..' not in rel.parts
   b=base64.b64decode(x['data']);assert len(b)==x['bytes'] and hashlib.sha256(b).hexdigest()==x['sha256']
   dest=D/'remote'/rel;dest.parent.mkdir(parents=True,exist_ok=True)
   with dest.open('xb') as f:f.write(b)
 verify([r for r in frozen if r['path']!='AGENTS.md'])
 m.save(D/'freeze_post.json',{'files':[record(ROOT/r['path']) for r in frozen],'nonadministrative_unchanged':True})
 acq=D/'remote/logs/reference_acquisition.json';a=json.loads(acq.read_text()) if acq.exists() else {}
 complete=p.returncode==0 and not timedout and any(x.get('event')=='COLLECTION_END' for x in events)
 if complete:
  for rel in ('tables/reference_contract.json','input/query_file_hash_receipt.json','input/remote_pre_post.json'):
   assert (D/'remote'/rel).is_file(),rel
  assert json.loads((D/'remote/tables/reference_contract.json').read_text())['status']=='PASS'
 status='M0 COMPLETE / AWAITING CONTROLLER REFERENCE LOCK' if complete else 'RETURN / M0 INCOMPLETE / NETWORK STOP' if a.get('status')=='RETURN' or p.returncode==255 else 'RETURN / M0 INCOMPLETE'
 summary={'status':status,'SSH_attempts':1,'GET_attempts':a.get('GET_attempts',0),'http_status':a.get('http_status'),'query_RDS_reads':0,'environment_reruns':0,'reference_schema_executed':(D/'remote/input/reference_read_intent.json').exists(),'ssh_exit':p.returncode,'timeout':timedout,'collected_files':sum(x.get('event')=='FILE' for x in events),'next':'Controller review; no further connection or mapping'}
 m.save(D/'execution_summary.json',summary)
 with (D/'executor_evidence.md').open('x',encoding='utf-8') as f:
  f.write('# M0 fixed-reference resume02 executor evidence\n\n'+json.dumps(summary,indent=2)+'\n\nAccepted environment reused, not rerun. Original schema unchanged. Query readRDS=0. Only new acquisition wrapper and exact schema process-group timeout cleanup implemented. Full diagnostics in remote/logs/reference_acquisition.json, worker logs and SSH receipts. No source replacement or retry. Existing failed runs preserved; no STATUS edit. See freeze_pre/post for authority integrity and any authorized administrative AGENTS difference.\n')
 files=[record(f) for f in sorted(D.rglob('*')) if f.is_file()]
 m.save(D/'output_manifest.json',{'status':status,'files':files,'self_excluded':True,'helper_files':[record(remote),record(Path(__file__))]})
 print(json.dumps(summary),flush=True)
if __name__=='__main__':main()
