"""Local-only fixtures; network/RDS access explicitly forbidden in this process."""
from pathlib import Path
import sys,json,copy,tempfile,subprocess,ast,base64,hashlib,socket,shutil
from unittest.mock import patch
import MOUSE_CD8_REFERENCE_MAP_01_M0_ir1_v2_core as C
import MOUSE_CD8_REFERENCE_MAP_01_M0_ir1_v2_transport as T
import MOUSE_CD8_REFERENCE_MAP_01_M0_ir1_v2_entry as E
import MOUSE_CD8_REFERENCE_MAP_01_M0_ir1_v2_worker as W
def main(root,out):
 root=Path(root);out=Path(out);results=[]
 def test(name,fn):
  fn();results.append({'test':name,'status':'PASS'})
 def rejects(fn):
  try:fn()
  except (AssertionError,ValueError,T.Stop,FileNotFoundError):return
  raise AssertionError('expected rejection')
 # All network attempts, including accidental library behavior, fail this local suite.
 def forbidden(*a,**kw):raise AssertionError('NETWORK_FORBIDDEN_IN_LOCAL_TESTS')
 with patch.object(socket,'create_connection',forbidden),patch.object(socket.socket,'connect',forbidden),patch.object(W.urllib.request,'urlopen',forbidden):
  original=C.read_tables(root);lock=C.scope_lock(original)
  test('nine_explicit_scopes_actual',lambda:C.validate_scopes(original,lock))
  C.table(out/'sidecar_scope.csv',C.validate_scopes(original,lock));C.save(out/'exact_key_scope_lock.json',lock)
  for name,mutate in [
   ('duplicate_key',lambda t:t[C.SCOPES[1][0]].append(copy.deepcopy(t[C.SCOPES[1][0]][0]))),
   ('missing_key',lambda t:t[C.SCOPES[3][0]].pop()),
   ('substitute_cell_same_count',lambda t:t[C.SCOPES[1][0]][0].update(cell_key='replacement')),
   ('wrong_set_assignment',lambda t:t[C.SCOPES[2][0]][0].update(set_name='original9')),
   ('wrong_unit_assignment',lambda t:t[C.SCOPES[6][0]][0].update(registered_unit_id='replacement')),
   ('external_HOLD_imported',lambda t:t[C.SCOPES[0][0]][0].update(cell_key=next(r['cell_key'] for r in t[C.SCOPES[2][0]] if r['set_name']=='original9'))),
   ('external_HOLD_dropped',lambda t:t[C.SCOPES[2][0]].remove(next(r for r in t[C.SCOPES[2][0]] if r['set_name']=='original9'))),
   ('external_HOLD_replaced_same_count',lambda t:next(r for r in t[C.SCOPES[2][0]] if r['set_name']=='original9').update(cell_key='other_external'))]:
   def run(mut=mutate):
    t=copy.deepcopy(original);mut(t);rejects(lambda:C.validate_scopes(t,lock))
   test(name,run)
  def transport_case(name,seq,action,expected,stopped=False):
   calls=[];sleeps=[]
   def backend(a,p):calls.append(a);return seq[len(calls)-1]
   tr=T.Transport(out/'mock_transport'/name,backend,sleeps.append)
   if stopped:rejects(lambda:tr.request(action,{'synthetic':True}))
   else:tr.request(action,{'synthetic':True})
   assert calls==expected
   if len(calls)>1:assert sleeps==[30]
   if action=='START':rejects(lambda:tr.request('START',{}));assert calls==expected
   if stopped:rejects(lambda:tr.request('INSPECT_EXISTING'));assert calls==expected
  test('START_success_once',lambda:transport_case('start',[{'ok':True}],'START',['START']))
  test('START_timeout_inspect_running_no_restart',lambda:transport_case('timeout',[{'ok':False,'timeout':True},{'ok':True,'alive':True}],'START',['START','INSPECT_EXISTING']))
  test('START_disconnect_inspect_exited_no_restart',lambda:transport_case('exit',[{'ok':False},{'ok':True,'exit_code':1}],'START',['START','INSPECT_EXISTING']))
  test('two_failures_permanent_STOP',lambda:transport_case('stop',[{'ok':False},{'ok':False}],'START',['START','INSPECT_EXISTING'],True))
  test('identity_conflict_immediate_STOP',lambda:transport_case('identity',[{'ok':False,'hard_conflict':True}],'START',['START'],True))
  test('remote_R_error_no_transport_retry',lambda:transport_case('rerror',[{'ok':False,'remote_program_error':True}],'START',['START'],True))
  test('INSPECT_never_START',lambda:transport_case('inspect',[{'ok':True}],'INSPECT_EXISTING',['INSPECT_EXISTING']))
  test('COLLECT_never_START',lambda:transport_case('collect',[{'ok':True}],'COLLECT',['COLLECT']))
  for a in ('START','INSPECT_EXISTING','COLLECT'):test('bootstrap_syntax_'+a,lambda a=a:ast.parse(T.bootstrap(a,{'files':[]})))
  data=b'synthetic';evt={'event':'FILE','path':'required.txt','bytes':len(data),'sha256':hashlib.sha256(data).hexdigest(),'b64':base64.b64encode(data).decode(),'collected':True}
  test('collection_verified',lambda:T.decode_collection([evt],out/'collect_ok',['required.txt']))
  test('collection_missing_rejected',lambda:rejects(lambda:T.decode_collection([],out/'collect_missing',['required.txt'])))
  test('collection_large_uncollected_rejected',lambda:rejects(lambda:T.decode_collection([dict(evt,collected=False)],out/'collect_large',['required.txt'])))
  test('collection_bad_hash_rejected',lambda:rejects(lambda:T.decode_collection([dict(evt,sha256='0'*64)],out/'collect_bad',['required.txt'])))
  test('collection_duplicate_rejected',lambda:rejects(lambda:T.decode_collection([evt,evt],out/'collect_duplicate',['required.txt'])))
  # File-hash routines on synthetic bytes only, never on an RDS file.
  f=out/'synthetic_bytes.bin';f.write_bytes(data)
  test('stream_hash_positive',lambda:W.verified_hash(f,len(data),hashlib.sha256(data).hexdigest()))
  test('stream_hash_negative',lambda:rejects(lambda:W.verified_hash(f,len(data),'0'*64)))
  # Exercise acquisition/cache logic with injected local byte stream and synthetic expected hashes.
  class Response:
   headers={'Content-Type':'application/octet-stream'}
   def __init__(self):self.done=False
   def __enter__(self):return self
   def __exit__(self,*a):return False
   def geturl(self):return 'SYNTHETIC_NO_NETWORK'
   def read(self,n):
    if self.done:return b''
    self.done=True;return data
  def acquisition():
   run=out/'acquire_fixture';run.mkdir();target=run/'cache/ref.bin';calls=[]
   with patch.object(W,'REF',str(target)),patch.object(W,'RSIZE',len(data)),patch.object(W,'RMD5',hashlib.md5(data).hexdigest()),patch.object(W.urllib.request,'urlopen',lambda *a,**kw:(calls.append('mock') or Response())):
    W.acquire_reference(run);assert len(calls)==1 and target.read_bytes()==data
    cached=out/'cache_fixture';cached.mkdir();W.acquire_reference(cached);assert len(calls)==1
  test('fixed_acquisition_mock_then_cache_reuse',acquisition)
  # No reference action may occur when environment stage fails.
  def failed_env():
   run=out/'env_failure_fixture';run.mkdir();(run/'sources').mkdir();(run/'sources/main.R').write_bytes(b'main');(run/'sources/utils.R').write_bytes(b'utils')
   events=[]
   def rr(*args):events.append('env');raise AssertionError('synthetic env failure')
   with patch.object(W,'REMOTE',str(run)),patch.object(W,'MAIN_SHA',C.digest_file(run/'sources/main.R')),patch.object(W,'UTILS_SHA',C.digest_file(run/'sources/utils.R')),patch.object(W,'run_r',rr),patch.object(W,'acquire_reference',lambda *a:events.append('reference')):
    rejects(lambda:W.execute(run));assert events==['env']
  test('environment_failure_blocks_reference',failed_env)
  def success_pipeline():
   run=out/'complete_pipeline_fixture';run.mkdir();(run/'sources').mkdir()
   for n in ('main.R','utils.R'):(run/'sources'/n).write_bytes(n.encode())
   q=out/'synthetic_query.bin';q.write_bytes(b'query');r=out/'synthetic_reference.bin';r.write_bytes(b'reference');events=[]
   def rr(run,stage,script,args):
    events.append(stage)
    if stage=='env':
     C.save(run/'preflight/environment_receipt.json',{'status':'PASS','query_reads':0,'reference_reads':0})
     (run/'preflight/author_cellstate_predict.R').write_text('synthetic author')
     (run/'preflight/capture_cellstate_predict.R').write_text('synthetic capture')
    else:C.save(run/'tables/reference_contract.json',{'status':'PASS'})
   def acq(run):
    events.append('acquire');v=W.verified_hash(r,r.stat().st_size,md5=hashlib.md5(r.read_bytes()).hexdigest());v.update(status='PASS');C.save(run/'input/reference_file_receipt.json',v);return v
   with patch.multiple(W,REMOTE=str(run),QUERY=str(q),QSIZE=5,QSHA=C.digest_file(q),REF=str(r),RSIZE=9,RMD5=hashlib.md5(r.read_bytes()).hexdigest(),MAIN_SHA=C.digest_file(run/'sources/main.R'),UTILS_SHA=C.digest_file(run/'sources/utils.R')),patch.object(W,'run_r',rr),patch.object(W,'acquire_reference',acq):
    W.execute(run)
   assert events==['env','acquire','schema']
   assert json.loads((run/'input/remote_pre_post.json').read_text())['query_RDS_reads']==0
   assert (run/'reports/M0_executor_evidence.md').is_file()
  test('full_worker_chain_synthetic_IO_only',success_pipeline)
  def valid_closeout_fixture():
   p=out/'synthetic_manifest_fixture';p.mkdir()
   required=[x for v in C.REQUIRED.values() for x in v]
   for rel in required:
    f=p/rel;f.parent.mkdir(parents=True,exist_ok=True);f.write_text('SYNTHETIC TEST ONLY')
   def put(n,x):(p/n).write_text(json.dumps(x))
   for s in ('env','schema','worker'):put(f'logs/{s}_exit.json',{'exit_code':0})
   put('preflight/environment_receipt.json',{'status':'PASS','query_reads':0,'reference_reads':0})
   ref={'status':'PASS','path':C.REF,'bytes':C.RSIZE,'md5':C.RMD5,'sha256':'a'*64,'source_url':C.URL};put('input/reference_file_receipt.json',ref)
   put('tables/reference_contract.json',{'status':'PASS','reference_reads':1,'query_reads':0,'ndim':2,'factor_levels':['CD8_NaiveLike','CD8_EarlyActiv','CD8_EffectorMemory','CD8_Tpex','CD8_Tex','CD4_NaiveLike','Tfh','Th1','Treg']})
   q={'status':'PASS','path':C.QUERY,'bytes':C.QSIZE,'sha256':C.QSHA,'query_RDS_reads':0};put('input/query_file_hash_receipt.json',q)
   put('input/remote_pre_post.json',{'unchanged':True,'query_RDS_reads':0,'query_pre':q,'query_post':q,'reference_pre':ref,'reference_post':ref})
   (p/'preflight/toy_gate_checks.csv').write_text('case,status\ngeneral,PASS\ntie,PASS\nlow_support,PASS\nsmall_query,PASS\n')
   E.validate_remote_complete(p)
   put('logs/worker_exit.json',{'exit_code':1});rejects(lambda:E.validate_remote_complete(p));put('logs/worker_exit.json',{'exit_code':0})
   put('input/query_file_hash_receipt.json',dict(q,query_RDS_reads=1));rejects(lambda:E.validate_remote_complete(p))
   # This synthetic snapshot is never sealed as a real M0 evidence package.
  test('final_required_contract_positive_and_negative',valid_closeout_fixture)
  # Every required artifact must exist; a manifest cannot bless placeholders/missing files.
  test('final_manifest_missing_rejected',lambda:rejects(lambda:E.validate_remote_complete(out/'missing_remote')))
  test('required_paths_unique',lambda:(_ for _ in ()).throw(AssertionError()) if len([x for v in C.REQUIRED.values() for x in v])!=len(set(x for v in C.REQUIRED.values() for x in v)) else None)
  test('hash64_and_paths',lambda:check_constants())
 C.table(out/'local_tests.csv',results)
 C.save(out/'test_summary.json',{'status':'PASS','tests':len(results),'network_calls':0,'RDS_reads':0,'remote_environment':'NOT_EXECUTED','real_reference':'NOT_EXECUTED'})
 print(json.dumps({'local_tests':len(results),'status':'PASS'}))
def check_constants():
 import re
 assert all(re.fullmatch('[0-9a-f]{64}',x) for x in (C.QSHA,C.MAIN_SHA,C.UTILS_SHA))
 assert re.fullmatch('[0-9a-f]{32}',C.RMD5)
 assert all(p.startswith('/') and '\\' not in p for p in (C.QUERY,C.REF,C.REMOTE))
if __name__=='__main__':main(sys.argv[1],sys.argv[2])
