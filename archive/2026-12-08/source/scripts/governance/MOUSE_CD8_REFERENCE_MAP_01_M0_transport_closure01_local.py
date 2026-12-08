"""Single run of preregistered local transport tests; no SSH/R/RDS."""
from pathlib import Path
import json,os,sys,subprocess,time,datetime,traceback,ast,socket
from unittest.mock import patch
import MOUSE_CD8_REFERENCE_MAP_01_M0_transport_closure01_adapter as A
import MOUSE_CD8_REFERENCE_MAP_01_M0_transport_closure01_entry as E
from MOUSE_CD8_REFERENCE_MAP_01_M0_ir1_v2_core import save,table,digest_file,verify_rows,REMOTE
ROOT=Path(__file__).resolve().parents[2];BASE=ROOT/'results/MOUSE_CD8_REFERENCE_MAP_01_v1/run01';OUT=BASE/'m0_transport_closure01'
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def preserve(stage):
 prior=BASE/'m0_local_R_resume01';m=prior/'output_manifest_local_R_resume01.json'
 assert digest_file(m)=='c7f5147fe625641f6746eca9ef5e44340cdf0792e442665a17386010012beba3'
 rows=json.loads(m.read_text())['files'];verify_rows(prior,rows)
 old=BASE/'m0_ir1_v2_local';scripts=json.loads((old/'script_freeze_pre.json').read_text())['scripts'];verify_rows(ROOT,scripts)
 inherited=json.loads((old/'input_pre.json').read_text());verify_rows(ROOT,inherited)
 verify_rows(old,json.loads((old/'output_manifest_local_chain_return.json').read_text())['files'])
 task=ROOT/'reports/tasks/MOUSE-CD8-REFERENCE-MAP-01_M0_transport_closure01.md';assert digest_file(task)=='ac1f0bf40ad9cedf67cda3ada406fa998a1019445379d3f5bf48a4fe442556e9'
 data={'accepted23':rows,'old11scripts':scripts,'inherited':inherited,'task_sha256':digest_file(task),'all_unchanged':True}
 save(OUT/f'preservation_{stage}.json',data);return data,scripts
def runtime_freeze(stage,old):
 rows=list(old)
 for p in sorted((ROOT/'scripts/governance').glob('MOUSE_CD8_REFERENCE_MAP_01_M0_transport_closure01_*.py')):
  rows.append({'path':str(p.relative_to(ROOT)).replace('\\','/'),'bytes':p.stat().st_size,'sha256':digest_file(p)})
 save(OUT/f'runtime_freeze_{stage}.json',{'scripts':rows,'active_entry':'MOUSE_CD8_REFERENCE_MAP_01_M0_transport_closure01_entry.py','active_transport':'MOUSE_CD8_REFERENCE_MAP_01_M0_transport_closure01_adapter.py','unchanged_dependencies':'original11; worker/core/schema/env/source unchanged','network_permission':'NONE; Controller grant required'})
 return rows
def raw(rc,stderr='',ev=None,timeout=False,stdout=None):return {'exit_code':rc,'stderr':stderr,'stdout':stdout if stdout is not None else ('\n'.join(json.dumps(x) for x in (ev or []))),'timeout':timeout}
PRE=raw(255,'debug1: Local version string SSH-2.0\nkex_exchange_identification: banner line 0: Exceeded MaxStartups\nkex_exchange_identification: Connection closed by remote host\n')
START=raw(0,'debug1: Sending command: python3 -',[{'event':'STARTED','pid':111}])
RUNNING=raw(0,ev=[{'event':'INSPECTION','exists':True,'alive':True,'start':{'pid':111},'exit':None,'errors':[]}])
ABSENT=raw(0,ev=[{'event':'INSPECTION','exists':False}])
def tests():
 results=[]
 def run_case(name,seq,expected_actions,expected_state=None,stop=False):
  calls=[];waits=[]
  def backend(action,payload):calls.append((action,payload));return seq[len(calls)-1]
  tr=A.Transport(OUT/'fixtures'/name,backend,waits.append);payload={'files':[{'sha256':'a'*64}],'script_freeze_sha256':'b'*64}
  try:
   r=tr.request('START',payload);assert not stop
   assert r['state']==expected_state and r['total_attempts']==len(expected_actions)
   assert r['M0_complete'] is False
   if expected_state in ('NOT_STARTED','UNKNOWN'):assert E.interpret(r,'START')['caller_status'].startswith('RETURN')
  except A.Stop:
   assert stop
  assert [c[0] for c in calls]==expected_actions
  assert waits==([30] if len(expected_actions)==2 else [])
  if expected_actions==['START','START']:assert A.payload_hash(calls[0][1])==A.payload_hash(calls[1][1])
  if len(calls)>1 and calls[-1][0]=='INSPECT_EXISTING':assert calls[-1][1] is None
  before=len(calls)
  try:tr.request('START',payload);raise AssertionError('duplicate START accepted')
  except A.Stop:pass
  assert len(calls)==before
  if stop:
   for action in ('INSPECT_EXISTING','COLLECT'):
    try:tr.request(action);raise AssertionError('STOP bypass')
    except A.Stop:pass
   assert len(calls)==before
  results.append({'test':name,'actions':','.join(expected_actions),'attempts':len(calls),'status':'PASS'})
 def forbidden(*a,**kw):raise AssertionError('NETWORK_FORBIDDEN')
 with patch.object(socket,'create_connection',forbidden),patch.object(socket.socket,'connect',forbidden):
  run_case('proven_preauth_identical_second_START',[PRE,START],['START','START'],'STARTED')
  run_case('proven_preauth_second_failure_STOP',[PRE,PRE],['START','START'],stop=True)
  run_case('sent_disconnect_inspect_running',[raw(255,'Sending command: python3 -\nconnection closed'),RUNNING],['START','INSPECT_EXISTING'],'RUNNING')
  for code in (0,1):
   exitstate=raw(0,ev=[{'event':'INSPECTION','exists':True,'alive':False,'start':{'pid':111},'exit':{'pid':111,'exit_code':code},'errors':[]}])
   run_case(f'timeout_inspect_exit{code}',[raw(None,timeout=True),exitstate],['START','INSPECT_EXISTING'],'EXITED_SUCCESS' if code==0 else None,stop=code!=0)
  run_case('timeout_inspect_absent_RETURN',[raw(None,timeout=True),ABSENT],['START','INSPECT_EXISTING'],'NOT_STARTED')
  run_case('missing_logs_unknown',[{'exit_code':255,'safe_to_retry':True},raw(0)],['START','INSPECT_EXISTING'],'UNKNOWN')
  run_case('no_events_exit0_UNKNOWN',[raw(0)],['START'],'UNKNOWN')
  for name,s in [('identity','IDENTITY_HARD_CONFLICT'),('hostkey','Host key verification failed'),('auth','Permission denied (publickey)'),('input','INPUT_CONFLICT_HASH')]:
   run_case(name,[raw(255,s)],['START'],stop=True)
  run_case('R_error_no_retry',[raw(1,'remote execution failed')],['START'],stop=True)
  for name,first in [('pid_excludes_proven',raw(255,PRE['stderr'],stdout='PID 111')),('sending_excludes_proven',raw(255,PRE['stderr']+'Sending command: python3 -')),('authenticated_excludes_proven',raw(255,PRE['stderr']+'Authenticated to server')),('timeout_excludes_proven',dict(PRE,timeout=True))]:
   run_case(name,[first,ABSENT],['START','INSPECT_EXISTING'],'NOT_STARTED')
  # Successful START can be followed by observations; no second launch.
  calls=[]
  def observe(a,p):calls.append(a);return START if a=='START' else RUNNING
  tr=A.Transport(OUT/'fixtures/observations',observe,lambda x:None)
  tr.request('START',{});tr.request('INSPECT_EXISTING');tr.request('COLLECT');assert calls==['START','INSPECT_EXISTING','COLLECT']
  results.append({'test':'observations_after_START','actions':','.join(calls),'attempts':3,'status':'PASS'})
  # Actual new caller + new transport + unchanged bundle, with a synthetic local grant.
  grant=OUT/'fixtures/grant.json';save(grant,{'status':'CONTROLLER_AUTHORIZED_REMOTE_RESUME','remote_root':REMOTE,'script_freeze_sha256':digest_file(OUT/'runtime_freeze_pre.json'),'purpose':'SYNTHETIC MOCK ONLY; no real network'})
  import MOUSE_CD8_REFERENCE_MAP_01_M0_ir1_v2_entry as oldentry
  with patch.object(oldentry,'Transport',side_effect=AssertionError('old Transport used')):
   calls=[]
   def backend(a,p):calls.append((a,p));return PRE if len(calls)==1 else START
   result=E.operation(ROOT,OUT/'fixtures/caller', 'START',grant,OUT/'runtime_freeze_pre.json',backend,lambda x:None)
   assert result['caller_status']=='REMOTE_START_CONFIRMED' and [x[0] for x in calls]==['START','START']
   assert calls[0][1]==calls[1][1]
  results.append({'test':'new_caller_new_adapter_real_bundle','actions':'START,START','attempts':2,'status':'PASS'})
  for name,changes in [('wrong_status',{'status':'LOCAL_ONLY'}),('wrong_root',{'remote_root':'/wrong'}),('wrong_freeze',{'script_freeze_sha256':'0'*64})]:
   g=json.loads(grant.read_text());g.update(changes);p=OUT/f'fixtures/{name}.json';save(p,g)
   try:E.require_grant(ROOT,p,OUT/'runtime_freeze_pre.json');raise RuntimeError('invalid grant accepted')
   except AssertionError:pass
   results.append({'test':name,'actions':'NONE','attempts':0,'status':'PASS'})
 table(OUT/'targeted_mock_tests.csv',results);save(OUT/'tests_receipt.json',{'status':'PASS','tests':len(results),'SSH_calls':0,'network_calls':0,'RDS_reads':0,'R_invocations':0,'old34_tests':'REUSED_NOT_RERUN'})
def worker():
 pre,old=preserve('pre');scripts=runtime_freeze('pre',old)
 for r in scripts:
  p=ROOT/r['path']
  if p.suffix=='.py':ast.parse(p.read_text(encoding='utf-8'))
 tests();post,_=preserve('post');after=runtime_freeze('post',old);assert pre==post and scripts==after
 save(OUT/'closure_receipt.json',{'status':'PASS_LOCAL_ONLY','runtime_unchanged':True,'preservation':True,'network_calls':0,'time':now()})
def finish(rc):
 testsrec=json.loads((OUT/'tests_receipt.json').read_text()) if (OUT/'tests_receipt.json').exists() else {}
 ok=rc==0 and testsrec.get('status')=='PASS' and (OUT/'closure_receipt.json').is_file()
 status='TRANSPORT LOCAL CLOSURE COMPLETE / AWAITING CONTROLLER REMOTE GRANT' if ok else 'RETURN / TRANSPORT LOCAL TEST FAILURE'
 text=f'''# Transport closure01 executor evidence

{status}

New adapter derives PROVEN_NOT_SENT only from original raw stderr/stdout/exit evidence: exit255, explicit MaxStartups identification/pre-auth rejection, no Sending command/STARTED/PID/authenticated evidence, no timeout. Only that case sends the exact same hash-bound START as the second/final attempt after30 seconds. Sent/uncertain failures inspect only; exists=false returns NOT_STARTED, no third START. Hard identity/hostkey/auth/input and remote program errors STOP without retry. transport_ok and remote state are distinct; M0_complete always false at transport level.

Actual local targeted checks: {testsrec.get('tests','NOT_COMPLETED')}; child exit={rc}. Raw synthetic receipts, request/payload hashes, attempt/action histories and30-second mocked backoff saved per case. New caller actually exercised new adapter with unchanged bundle; old Transport bypass guarded. Grant status/root/full-runtime-freeze mismatches rejected. Successful START followed only by INSPECT/COLLECT; worker exit0 means awaiting validated collection, not M0 PASS.

Full runtime freeze includes new entry+adapter+test helper and original11 dependencies including immutable worker/schema/env/main/utils; all original bytes and accepted23-file localR package plus inherited inputs preserved before/after. Prior34Python/Rfixtures not rerun. New Python syntax parsed, no package install. Main required functions retain old bundle/collector as read-only dependencies, not old start caller.

0SSH,0network,0RDS,0R executions. Synthetic grant is only an injected-backend mock, not remote authorization. Current remote root stays proposed and requires exact Controller grant. No mapping/M1-M4/C1. Scientific/reference/query/resource constants unchanged.

Evidence: targeted_mock_tests.csv, tests_receipt.json, fixtures/, runtime_freeze_pre/post.json, preservation_pre/post.json and actual local PID/exit/stdout/stderr in logs. Final manifest self-excludes and records exact hashes.

Suggested next instruction: Review this exact runtime freeze and targeted transport receipts; only then grant bounded remote M0 recovery, without query readRDS or mapping.
'''
 (OUT/'TRANSPORT_executor_evidence.md').write_text(text,encoding='utf-8')
 files=[{'path':str(p.relative_to(OUT)).replace('\\','/'),'bytes':p.stat().st_size,'sha256':digest_file(p)} for p in sorted(OUT.rglob('*')) if p.is_file() and p.name!='output_manifest_transport_closure01.json']
 save(OUT/'output_manifest_transport_closure01.json',{'status':status,'files':files,'self_excluded':True,'runtime_freeze_sha256':digest_file(OUT/'runtime_freeze_pre.json'),'network_calls':0,'RDS_reads':0})
 print(json.dumps({'status':status,'tests':testsrec.get('tests'),'files':len(files),'manifest_sha256':digest_file(OUT/'output_manifest_transport_closure01.json'),'runtime_freeze_sha256':digest_file(OUT/'runtime_freeze_pre.json')}))
if __name__=='__main__':
 if len(sys.argv)>1 and sys.argv[1]=='worker':
  try:worker()
  except Exception:traceback.print_exc();sys.exit(1)
 else:
  OUT.mkdir(exist_ok=False);(OUT/'logs').mkdir()
  with (OUT/'logs/stdout.log').open('xb') as so,(OUT/'logs/stderr.log').open('xb') as se:
   p=subprocess.Popen([sys.executable,__file__,'worker'],stdout=so,stderr=se,env=dict(os.environ,PYTHONIOENCODING='utf-8'))
   save(OUT/'logs/start.json',{'pid':p.pid,'supervisor_pid':os.getpid(),'start':now()});rc=p.wait()
  save(OUT/'logs/exit.json',{'pid':p.pid,'exit_code':rc,'end':now()});finish(rc);sys.exit(rc)
