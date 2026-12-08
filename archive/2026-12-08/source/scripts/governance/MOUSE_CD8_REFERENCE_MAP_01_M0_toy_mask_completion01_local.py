"""Authorized local typed-mask/filename completion. No network/RDS or old suite rerun."""
from pathlib import Path
import os,sys,json,csv,subprocess,time,datetime,ast,difflib,shutil,traceback,socket
from unittest.mock import patch
from MOUSE_CD8_REFERENCE_MAP_01_M0_toy_mask_completion01_core import digest_file,verify_rows,save,table,PREFIX,SOURCE_ROOT,REQUIRED,REMOTE
ROOT=Path(__file__).resolve().parents[2];BASE=ROOT/'results/MOUSE_CD8_REFERENCE_MAP_01_v1/run01';OUT=BASE/'m0_toy_mask_completion01_local'
TASKS={'reports/tasks/MOUSE-CD8-REFERENCE-MAP-01_M0_toy_mask_completion01.md':'bed77832f630b9b40045cf85d95bbb2a7b2b3864e9e2eacd0a14ca1f4fe50781','reports/tasks/MOUSE-CD8-REFERENCE-MAP-01_M0_toy_mask_completion01_filename_addendum.md':'ac6ff07486080133efa41c4d7b86e71cb6f68cb6f43da7b83c0e65a0a483136f'}
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def preserve(stage):
 p=BASE/'m0_ir1_v2_remote/output_manifest_remote_RETURN.json'
 assert digest_file(p)=='5694e337e73e3816a07ac996e3956033468b9405b993e3c90841fe9c65085218'
 old=json.loads(p.read_text());verify_rows(p.parent,old['files']);verify_rows(ROOT,old['helpers'])
 freeze=json.loads((BASE/'m0_transport_closure01/runtime_freeze_pre.json').read_text());verify_rows(ROOT,freeze['scripts'])
 original=json.loads((ROOT/'results/tables/MOUSE-CD8-REFERENCE-MAP-01_authorization_freeze_v1.json').read_text());verify_rows(ROOT,original['inputs'])
 for p,h in TASKS.items():assert digest_file(ROOT/p)==h
 r={'prior52':old['files'],'prior_helpers':old['helpers'],'runtime14':freeze['scripts'],'original36':original['inputs'],'task_hashes':TASKS,'unchanged':True}
 save(OUT/f'preservation_{stage}.json',r);return r
def runtime_freeze(stage):
 paths=sorted((ROOT/'scripts/governance').glob(PREFIX+'*'))+[ROOT/SOURCE_ROOT/'R/main.R',ROOT/SOURCE_ROOT/'R/utils.R']
 rows=[{'path':str(p.relative_to(ROOT)).replace('\\','/'),'bytes':p.stat().st_size,'sha256':digest_file(p)} for p in paths if p.is_file()]
 save(OUT/f'runtime_freeze_{stage}.json',{'scripts':rows,'authorities':TASKS,'remote_root':REMOTE,'active_entry':f'scripts/governance/{PREFIX}entry.py','active_adapter':f'scripts/governance/{PREFIX}adapter.py','environment':f'scripts/governance/{PREFIX}env.R','current_permission':'LOCAL_ONLY; exact remote grant pending'})
 return rows
def diff_and_bind():
 old='MOUSE_CD8_REFERENCE_MAP_01_M0_ir1_v2_';folder=ROOT/'scripts/governance';mapping={'core.py':old+'core.py','worker.py':old+'worker.py','transport_base.py':old+'transport.py','entry_base.py':old+'entry.py','schema.R':old+'schema.R','env.R':'MOUSE_CD8_REFERENCE_MAP_01_M0_ir1_env.R','adapter.py':'MOUSE_CD8_REFERENCE_MAP_01_M0_transport_closure01_adapter.py','entry.py':'MOUSE_CD8_REFERENCE_MAP_01_M0_transport_closure01_entry.py'}
 changes=[]
 for dst,src in mapping.items():
  a=(folder/src).read_text();b=(folder/(PREFIX+dst)).read_text();diff=''.join(difflib.unified_diff(a.splitlines(True),b.splitlines(True),fromfile=src,tofile=PREFIX+dst))
  p=OUT/'diffs'/f'{dst}.diff';p.parent.mkdir(parents=True,exist_ok=True);p.write_text(diff,encoding='utf-8')
  changes.append({'old':src,'new':PREFIX+dst,'old_sha256':digest_file(folder/src),'new_sha256':digest_file(folder/(PREFIX+dst)),'diff':str(p.relative_to(OUT))})
 assert digest_file(folder/(PREFIX+'schema.R'))==digest_file(folder/(old+'schema.R'))
 # Worker logic unchanged except importing the newly root-bound core.
 assert (folder/(PREFIX+'worker.py')).read_text().replace(PREFIX,old)==(folder/(old+'worker.py')).read_text()
 # The new adapter changes only its import path to the isolated base transport.
 a=(folder/'MOUSE_CD8_REFERENCE_MAP_01_M0_transport_closure01_adapter.py').read_text().replace(old+'core',PREFIX+'core').replace(old+'transport',PREFIX+'transport_base')
 assert a==(folder/(PREFIX+'adapter.py')).read_text()
 table(OUT/'bounded_diff_manifest.csv',changes)
 for p in folder.glob(PREFIX+'*.py'):ast.parse(p.read_text(encoding='utf-8'))
 from MOUSE_CD8_REFERENCE_MAP_01_M0_toy_mask_completion01_entry import Transport,operation
 from MOUSE_CD8_REFERENCE_MAP_01_M0_toy_mask_completion01_adapter import Transport as ActiveTransport
 from MOUSE_CD8_REFERENCE_MAP_01_M0_toy_mask_completion01_entry_base import bundle
 from MOUSE_CD8_REFERENCE_MAP_01_M0_toy_mask_completion01_transport_base import bootstrap
 assert Transport is ActiveTransport
 b=bundle(ROOT,OUT/'runtime_freeze_pre.json');by={x['path']:x for x in b['files']}
 assert by['code/env_body.R']['sha256']==digest_file(folder/(PREFIX+'env.R'))
 assert by['code/mask.R']['sha256']==digest_file(folder/(PREFIX+'mask.R'))
 assert by['code/schema.R']['sha256']==digest_file(folder/(old+'schema.R'))
 startcode=bootstrap('START',b);ast.parse(startcode)
 assert REMOTE in startcode and 'm0_ir1_v2_remote' not in startcode and PREFIX+'worker.py' in startcode
 # Execute new caller against injected local inspection only, not any transport suite.
 grant=OUT/'synthetic_binding_grant.json';save(grant,{'status':'CONTROLLER_AUTHORIZED_REMOTE_RESUME','remote_root':REMOTE,'script_freeze_sha256':digest_file(OUT/'runtime_freeze_pre.json'),'synthetic_only':True})
 calls=[]
 def fake(action,payload):calls.append(action);return {'exit_code':0,'stderr':'','stdout':json.dumps({'event':'INSPECTION','exists':False}),'timeout':False}
 def forbidden(*a,**kw):raise AssertionError('network prohibited')
 with patch.object(socket,'create_connection',forbidden),patch.object(socket.socket,'connect',forbidden):
  r=operation(ROOT,OUT/'binding_fixture','INSPECT_EXISTING',grant,OUT/'runtime_freeze_pre.json',backend=fake,sleep=lambda t:None)
 assert calls==['INSPECT_EXISTING'] and r['caller_status']=='RETURN / NOT_STARTED'
 save(OUT/'caller_bundle_binding.json',{'new_entry_uses_new_adapter':True,'remote_root':REMOTE,'new_env_staged':True,'new_mask_staged':True,'schema_bytes_unchanged':True,'worker_logic_unchanged':True,'adapter_rules_unchanged':True,'mock_inspect_only':True,'files':[{k:v for k,v in x.items() if k!='b64'} for x in b['files']],'network_calls':0})
def local_R():
 exe=shutil.which('Rscript');assert exe
 script=f'scripts/governance/{PREFIX}local_tests.R';relative='results/MOUSE_CD8_REFERENCE_MAP_01_v1/run01/m0_toy_mask_completion01_local'
 cmd=[exe,script,'.',relative];assert all(x.isascii() for x in cmd[1:])
 env=os.environ.copy();removed={k:env.pop(k) for k in list(env) if k.startswith('LC_') or k in ('LANG','LANGUAGE')};env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
 with (OUT/'logs/R_stdout.log').open('xb') as so,(OUT/'logs/R_stderr.log').open('xb') as se:
  p=subprocess.Popen(cmd,cwd=ROOT,env=env,stdout=so,stderr=se);t=time.monotonic()
  save(OUT/'logs/R_start.json',{'pid':p.pid,'start':now(),'argv':cmd,'cwd':str(ROOT),'child_locale_overrides_removed':removed});rc=p.wait()
 save(OUT/'logs/R_exit.json',{'pid':p.pid,'exit_code':rc,'elapsed':time.monotonic()-t,'end':now()});assert rc==0,'LOCAL_TYPED_TEST_RETURN_NO_RETRY'
 def rows(name):return list(csv.DictReader((OUT/name).open(encoding='utf-8-sig')))
 typed=rows('typed_mask_fixtures.csv');assert len(typed)==14 and all(x['pass']=='TRUE' for x in typed)
 produced=rows('actual_producer_exports.csv');assert len(produced)==2
 worker=(ROOT/f'scripts/governance/{PREFIX}worker.py').read_text();canon='preflight/author_cellstate_predict.R'
 assert canon in [x['actual_producer_file'] for x in produced] and canon in worker and canon in REQUIRED['environment']
 assert (OUT/'producer_fixture'/canon).is_file() and all(x['body_unchanged']=='TRUE' for x in produced)
 save(OUT/'producer_consumer_contract.json',{'actual_env_export_executed_on_frozen_author_definitions':True,'canonical':canon,'worker_reads_canonical':True,'core_requires_canonical':True,'collector_uses_same_REQUIRED':True,'source_function_content_unchanged':True,'no_author_toy_execution':True})
 save(OUT/'tests_receipt.json',{'status':'PASS_LOCAL_ONLY','typed_tests':14,'producer_exports':2,'R_syntax_scripts':len(rows('R_syntax.csv')),'network_calls':0,'RDS_reads':0,'remote_environment':'NOT_EXECUTED','prior34_22_R_tests':'NOT_RERUN'})
def worker():
 pre=preserve('pre');f=runtime_freeze('pre');diff_and_bind();local_R();post=preserve('post');g=runtime_freeze('post');assert pre==post and f==g
 save(OUT/'closure_receipt.json',{'status':'PASS_LOCAL_ONLY','input_runtime_prepost_unchanged':True})
def close(rc):
 good=rc==0 and (OUT/'closure_receipt.json').exists();status='TOY MASK LOCAL COMPLETION PREPARED / AWAITING CONTROLLER EXACT REMOTE GRANT' if good else 'RETURN / LOCAL TOY MASK COMPLETION FAILURE'
 receipt=json.loads((OUT/'tests_receipt.json').read_text()) if (OUT/'tests_receipt.json').exists() else {}
 text=f'''# Toy-mask completion01 local executor evidence

{status}

Local typed negative/positive checks={receipt.get('typed_tests','NOT_COMPLETED')}; actual env export expressions on frozen author function definitions={receipt.get('producer_exports','NOT_COMPLETED')}; parsed R scripts={receipt.get('R_syntax_scripts','NOT_COMPLETED')}. Actual child PID/exit/stdout/stderr and one R invocation in logs. No author classifier toys rerun locally, no Seurat package checks, no SSH/network/RDS/install. Prior accepted34/22/R suites reused, not rerun.

New env only adds typed/order evidence+mask validation and the separately authorized canonical author filename export. Both task SHA values are bound in runtime freeze. Helper permits names difference only when present names match unique exact query keys; numeric/character/NA/dimension/other-attribute/value/key/name errors rejected. Threshold0.95, default0.2,seed20260911,k,capture hook,source algorithm and1e-12 remain unchanged. Lossless dput evidence records actual/expected masks and attributes before remote comparison. This local test does not establish the previous remote mismatch was names-only.

Actual producer expressions now write author_cellstate_predict.R with unchanged source function content; local test checks actual worker read path and required/collector list. Old dot-named artifact remains untouched. Source/schema bytes and worker logic unchanged except isolated core import; new caller/adapter/base/core/bundle reference the approved new isolated root and new env/mask payload. Complete payload manifest and exact bounded diffs are supplied. No failed root reused; new remote root not created.

Original36/runtime14/52 failed artifacts/helpers preserved; new runtime freeze checked before/after. Canonical reference file41398167/query hash/receipt schema and scientific rules unchanged. All actual remote package/toy/serializer/reference/query-filehash completion remains pending a new exact grant. Synthetic binding grant is an injected backend fixture, not authorization; caller returns NOT_STARTED for absent mock root. Report does not claim M0 or remote environment PASS.

Runtime: runtime_freeze_pre.json binds active entry+adapter+worker/core/env/schema/mask and source dependencies plus local test helper; caller_bundle_binding.json shows actual staged source hashes. bounded_diff_manifest.csv and diffs/ disclose every copied-file change. producer_consumer_contract.json proves canonical path from actual producer to consumers. Final index self-excludes and includes actual exit receipts.

Suggested next instruction: Review exact diff,typed fixtures,producer-consumer contract and runtime freeze; then issue the new exact grant for original unfinished M0 only, no query readRDS or mapping.
'''
 (OUT/'TOY_MASK_LOCAL_executor_evidence.md').write_text(text,encoding='utf-8')
 files=[{'path':str(p.relative_to(OUT)).replace('\\','/'),'bytes':p.stat().st_size,'sha256':digest_file(p)} for p in sorted(OUT.rglob('*')) if p.is_file() and p.name!='output_manifest_toy_mask_local.json']
 save(OUT/'output_manifest_toy_mask_local.json',{'status':status,'files':files,'self_excluded':True,'runtime_freeze_sha256':digest_file(OUT/'runtime_freeze_pre.json'),'network_calls':0,'RDS_reads':0})
 print(json.dumps({'status':status,'tests':receipt,'files':len(files),'manifest_sha256':digest_file(OUT/'output_manifest_toy_mask_local.json'),'runtime_freeze_sha256':digest_file(OUT/'runtime_freeze_pre.json')}))
if __name__=='__main__':
 if len(sys.argv)>1 and sys.argv[1]=='worker':
  try:worker()
  except Exception:traceback.print_exc();sys.exit(1)
 else:
  OUT.mkdir(exist_ok=False);(OUT/'logs').mkdir()
  with (OUT/'logs/stdout.log').open('xb') as so,(OUT/'logs/stderr.log').open('xb') as se:
   p=subprocess.Popen([sys.executable,__file__,'worker'],stdout=so,stderr=se,env=dict(os.environ,PYTHONIOENCODING='utf-8'));save(OUT/'logs/start.json',{'pid':p.pid,'supervisor_pid':os.getpid(),'start':now()});rc=p.wait()
  save(OUT/'logs/exit.json',{'pid':p.pid,'exit_code':rc,'end':now()});close(rc);sys.exit(rc)
