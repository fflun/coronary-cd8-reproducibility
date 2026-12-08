"""One authorized local R invocation and evidence-bound closure; zero network/RDS."""
from pathlib import Path
import os,sys,json,csv,datetime,subprocess,shutil,time,ctypes,traceback
from MOUSE_CD8_REFERENCE_MAP_01_M0_ir1_v2_core import digest_file,verify_rows,save,table
ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/MOUSE_CD8_REFERENCE_MAP_01_v1/run01'
PRIOR=BASE/'m0_ir1_v2_local';OUT=BASE/'m0_local_R_resume01'
RTEST='scripts/governance/MOUSE_CD8_REFERENCE_MAP_01_M0_ir1_v2_local_R_tests.R'
OUTREL='results/MOUSE_CD8_REFERENCE_MAP_01_v1/run01/m0_local_R_resume01'
REQUIRED=['R_syntax_checks.csv','local_version_fixtures.csv','preflight/serializer_checks.csv','preflight/serializer.csv','local_R_receipt.txt']
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def preservation(stage):
 m=PRIOR/'output_manifest_local_chain_return.json'
 assert digest_file(m)=='68e61e4cc3bb19e1e15f48e0f3cc7276d30321f87e7244d4426420c73711e546'
 records=json.loads(m.read_text())['files'];verify_rows(PRIOR,records)
 freeze=PRIOR/'script_freeze_pre.json';assert digest_file(freeze)=='f6ec98a776fda08290d850f887946a015ef585fe219988f337b5e519d862c1d3'
 scripts=json.loads(freeze.read_text())['scripts'];verify_rows(ROOT,scripts)
 inputs=json.loads((PRIOR/'input_pre.json').read_text());verify_rows(ROOT,inputs)
 task=ROOT/'reports/tasks/MOUSE-CD8-REFERENCE-MAP-01_M0_local_R_resume01.md'
 assert digest_file(task)=='a4bf4a1bc62dd2e76c2b6537727ef92a23b61c96e9ab49b87320148f450dc4a1'
 result={'prior123':records,'original11scripts':scripts,'inherited_inputs':inputs,'task_sha256':digest_file(task),'all_unchanged':True}
 save(OUT/f'preservation_{stage}.json',result);return result
def status_from(e):
 ok=(e.get('python_reused') is True and e.get('r_exit')==0 and e.get('r_receipt_valid') is True and e.get('required_valid') is True and e.get('post_valid') is True and e.get('bundle_valid') is True and e.get('report_mock_pass') is True)
 return 'LOCAL CHAIN PREPARED / AWAITING CONTROLLER REMOTE-RESUME REVIEW' if ok else 'RETURN / LOCAL PREPARATION INCOMPLETE'
def mock_tests():
 good={'python_reused':True,'r_exit':0,'r_receipt_valid':True,'required_valid':True,'post_valid':True,'bundle_valid':True,'report_mock_pass':True}
 cases=[('Python_PASS_R_FAIL',dict(good,r_exit=1,r_receipt_valid=False),False),('R_PASS_REQUIRED_MISSING',dict(good,required_valid=False),False),('POST_MISSING',dict(good,post_valid=False),False),('ALL_RECEIPTS_VALID',good,True)]
 rows=[]
 for name,e,expected in cases:
  status=status_from(e);actual=status.startswith('LOCAL CHAIN PREPARED');assert actual==expected
  rows.append({'case':name,'expected_prepared':expected,'actual_status':status,'pass':True})
 table(OUT/'report_binding_mock_tests.csv',rows)
def read_csv(path):return list(csv.DictReader(path.open(encoding='utf-8-sig',newline='')))
def validate_r():
 assert all((OUT/p).is_file() for p in REQUIRED),'MISSING_R_REQUIRED'
 syntax=read_csv(OUT/'R_syntax_checks.csv');assert len(syntax)==3 and all(x['parsed']=='TRUE' for x in syntax),'R_PARSE_COVERAGE'
 versions=read_csv(OUT/'local_version_fixtures.csv');assert len(versions)==4 and all(x['expected']==x['actual'] for x in versions),'VERSION_FIXTURE'
 serializer=read_csv(OUT/'preflight/serializer_checks.csv');assert len(serializer)==6 and all(x['pass']=='TRUE' for x in serializer),'SERIALIZER_FIXTURE'
 receipt=(OUT/'local_R_receipt.txt').read_text();assert 'RDS_reads=0' in receipt and 'network_calls=0' in receipt and 'NOT_EXECUTED' in receipt
 return {'syntax_scripts':len(syntax),'version_fixtures':len(versions),'serializer_fixtures':len(serializer),'receipt':receipt}
def peak_rss(p):
 if os.name!='nt':return None
 class PMC(ctypes.Structure):
  _fields_=[('cb',ctypes.c_ulong),('PageFaultCount',ctypes.c_ulong)]+[(x,ctypes.c_size_t) for x in ['PeakWorkingSetSize','WorkingSetSize','QuotaPeakPagedPoolUsage','QuotaPagedPoolUsage','QuotaPeakNonPagedPoolUsage','QuotaNonPagedPoolUsage','PagefileUsage','PeakPagefileUsage']]
 v=PMC();v.cb=ctypes.sizeof(v);fn=ctypes.windll.psapi.GetProcessMemoryInfo
 fn.argtypes=[ctypes.c_void_p,ctypes.POINTER(PMC),ctypes.c_ulong];fn.restype=ctypes.c_int
 return int(v.PeakWorkingSetSize) if fn(ctypes.c_void_p(int(p._handle)),ctypes.byref(v),v.cb) else None
def main():
 OUT.mkdir(exist_ok=False);(OUT/'logs').mkdir();e={'python_reused':False,'r_exit':None,'r_receipt_valid':False,'required_valid':False,'post_valid':False,'bundle_valid':False,'report_mock_pass':False};error=None
 helper={'path':str(Path(__file__).relative_to(ROOT)).replace('\\','/'),'bytes':Path(__file__).stat().st_size,'sha256':digest_file(__file__)}
 save(OUT/'helper_freeze_pre.json',helper)
 try:
  pre=preservation('pre')
  oldpy=json.loads((PRIOR/'logs/python_tests_exit.json').read_text());tests=read_csv(PRIOR/'local_tests.csv')
  assert oldpy['exit_code']==0 and len(tests)==34 and all(x['status']=='PASS' for x in tests)
  e['python_reused']=True;save(OUT/'reused_Python_receipt.json',{'source':str(PRIOR/'local_tests.csv'),'sha256':digest_file(PRIOR/'local_tests.csv'),'exit':oldpy,'tests':34,'action':'REUSED_NOT_RERUN'})
  mock_tests();e['report_mock_pass']=True
  rscript=shutil.which('Rscript');assert rscript
  for rel in [RTEST,OUTREL,'.']:assert rel.isascii()
  assert (ROOT/RTEST).is_file()
  cmd=[rscript,RTEST,'.',OUTREL]
  env=os.environ.copy();removed={k:env.pop(k) for k in list(env) if k.startswith('LC_') or k in ('LANG','LANGUAGE')}
  env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
  start=time.monotonic();peak=0
  save(OUT/'launcher_contract.json',{'argv':cmd,'cwd':str(ROOT),'ASCII_R_arguments':True,'test_source_sha256':digest_file(ROOT/RTEST),'removed_child_locale_overrides':removed,'OS_locale_changed':False,'warnings_suppressed':False,'max_R_invocations':1})
  with (OUT/'logs/R_stdout.log').open('xb') as so,(OUT/'logs/R_stderr.log').open('xb') as se:
   p=subprocess.Popen(cmd,cwd=ROOT,env=env,stdout=so,stderr=se)
   save(OUT/'logs/R_start.json',{'pid':p.pid,'supervisor_pid':os.getpid(),'start':now(),'argv':cmd,'cwd':str(ROOT)})
   while p.poll() is None:
    observed=peak_rss(p)
    if observed is not None:peak=max(peak,observed)
    time.sleep(.05)
   e['r_exit']=p.returncode
  save(OUT/'logs/R_exit.json',{'pid':p.pid,'exit_code':p.returncode,'end':now(),'elapsed_seconds':time.monotonic()-start,'peak_RSS_bytes_observed':peak,'internal_threads_requested':1})
  assert e['r_exit']==0,'ACTUAL_LOCAL_R_FAILED_NO_RETRY'
  validation=validate_r();e['r_receipt_valid']=True;e['required_valid']=True;save(OUT/'R_validation.json',validation)
  from MOUSE_CD8_REFERENCE_MAP_01_M0_ir1_v2_entry import bundle
  b=bundle(ROOT,PRIOR/'script_freeze_pre.json')
  save(OUT/'bundle_manifest.json',{'files':[{k:v for k,v in row.items() if k!='b64'} for row in b['files']],'script_freeze_sha256':b['script_freeze_sha256'],'source_bytes_verified':True,'network_calls':0,'action':'PREPARED_NOT_TRANSMITTED'})
  e['bundle_valid']=True
 except Exception as ex:
  error=repr(ex)
  (OUT/'logs/local_error.log').write_text(traceback.format_exc(),encoding='utf-8')
 finally:
  try:
   post=preservation('post');e['post_valid']=post==pre
   assert digest_file(__file__)==helper['sha256'];save(OUT/'helper_freeze_post.json',helper)
  except Exception as ex:error=(error or '')+'; post: '+repr(ex);e['post_valid']=False
  status=status_from(e);save(OUT/'stage_status.json',{'status':status,'receipts':e,'error':error,'network_calls':0,'RDS_reads':0,'remote':'NOT_EXECUTED'})
  table(OUT/'stage_status.csv',[{'stage':k,'verified':v,'source':'actual/reused receipts; see stage_status.json'} for k,v in e.items()])
  rword='ACTUALLY_TESTED: original R parser/base-R version/serializer fixtures passed.' if e['r_exit']==0 and e['r_receipt_valid'] and e['required_valid'] else 'NOT COMPLETED: local R parsing/fixtures have not passed all receipt/content checks.'
  text=f'''# LOCAL R resume01 executor evidence

## Status
{status}

REUSED: prior34 Python PASS checks and original11-script freeze, verified by hash; not rerun.
{rword}
PREPARED: bundle valid={e['bundle_valid']}; no files transmitted.
ACTUALLY_TESTED: four predefined report-binding mocks passed={e['report_mock_pass']}. Nonzero R exit,missing fixture or missing post cannot yield PREPARED.
INTEGRITY: inherited inputs/123 prior files/11 scripts preserved={e['post_valid']}. New helper separately frozen before/after. Old reports and scripts not edited.
NOT_EXECUTED: remote R4.5.3/packages/toy, real reference/cache/schema/queryhash, mapping/M1-M4/C1.

## Invocation and scope
One actual local R invocation only. Explicit cwd is original project root; script,root='.',out arguments are ASCII relative paths. Source script bytes unchanged. Locale overrides removed only from child environment and recorded; warnings were not suppressed. Local R4.6.1 is only a parser/synthetic I/O runtime. Actual PID/start/exit/stdout/stderr/elapsed/observed peak RSS in logs. Zero SSH/SFTP/network/RDS/install;STATUS and memberships unchanged.

## Evidence-bound closure
stage_status.json binds current narrative to actual exit,validated fixture contents,reused Python receipt,bundle check,pre/post and report mocks. New output manifest indexes this delivery; previous incorrect report is not used as completion evidence. Synthetic fixtures are not biological findings or real M0 outputs.

Observed error: {error or 'none'}.

Suggested next instruction: Review these exact local receipts and bundle/script freeze; only then explicitly decide whether to authorize original M0 remote recovery. Do not start mapping.
'''
  (OUT/'LOCAL_R_resume01_executor_evidence.md').write_text(text,encoding='utf-8')
  save(OUT/'logs/local_completion_receipt.json',{'pid':os.getpid(),'status':status,'end':now(),'R_invocations':1 if e['r_exit'] is not None else 0})
  files=[{'path':str(p.relative_to(OUT)).replace('\\','/'),'bytes':p.stat().st_size,'sha256':digest_file(p)} for p in sorted(OUT.rglob('*')) if p.is_file() and p.name!='output_manifest_local_R_resume01.json']
  save(OUT/'output_manifest_local_R_resume01.json',{'status':status,'files':files,'helper':helper,'self_excluded':True,'original_script_freeze_sha256':digest_file(PRIOR/'script_freeze_pre.json'),'prior_return_manifest_sha256':digest_file(PRIOR/'output_manifest_local_chain_return.json'),'network_calls':0,'RDS_reads':0})
  print(json.dumps({'status':status,'error':error,'files':len(files),'manifest_sha256':digest_file(OUT/'output_manifest_local_R_resume01.json')}))
 return 0 if status.startswith('LOCAL CHAIN PREPARED') else 1
if __name__=='__main__':sys.exit(main())
