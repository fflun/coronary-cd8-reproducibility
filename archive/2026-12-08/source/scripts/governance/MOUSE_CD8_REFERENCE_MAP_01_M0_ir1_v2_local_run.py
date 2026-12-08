"""Actual LOCAL-ONLY preparation supervisor and evidence seal. No network/RDS."""
from pathlib import Path
import sys,json,os,subprocess,datetime,ast,shutil,traceback
from MOUSE_CD8_REFERENCE_MAP_01_M0_ir1_v2_core import *
ROOT=Path(__file__).resolve().parents[2];BASE=ROOT/'results/MOUSE_CD8_REFERENCE_MAP_01_v1/run01';OUT=BASE/'m0_ir1_v2_local'
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def integrity(stage):
 manifests=['results/tables/MOUSE-CD8-REFERENCE-MAP-01_authorization_freeze_v1.json','results/tables/MOUSE-CD8-REFERENCE-MAP-01_M0-IR1_freeze_v1.json','results/tables/MOUSE-CD8-REFERENCE-MAP-01_M0-IR1_local_chain_freeze_v1.json']
 rows=[]
 for name in manifests:
  m=json.loads((ROOT/name).read_text());verify_rows(ROOT,m['inputs'])
  rows.extend(dict(x,authority=name) for x in m['inputs'])
 for name in ('resume01/output_manifest_return.json','m0_ir1_01/output_manifest_M0_ir1.json'):
  p=BASE/name;m=json.loads(p.read_text());base=BASE if name.startswith('resume01/') else p.parent
  verify_rows(base,m['files']);verify_rows(ROOT,m['scripts'])
  rows.extend({'path':str((base/x['path']).relative_to(ROOT)).replace('\\','/'),'bytes':x['bytes'],'sha256':x['sha256'],'authority':name} for x in m['files'])
  rows.extend(dict(x,authority=name) for x in m['scripts'])
 save(OUT/f'input_{stage}.json',rows);return rows
def freeze(stage):
 files=sorted((ROOT/'scripts/governance').glob(PREFIX+'*'))
 files += [ROOT/'scripts/governance/MOUSE_CD8_REFERENCE_MAP_01_M0_ir1_env.R',ROOT/SOURCE_ROOT/'R/main.R',ROOT/SOURCE_ROOT/'R/utils.R']
 rows=[{'path':str(p.relative_to(ROOT)).replace('\\','/'),'bytes':p.stat().st_size,'sha256':digest_file(p)} for p in files if p.is_file()]
 save(OUT/f'script_freeze_{stage}.json',{'scripts':rows,'time':now(),'role':'LOCAL preparation scripts and immutable reused dependencies'});return rows
def command(name,cmd):
 with (OUT/f'logs/{name}_stdout.log').open('xb') as so,(OUT/f'logs/{name}_stderr.log').open('xb') as se:
  p=subprocess.Popen(cmd,stdout=so,stderr=se,env=dict(os.environ,PYTHONIOENCODING='utf-8',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1'))
  save(OUT/f'logs/{name}_start.json',{'pid':p.pid,'argv':cmd,'start':now(),'network_authorized':False,'RDS_authorized':False});rc=p.wait()
 save(OUT/f'logs/{name}_exit.json',{'pid':p.pid,'exit_code':rc,'end':now()});assert rc==0,name+' FAILED; preserve evidence and RETURN'
def worker():
 before=integrity('pre');scripts=freeze('pre')
 checks=[]
 for row in scripts:
  p=ROOT/row['path']
  if p.suffix=='.py':ast.parse(p.read_text(encoding='utf-8'));checks.append({'path':row['path'],'check':'Python AST syntax','status':'PASS'})
 table(OUT/'syntax_python.csv',checks)
 save(OUT/'stage_contract.json',stage_contract())
 rscript=shutil.which('Rscript');assert rscript,'Local R parser unavailable: actual remote gate stays unexecuted'
 command('python_tests',[sys.executable,str(ROOT/f'scripts/governance/{PREFIX}tests.py'),str(ROOT),str(OUT)])
 command('R_syntax_synthetic',[rscript,str(ROOT/f'scripts/governance/{PREFIX}local_R_tests.R'),str(ROOT),str(OUT)])
 from MOUSE_CD8_REFERENCE_MAP_01_M0_ir1_v2_entry import bundle
 b=bundle(ROOT,OUT/'script_freeze_pre.json')
 save(OUT/'bundle_manifest.json',{'files':[{k:v for k,v in x.items() if k!='b64'} for x in b['files']],'script_freeze_sha256':b['script_freeze_sha256'],'transport_executed':False})
 req=[
 ('authority','local_chain_task + inherited contracts','integrity pre/post','verified original36/IR1/local appendix + previous42+10 artifacts','none locally'),
 ('sidecar scope','explicit SCOPES and exact key lock','sidecar_scope.csv + negative fixtures','5x1757; targeted70/13 internal,9 external;29/29/5 units','remote query content NOT_EXECUTED'),
 ('package version','reuse immutable env E1 exact DESCRIPTION+compareVersion','local_version_fixtures.csv','base-R semantic fixtures only','remote11 DESCRIPTION/load/session NOT_EXECUTED'),
 ('author interface/toys','immutable env_body.R and staged exact main.R','R syntax + source hash + bundle manifest','code prepared; original legal toy/capture goals retained','real pinned R/toy NOT_EXECUTED'),
 ('serializer','original explicit character/numeric block','preflight/serializer_checks.csv','actual local positive/negative base-R I/O','remote runtime NOT_EXECUTED'),
 ('transport','START / INSPECT_EXISTING / COLLECT','mock_transport receipts and local_tests.csv','timeout/disconnect never repeat START;30s mocked backoff;STOP persists','no SSH or remote PID observations'),
 ('reference acquisition','fixed URL worker cache/hash stage','mock acquisition/cache and syntax','bytes/MD5/SHA guarded;partials preserved;two attempts maximum','real file NOT_EXECUTED'),
 ('reference schema','schema.R','R parser + stage contract','one reference read intent;assays/VF/ninelevels/PCA/UMAP/species','real schema NOT_EXECUTED'),
 ('query integrity','worker verified_hash only','synthetic byte stream tests/full mock pipeline','file SHA/prepost;no query readRDS','real file hash NOT_EXECUTED'),
 ('closure','collector required coverage + status checks','positive/negative synthetic closure fixture','missing/uncollected/hash mismatch/nonzero exit/query read rejected','actual M0 package NOT_EXECUTED'),
 ('resources/dependencies','single local test process per stage;future singleR','actual PID/exit + stage_contract','local R version explicitly not server version;no installs','server CPU/RSS NOT_EVALUATED'),
 ('terminal','local supervisor/report/index','LOCAL_CHAIN_executor_evidence.md','stop awaiting Controller remote-resume review','remote authorization file and output root need Controller lock')]
 table(OUT/'requirements_implementation_evidence_gap.csv',[dict(zip(['requirement','implementation','evidence','validated_scope','remaining_gap'],r)) for r in req])
 after=integrity('post');post=freeze('post');assert before==after and scripts==post
 save(OUT/'local_worker_result.json',{'status':'LOCAL_TESTS_COMPLETE_PENDING_SUPERVISOR_EXIT','network_calls':0,'RDS_reads':0,'remote_R':'NOT_EXECUTED','mapping':'NOT_EXECUTED','time':now()})
 print('Local chain tests and integrity complete; remote remains paused.',flush=True)
def seal(rc):
 passed=rc==0;tests=json.loads((OUT/'test_summary.json').read_text()) if (OUT/'test_summary.json').exists() else {'tests':0}
 status='LOCAL CHAIN PREPARED / AWAITING CONTROLLER REMOTE-RESUME REVIEW' if passed else 'RETURN / LOCAL CHAIN TEST FAILURE'
 report=f'''# LOCAL CHAIN executor evidence

## Execution status
{status}

## Completed locally
Explicit nine-table adapter and exact frozen-ID scope checks, synthetic duplicate/missing/wrong-scope/external-HOLD rejection tests, transport START/INSPECT/COLLECT mocks, fixed-reference acquisition/cache mock, hash and complete producer-consumer mock, bounded collection and required-artifact tests. Python tests: {tests['tests']}. Actual local R parsed prepared R code and ran only base-R version/serializer fixtures. Local R4.6.1 is a syntax/I/O test runtime, NOT the frozen remote R4.5.3 environment.

Prepared whole M0 chain: source hash and reused environment → fixed reference/cache → single reference schema read → query streaming hash → pre/post → actual-exit/required-artifact collector and seal. Separate staged code/bundle manifest; no network call was made. The existing immutable env E1–E4 script is reused as `code/env_body.R`, hash-bound in both script freeze and bundle, not silently edited. All new scripts use the authorized v2 prefix. Current mock fixtures explicitly remain SYNTHETIC, including files with example remote paths; none is a real reference receipt.

## Inputs / identity preservation
Original36 inputs, IR1/local-chain appendices and both prior RETURN packages checked before/after. Five full cell tables each1757; targeted original70 and13 remain internal, original9 remains9 external historical HOLD. Both unit tables29; identifier subset5. Exact IDs checked, not counts alone. No table/membership/STATUS change;29 units are not interpreted as29 mice. All old scripts/errors remain unchanged.

## Execution and scope
Actual local child PIDs/start/exit/stdout/stderr are in logs; supervisor exit_code={rc}. Scripts frozen before local tests and checked after. No SSH/SFTP/download, no real RDS reads, no remote R/package check/install, no projection/classification or M1–M4/C1. Sequential local tests use one worker and one requested internal thread; no simultaneous server work.

## Limitations and required Controller decision
This is local code-chain preparation ONLY, not environment PASS or M0 PASS. Real pinned-package loading, DESCRIPTION, author/capture toys, reference bytes/MD5/SHA/schema/species/ndim and query file hashes remain NOT_EXECUTED. Remote start requires a new explicit Controller grant with status CONTROLLER_AUTHORIZED_REMOTE_RESUME, exact script_freeze SHA and approved remote root; current local-only freeze cannot unlock it. Prepared remote root is {REMOTE}, a proposed isolated path for review, not created or authorized by this report. Any alternative root needs explicit reviewed binding, never a silent fallback.

Before remote execution Controller should review stage_contract.json, requirements_implementation_evidence_gap.csv, bundle_manifest.json and transport/collection tests. Prepared START attempts once; any failure then inspects rather than resending startup; duplicate START is blocked. User recovery after persistent STOP requires a separate explicit review, not automatic periodic retries. Scientific method, markers, thresholds, reference, versions and memberships unchanged.

## Outputs
This directory is the sole local evidence root. output_manifest_local_chain.json indexes exact files, bytes and SHA256 with self-exclusion. Script freeze records include all new code and immutable env/source dependencies. No current M0 completion manifest or fake zero-label output is created.

Suggested next instruction: Review this local chain and exact script freeze, then explicitly authorize the original Executor's remaining remote M0 under an approved isolated root; no query RDS read or mapping.
'''
 (OUT/'LOCAL_CHAIN_executor_evidence.md').write_text(report,encoding='utf-8')
 files=[{'path':str(p.relative_to(OUT)).replace('\\','/'),'bytes':p.stat().st_size,'sha256':digest_file(p)} for p in sorted(OUT.rglob('*')) if p.is_file() and p.name!='output_manifest_local_chain.json']
 save(OUT/'output_manifest_local_chain.json',{'status':status,'self_excluded':True,'files':files,'script_freeze_pre_sha256':digest_file(OUT/'script_freeze_pre.json'),'network_calls':0,'RDS_reads':0,'remote_environment':'NOT_EXECUTED','real_M0':'NOT_EXECUTED'})
 print(json.dumps({'status':status,'files':len(files),'manifest_sha256':digest_file(OUT/'output_manifest_local_chain.json')}))
if __name__=='__main__':
 if len(sys.argv)>1 and sys.argv[1]=='worker':
  try:worker()
  except Exception:
   traceback.print_exc();sys.exit(1)
 else:
  OUT.mkdir(exist_ok=False);(OUT/'logs').mkdir()
  with (OUT/'logs/local_stdout.log').open('xb') as so,(OUT/'logs/local_stderr.log').open('xb') as se:
   p=subprocess.Popen([sys.executable,__file__,'worker'],stdout=so,stderr=se,env=dict(os.environ,PYTHONIOENCODING='utf-8'))
   save(OUT/'logs/local_start.json',{'pid':p.pid,'supervisor_pid':os.getpid(),'start':now(),'network':False,'RDS':False});rc=p.wait()
  save(OUT/'logs/local_exit.json',{'pid':p.pid,'exit_code':rc,'end':now()});seal(rc);sys.exit(rc)
