"""Finish the same synthetic chain through QA-bound success/failure package gates."""
from pathlib import Path
import sys,json,copy,csv
from HUMAN_CD8_BIOLOGY_01_e2e_runtime_v1 import supervise,collect_identity,receipt_matches,manifest_for,verify_manifest,save,sha,launch_authorized,r_command
from HUMAN_CD8_BIOLOGY_01_e2e_delivery_v1 import evaluate
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/e2e_ir1_preflight01';TEST=RUN/'packaging_tests'
checks=[]
def test(n,value):
    checks.append(dict(test=n,expected=True,observed=bool(value),passed=bool(value)))
    assert value,n
# These processes are tiny synthetic process-wrapper fixtures, never R or analysis.
code=supervise([sys.executable,'-c','print("SYNTHETIC_PROCESS_SUCCESS")'],ROOT,TEST/'success_process')
success=collect_identity(TEST/'success_process');test('exit receipt identity success',code==0 and success['exit_code']==0)
code=supervise([sys.executable,'-c','import sys; print("SYNTHETIC_TOP_LEVEL_FAILURE",file=sys.stderr); sys.exit(7)'],ROOT,TEST/'failure_process')
failure=collect_identity(TEST/'failure_process');test('top level failure exit captured',code==7 and failure['exit_code']==7)
r=json.loads((TEST/'success_process/receipt.json').read_text(encoding='utf-8'));e=json.loads((TEST/'success_process/exit.json').read_text(encoding='utf-8'))
bad=copy.deepcopy(e);bad['pid']+=1;test('wrong PID exit refused',not receipt_matches(r,bad))
bad=copy.deepcopy(e);bad['identity_token']='other';test('reused identity token refused',not receipt_matches(r,bad))
test('process launched not analysis complete',r['stage']=='PROCESS_LAUNCHED' and not r['M0_ENTERED'] and not r['RDS_READ'] and not r['ANALYSIS_COMPLETE'])
try:launch_authorized({'science_allowed':False},{},'NO_SCRIPT','NO_OUTPUT')
except PermissionError:denied=True
else:denied=False
test('current E2E authorization cannot launch real science',denied)
remote=json.loads((RUN/'logs/remote_invocation_contract.json').read_text(encoding='utf-8'))
test('shared default invocation excludes local vanilla',r_command(remote['binary'],'X')==[remote['binary'],'-e','X'] and '--vanilla' not in remote['argv'] and remote['probe_passed'])
qa=json.loads((RUN/'logs/figure_visual_QA.json').read_text(encoding='utf-8'))
qa['file_hashes']=[dict(path='figures/'+n,sha256=sha(RUN/'figures'/n)) for n in qa['accepted_figures']]
save(RUN/'logs/figure_QA_bound.json',qa)
review=dict(pass_=True,scope='Synthetic interpretation only; reviewed report contains explicit no-human-evidence boundary',file_hashes=[dict(path='SYNTHETIC_chain_report.md',sha256=sha(RUN/'SYNTHETIC_chain_report.md')),dict(path='tables/claim_evidence_table.csv',sha256=sha(RUN/'tables/claim_evidence_table.csv'))])
review['pass']=review.pop('pass_');save(RUN/'logs/interpretation_review_bound.json',review)
artifacts=[p for sub in ('tables','figures') for p in (RUN/sub).glob('*') if p.is_file()]+[RUN/'SYNTHETIC_chain_report.md',RUN/'logs/numerical_receipt.json']
manifest=manifest_for(RUN,artifacts);test('manifest exact bytes sha',verify_manifest(RUN,manifest));save(TEST/'success_manifest.json',manifest)
ok,required=evaluate(RUN,'synthetic',success,qa,review,manifest);save(TEST/'success_package.json',ok)
test('whole synthetic package success after all gates',ok['status']=='SYNTHETIC_PACKAGE_COMPLETE' and not ok['controller_pass'])
ret,_=evaluate(RUN,'synthetic',failure,qa,review,manifest);save(TEST/'failure_package.json',ret);test('failed process never complete',not ret['evidence_package_complete'])
badqa=copy.deepcopy(qa);badqa['pass']=False
ret,_=evaluate(RUN,'synthetic',success,badqa,review,manifest);test('missing visual QA never complete',not ret['evidence_package_complete'])
badmanifest=copy.deepcopy(manifest);badmanifest[0]['sha256']='0'*64
ret,_=evaluate(RUN,'synthetic',success,qa,review,badmanifest);test('tampered manifest never complete',not ret['evidence_package_complete'])
badreview=copy.deepcopy(review);badreview['file_hashes'][0]['sha256']='0'*64
ret,_=evaluate(RUN,'synthetic',success,qa,badreview,manifest);test('stale interpretation review never complete',not ret['evidence_package_complete'])
ret,real_required=evaluate(RUN,'real',success,qa,review,manifest);save(TEST/'real_mode_rejection.json',ret)
test('synthetic success cannot become real science complete',not ret['evidence_package_complete'])
save(TEST/'required_synthetic_outputs.json',required);save(TEST/'required_real_outputs_not_executed.json',real_required)
save(RUN/'logs/packaging_tests.json',checks)
print(json.dumps(dict(tests=len(checks),passed=sum(x['passed'] for x in checks),status='SYNTHETIC_CHAIN_AND_PACKAGE_COMPLETE_REAL_NOT_EXECUTED')))
