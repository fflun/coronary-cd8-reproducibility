"""Finalize engineering evidence, protected baselines and requirement matrix. No RDS/SSH."""
from pathlib import Path
import json,csv,difflib,copy,socket
from unittest.mock import patch
from HUMAN_CD8_BIOLOGY_01_e2e_runtime_v1 import sha,save,launch_authorized,manifest_for,verify_manifest
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/e2e_ir1_preflight01'
pre=json.loads((OUT/'logs/protection_pre.json').read_text(encoding='utf-8'))
for x in pre:
    p=ROOT/x['path'];x['post_sha256']=sha(p);x['post_bytes']=p.stat().st_size;x['unchanged']=x['sha256']==x['post_sha256'] and x['bytes']==x['post_bytes']
assert all(x['unchanged'] for x in pre)
save(OUT/'logs/protection_post.json',pre)
historical=[]
sources=['results/HUMAN_CD8_BIOLOGY_01_v1/run01/tables/output_manifest.csv','results/HUMAN_CD8_BIOLOGY_01_v1/run02/recovery/run01_and_inputs_preservation.json','results/HUMAN_CD8_BIOLOGY_01_v1/run02/recovery/output_manifest.json','results/HUMAN_CD8_BIOLOGY_01_v1/run02/recovery_ir1/output_manifest.json']
for n in sources:
    p=ROOT/n
    if p.suffix=='.csv':
        with p.open(encoding='utf-8-sig',newline='') as f:entries=list(csv.DictReader(f))
    else:
        obj=json.loads(p.read_text(encoding='utf-8'));entries=obj if isinstance(obj,list) else obj['records']
    for x in entries:
        q=Path(x['path']);q=q if q.is_absolute() else ROOT/q
        assert q.suffix.lower()!='.rds','RDS file reads forbidden in this task'
        actual=sha(q);historical.append(dict(path=str(q),baseline_kind='PRIOR_SEALED_MANIFEST_NOT_NEW_LIVE_PRE',baseline_manifest=n,expected_sha256=x['sha256'],post_sha256=actual,bytes=q.stat().st_size,unchanged=actual==x['sha256'] and q.stat().st_size==int(x['bytes'])))
assert all(x['unchanged'] for x in historical)
save(OUT/'logs/historical_manifest_baseline_post.json',historical)
# Targeted tests of the final future-manifest guard; subprocess and execution mocked forbidden.
guard=[]
script=ROOT/'scripts/atlas/HUMAN_CD8_BIOLOGY_01_executor_e2e_candidate_v1.R'
base=dict(science_allowed=True,status='CONTROLLER_AUTHORIZED_REAL_RESUME',script_sha256=sha(script),implementation_files=[])
contract=dict(mode='default_Rscript',probe_passed=True,host=socket.gethostname(),cwd=str(Path.cwd()))
for label,items,expected in [('empty implementation manifest',[],'REVIEWED_IMPLEMENTATION_MANIFEST_REQUIRED'),('wrong helper hash',[dict(path=str(ROOT/'scripts/atlas/HUMAN_CD8_BIOLOGY_01_e2e_core_v1.R'),sha256='0'*64)],'IMPLEMENTATION_DEPENDENCY_HASH_CONFLICT')]:
    auth=copy.deepcopy(base);auth['implementation_files']=items
    with patch('HUMAN_CD8_BIOLOGY_01_e2e_runtime_v1.subprocess.run',side_effect=AssertionError('FORBIDDEN_PROCESS')),patch('HUMAN_CD8_BIOLOGY_01_e2e_runtime_v1.supervise',side_effect=AssertionError('FORBIDDEN_SCIENCE')):
        try:launch_authorized(auth,contract,script,OUT/'NEVER_CREATED_REAL_OUTPUT')
        except ValueError as e:observed=str(e)
        else:observed='UNEXPECTED'
    assert observed==expected
    guard.append(dict(test=label,expected=expected,observed=observed,passed=True,actual_launch=False))
assert not (OUT/'NEVER_CREATED_REAL_OUTPUT').exists()
save(OUT/'logs/implementation_manifest_guard_tests.json',guard)
# Exact paths per original Controller requirement row, not new scientific criteria.
mapping={
'R01':('RETAINED','report; logs/current_authorization.json'),
'R02':('HASH_VERIFIED','logs/protection_pre.json; logs/protection_post.json'),
'R03':('REUSED_PKEY_PASS','run04/logs/PKEY_fixture_results.csv; tables/synthetic_tests.csv'),
'R04':('REUSED_PKEY_PASS','run04/logs/PKEY_local_real54_closure.csv; PKEY AST equality'),
'R05':('LOCAL_SYNTHETIC_PASS','logs/local_invocation_contract.json; logs/synthetic.stdout'),
'R06':('E01_IMPLEMENTED_PROBED','logs/remote_invocation_contract.json; e2e_runtime_v1.py'),
'R07':('RETAINED_SYNTHETIC','tables/reference_overlap_availability.csv; tables/reference_view_intersections.csv'),
'R08':('RETAINED_NO_REAL_SCORE','logs/science_candidate.diff; original frozen program inputs'),
'R09':('SYNTHETIC_PASS','tables/new_axis_cell_scores.csv; tables/feature_information.csv; tables/synthetic_tests.csv'),
'R10':('RETAINED_SYNTHETIC','tables/synthetic_proportions.csv; tables/donor_condition_function_description.csv'),
'R11':('NO_UNRELATED_REFACTOR','logs/science_candidate.diff; retained donor median estimator'),
'R12':('E02_SYNTHETIC_PASS','tables/same_cluster_sensitivity.csv; tables/unit_function_effects.csv; tables/synthetic_tests.csv'),
'R13':('FROZEN_KEYS_RETAINED','logs/science_candidate.diff; prior reviewed unit-key probes'),
'R14':('E03_SYNTHETIC_PASS','tables/sensitivity_applicability_prelock.csv; tables/fixed_robustness.csv'),
'R15':('SYNTHETIC_PASS','tables/leave_one_unit_out.csv; logs/numerical_receipt.json'),
'R16':('E04_SYNTHETIC_PASS','tables/claim_evidence_table.csv; tables/feature_information.csv'),
'R17':('DESCRIPTIVE_CEILING_RETAINED','tables/claim_evidence_table.csv; SYNTHETIC_chain_report.md'),
'R18':('E05_SYNTHETIC_PACKAGE_PASS','figures/; logs/figure_QA_bound.json; packaging_tests/success_package.json; e2e_required_outputs_v1.json'),
'R19':('SYNTHETIC_NA_FAILURE_TESTED','packaging_tests/failure_package.json; packaging_tests/real_mode_rejection.json'),
'R20':('SYNTHETIC_SERIAL_ONLY','logs/local_invocation_contract.json; real resource peak NOT_EXECUTED'),
'R21':('PROTECTED','logs/protection_post.json; logs/historical_manifest_baseline_post.json'),
'R22':('REAL_PAUSE_RETAINED','logs/current_authorization.json; logs/implementation_manifest_guard_tests.json'),
'R23':('REAL_NOT_EXECUTED','packaging_tests/required_real_outputs_not_executed.json')}
with (ROOT/'results/tables/HUMAN-CD8-BIOLOGY-01_E2E_REVIEW_01_requirement_matrix_v1.csv').open(encoding='utf-8-sig',newline='') as f:rows=list(csv.DictReader(f))
for row in rows:
    row['e2e_ir1_status'],row['e2e_evidence']=mapping[row['id']];row['real_science_status']='NOT_EXECUTED_THIS_TASK'
with (OUT/'tables/requirement_matrix_e2e_ir1.csv').open('x',encoding='utf-8',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
for old,new,name in [('HUMAN_CD8_BIOLOGY_01_launch_run04_v1.py','HUMAN_CD8_BIOLOGY_01_e2e_runtime_v1.py','launch_runtime.diff'),('HUMAN_CD8_BIOLOGY_01_seal_run04_v1.py','HUMAN_CD8_BIOLOGY_01_e2e_delivery_v1.py','failure_seal_to_delivery.diff')]:
    a=ROOT/'scripts/atlas'/old;b=ROOT/'scripts/atlas'/new
    with (OUT/'logs'/name).open('x',encoding='utf-8') as f:f.write(''.join(difflib.unified_diff(a.read_text(encoding='utf-8').splitlines(True),b.read_text(encoding='utf-8').splitlines(True),fromfile=old,tofile=new)))
save(OUT/'logs/final_engineering_status.json',dict(status='IMPLEMENTATION READY / AWAITING CONTROLLER REVIEW',numerical_assertions=25,delivery_assertions=14,final_manifest_guard_assertions=2,prior_PKEY_reused=13,RDS_reads=0,human_new_scoring=0,server_science_launches=0,staging=0,science_run05_created=False,protected_live_pre_post_records=len(pre),historical_baseline_post_records=len(historical),real_scientific_result='NOT_EXECUTED',controller_pass=False))
files=[p for p in OUT.rglob('*') if p.is_file()]
files += list((ROOT/'scripts/atlas').glob('HUMAN_CD8_BIOLOGY_01_e2e_*'))+[script,ROOT/'reports/HUMAN-CD8-BIOLOGY-01-E2E-IR1_executor_evidence_v1.md']
files=[p for p in files if p.is_file()]
manifest=manifest_for(ROOT,sorted(set(files)));save(OUT/'logs/output_manifest.json',manifest)
assert verify_manifest(ROOT,manifest)
save(OUT/'logs/seal.json',dict(status='IMPLEMENTATION READY / AWAITING CONTROLLER REVIEW',output_records=len(manifest),manifest_sha256=sha(OUT/'logs/output_manifest.json'),human_analysis_completed=False,stop=True))
print(json.dumps(dict(output_records=len(manifest),manifest_sha256=sha(OUT/'logs/output_manifest.json'),live_pre_post=len(pre),historical_baseline_post=len(historical))))
