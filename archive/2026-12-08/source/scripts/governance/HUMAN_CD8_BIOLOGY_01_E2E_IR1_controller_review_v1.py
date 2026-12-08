"""Controller: existing engineering package, synthetic arithmetic and delivery guards only."""
from pathlib import Path
import csv,json,hashlib,sys,statistics,math
sys.dont_write_bytecode=True
root=Path(__file__).resolve().parents[2]
run=root/'results/HUMAN_CD8_BIOLOGY_01_v1/e2e_ir1_preflight01'
out=root/'results/HUMAN_CD8_BIOLOGY_01_v1/e2e_ir1_controller_review01'
out.mkdir(exist_ok=False)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def readj(p):return json.loads(Path(p).read_text(encoding='utf-8'))
def csvread(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def save(n,obj):
 with (out/n).open('x',encoding='utf-8',newline='\n') as f:json.dump(obj,f,ensure_ascii=False,indent=2,allow_nan=False);f.write('\n')
checks=[]
def record(n,ok,detail):checks.append(dict(check=n,pass_check=bool(ok),detail=detail))
manifest=readj(run/'logs/output_manifest.json')
record('74 output integrity',len(manifest)==74 and all((root/x['path']).stat().st_size==x['bytes'] and sha(root/x['path'])==x['sha256'] for x in manifest),len(manifest))
pre=readj(run/'logs/protection_pre.json')
record('204 live pre current integrity',len(pre)==204 and all(sha(root/x['path'])==x['sha256'] for x in pre),len(pre))
hist=readj(run/'logs/historical_manifest_baseline_post.json')
record('317 historical baseline current integrity',len(hist)==317 and all(sha(Path(x['path']))==x['expected_sha256'] for x in hist),len(hist))
tests=csvread(run/'tables/synthetic_tests.csv')
record('25 synthetic checks',len(tests)==25 and all(x['passed']=='TRUE' for x in tests),len(tests))
for fn,n in [('packaging_tests.json',14),('implementation_manifest_guard_tests.json',2)]:
 t=readj(run/'logs'/fn);record(fn,len(t)==n and all(x['passed'] for x in t),n)
def num(v):return None if v in ('','NA',None) else float(v)
def close(a,b):return a is None and b is None or a is not None and b is not None and abs(a-b)<1e-10
allunit=csvread(run/'tables/all_unit_effects.csv')
summary=csvread(run/'tables/cohort_direction_summary.csv')
groups={}
for r in allunit:groups.setdefault(tuple(r[k] for k in ('view','contrast','dataset','feature')),[]).append(r)
verified=0;bad=[]
for r in summary:
 key=tuple(r[k] for k in ('view','contrast','dataset','feature'))
 rows=groups[key];valid=[x for x in rows if x['applicable']=='TRUE' and num(x['effect']) is not None]
 vals=[num(x['effect']) for x in valid];med=statistics.median(vals) if vals else None
 qualified=[x for x in valid if num(x['n_candidate_qualifying'])>=3 and num(x['n_reference_qualifying'])>=5]
 same=None
 if qualified and med not in (None,0):same=sum((num(x['effect'])>0)-(num(x['effect'])<0)==(med>0)-(med<0) for x in qualified)/len(qualified)
 expected='CONSISTENT_WORKING_UNIT_DIRECTION' if len(qualified)>=6 and same is not None and same>=.7 else 'COVERAGE_LIMITED_OR_HETEROGENEOUS'
 ok=close(num(r['median_effect']),med) and close(num(r['qualified_agreement']),same) and int(r['n_qualified'])==len(qualified) and r['descriptive_consistency']==expected
 verified+=int(ok)
 if not ok:bad.append(key)
record('Independent synthetic unit direction arithmetic',not bad,dict(rows=len(summary),verified=verified,bad=bad[:10]))
# Invoke only pure delivery functions on already-generated synthetic evidence.
# Do not call launcher, supervisor, R, package writer, or scientific main.
sys.path.insert(0,str(root/'scripts/atlas'))
from HUMAN_CD8_BIOLOGY_01_e2e_delivery_v1 import evaluate
from HUMAN_CD8_BIOLOGY_01_e2e_runtime_v1 import collect_identity
process=collect_identity(run/'packaging_tests/success_process')
qa=readj(run/'logs/figure_QA_bound.json');review=readj(run/'logs/interpretation_review_bound.json')
full=readj(run/'packaging_tests/success_manifest.json')
base,_=evaluate(run,'synthetic',process,qa,review,full)
empty,_=evaluate(run,'synthetic',process,qa,review,[])
omitted_path='tables/new_axis_cell_scores.csv'
assert any(x['path']==omitted_path for x in full)
subset=[x for x in full if x['path']!=omitted_path]
omitted,_=evaluate(run,'synthetic',process,qa,review,subset)
save('delivery_guard_counterexamples.json',dict(baseline=base,empty_manifest=empty,
  omitted_required_hash_path=omitted_path,omitted_required_hash=omitted,
  source_files_modified=False,actual_scientific_completion=False))
record('Delivery must reject empty manifest',not empty['evidence_package_complete'],empty['status'])
record('Delivery must reject unhashed required output',not omitted['evidence_package_complete'],omitted['status'])
na_rows=[r for r in summary if r['applicable']=='FALSE']
misleading=[r for r in na_rows if any(num(r[n])==0 for n in ('nominal_candidates','nominal_references','measured_candidates','measured_references','contributing_candidates','contributing_references'))]
save('inapplicable_summary_numeric_zero_examples.json',dict(rows=len(na_rows),rows_with_zero_totals=len(misleading),examples=misleading[:2],scope_flag_and_effect_NA_preserved=True))
save('controller_checks.json',checks)
save('controller_integrity_and_scope.json',dict(STATUS_sha256=sha(root/'STATUS.md'),run05_local_exists=(run.parent/'run05').exists(),
 package_sha256=sha(run/'logs/output_manifest.json'),human_expression_read=False,RDS_reads=0,new_science_runs=0,
 receipt=readj(run/'logs/numerical_receipt.json')))
print(json.dumps(checks,ensure_ascii=False,indent=2))
