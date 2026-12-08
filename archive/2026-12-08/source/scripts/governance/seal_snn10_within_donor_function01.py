"""Delivery integrity only; no scientific recomputation or model execution."""
from pathlib import Path
import json,csv,hashlib,datetime,shutil
ROOT=Path(__file__).resolve().parents[2]
B=ROOT/'results/HUMAN_GSE314596_SNN10_WITHIN_DONOR_FUNCTION_01_v1/run01'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
now=lambda:datetime.datetime.now(datetime.timezone.utc).isoformat()
def dump(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
def load(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def csvrows(n):
 with (B/'tables'/n).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
assert not (B/'receipts/completion.json').exists(),'Delivery already complete; do not reseal blindly'
assert load(B/'receipts/preflight.json')['status']=='PASS'
assert load(B/'receipts/numeric_validation.json')==dict(status='PASS',checks=484,time=load(B/'receipts/numeric_validation.json')['time'],independent='R versus SciPy signed rank; CSV/stdlib medians; pairwise rank definition')
assert load(B/'receipts/visual_qa.json')['status']=='PASS'
for x in load(B/'receipts/input_pre_integrity.json'):
 p=Path(x['path']);assert p.stat().st_size==x['bytes'] and sha(p)==x['sha256'] and x['verified']
assert load(B/'receipts/input_post_integrity.json')==load(B/'receipts/input_pre_integrity.json')
F=ROOT/'reports/tasks/HUMAN-GSE314596-SNN10-WITHIN-DONOR-FUNCTION-01_freeze_v1.json'
assert sha(F)=='776e47c572afd1943fe169596f214ffdc1f668b05201c7a3cd8b5e02fc02c769'
for x in load(B/'inputs/execution_code_freeze.json'):
 p=Path(x['path']);assert sha(p)==x['sha256'];shutil.copy2(p,B/'code'/p.name)
shutil.copy2(Path(__file__),B/'code'/Path(__file__).name)
rowcounts={n:len(csvrows(n)) for n in ['donor_group_coverage.csv','paired_program_values.csv','primary_9_comparisons.csv','ge3_sensitivity_no_tests.csv','primary_leave_one_donor_out.csv','depth_context.csv','interpretation_matrix.csv','program_dictionary_reused.csv','numeric_checks.csv']}
assert rowcounts['donor_group_coverage.csv']==26 and rowcounts['paired_program_values.csv']==234
assert rowcounts['primary_9_comparisons.csv']==9 and rowcounts['ge3_sensitivity_no_tests.csv']==9
assert rowcounts['primary_leave_one_donor_out.csv']==126 and rowcounts['interpretation_matrix.csv']==9
assert rowcounts['program_dictionary_reused.csv']==23 and rowcounts['numeric_checks.csv']==484
assert all(x['PASS']=='True' for x in csvrows('numeric_checks.csv'))
for n in ['RESULTS.md','RUN_COMMANDS.md']:assert (B/'reports'/n).stat().st_size>100
for n in ['01_donor_differences','02_sensitivity']:
 assert (B/f'figures/{n}.png').read_bytes().startswith(b'\x89PNG')
 assert (B/f'figures/{n}.pdf').read_bytes().startswith(b'%PDF')
assert (B/'within-donor-sources.html').exists()
admin=[]
for n in ['PROJECT_CURRENT.md','STATUS.md']:
 target=B/'receipts'/('after_'+n);shutil.copy2(ROOT/n,target)
 admin.append(dict(file=n,before_sha256=sha(B/'administrative_before'/n),after_sha256=sha(target),reason='Authorized execution completion record; original administrative snapshot preserved, not scientific drift'))
dump(B/'receipts/administrative_updates.json',admin)
events=[json.loads(x) for x in (B/'logs/execution.jsonl').read_text(encoding='utf-8').splitlines()]
assert len([x for x in events if x['event']=='R_run' and x['exit']==0])==1
assert not [x for x in events if x['event']=='ERROR']
with (B/'logs/execution.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(dict(time=now(),event='DELIVERY_SEALED',status='EXECUTION COMPLETE / AWAITING ORCHESTRATOR REVIEW',initial_import_failure_preserved=True,no_next_stage=True))+'\n')
shutil.copy2(B/'logs/execution.jsonl',B/'logs/execution.jsonl.sealed')
assert sha(B/'logs/execution.jsonl')==sha(B/'logs/execution.jsonl.sealed')
dump(B/'receipts/completion.json',dict(time=now(),status='EXECUTION COMPLETE / AWAITING ORCHESTRATOR REVIEW',rowcounts=rowcounts,numeric_checks=484,input_control_pre_post=13,freeze_sha256=sha(F),successful_main_R_runs=1,main_donors=14,sensitivity_donors=18,sample37_retained=True,scientific_redefinition=False,server_used=False,notes='Initial missing SciPy dispatch corrected with existing private import adapter; no science ran during those failures. No new HLAII/disease tests.'))
files=sorted(p for p in B.rglob('*') if p.is_file() and p.name not in ['output_manifest.csv','manifest_verification.json'])
with (B/'output_manifest.csv').open('w',encoding='utf-8',newline='') as f:
 w=csv.DictWriter(f,fieldnames=['relative_path','bytes','sha256']);w.writeheader()
 for p in files:w.writerow(dict(relative_path=p.relative_to(B).as_posix(),bytes=p.stat().st_size,sha256=sha(p)))
with (B/'output_manifest.csv').open(encoding='utf-8',newline='') as f:rows=list(csv.DictReader(f))
for x in rows:
 p=B/x['relative_path'];assert p.stat().st_size==int(x['bytes']) and sha(p)==x['sha256']
dump(B/'receipts/manifest_verification.json',dict(time=now(),status='PASS',files=len(rows),manifest_sha256=sha(B/'output_manifest.csv'),exclusions='Manifest and this verification receipt are not self-hashed'))
print(json.dumps(dict(status='DELIVERY_COMPLETE',files=len(rows),rowcounts=rowcounts),ensure_ascii=False))
