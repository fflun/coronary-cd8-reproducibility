"""Seal Controller's local engineering acceptance; no science or server operations."""
from pathlib import Path
import csv, hashlib, json, datetime
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/e2e_ir1_closeout01'
DEST=ROOT/'results/tables/HUMAN-CD8-BIOLOGY-01-E2E-IR1-CLOSEOUT-01_acceptance_freeze_v1.json'
def sha(p):
    p=Path(p);assert p.suffix.lower()!='.rds'
    return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads(Path(p).read_text(encoding='utf-8'))
def rec(p):
    p=Path(p);return dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p))
assert not DEST.exists()
manifest=read(RUN/'logs/output_manifest.json')
assert len(manifest)==24 and len({x['path'] for x in manifest})==24
assert all(rec(ROOT/x['path'])==x for x in manifest)
pre=read(RUN/'logs/input_pre_post.json')
assert len(pre)==390 and len({x['path'] for x in pre})==390
old_status='7dac73a91e08bdc64c7c0361dea0d384ec3ec6bfac9b34dea5fc1a17c0bf8b96'
status=(ROOT/'STATUS.md').read_text(encoding='utf-8')
start=status.index('## 2026-09-10 Human E2E-IR1局部工程修订正式验收')
end=status.index('## 2026-09-10 Human工程局部收口授权 / Mouse暂停')
reconstructed=status[:start]+status[end:]
assert hashlib.sha256(reconstructed.encode('utf-8')).hexdigest()==old_status
status_records=[]
for x in pre:
    assert x['sha256']==x['post_sha256'] and x['unchanged'] is True
    if x['path']=='STATUS.md':
        assert x['sha256']==old_status
        status_records.append(dict(path='STATUS.md',pre_and_executor_post_sha256=old_status,
                                   controller_admin_post=rec(ROOT/'STATUS.md'),
                                   reason='CONTROLLER_ACCEPTANCE_ADMIN_APPEND_ONLY',
                                   prior_content_exactly_reconstructed=True))
    else:
        now=rec(ROOT/x['path']);assert all(now[k]==x[k] for k in ('path','bytes','sha256'))
assert len(status_records)==1
checks=read(ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/e2e_ir1_closeout_controller_review01/controller_checks.json')
assert checks['passed']==31 and checks['failed']==0 and checks['STATUS_pre_acceptance_sha256']==old_status
cases=read(RUN/'logs/H1_cases.json')
assert len(cases)==42 and all(x['passed'] and x['actual']==x['expected'] for x in cases)
with (RUN/'tables/H2_pure_function_cases.csv').open(encoding='utf-8',newline='') as f:h2=list(csv.DictReader(f))
assert len(h2)==4 and all(x['passed']=='TRUE' for x in h2)
with (ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/run04/logs/PKEY_fixture_results.csv').open(encoding='utf-8-sig',newline='') as f:pkey=list(csv.DictReader(f))
assert len(pkey)==13 and all(x['pass']=='TRUE' for x in pkey)
paths=[
 'reports/HUMAN-CD8-BIOLOGY-01-E2E-IR1-CLOSEOUT-01_controller_acceptance_v1.md',
 'reports/tasks/HUMAN-CD8-BIOLOGY-01-E2E-IR1-CLOSEOUT-01_executor_task_v1.md',
 'results/tables/HUMAN-CD8-BIOLOGY-01-E2E-IR1-CLOSEOUT-01_task_freeze_v1.json',
 'results/HUMAN_CD8_BIOLOGY_01_v1/e2e_ir1_closeout_controller_review01/controller_checks.json',
 'results/HUMAN_CD8_BIOLOGY_01_v1/e2e_ir1_closeout01/logs/output_manifest.json',
 'results/HUMAN_CD8_BIOLOGY_01_v1/e2e_ir1_closeout01/logs/seal.json',
 'scripts/governance/HUMAN_CD8_BIOLOGY_01_E2E_IR1_CLOSEOUT_01_controller_review.py',
 'scripts/governance/HUMAN_CD8_BIOLOGY_01_E2E_IR1_CLOSEOUT_01_seal_acceptance.py',
 'STATUS.md']
obj=dict(task_id='HUMAN-CD8-BIOLOGY-01-E2E-IR1-CLOSEOUT-01',
 status='PASS / LOCAL ENGINEERING CLOSEOUT COMPLETE / REVIEWED IMPLEMENTATION CANDIDATE',
 utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
 verified=dict(executor_artifacts=24,executor_H1_cases=42,executor_H2_cases=4,
               controller_checks=31,executor_pre_post=390,post_admin_unchanged_nonstatus=389,
               PKEY_records=13,summary_rows=798,inapplicable_rows=338,NA_entries=2028,
               applicable_rows_unchanged=460),
 artifacts=[rec(ROOT/p) for p in paths],
 reviewed_implementation=[rec(ROOT/'scripts/atlas'/n) for n in
  ('HUMAN_CD8_BIOLOGY_01_e2e_closeout_core_v1.R','HUMAN_CD8_BIOLOGY_01_e2e_closeout_delivery_v1.py')],
 status_admin_transition=status_records[0],
 production_entry_adopted=False,API_adoption_required='evaluate dict return and explicit new core reference',
 real_scientific_result='INCOMPLETE / NOT EXECUTED BY THIS CLOSEOUT',
 RDS_reads=0,server_connections=0,full_numerical_chain_rerun=False,
 run05_authorized=False,mouse_authorized=False,next_stage_authorized=False)
with DEST.open('x',encoding='utf-8',newline='\n') as f:json.dump(obj,f,ensure_ascii=False,indent=2);f.write('\n')
print(json.dumps(dict(acceptance=rec(DEST),status=rec(ROOT/'STATUS.md'),verified=obj['verified']),ensure_ascii=False,indent=2))
