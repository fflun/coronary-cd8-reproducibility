"""Controller administrative freeze; no scientific computation or server access."""
from pathlib import Path
import hashlib,json,datetime
root=Path(__file__).resolve().parents[2]
stem='HUMAN-CD8-BIOLOGY-01-E2E-IR1-CLOSEOUT-01'
destination=root/'results/tables'/f'{stem}_task_freeze_v1.json'
assert not destination.exists()
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
def readj(p):return json.loads(Path(p).read_text(encoding='utf-8'))
def record(p):return dict(path=Path(p).relative_to(root).as_posix(),bytes=Path(p).stat().st_size,sha256=sha(p))
old_status='d4da967d01d8f17724cf3103cfe207e3c081a79c707559421b59070136cb44d8'
new_status=sha(root/'STATUS.md')
assert sha(root/'results/HUMAN_CD8_BIOLOGY_01_v1/run02/inputs/STATUS.md')==old_status
run=root/'results/HUMAN_CD8_BIOLOGY_01_v1/e2e_ir1_preflight01'
manifest=readj(run/'logs/output_manifest.json')
assert len(manifest)==74
assert all(sha(root/x['path'])==x['sha256'] and (root/x['path']).stat().st_size==x['bytes'] for x in manifest)
oldrecords=readj(run/'logs/protection_pre.json')
historic=readj(run/'logs/historical_manifest_baseline_post.json')
admin_exceptions=[]
for x in oldrecords+historic:
 p=(root/x['path']).resolve();expected=x.get('expected_sha256',x.get('sha256'))
 if p==(root/'STATUS.md').resolve():
  assert expected==old_status
  admin_exceptions.append(dict(path='STATUS.md',expected_old_sha256=expected,current_sha256=new_status,status='AUTHORIZED_CONTROLLER_ADMIN_UPDATE'))
 else:assert sha(p)==expected,str(p)
sources=[root/'AGENTS.md',root/'STATUS.md',root/f'reports/tasks/{stem}_executor_task_v1.md',
 root/'reports/tasks/HUMAN-CD8-BIOLOGY-01_executor_task_v1.md',
 root/'reports/tasks/HUMAN-CD8-BIOLOGY-01-E2E-IR1_revision_plan_v1.md',
 root/'reports/HUMAN-CD8-BIOLOGY-01-E2E-IR1_controller_review_v1.md',
 root/'reports/reviews/2026-09-10_mouse_human_integrated_scientific_audit_v1.md',
 root/'reports/reviews/2026-09-10_mouse_human_integrated_audit_checks_v2.json',
 run/'logs/output_manifest.json',run/'logs/seal.json',
 run/'logs/protection_pre.json',run/'logs/protection_post.json',run/'logs/historical_manifest_baseline_post.json',
 root/'results/tables/HUMAN-CD8-BIOLOGY-01_input_manifest_v1.json',
 root/'results/tables/HUMAN-CD8-BIOLOGY-01_program_freeze_v1.json',
 root/'results/tables/HUMAN-CD8-BIOLOGY-01_task_freeze_v1.json']
sources.extend(root/x['path'] for x in manifest)
inputs=[record(p) for p in sorted(set(sources))]
freeze=dict(task_id=stem,parent_task='HUMAN-CD8-BIOLOGY-01-E2E-IR1',
 status='AUTHORIZED_FOR_LOCAL_ENGINEERING_CLOSEOUT_ONLY',utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
 taskbook=record(root/f'reports/tasks/{stem}_executor_task_v1.md'),inputs=inputs,
 original_74_manifest_sha256=sha(run/'logs/output_manifest.json'),
 status_admin_transition=dict(old_snapshot='results/HUMAN_CD8_BIOLOGY_01_v1/run02/inputs/STATUS.md',old_sha256=old_status,
  current_path='STATUS.md',current_sha256=new_status,reason='User-authorized Controller administrative progress update; old scientific states preserved'),
 historical_status_exception_records=admin_exceptions,
 authorization_source_thread='01a0894c-27f4-7ae1-99fc-1b7ca5a496f1',
 executor_thread='01a03e7a-e3f0-74a3-8091-640df910f5b5',
 allowed_output='results/HUMAN_CD8_BIOLOGY_01_v1/e2e_ir1_closeout01',
 science_allowed=False,RDS_read_allowed=False,server_science_allowed=False,run05_allowed=False,mouse_allowed=False)
with destination.open('x',encoding='utf-8',newline='\n') as f:json.dump(freeze,f,ensure_ascii=False,indent=2);f.write('\n')
print(json.dumps(dict(taskbook_sha256=freeze['taskbook']['sha256'],freeze_sha256=sha(destination),inputs=len(inputs),status_sha256=new_status,historical_admin_exceptions=len(admin_exceptions)),indent=2))
