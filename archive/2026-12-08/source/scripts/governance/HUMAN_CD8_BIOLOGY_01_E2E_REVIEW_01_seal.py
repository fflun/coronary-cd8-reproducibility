"""Seal only this Controller audit; do not mutate project inputs or execution state."""
import csv, hashlib, json
from pathlib import Path

root=Path(__file__).resolve().parents[2]
out=root/'results/HUMAN_CD8_BIOLOGY_01_v1/e2e_review01'
assert not (out/'audit_manifest.json').exists()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
summary=json.loads((out/'integrity_summary.json').read_text(encoding='utf-8'))
assert sha(root/'STATUS.md')==summary['STATUS_sha256']
assert sha(root/'reports/tasks/HUMAN-CD8-BIOLOGY-01_executor_task_v1.md')==summary['taskbook_sha256']
assert sha(root/'scripts/atlas/HUMAN_CD8_BIOLOGY_01_executor_run04_v1.R')==summary['script_sha256']
records=json.loads((out/'local_integrity_records.json').read_text(encoding='utf-8'))
assert all(sha(root/x['path'])==x['expected'] for x in records)
matrix=root/'results/tables/HUMAN-CD8-BIOLOGY-01_E2E_REVIEW_01_requirement_matrix_v1.csv'
with matrix.open(encoding='utf-8',newline='') as f:rows=list(csv.DictReader(f))
assert len(rows)==23 and len({x['id'] for x in rows})==23 and all(None not in x for x in rows)
files=[p for p in out.iterdir() if p.is_file()]
files.extend(root/'scripts/governance'/n for n in [
 'HUMAN_CD8_BIOLOGY_01_E2E_REVIEW_01_probes.R',
 'HUMAN_CD8_BIOLOGY_01_E2E_REVIEW_01_synthetic_chain.R',
 'HUMAN_CD8_BIOLOGY_01_E2E_REVIEW_01_integrity.py',
 'HUMAN_CD8_BIOLOGY_01_E2E_REVIEW_01_seal.py'])
files.extend([matrix,root/'reports/HUMAN-CD8-BIOLOGY-01_E2E_REVIEW_01_controller_report_v1.md',
 root/'reports/tasks/HUMAN-CD8-BIOLOGY-01-E2E-IR1_revision_plan_v1.md'])
manifest=[dict(path=p.relative_to(root).as_posix(),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(set(files))]
def save(name,obj):
 with (out/name).open('x',encoding='utf-8',newline='\n') as f:json.dump(obj,f,ensure_ascii=False,indent=2);f.write('\n')
save('audit_manifest.json',manifest)
save('audit_seal.json',dict(status='CONTROLLER_IMPLEMENTATION_REVIEW_COMPLETE',
 scientific_task_status='HOLD_FOR_CONSOLIDATED_REVISION',
 plan_status='PROPOSED_NOT_AUTHORIZED_NOT_DISPATCHED',
 manifest_sha256=sha(out/'audit_manifest.json'),artifacts=len(manifest),requirement_rows=len(rows),
 all_protected_records_still_match=True,STATUS_unchanged=True,RDS_reads=0,new_scientific_runs=0))
assert all(sha(root/x['path'])==x['sha256'] for x in manifest)
print(json.dumps(dict(artifacts=len(manifest),report_sha256=sha(root/'reports/HUMAN-CD8-BIOLOGY-01_E2E_REVIEW_01_controller_report_v1.md'),
 plan_sha256=sha(root/'reports/tasks/HUMAN-CD8-BIOLOGY-01-E2E-IR1_revision_plan_v1.md'),
 audit_manifest_sha256=sha(out/'audit_manifest.json')),indent=2))
