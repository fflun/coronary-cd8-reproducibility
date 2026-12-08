"""Seal controller acceptance only; never mutate executor/frozen inputs."""
from pathlib import Path
import csv
import hashlib
import json

root = Path(__file__).resolve().parents[2]
checks = json.loads((root / 'results/tables/MA-R2_controller_checks_v1.json').read_text(encoding='utf-8-sig'))
assert checks['all_pass'] and checks['n_checks'] == 22
paths = [
    'reports/MA-R2_controller_acceptance_v1.md',
    'results/MA_R2_v1/run01/output_manifest.csv',
    'results/tables/MA-R2_controller_checks_v1.json',
    'scripts/audit/MA_R2_controller_checks_v1.py',
    'reports/tasks/MA-R2_executor_task_v1.md',
    'results/tables/MA-R2_task_freeze_v1.csv',
    'results/tables/MA-R2_input_manifest_v1.csv',
    'results/tables/MA-R2_split_design_v1.tsv',
    'scripts/governance/MA_R2_acceptance_seal_v1.py',
    'STATUS.md',
]
rows = []
for rel in paths:
    data = (root / rel).read_bytes()
    rows.append(dict(path=rel, bytes=len(data), sha256=hashlib.sha256(data).hexdigest(),
                     role='POINT_IN_TIME_STATUS_SNAPSHOT' if rel == 'STATUS.md' else 'REVIEWED_EVIDENCE',
                     verdict='PASS_WITH_LIMITATIONS', target_identity='NOT_READY_NOT_FROZEN'))
out = root / 'results/tables/MA-R2_reviewed_freeze_v1.csv'
with out.open('x', encoding='utf-8', newline='') as stream:
    writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)
for row in rows:
    data = (root / row['path']).read_bytes()
    assert len(data) == row['bytes'] and hashlib.sha256(data).hexdigest() == row['sha256']
print(json.dumps({'entries': len(rows), 'verified': True, 'index': str(out),
                  'sha256': hashlib.sha256(out.read_bytes()).hexdigest()}, ensure_ascii=False))
