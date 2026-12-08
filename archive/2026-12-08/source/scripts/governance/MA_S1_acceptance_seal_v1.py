"""Seal reviewed descriptive evidence, not target identity."""
from pathlib import Path
import csv, hashlib
root=Path(__file__).resolve().parents[2]
paths=[('reports/MA-S1_controller_acceptance_v1.md','CONTROLLER_DESCRIPTIVE_ACCEPTANCE_NOT_TARGET_FREEZE'),
       ('results/MA_S1_v1/run01/output_manifest.csv','REVIEWED_EXECUTOR_EVIDENCE_INDEX'),
       ('results/MA_S1_v1/run01/report/figure_delivery_index.csv','FINAL_FIGURE_SELECTION'),
       ('results/tables/MA-S1_controller_checks_v1.json','CONTROLLER_47_CHECKS'),
       ('scripts/audit/MA_S1_controller_checks_v1.py','READ_ONLY_CONTROLLER_CHECK_SCRIPT'),
       ('results/tables/MA-S1_task_freeze_v1.csv','UNCHANGED_TASK_RULES_INDEX'),
       ('STATUS.md','POINT_IN_TIME_ACCEPTANCE_LEDGER_SNAPSHOT')]
dest=root/'results/tables/MA-S1_reviewed_freeze_v1.csv'
with dest.open('x',encoding='utf-8',newline='') as f:
    w=csv.writer(f); w.writerow(['path','bytes','sha256','role'])
    for rel,role in paths:
        p=root/rel; b=p.read_bytes()
        w.writerow([str(p),len(b),hashlib.sha256(b).hexdigest(),role])
print('REVIEWED_INDEX_SHA256='+hashlib.sha256(dest.read_bytes()).hexdigest())
