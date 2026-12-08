"""Controller authorization addendum only. No network or RDS access."""
from pathlib import Path
import json
import hashlib
import datetime

ROOT = Path(__file__).resolve().parents[2]
TASK = 'reports/tasks/HUMAN-CD8-BIOLOGY-01-RESUME-01-IR1_executor_task_v1.md'
OUT = 'results/tables/HUMAN-CD8-BIOLOGY-01-RESUME-01-IR1_authorization_freeze_v1.json'


def read(name):
    return json.loads((ROOT/name).read_text(encoding='utf-8-sig'))


def record(name):
    p = ROOT/name
    assert p.suffix.lower() != '.rds'
    return dict(path=name, bytes=p.stat().st_size, sha256=hashlib.sha256(p.read_bytes()).hexdigest())


def verify(rows):
    for row in rows:
        assert record(row['path']) == {k: row[k] for k in ('path','bytes','sha256')}, row['path']


def main():
    assert not (ROOT/OUT).exists()
    parent = 'results/tables/HUMAN-CD8-BIOLOGY-01-RESUME-01_authorization_freeze_v1.json'
    auth = read(parent)
    old = 'results/HUMAN_CD8_BIOLOGY_01_v1/resume01_preflight/return_manifest.json'
    diagnosis = 'reports/diagnostics/2026-09-10_connection01/manifest.json'
    verify(auth['inputs']); verify(read(old)); verify(read(diagnosis))
    paths = [TASK, parent, old,
             'results/HUMAN_CD8_BIOLOGY_01_v1/resume01_preflight/return_seal.json',
             'reports/reviews/HUMAN-CD8-BIOLOGY-01-RESUME-01_end_to_end_flow_review_v1.md',
             'results/HUMAN_CD8_BIOLOGY_01_v1/resume01_controller_flow_review01/controller_checks.json',
             'scripts/governance/HUMAN_CD8_BIOLOGY_01_RESUME_01_controller_flow_audit_v1.py',
             diagnosis, 'reports/diagnostics/2026-09-10_connection01/report.md',
             'scripts/governance/HUMAN_CD8_BIOLOGY_01_RESUME_01_IR1_freeze.py']
    result = dict(task_id='HUMAN-CD8-BIOLOGY-01-RESUME-01-IR1',
                  utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                  status='AUTHORIZED_BOUNDED_ADOPTION_PREFLIGHT_THEN_ORIGINAL_REAL_HUMAN_RESUME',
                  source_authorization=auth['authorization_source_thread'],
                  executor_thread=auth['executor_thread'],
                  taskbook=record(TASK), inputs=[record(n) for n in paths],
                  inherited_current_control=auth['inputs'],
                  preserved_return_artifacts=read(old), preserved_diagnosis_artifacts=read(diagnosis),
                  science_allowed=True, scope='ORIGINAL_FROZEN_HUMAN_ONLY', mouse_allowed=False,
                  scientific_rules_changed=False, root_STATUS_modified=False,
                  resource_amendment=auth['resource_amendment'],
                  authoritative_RDS=auth['authoritative_RDS'], frozen_membership=auth['frozen_membership'],
                  local_and_remote_preflight='results/HUMAN_CD8_BIOLOGY_01_v1/resume01_ir1_preflight',
                  real_output='results/HUMAN_CD8_BIOLOGY_01_v1/run05',
                  real_report='reports/HUMAN-CD8-BIOLOGY-01_run05_ir1_executor_evidence_v1.md',
                  max_postnumeric_retry='run05_retry01 (inherited, not additional)',
                  reconnect_on_repeated_close=False,
                  connection_diagnosis='CURRENT_PROBES_PASS / INTERMITTENT_CLOSE_ROOT_CAUSE_UNRESOLVED',
                  current_controller_RDS_reads=0, current_controller_network_calls=0,
                  final_scientific_acceptance='AWAITING_REAL_RESULTS_AND_CONTROLLER_REVIEW')
    with (ROOT/OUT).open('x', encoding='utf-8') as f:
        json.dump(result, f, ensure_ascii=False, indent=2)
    print(json.dumps(dict(taskbook=record(TASK), freeze=record(OUT)), ensure_ascii=False))


if __name__ == '__main__':
    main()
