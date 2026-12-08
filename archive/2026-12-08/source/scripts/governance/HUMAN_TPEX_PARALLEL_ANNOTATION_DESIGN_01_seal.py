"""Seal design/review documents only; no expression or scientific computation."""
from pathlib import Path
import hashlib
import json
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'results/tables/HUMAN-TPEX-PARALLEL-ANNOTATION-DESIGN-01_design_freeze_v1.json'
if OUT.exists():
    raise SystemExit('STOP: design freeze exists; do not overwrite')

def record(path):
    p = Path(path)
    if not p.is_absolute():
        p = ROOT / p
    if p.suffix.lower() in {'.rds', '.h5', '.h5ad', '.mtx'}:
        raise RuntimeError('Forbidden expression/object input')
    b = p.read_bytes()
    return {'path': str(p), 'bytes': len(b), 'sha256': hashlib.sha256(b).hexdigest()}

prior_path = ROOT / 'results/tables/HUMAN-TPEX-METHOD-COMPARISON-01_review_manifest_v1.json'
prior = json.loads(prior_path.read_text(encoding='utf-8-sig'))
preserved = []
for r in prior['preserved_control_files']:
    actual = record(r['path'])
    assert actual['sha256'] == r['after'], ('control drift', r['path'])
    preserved.append(dict(actual, baseline_sha256=r['after'], unchanged=True))
for r in prior['existing_csv_pre_post']:
    actual = record(r['path'])
    assert actual['sha256'] == r['sha256_post'], ('existing CSV drift', r['path'])
    preserved.append(dict(actual, baseline_sha256=r['sha256_post'], unchanged=True))
for r in prior['artifacts']:
    actual = record(r['path'])
    assert actual['sha256'] == r['sha256'] and actual['bytes'] == r['bytes'], r['path']

sourcepath = ROOT / 'reports/sources/HUMAN-TPEX-PARALLEL-ANNOTATION-DESIGN-01_v1/source_manifest.json'
source = json.loads(sourcepath.read_text(encoding='utf-8'))
for r in source['sources']:
    a = record(r['path'])
    assert a['sha256'] == r['sha256'] and a['bytes'] == r['bytes'], r['path']
figshare = json.loads((sourcepath.parent / 'human_reference_figshare_v1.json').read_text(encoding='utf-8'))
assert len(figshare['files'][0]['computed_md5']) == 32

deliverables = [
    'reports/tasks/HUMAN-TPEX-PARALLEL-ANNOTATION-DESIGN-01_design_v1.md',
    'reports/HUMAN-TPEX-PARALLEL-ANNOTATION-DESIGN-01_paper_routes_v1.md',
    'reports/HUMAN-TPEX-PARALLEL-ANNOTATION-DESIGN-01_interpretation_erratum_v1.md',
    'reports/MOUSE-TPEX-METHOD-READONLY-REVIEW-01_controller_review_v1.md',
    'scripts/governance/HUMAN_TPEX_PARALLEL_ANNOTATION_DESIGN_01_sources.py',
    'scripts/governance/HUMAN_TPEX_PARALLEL_ANNOTATION_DESIGN_01_seal.py',
]
for rel in deliverables[:4]:
    t = (ROOT / rel).read_text(encoding='utf-8')
    assert '\ufffd' not in t and t.count('```') % 2 == 0, rel

mouse_evidence = [
    'reports/tasks/C0-TR2_executor_task.md',
    'reports/tasks/C0-TR2-AM1-IR1_executor_task.md',
    'scripts/atlas/25_c0_tr2_am1_ir1_v2r2.R',
    'reports/C0-TR2-AM1-IR1-v2r2_orchestrator_adjudication_and_C0_closeout.md',
    'results/tables/atlas_C0_tr2_am1_ir1_v2r2_orchestrator_decision_v1.csv',
    'scripts/atlas/ma_s1_v1_run01.R',
    'reports/tasks/MA-S1_executor_task_v1.md',
    'reports/MA-GDT-ALIAS-TR1_controller_adjudication_v1.md',
    'results/MA_GDT_ALIAS_TR1_v1/run02/tables/controller_impact_summary.csv',
    'reports/MA-ID-TCR-B1_controller_acceptance_v1.md',
    'reports/MA-ID-ADT-EXPLORATORY-01_controller_acceptance_v1.md',
    'reports/MA-ID-TPEX-COMPETE-01-IR1_controller_acceptance_v1.md',
]
result = {
    'task': 'HUMAN-TPEX-PARALLEL-ANNOTATION-DESIGN-01',
    'created_at_utc': datetime.now(timezone.utc).isoformat(),
    'status': 'DESIGN SNAPSHOT FROZEN / EXECUTION NOT AUTHORIZED',
    'mouse_review_status': 'READ_ONLY_REVIEW_COMPLETE / PRODUCTION_PAUSE_REMAINS',
    'boundary': {'human': [16323, 127, 473], 'mouse': [1757, 315, 15, 13],
                 'RDS_reads': 0, 'expression_downloads': 0, 'new_scientific_computations': 0,
                 'synthetic_tests_executed': False, 'query_mapping_executed': False,
                 'STATUS_modified': False, 'executor_dispatched': False},
    'artifacts': [record(p) for p in deliverables] + [record(sourcepath)] + source['sources'],
    'prior_review_manifest': record(prior_path),
    'prior_review_artifacts_verified': len(prior['artifacts']),
    'preserved_against_prior_verified_snapshot': preserved,
    'mouse_evidence_current_snapshot_NOT_pre_post': [record(p) for p in mouse_evidence],
    'limitations': [
        'No reference RDS inspected; published metadata is not a download verification.',
        'No real or synthetic shadow computation; all tests are specifications only.',
        'Mouse final numeric results cited from accepted closeout, not null recomputation.',
        'Mouse exclusion-reason branch defect proven in code; affected row count unverified.',
        'Reference calibration/source leakage and construction-to-artifact linkage remain open.',
    ],
}
with OUT.open('x', encoding='utf-8', newline='\n') as f:
    json.dump(result, f, ensure_ascii=False, indent=2)
    f.write('\n')
# Verify the actual final saved artifacts, not just the generated record.
for r in result['artifacts']:
    assert record(r['path']) == {k: r[k] for k in ('path', 'bytes', 'sha256')}
print(json.dumps({'freeze': record(OUT), 'artifacts_verified': len(result['artifacts']),
                  'protected_controls_verified': len(preserved),
                  'prior_artifacts_verified': len(prior['artifacts']),
                  'status': result['status']}, ensure_ascii=False))
