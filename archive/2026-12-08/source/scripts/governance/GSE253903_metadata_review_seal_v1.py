"""Read-back review and seal of metadata decision artifacts, not expression analysis."""
import csv
import hashlib
import json
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / 'results/HUMAN_GSE253903_METADATA_REVIEW_01_v1'
TABLES = ROOT / 'results/tables'
P = 'HUMAN-GSE253903-PATIENT-METADATA-REVIEW-01_'

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def read(p):
    with p.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

def main():
    decision_path = TABLES / (P + 'reviewed_v1_decision_record.json')
    manifest_path = TABLES / (P + 'output_manifest.json')
    assert not decision_path.exists() and not manifest_path.exists()
    rows = read(TABLES / (P + 'patient_mapping_reviewed_v1.csv'))
    runs = read(TABLES / (P + 'technical_runs_audit.csv'))
    integrity = read(TABLES / (P + 'protected_input_integrity.csv'))
    assert len(rows) == 12 and len(runs) == 27
    assert len({r['patient_unit_id'] for r in rows}) == 12
    assert Counter(r['symptom'] for r in rows) == {'Symptomatic': 6, 'Asymptomatic': 6}
    assert sum(int(r['n_sequencing_runs']) for r in rows) == 27
    assert len({r['run_accession'] for r in runs}) == 27
    for r in rows:
        matched = [x for x in runs if x['library_name'] == r['gsm']]
        assert set(r['sequencing_runs'].split(';')) == {x['run_accession'] for x in matched}
        assert {x['sample_accession'] for x in matched} == {r['biosample']}
        assert {x['experiment_accession'] for x in matched} == {r['technical_unit']}
        assert r['analysis_execution_authorized_this_turn'] == 'False'
    for r in integrity:
        assert sha(ROOT / r['path']) == r['sha256_before'] == r['sha256_after']
    summary = json.loads((RUN / 'review_summary.json').read_text())
    for rec in summary['outputs']:
        path = ROOT / rec['path']
        assert sha(path) == rec['sha256'] and path.stat().st_size == rec['bytes']
    report = ROOT / 'reports/HUMAN-GSE253903-PATIENT-METADATA-REVIEW-01_controller_decision_v1.md'
    assert report.exists()
    decision = {
        'task': 'HUMAN-GSE253903-PATIENT-METADATA-REVIEW-01',
        'sealed_utc': datetime.now(timezone.utc).isoformat(),
        'controller_verdict': 'PASS_WITH_RESTRICTIONS',
        'patient_unit_eligibility': '12_STUDY_DECLARED_ANONYMOUS_INDIVIDUALS_ACCEPTED_FOR_WITHIN_COHORT_EXPLORATORY_DESIGN',
        'clinical_patient_identifier_recovery': 'NOT_CLAIMED',
        'pooling': 'NO_CROSS_PATIENT_POOL_INDICATED_BY_DESIGN_EXPLICIT_FIELD_ABSENT',
        'technical_replicates': '27_RUNS_NESTED_IN_12_LIBRARIES_12_SUBJECT_UNITS_NOT_INDEPENDENT_REPLICATES',
        'condition_contrast': '6_SYMPTOMATIC_VS_6_ASYMPTOMATIC_CAROTID_PLAQUE',
        'new_scientific_analysis_authorized_or_executed': False,
        'frozen_objects_and_membership_changed': False,
        'administrative_state_files_changed': False,
        'mapping_sha256': sha(TABLES / (P + 'patient_mapping_reviewed_v1.csv')),
        'controller_report_sha256': sha(report),
        'next_step_recommendation': 'DESIGN_PATIENT_LEVEL_EXPLORATORY_COMPARISON_ONLY_NOT_AUTO_DISPATCHED',
        'required_limits': [
            'No healthy control or causal disease claim.',
            'Do not count SRR runs or cells as biological replicates.',
            'Private clinical ID, detailed event/medication/batch remain NA.',
            'Within-source quantile candidate fractions are not absolute target abundance.',
            'Do not overwrite prior metadata sidecars or change candidates, clusters or entry.',
        ],
        'review_type': 'CONTROLLER_METADATA_REVIEW_WITH_READBACK_NOT_EXTERNAL_INDEPENDENT_REVIEW',
        'qc_checks_pass': summary['qc_pass'],
        'preserved_input_files': len(integrity),
    }
    decision_path.write_text(json.dumps(decision, indent=2), encoding='utf-8')
    files = set(p for p in RUN.rglob('*') if p.is_file())
    files.update(TABLES.glob(P + '*.csv'))
    files.update([decision_path, report, ROOT / 'logs/HUMAN-GSE253903-PATIENT-METADATA-REVIEW-01.log',
        ROOT / 'scripts/governance/GSE253903_metadata_source_fetch_v1.py',
        ROOT / 'scripts/governance/GSE253903_patient_metadata_review_v1.py', Path(__file__).resolve()])
    manifest = [{'path': str(p.relative_to(ROOT)), 'bytes': p.stat().st_size, 'sha256': sha(p)} for p in sorted(files)]
    manifest_path.write_text(json.dumps(manifest, indent=2, ensure_ascii=False), encoding='utf-8')
    for item in json.loads(manifest_path.read_text(encoding='utf-8')):
        p = ROOT / item['path']
        assert sha(p) == item['sha256'] and p.stat().st_size == item['bytes']
    print(json.dumps({'verdict': decision['controller_verdict'], 'metadata_qc': summary['qc_pass'],
        'preserved_inputs':len(integrity), 'sealed_artifacts':len(manifest),
        'decision_sha256': sha(decision_path), 'manifest_sha256': sha(manifest_path)}, indent=2))

if __name__ == '__main__':
    main()
