"""Design-only provenance freeze. No proportions, group effects, tests or scores."""
import csv
import hashlib
import json
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TASK = 'HUMAN-GSE309462-CD8-STATE-COMPOSITION-SYMPTOM-01'
OUT = ROOT / 'results/HUMAN_GSE309462_CD8_STATE_COMPOSITION_SYMPTOM_01_design_v1'
BOOK = ROOT / f'reports/tasks/{TASK}_executor_task_v1.md'
PREFIX = 'results/tables/HUMAN-GSE309462-INDEPENDENT-QC-CD8-ENTRY-01_'
PARENT = 'results/HUMAN_GSE309462_INDEPENDENT_QC_CD8_ENTRY_01_v1/run01/'
STATES = ['MEMORY_ONLY', 'CYTOTOXIC_ONLY', 'MIXED', 'STATE_UNRESOLVED']

def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()

def record(path, kind):
    return dict(path=path.relative_to(ROOT).as_posix(), kind=kind,
                bytes=path.stat().st_size, sha256=digest(path))

def rows(path):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))

def savecsv(path, data):
    with path.open('x', encoding='utf-8-sig', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(data[0]))
        writer.writeheader()
        writer.writerows(data)

def main():
    if OUT.exists():
        raise SystemExit('Design directory already exists; inspect instead of overwriting.')
    core_path = ROOT / (PREFIX + 'CD8_core_v1.csv')
    coverage_path = ROOT / (PREFIX + 'patient_coverage_v1.csv')
    clinical_path = ROOT / 'results/HUMAN_GSE309462_CLINICAL_CD8_METADATA_READINESS_01_v1/patient_sample_cd8_coverage.csv'
    core = rows(core_path)
    assert len(core) == 3999
    assert len({x['canonical_cell_key'] for x in core}) == 3999
    assert Counter(x['old_state'] for x in core) == Counter(dict(zip(STATES, [1240, 213, 201, 2345])))
    coverage = [r for r in rows(coverage_path) if r['layer'] == 'core']
    clinical = {r['sample']: r for r in rows(clinical_path)}
    assert len(coverage) == len(clinical) == 12
    expected = {f'Sample{i}': 'symptomatic' if i <= 6 else 'asymptomatic' for i in range(1, 13)}
    eligibility = []
    for r in sorted(coverage, key=lambda x: int(x['sample'][6:])):
        sample = r['sample']
        cells = [x for x in core if x['sample'] == sample]
        c = Counter(x['old_state'] for x in cells)
        assert len(cells) == int(r['n']) == sum(int(r[s]) for s in STATES)
        assert all(c[s] == int(r[s]) for s in STATES)
        assert all(x['GSM'] == r['GSM'] for x in cells)
        assert r['GSM'] == clinical[sample]['GSM']
        assert r['author_clinical_group'] == clinical[sample]['clinical_group'] == expected[sample]
        eligibility.append(dict(sample=sample, GSM=r['GSM'], clinical_group=expected[sample],
            n_core=len(cells), **{s: c[s] for s in STATES}, primary_included=True,
            reason='All frozen core; no per-state numerator threshold',
            patient_unit_basis=r['patient_unit_basis']))
    paths = [(core_path, 'scientific'), (coverage_path, 'scientific'), (clinical_path, 'scientific')]
    for name in ['CD8_extended_v1.csv', 'CD8_boundary_v1.csv']:
        paths.append((ROOT / (PREFIX + name), 'protected_not_analyzed'))
    for name in ['output_manifest.json', 'execution_freeze.json']:
        paths.append((ROOT / PARENT / name, 'parent_provenance'))
    for i in range(1, 13):
        paths.append((ROOT / PARENT / f'remote_final/outputs/Sample{i}/cell_entry_evidence.csv', 'metadata_whitelist_only'))
    for name in [
        'reports/tasks/HUMAN-GSE309462-INDEPENDENT-QC-CD8-ENTRY-01_executor_task_v1.md',
        'reports/HUMAN-GSE309462-INDEPENDENT-QC-CD8-ENTRY-01_controller_acceptance_v1.md',
        'reports/tasks/HUMAN-GSE309462-HLADRB1-SYMPTOM-STATE-GAP-01_executor_task_v1.md',
        'reports/HUMAN-GSE309462-HLADRB1-SYMPTOM-STATE-GAP-01_controller_acceptance_v1.md']:
        paths.append((ROOT / name, 'method_scope_reference'))
    inputs = [record(p, kind) for p, kind in paths]
    OUT.mkdir(parents=True)
    admin = OUT / 'administrative_before'
    admin.mkdir()
    for name in ['PROJECT_CURRENT.md', 'STATUS.md', 'AGENTS.md']:
        (admin / name).write_bytes((ROOT / name).read_bytes())
    savecsv(OUT / 'input_manifest.csv', inputs)
    savecsv(OUT / 'frozen_patient_eligibility.csv', eligibility)
    checks = dict(core_keys_unique=3999, state_counts_match_existing=True,
        patient_rows=12, clinical_key_and_group_closure=True,
        no_group_effects_or_proportions_computed=True, no_statistical_analysis_executed=True,
        no_scoring_or_state_changes=True, future_environment_preflight='NOT_EXECUTED',
        scientific_inputs_unchanged=all(record(ROOT / r['path'], r['kind']) == r for r in inputs))
    assert checks['scientific_inputs_unchanged']
    (OUT / 'design_checks.json').write_text(json.dumps(checks, indent=2), encoding='utf-8')
    frozen = dict(task=TASK, status='DESIGN FROZEN / NOT EXECUTED / EXECUTION NOT AUTHORIZED',
        frozen_at_utc=datetime.now(timezone.utc).isoformat(), taskbook=record(BOOK, 'frozen_taskbook'),
        artifacts=[record(OUT / name, 'design_artifact') for name in
                   ['input_manifest.csv', 'frozen_patient_eligibility.csv', 'design_checks.json']],
        freeze_script=record(Path(__file__), 'design_only_script'),
        administrative_note='Before snapshots are historical; current administrative updates do not change scientific inputs.',
        scientific_input_count=len(inputs), execution_started=False)
    (OUT / 'freeze_record.json').write_text(json.dumps(frozen, indent=2), encoding='utf-8')
    print(json.dumps(dict(taskbook_sha256=frozen['taskbook']['sha256'], **checks), indent=2))

if __name__ == '__main__':
    main()
