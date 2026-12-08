"""Freeze design and audit existing metadata only; never load expression or fit models."""
from pathlib import Path
import csv
import hashlib
import json
import shutil
import sys
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'results/HUMAN_HLADRB1_CLINICAL_STATE_GAP_VALIDATION_DESIGN_01_v1'
TASK = ROOT / 'reports/tasks/HUMAN-HLADRB1-CLINICAL-STATE-GAP-VALIDATION-01_design_v1.md'
REPORT = ROOT / 'reports/HUMAN-HLADRB1-CLINICAL-STATE-GAP-VALIDATION-01_alternatives_v1.md'
PROTECTED = [
 'STATUS.md',
 'reports/HUMAN-CORONARY-HLADRB1-ICM-NICM-EXPLORATORY-01_completion_v1.md',
 'reports/HUMAN-CORONARY-HLAII-CELL-LINEAGE-CHECK-01_completion_v1.md',
 'reports/HUMAN-GSE328800-METADATA-EXTRACT-01_completion.md',
 'reports/GSE328800_GITHUB_FINAL_REVIEW_20261015.md',
 'reports/GSE328800_SUPERSERIES_HF_REVIEW_20261015.md',
 'reports/HUMAN-CD8-MANUSCRIPT-WRITING-LAYOUT-01_manuscript_v4g.md',
 'reports/HUMAN-GSE253903-CD8-ENTRY-STATE-01_PhaseB_controller_acceptance_v1.md',
 'reports/HUMAN-GSE246315-EXTERNAL-VALIDATION-READINESS-01_integrated_report_v1.md',
 'results/tables/HUMAN-CORONARY-HLADRB1-ICM-NICM-EXPLORATORY-01_v1_statistics.csv',
 'results/tables/HUMAN-CORONARY-HLADRB1-ICM-NICM-EXPLORATORY-01_v1_unit_evidence.csv',
 'results/tables/HUMAN-ARTERY-SINGLECELL-DATASET-INVENTORY-ROLE-AUDIT-01_master_inventory_v1.csv',
 'results/tables/HUMAN-GSE246315-EXTERNAL-VALIDATION-READINESS-01_paper_series_patient_sample_run_map_v1.csv',
 'results/tables/HUMAN-GSE246315-PATIENT-PAIRED-REPLICATION-01_patient_design_v1.csv',
 'results/HUMAN_ARTERY_SINGLECELL_INVENTORY_ROLE_AUDIT_01_v1/sources/GSE260657_metadata.txt',
 'results/HUMAN_ARTERY_SINGLECELL_INVENTORY_ROLE_AUDIT_01_v1/sources/GSE196943_metadata.txt',
 'scripts/atlas/human_coronary_ifn_depth_sensitivity01.py',
 'reports/tasks/HUMAN-CORONARY-IFN-DEPTH-SENSITIVITY-01_plan_v1.md',
]

def meta(p):
    p = Path(p)
    return dict(path=p.relative_to(ROOT).as_posix(), bytes=p.stat().st_size,
                sha256=hashlib.sha256(p.read_bytes()).hexdigest())

def save(name, data):
    p = OUT / name
    assert not p.exists(), f'Preserve existing artifact: {p}'
    p.write_text(json.dumps(data, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')

def rows(rel):
    with (ROOT / rel).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

if sys.argv[1] == 'prepare':
    OUT.mkdir(parents=True, exist_ok=True)
    save('protected_inputs_before.json', [meta(ROOT / p) for p in PROTECTED])
    before = OUT / 'PROJECT_CURRENT.before.md'
    assert not before.exists()
    shutil.copy2(ROOT / 'PROJECT_CURRENT.md', before)
    save('preparation_receipt.json', {'time_utc': datetime.now(timezone.utc).isoformat(),
         'project_current_before': meta(before), 'purpose': 'design and existing metadata only'})
elif sys.argv[1] == 'finalize':
    old = json.loads((OUT / 'protected_inputs_before.json').read_text(encoding='utf-8'))
    after = [dict(**meta(ROOT / x['path']), pre_post_same=meta(ROOT / x['path']) == x) for x in old]
    assert all(x['pre_post_same'] for x in after)
    # Inspect only existing SOFT metadata, never expression values.
    soft = (ROOT / PROTECTED[14]).read_text(encoding='utf-8-sig')
    samples = []
    for block in soft.split('^SAMPLE = ')[1:]:
        lines = block.splitlines()
        status = [l.split('subject status: ', 1)[1] for l in lines if l.startswith('!Sample_characteristics_ch1 = subject status: ')]
        assert len(status) == 1
        samples.append({'gsm': lines[0].strip(), 'clinical_label': status[0],
                        'human_record_mouse_assembly_text': 'Assembly: GRCm38' in block,
                        'independent_patient_confirmed': None, 'CD8_two_state_coverage': None})
    assert len(samples) == len({r['gsm'] for r in samples}) == 15
    assert sum(r['clinical_label'] == 'Symptomatic patient' for r in samples) == 8
    assert sum(r['clinical_label'] == 'Asymptomatic patient' for r in samples) == 7
    # Join patient metadata to already-completed design eligibility, no effect values.
    bridge = rows(PROTECTED[12])
    labels = {}
    for r in bridge:
        k = r['patient_unit']
        assert k not in labels or labels[k] == r['condition_author']
        labels[k] = r['condition_author']
    design = rows(PROTECTED[13])
    coverage = {}
    for contrast in ('primary', 'U_sensitivity'):
        eligible = [r for r in design if r['contrast'] == contrast and r['eligible'].lower() == 'true']
        assert len(eligible) == len({r['patient_unit'] for r in eligible})
        coverage[contrast] = {g: sum(labels[r['patient_unit']] == g for r in eligible) for g in ('Type_2', 'No_diabetes')}
    assert coverage == {'primary': {'Type_2': 6, 'No_diabetes': 2}, 'U_sensitivity': {'Type_2': 6, 'No_diabetes': 1}}
    text = TASK.read_text(encoding='utf-8')
    for token in ('ANALYSIS NOT AUTHORIZED', 'INPUT_HOLD', 'SENSITIVITY_DEPENDENT', '0.25', 'ICM≥5人', 'NICM≥5人'):
        assert token in text, token
    save('metadata_only_checks.json', {'GSE260657_sources': samples,
         'GSE246315_existing_eligible_clinical_coverage': coverage,
         'new_expression_read': False, 'new_scientific_statistics': False,
         'large_RDS_rehashed': False, 'source_limit': 'existing metadata and design tables only'})
    save('protected_inputs_after.json', after)
    save('freeze_record.json', {'status': 'DESIGN_FROZEN_INPUT_NOT_READY_ANALYSIS_NOT_AUTHORIZED',
         'date_local': '2026-10-15', 'timezone': 'Asia/Hong_Kong',
         'created_utc': datetime.now(timezone.utc).isoformat(),
         'taskbook': meta(TASK), 'alternatives_report': meta(REPORT),
         'script': meta(Path(__file__).resolve()), 'protected_input_count': len(after),
         'all_protected_inputs_unchanged': True,
         'PROJECT_CURRENT_before': meta(OUT / 'PROJECT_CURRENT.before.md'),
         'PROJECT_CURRENT_after': meta(ROOT / 'PROJECT_CURRENT.md'),
         'authority_note': 'Design freeze does not authorize expression, entry annotation or clinical computation.',
         'next_recommendation_only': 'HUMAN-GSE260657-HLADRB1-CONTEXT-READINESS-01 metadata only'})
    artifacts = [TASK, REPORT, Path(__file__).resolve(), ROOT/'PROJECT_CURRENT.md'] + sorted(p for p in OUT.iterdir() if p.is_file())
    save('output_manifest.json', [meta(p) for p in artifacts])
    print(json.dumps({'taskbook': meta(TASK), 'protected_inputs':len(after), 'checks':'PASS_METADATA_AND_DESIGN_ONLY'}, ensure_ascii=False))
else:
    raise SystemExit('Expected prepare or finalize')
