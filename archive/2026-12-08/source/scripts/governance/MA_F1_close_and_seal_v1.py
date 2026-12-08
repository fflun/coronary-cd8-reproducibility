"""MA-F1 governance only: verify selected accepted evidence and seal a closure.
No expression, RDS, server, statistical analysis or candidate updates.
"""
from pathlib import Path
from collections import Counter
import csv
import hashlib
import json
import sys

ROOT = Path(__file__).resolve().parents[2]
def read_csv(rel):
    with (ROOT / rel).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))
def digest(path):
    b = path.read_bytes()
    return {'bytes': len(b), 'sha256': hashlib.sha256(b).hexdigest()}
def put_new(rel, value):
    with (ROOT / rel).open('x', encoding='utf-8') as f:
        json.dump(value, f, ensure_ascii=False, indent=2)
        f.write('\n')

checks = {}
sources = set()
def verify_row(row, path):
    d = digest(path)
    assert d['bytes'] == int(row['bytes']) and d['sha256'] == row['sha256'], str(path)
    sources.add(path.relative_to(ROOT).as_posix())

# Only selected report/index entries. Historical STATUS snapshots are not live locks.
for index, report in [
    ('results/tables/MA-L1_run02_controller_acceptance_manifest.csv', 'MA-L1_run02_controller_acceptance.md'),
    ('results/tables/MA-U1_reviewed_freeze_v1.csv', 'MA-U1_controller_acceptance_v1.md'),
    ('results/tables/MA-S1_reviewed_freeze_v1.csv', 'MA-S1_controller_acceptance_v1.md'),
    ('results/tables/MA-R2_reviewed_freeze_v1.csv', 'MA-R2_controller_acceptance_v1.md'),
]:
    rows = read_csv(index)
    selected = [r for r in rows if Path(r['path']).name == report or 'output_manifest.csv' in r['path']]
    assert selected
    for r in selected:
        p = Path(r['path'])
        verify_row(r, p if p.is_absolute() else ROOT / p)
    sources.add(index)
    checks[report + '_sealed_hash'] = True

selected_tables = {
    'results/MA_S1_v1/run01': ['tables/working_annotation_decisions.csv', 'report/figure_delivery_index.csv'],
    'results/MA_R2_v1/run01': ['tables/target_readiness.csv', 'tables/program_consistency_class.csv',
                            'tables/leave_largest_unit_summary.csv', 'tables/S1_flags_readonly.csv'],
    'results/MA_U1_v1/run01': ['MA_U1_v1_comparability_contrasts.csv'],
}
for base, names in selected_tables.items():
    manifest = 'MA_U1_v1_output_manifest.csv' if 'MA_U1' in base else 'output_manifest.csv'
    rows = read_csv(base + '/' + manifest)
    for name in names:
        found = [r for r in rows if r['relative_path'].replace('\\', '/') == name]
        assert len(found) == 1, name
        verify_row(found[0], ROOT / base / name)
        checks[name + '_hash'] = True

ann = read_csv('results/MA_S1_v1/run01/tables/working_annotation_decisions.csv')
assert [int(x['n_CD8']) for x in ann] == [754,308,176,139,136,120,92,32]
assert {x['cluster'] for x in ann} == set(map(str, range(8)))
assert sum(int(x['n_CD8']) for x in ann) == 1757
assert sum(int(x['joint_n']) for x in ann) == 13
assert sum(int(x['cleaner_n']) for x in ann) == 0
checks['8_cluster_report_totals'] = True
flags = read_csv('results/MA_R2_v1/run01/tables/S1_flags_readonly.csv')
assert len(flags) == len({x['cell_key'] for x in flags}) == 1757
joint = [x for x in flags if x['joint_flag'].lower() == 'true']
assert len(joint) == 13 and sorted(Counter(x['joint_class'] for x in joint).values()) == [3,10]
assert len({x['registered_unit'] for x in joint}) == 7
checks['joint13_10plus3_7units'] = True
pr = [x for x in read_csv('results/MA_R2_v1/run01/tables/program_consistency_class.csv') if x['view']=='PRIMARY1757']
assert len(pr) == 10
assert {x['program'] for x in pr if x['status']=='COHORT_CONSISTENT_PROGRAM_SUPPORT'} == {'memory_preservation','naive_Tcm','cytotoxic','GZMK_associated'}
checks['four_program_support_only'] = True
assert next(x for x in pr if x['program']=='checkpoint_context')['n_evaluable_cohorts']=='1'
checks['checkpoint_1cohort'] = True
ready = read_csv('results/MA_R2_v1/run01/tables/target_readiness.csv')
assert ready[0]['status']=='NOT_READY' and ready[0]['membership_change'].lower()=='false'
checks['target_not_ready_not_new_membership'] = True
ct = Counter(x['disposition'] for x in read_csv('results/MA_U1_v1/run01/MA_U1_v1_comparability_contrasts.csv'))
assert ct == {'DESCRIPTIVE_ONLY':4, 'UNKNOWN_PENDING_SOURCE':2, 'NON_ESTIMABLE':4}
checks['contrast_4descriptive_2unknown_4nonestimable'] = True

for rel in ['reports/MOUSE-AORTA-META-ATLAS-01_POST-IR2-ROADMAP_v1.md',
            'reports/MOUSE-AORTA-META-ATLAS-01-A1-TR1-IR2_v2_controller_acceptance.md',
            'results/tables/mouse_aorta_IR2_v2_controller_acceptance_record.csv',
            'reports/tasks/MA-S1_executor_task_v1.md', 'reports/tasks/MA-R2_executor_task_v1.md',
            'results/tables/MA-R2_controller_checks_v1.json']:
    assert (ROOT / rel).is_file()
    sources.add(rel)

if '--check-only' in sys.argv:
    print(json.dumps({'checks':len(checks), 'all_pass':all(checks.values()), 'written':False}))
    raise SystemExit(0)

put_new('results/tables/MA-F1_closure_checks_v1.json', {
    'task':'MA-F1', 'checks':checks, 'all_pass':all(checks.values()),
    'scope':'Selected accepted report/table hashes and existing totals only; no expression or upstream re-audit',
    'independent_replicates_inferred':False, 'target_membership_created':False,
    'new_analysis_executed':False, 'next_execution_authorized':False,
})
outputs = ['reports/MA-F1_controller_closure_v1.md',
           'results/tables/MA-F1_closure_checks_v1.json',
           'scripts/governance/MA_F1_close_and_seal_v1.py', 'STATUS.md']
entries = []
for rel in sorted(sources) + outputs:
    entries.append(dict(path=rel, **digest(ROOT / rel), role=(
        'POINT_IN_TIME_STATUS' if rel=='STATUS.md' else 'CONTROLLER_OUTPUT' if rel in outputs else 'ACCEPTED_INPUT_REFERENCE')))
put_new('results/tables/MA-F1_reviewed_freeze_v1.json', {
    'version':'MA_F1_mouse_CD8_descriptive_evidence_v1',
    'verdict':'COMPLETE_DESCRIPTIVE_EVIDENCE_AND_NAMING_FROZEN_WITH_LIMITATIONS',
    'target_identity':'NOT_ESTABLISHED', 'target_membership_freeze':'NOT_GRANTED',
    'next_task':'MA-REPORT-01_PROPOSED_NOT_DISPATCHED', 'entries':entries,
})
print(json.dumps({'checks':len(checks), 'all_pass':True, 'sealed_entries':len(entries),
                  'freeze':digest(ROOT / 'results/tables/MA-F1_reviewed_freeze_v1.json')}, ensure_ascii=False))
