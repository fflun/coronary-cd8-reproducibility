"""Bounded Controller acceptance of delivery01; reuses the accepted numeric checkpoint.

No executor helpers, RDS, SSH, expression, inference or output-package writes.
The pre-acceptance STATUS hash is checked before the Controller administrative update.
"""
import csv
import hashlib
import json
import math
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/HUMAN_REFERENCE18_DISTRIBUTION_01_v1'
RUN = BASE / 'run01/delivery01'
OUT = BASE / 'controller_review_v1/controller_delivery_check_v3.json'
checks = []

def check(name, value):
    checks.append({'check': name, 'pass': bool(value)})

def js(path):
    return json.loads(Path(path).read_text(encoding='utf-8-sig'))

def rows(path):
    with Path(path).open(encoding='utf-8-sig', newline='') as handle:
        return list(csv.DictReader(handle))

def sha(path):
    with Path(path).open('rb') as handle:
        return hashlib.file_digest(handle, 'sha256').hexdigest()

def artifact(base, row):
    path = (base / row['relative_path']).resolve()
    ok = path.is_relative_to(ROOT) and path.is_file()
    check('integrity:' + str(path.relative_to(ROOT)), ok and path.stat().st_size == row['bytes'] and sha(path) == row['sha256'])

def same_number(value, expected):
    if expected is None:
        return value in ('', 'NA')
    return math.isclose(float(value), expected, rel_tol=1e-12, abs_tol=1e-14)

def counts(row, selected):
    fields = ('n_CD8', 'n_reference_label18', 'n_frozen_candidate127', 'n_frozen_supporting473')
    ok = all(int(row[f]) == sum(int(s[f]) for s in selected) for f in fields)
    n = sum(int(s['n_CD8']) for s in selected)
    t = sum(int(s['n_reference_label18']) for s in selected)
    return ok and same_number(row['label_CD8_proportion'], t / n if n else None)

manifest = js(RUN / 'output_manifest_final.json')
check('final_manifest_designation', sha(RUN / 'output_manifest_final.json') == 'b2fc6878e5e8a071e77dc052c855db8d95acb267806995fc29dfad6937d11fcd')
for section, base in [('files', RUN), ('external_dependencies', ROOT), ('scripts', ROOT)]:
    entries = manifest[section]
    check('unique:' + section, len(entries) == len({r['relative_path'] for r in entries}))
    for item in entries:
        artifact(base, item)
check('manifest_complete', {r['relative_path'] for r in manifest['files']} == {
    p.relative_to(RUN).as_posix() for p in RUN.rglob('*') if p.is_file() and p.name != 'output_manifest_final.json'})
required = js(RUN / 'required_artifact_manifest.json')
check('required_unique', len(required) == len({(r['kind'], r['relative_path']) for r in required}))
for item in required:
    artifact(ROOT if item['kind'] == 'external_dependency' else RUN, item)
before, after = js(RUN / 'logs/input_pre.json'), js(RUN / 'logs/input_post.json')
check('input_pre_post_exact', before == after and len(before) == 34)
for item in after:
    artifact(ROOT, item)
checkpoint = js(BASE / 'controller_review_v1/controller_partial_check_v1.json')
check('accepted_checkpoint', checkpoint['status'] == 'PARTIAL_TABLES_VERIFIED_NOT_TASK_COMPLETE' and checkpoint['original_field_roundtrip'])
check('dependencies_are_accepted', manifest['external_dependencies'] == checkpoint['accepted_files'])
for item in checkpoint['accepted_files']:
    artifact(ROOT, item)

tables = {p.name: rows(p) for p in (RUN / 'tables').glob('*.csv')}
check('14_final_csv', len(tables) == 14)
for name, content in tables.items():
    header = list(content[0]) if content else []
    check('case_safe_header:' + name, len(header) == len({h.lower() for h in header}) and None not in header)
lineage = tables['column_lineage.csv']
for name in ('sample_distribution.csv', 'donor_pool_distribution.csv', 'donor_condition_distribution.csv'):
    maps = [r for r in lineage if r['output_file'] == name]
    original = rows(ROOT / maps[0]['source_file'])
    current = tables[name]
    check('lineage_complete:' + name, set(current[0]) == {r['output_column'] for r in maps} and set(original[0]) == {r['source_column'] for r in maps})
    check('values_exact:' + name, len(current) == len(original) and all(
        all(c[r['output_column']] == o[r['source_column']] and r['recalculated'] == 'False' for r in maps)
        for c, o in zip(current, original)))

samples = tables['sample_distribution.csv']
donors = tables['donor_pool_distribution.csv']
dc = tables['donor_condition_distribution.csv']
datasets = tables['dataset_distribution.csv']
conditions = tables['condition_and_independent_unit_coverage.csv']
provenance = tables['reference18_provenance.csv']
si = {(s['dataset'], s['sample_id']): s for s in samples}
check('dimensions', (len(samples), len(donors), len(dc), len(datasets), len(conditions), len(provenance)) == (54, 44, 17, 5, 8, 18))
check('54_unique_samples', len(si) == 54)
check('49_active_13_positive_5_NA', sum(int(s['n_CD8']) > 0 for s in samples) == 49 and sum(int(s['n_reference_label18']) > 0 for s in samples) == 13 and all(s['label_CD8_proportion'] == 'NA' for s in samples if int(s['n_CD8']) == 0))
for content in (samples, donors, datasets, conditions):
    check('closed_grain:' + str(len(content)), [sum(int(s[f]) for s in content) for f in ('n_CD8','n_reference_label18','n_frozen_candidate127','n_frozen_supporting473')] == [16323,18,127,473])
eligible_donor_samples = [s for s in samples if s['donor_id']]
check('donor_condition_verified_subset', [sum(int(r[f]) for r in dc) for f in ('n_CD8','n_reference_label18','n_frozen_candidate127','n_frozen_supporting473')] == [sum(int(s[f]) for s in eligible_donor_samples) for f in ('n_CD8','n_reference_label18','n_frozen_candidate127','n_frozen_supporting473')] == [2611,6,5,26])
check('donor_condition_source_sample_coverage', {(r['dataset'], sid) for r in dc for sid in r['sample_ids'].split(';')} == {(s['dataset'],s['sample_id']) for s in eligible_donor_samples})
for row in dc:
    check('donor_condition_counts:' + row['dataset'] + row['donor_id'] + row['condition_analysis'], counts(row,[si[(row['dataset'],sid)] for sid in row['sample_ids'].split(';')]))
for row in datasets:
    selected = [s for s in samples if s['dataset'] == row['dataset']]
    check('dataset:' + row['dataset'], counts(row, selected))
for row in conditions:
    selected = [s for s in samples if (s['dataset'], s['condition_analysis']) == (row['dataset'], row['condition_analysis'])]
    all_donors = {s['donor_id'] for s in selected if s['donor_id']}
    active_donors = {s['donor_id'] for s in selected if s['donor_id'] and int(s['n_CD8']) > 0}
    check('condition:' + row['dataset'] + row['condition_analysis'], counts(row, selected) and int(row['n_manifest_samples']) == len(selected) and int(row['n_CD8_positive_samples']) == sum(int(s['n_CD8']) > 0 for s in selected) and int(row['n_manifest_donor_groups']) == len(all_donors) and int(row['n_CD8_positive_donor_groups']) == len(active_donors))
    check('condition_no_authorization:' + row['dataset'] + row['condition_analysis'], row['disease_inference_authorized'] == row['pseudobulk_authorized'] == 'False')

predictions = rows(ROOT / 'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/tables/cell_reference_predictions.csv')
targets = {p['barcode']: p for p in predictions if p['author_label'] == 'CD8.TPEX'}
ids = rows(ROOT / 'results/HUMAN_REFERENCE18_ADT_COVERAGE_01_v1/run01/cell_coverage_trace.csv')
check('18_ids_exact', len(targets) == 18 and {(r['cell_label'], r['barcode']) for r in provenance} == {(r['cell_label'], r['barcode']) for r in ids})
for row in provenance:
    p = targets[row['barcode']]
    s = si[(row['dataset'], row['sample_id'])]
    check('provenance:' + row['cell_label'], row['legacy_membership'] == p['legacy_membership'] == 'neither' and all(row[f] == p[f] for f in ('author_label', 'author_confidence', 'cluster')) and all(row[f] == s[f] for f in ('dataset','sample_id','sample_batch','donor_id','donor_status','condition_analysis','tissue_site','source_unit_key','n_CD8','n_reference_label18')) and row['treatment_value'] == 'UNKNOWN' and row['technical_scrublet_fields_usage'] == 'NOT_USED_IN_DISTRIBUTION')

concentration = tables['concentration_and_coverage.csv']
for row in concentration:
    source = {'sample': samples, 'donor_pool_working': donors, 'dataset': datasets}[row['level']]
    selected = [s for s in source if row['scope'] == 'ALL' or s['dataset'] == row['scope']]
    ns = sorted((int(s['n_reference_label18']) for s in selected), reverse=True)
    total, peak, top3 = sum(ns), max(ns), sum(ns[:3])
    check('concentration:' + row['level'] + row['scope'], int(row['n_skeleton_units']) == len(selected) and int(row['n_valid_CD8_units']) == sum(int(s['n_CD8']) > 0 for s in selected) and int(row['n_label_positive_units']) == sum(n > 0 for n in ns) and int(row['n_labels_scope']) == total and int(row['max_unit_n']) == peak and int(row['top3_n']) == top3 and same_number(row['max_unit_contribution_to_18'], peak / 18) and same_number(row['top3_contribution_to_18'], top3 / 18) and same_number(row['max_unit_contribution_within_scope'], peak / total if total else None) and same_number(row['top3_contribution_within_scope'], top3 / total if total else None) and row['independent_replicate_claim'] == 'False')
feasibility = tables['disease_comparison_feasibility.csv']
check('nine_routes_no_tests', len(feasibility) == 9 and all(r['disease_significance_authorized'] == r['pseudobulk_authorized'] == 'False' for r in feasibility))
ci = {(r['dataset'], r['condition_analysis']): r for r in conditions}
for row in feasibility:
    coverage = json.loads(row['group_coverage_json'])
    check('feasibility_denominators:' + row['dataset_scope'] + row['route'], all(all(str(g[k]) == ci[(g['dataset'],g['condition_analysis'])][k] for k in ('n_CD8','n_reference_label18','n_manifest_samples','n_CD8_positive_donor_groups')) for g in coverage))
check('P4_separate_grains', len([r for r in dc if r['dataset'] == 'GSE317680' and r['donor_id'] == 'P4']) == 2 and len([r for r in donors if r['dataset'] == 'GSE317680' and r['donor_id'] == 'P4']) == 1)
check('patient_labels_1_1_3', {r['donor_id']: int(r['n_reference_label18']) for r in donors if r['dataset'] == 'GSE198750'} == {'patient1': 1, 'patient2': 1, 'patient3': 3})
state = js(RUN / 'delivery_status.json')
actual = js(RUN / 'logs/assembly_exit.json')
package = js(RUN / 'logs/package_exit_observed.json')
check('actual_exit_and_delivery', actual['exit_code'] == package['package_exit_code'] == 0 and actual['pid'] == 36792 and state['status'] == 'EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW' and state['required_validated_before_completion'])
check('no_science_restart', not state['analyze_called'] and not state['downstream_started'] and state['SSH'] == state['RDS_reads'] == 0)
readlog = [json.loads(s) for s in (RUN / 'logs/reads.jsonl').read_text(encoding='utf-8').splitlines()]
check('assembler_read_only_accepted4', len(readlog) == 4 and all(r['relative_path'] in {a['relative_path'] for a in checkpoint['accepted_files']} for r in readlog))
resource = js(RUN / 'logs/resource_receipt.json')
check('resource_scope', resource['worker_threads'] == 1 and resource['worker_peak_RSS_bytes'] < resource['limit_bytes'] == 2147483648 and resource['SSH'] == resource['RDS_reads'] == 0)
qc = tables['qc_checks.csv']
check('executor_QC', all(r['status'] == 'PASS' for r in qc))
summary = {'controller_check_correction': 'v2 closed_grain:17 incorrectly required all16323 in donor-only subset; v3 checks verified donor source coverage and each row. v2 source and failed receipt retained; no executor result changed.', 'captured_utc': datetime.now(timezone.utc).isoformat(), 'status': 'PASS' if all(c['pass'] for c in checks) else 'RETURN', 'checks': checks, 'n_checks': len(checks), 'failed_checks': [c for c in checks if not c['pass']], 'manifest_sha256': sha(RUN / 'output_manifest_final.json'), 'internal_files': len(manifest['files']), 'scripts': len(manifest['scripts']), 'external_dependencies': len(manifest['external_dependencies']), 'required_artifacts': len(required), 'input_preservation_records': len(before), 'executor_qc': dict(Counter(r['status'] for r in qc)), 'partial_checkpoint_reused': str((BASE / 'controller_review_v1/controller_partial_check_v1.json').relative_to(ROOT)), 'pre_acceptance_status_sha256': sha(ROOT / 'STATUS.md'), 'RDS_reads': 0, 'SSH': 0, 'new_expression_analysis': 0, 'final_assembly_pid': actual['pid'], 'scientific_interpretation': 'CONTROLLER_REPORT_ONLY'}
with OUT.open('x', encoding='utf-8') as handle:
    json.dump(summary, handle, ensure_ascii=False, indent=2)
print(json.dumps({k:v for k,v in summary.items() if k != 'checks'}, ensure_ascii=False))
