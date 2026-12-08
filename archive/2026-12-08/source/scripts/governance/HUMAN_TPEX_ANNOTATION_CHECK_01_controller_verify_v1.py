"""Read-only independent verification of existing small sidecars, not new analysis."""
import csv
import hashlib
import json
import math
import statistics
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PACKAGE = ROOT / 'results/HUMAN_TPEX_ANNOTATION_CHECK_01_v1/run01'
MAP = ROOT / 'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/mapping'
CONTEXT = ROOT / 'results/CD8_STATE_COMPARABILITY_01_v1/run01/final02/human'


def digest(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def rows(path):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))


manifest = json.loads((PACKAGE / 'manifest.json').read_text(encoding='utf-8'))
assert digest(PACKAGE / 'manifest.json') == '48d3610ea77a91ef887a943f8aea05dcd862e43a938a16e6c272aaa08d0e93e3'
for item in manifest['scientific_inputs'] + manifest['administrative']:
    path = ROOT / item['path']
    assert path.stat().st_size == item['bytes']
    assert digest(path) == item['pre_sha256'] == item['post_sha256']
for item in manifest['outputs']:
    path = ROOT / item['path']
    assert path.stat().st_size == item['bytes'] and digest(path) == item['sha256']
assert digest(ROOT / manifest['script']['path']) == manifest['script']['sha256']

evidence = rows(PACKAGE / 'method_competing_evidence.csv')
counts = Counter(row['row_type'] for row in evidence)
assert counts == {'cell': 6, 'context': 55, 'method': 1}
cross_rows = rows(CONTEXT / 'cell_key_crosswalk.csv')
cross = {row['cell_key']: row for row in cross_rows}
score_rows = rows(ROOT / 'results/tables/atlas_CD8_state01_cell_program_scores.csv')
scores = {row['barcode']: row for row in score_rows}
assert len(cross_rows) == len(cross) == len(score_rows) == len(scores) == 16323
assert set(cross) == set(scores)
assert all(cross[b]['cluster'] == scores[b]['cluster'] and cross[b]['cohort'] == scores[b]['dataset'] for b in cross)
assert sum(row['candidate127'] == 'True' for row in cross_rows) == 127
assert sum(row['supporting473'] == 'True' for row in cross_rows) == 473
assert sum(row['reference_TPEX'] == 'True' for row in cross_rows) == 18
assert not any(row['candidate127'] == row['supporting473'] == 'True' for row in cross_rows)

six = {row['barcode']: row for row in rows(ROOT / 'results/HUMAN_REFERENCE6_DESCRIBE_01_v1/run01/cell_evidence.csv')}
cells = [row for row in evidence if row['row_type'] == 'cell']
assert {row['barcode'] for row in cells} == set(six)
neighbors = rows(MAP / 'nn_self_indices.csv')
reference_neighbors = rows(MAP / 'nn_toref_indices.csv')
supports = rows(MAP / 'class_support.csv')
order = [row['barcode'] for row in neighbors]
assert order == [row['barcode'] for row in reference_neighbors] == [row['barcode'] for row in supports]
lookup = {barcode: index for index, barcode in enumerate(order)}
ref_labels = {int(row['index']): row['label'] for row in rows(MAP / 'reference_index_labels.csv')}
labels = [field for field in supports[0] if field != 'barcode']
errors, cell_findings = [], []
for row in cells:
    barcode = row['barcode']
    assert cross[barcode]['candidate127'] == cross[barcode]['supporting473'] == 'False'
    detail = json.loads(row['detail_json'])
    index = lookup[barcode]
    weights = [0.9 ** rank for rank in range(5)]
    total = {label: 0.0 for label in labels}
    for rank, neighbor_detail in enumerate(detail['neighbors']):
        j = int(neighbors[index][str(rank + 1)]) - 1
        b = order[j]
        votes = Counter(ref_labels[int(reference_neighbors[j][str(k)])] for k in range(1, 6))
        assert neighbor_detail['barcode'] == b
        assert neighbor_detail['sample_key'] == cross[b]['sample_key']
        assert neighbor_detail['cluster'] == cross[b]['cluster']
        assert neighbor_detail['reference_votes'] == votes
        for label in labels:
            total[label] += weights[rank] * votes[label]
    for label in labels:
        total[label] /= 5 * sum(weights)
        errors.append(abs(total[label] - float(supports[index][label])))
    ranked = sorted(labels, key=lambda label: -total[label])
    assert ranked[0] == detail['label'] == six[barcode]['reference_label']
    assert ranked[1] == detail['top2'] == six[barcode]['second_reference_label']
    assert abs(total[ranked[0]] - float(detail['support'])) < 1e-12
    assert abs(total[ranked[0]] - total[ranked[1]] - float(detail['margin'])) < 1e-12
    assert not detail['tie']
    for field, value in detail['existing_values'].items():
        assert value == scores[barcode][field]
    cell_findings.append({'cell': row['key'], 'self_TPEX_votes': detail['neighbors'][0]['reference_votes'].get('CD8.TPEX', 0), 'support': float(detail['support']), 'top2': detail['top2'], 'margin': float(detail['margin'])})
assert max(errors) < 1e-12

fields_checked = 0
for row in evidence:
    if row['row_type'] != 'context':
        continue
    assert row['evidence_level'] == 'INCLUSIVE_CONTEXT_NOT_CASE_CONTROL'
    detail = json.loads(row['detail_json'])
    sample, cluster = row['sample_key'], row['cluster']
    cohort = sample.split('::')[0]
    same = [b for b, r in cross.items() if r['sample_key'] == sample and r['cluster'] == cluster]
    assert detail['same_sample_cluster_n'] == len(same)
    if same:
        background, grain = same, 'same_sample_cluster'
    else:
        background = [b for b, r in cross.items() if r['cohort'] == cohort and r['cluster'] == cluster]
        grain = 'same_cohort_cluster_fallback'
        if not background:
            background = [b for b, r in cross.items() if r['cluster'] == cluster]
            grain = 'all_cluster_cross_source_fallback'
    assert int(row['n']) == len(background) and row['grain'] == grain
    for field, reported in detail['median_existing_values'].items():
        values = [float(scores[b][field]) for b in background if scores[b][field] not in ('', 'NA', 'NaN')]
        values = [value for value in values if math.isfinite(value)]
        assert reported['n'] == len(values)
        expected = statistics.median(values) if values else None
        assert reported['median'] == expected
        fields_checked += 1

events = [json.loads(line) for line in (PACKAGE / 'execution.jsonl').read_text(encoding='utf-8').splitlines()]
assert events[0]['event'] == 'START' and events[-1]['event'] == 'COMPLETE'
assert all(value == 0 for value in manifest['prohibited_operations'].values())
result = {
    'task': 'HUMAN-TPEX-ANNOTATION-CHECK-01',
    'checked_utc': datetime.now(timezone.utc).isoformat(),
    'controller_verdict': 'PASS WITH METHOD-DOMAIN AND IDENTITY-DISCRIMINATION LIMITATIONS / CLOSED',
    'target_identity': 'NOT_UPGRADED',
    'scientific_inputs_current_pre_post_match': len(manifest['scientific_inputs']),
    'outputs_and_executor_script_current_hash_match': len(manifest['outputs']) + 1,
    'package_manifest_sha256': digest(PACKAGE / 'manifest.json'),
    'row_types': dict(counts),
    'existing_context_field_summaries_verified': fields_checked,
    'saved_support_max_error': max(errors),
    'cell_evidence': cell_findings,
    'membership_counts': {'CD8': 16323, 'candidate127': 127, 'supporting473': 473, 'reference_TPEX': 18, 'focus': 6},
    'STATUS_sha256': digest(ROOT / 'STATUS.md'),
    'RDS_integrity': 'Prior accepted receipt only; no read or rehash this audit',
    'new_analysis_or_sensitivity_authorized': False,
    'controller_script_sha256': digest(Path(__file__)),
}
destination = ROOT / 'results/tables/HUMAN-TPEX-ANNOTATION-CHECK-01_controller_acceptance_v1.json'
with destination.open('x', encoding='utf-8') as stream:
    json.dump(result, stream, ensure_ascii=False, indent=2)
    stream.write('\n')
print(json.dumps(result, ensure_ascii=False))
