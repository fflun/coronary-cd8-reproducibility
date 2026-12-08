"""Read-only saved-metadata provenance trace; no expression/RDS/SSH/repairs."""
from pathlib import Path
import csv
import hashlib
import json
import math

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'reports/reviews/HUMAN-SCRUBLET-PROVENANCE-01_checks.json'
PATHS = {
    'source_export': 'results/tables/atlas_CD8_only_provisional_v1_metadata.csv',
    'source_binding': 'results/tables/atlas_CD8_state01_input_manifest.csv',
    'partition': 'results/tables/atlas_CD8_only_reviewed_partition_v1.csv',
    'target': 'results/tables/atlas_CD8_target01_cell_proposed_status.csv',
    'old_metadata': 'results/tables/atlas_CD8_metadata_gate01_cd8_16323_metadata_candidate.csv',
    'high_trace': 'results/tables/provenance_review01_issue01_audit_high_cell_trace.csv',
    'reviewed_metadata': 'results/tables/atlas_CD8_metadata_gate01_reviewed_v1_cell_metadata.csv',
    'reviewed_binding': 'results/tables/atlas_CD8_metadata_gate01_reviewed_v1_manifest.csv',
    'human_snapshot': 'results/HUMAN_CD8_BIOLOGY_01_v1/run02/inputs/results/tables/atlas_CD8_metadata_gate01_reviewed_v1_cell_metadata.csv',
    'human_role': 'results/HUMAN_CD8_BIOLOGY_01_v1/run05_retry01/tables/reference_role_prelock.csv',
    'B1_membership': 'results/tables/atlas_CD8_B1_function01_candidate_reference_membership.csv',
    'upstream_distribution': 'results/tables/provenance_review01_issue01_scrublet_score_distribution.csv',
    'source_script': 'scripts/atlas/07_cd8_only_atlas.R',
    'metadata_script': 'scripts/atlas/11_cd8_metadata_gate01.R',
    'revision_script': 'scripts/atlas/12_cd8_metadata_gate01_r1.py',
    'provenance_script': 'scripts/provenance/review01_issue01.R',
    'STATUS': 'STATUS.md',
}

def digest(p, algo='sha256'):
    return hashlib.new(algo, p.read_bytes()).hexdigest()

def rows(key):
    with (ROOT / PATHS[key]).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

def val(x):
    if x is None or x in ('', 'NA', 'NaN', 'nan'):
        return None
    y = float(x)
    return y if math.isfinite(y) else None

def unique(rs, key='barcode'):
    result = {r[key]: r for r in rs}
    assert len(rs) == len(result), key
    return result

def main():
    assert not OUT.exists(), 'Never overwrite prior evidence'
    pre = {k: {'path': p, 'bytes': (ROOT / p).stat().st_size,
               'sha256': digest(ROOT / p)} for k, p in PATHS.items()}
    source = unique(rows('source_export'))
    reviewed = unique(rows('reviewed_metadata'))
    old = unique(rows('old_metadata'))
    role = unique(rows('human_role'))
    partition = unique(rows('partition'))
    target = unique(rows('target'))
    target127 = {b for b, r in target.items() if r['proposed_status'] == 'target_compatible_provisional_candidate'}
    supporting473 = {b for b, r in target.items() if r['proposed_status'] == 'dataset_dominant_unresolved'}
    assert len(source) == 16323 and set(source) == set(reviewed) == set(old) == set(role) == set(partition) == set(target)
    assert len(target127) == 127 and len(supporting473) == 473 and not target127 & supporting473
    bind = next(r for r in rows('source_binding') if r['item'] == 'provisional_metadata')
    md5 = digest(ROOT / PATHS['source_export'], 'md5')
    assert md5 == bind['md5'] == bind['expected_md5'] == 'e7b9f5e0efebbeb283cb505d31d2fe7d'
    assert int(bind['bytes']) == pre['source_export']['bytes']
    rbind = next(r for r in rows('reviewed_binding') if r['file'] == Path(PATHS['reviewed_metadata']).name)
    assert rbind['sha256'] == pre['reviewed_metadata']['sha256'] == pre['human_snapshot']['sha256']
    trace = unique(rows('high_trace'), 't_barcode')
    entered = {b: r for b, r in trace.items() if r['entered_frozen_CD8'] == 'TRUE'}
    g314 = {b: r for b, r in source.items() if r['dataset'] == 'GSE314596'}
    scores = {b: val(r['scrublet_score']) for b, r in g314.items()}
    assert len(g314) == 13330 and all(v is not None for v in scores.values())
    high = {b for b, s in scores.items() if s > .2}
    low = set(g314) - high
    assert high == set(entered) and len(high) == 159
    assert not any('scrublet_score' in r for r in old.values())
    values_equal = lambda x, y: (x is None and y is None) or (x is not None and y is not None and math.isclose(x, y, rel_tol=1e-12, abs_tol=1e-12))
    simulated_matches = 0
    for b, r in reviewed.items():
        expected_score = val(entered[b]['scrublet_score']) if b in entered else None
        expected_available = r['dataset'] == 'GSE314596'
        expected_high = b in entered
        assert values_equal(val(r['scrublet_score']), expected_score), b
        assert (r['scrublet_score_available'] == 'TRUE') == expected_available, b
        assert (r['scrublet_high_gt_0_2'] == 'TRUE') == expected_high, b
        assert values_equal(val(role[b]['scrublet_score']), expected_score), b
        assert role[b]['scrublet_high_gt_0_2'] == r['scrublet_high_gt_0_2'], b
        if b in entered:
            assert values_equal(scores[b], expected_score), b
            assert entered[b]['sampleID'] == source[b]['sampleID'] == reviewed[b]['sample_id'], b
        assert source[b]['dataset'] == partition[b]['dataset'] == r['dataset'], b
        assert source[b]['sample_batch'] == partition[b]['sample_batch'] == r['sample_batch'], b
        assert str(source[b]['cd8_only_cluster']) == str(partition[b]['cd8_partition_reviewed_v1']), b
        simulated_matches += 1
    b1 = rows('B1_membership')
    b1unique = {}
    for r in b1:
        b = r['barcode']
        s = val(r.get('scrublet_score'))
        if b in b1unique:
            assert values_equal(s, b1unique[b])
        b1unique[b] = s
    b1g314 = {b: s for b, s in b1unique.items() if b in g314}
    source_match = sum(values_equal(s, scores[b]) for b, s in b1g314.items())
    coverage = []
    for name, universe in [('GSE314596_CD8', set(g314)), ('GSE314596_candidate', target127 & set(g314)), ('GSE314596_supporting', supporting473 & set(g314))]:
        for version, table in [('source_export', source), ('reviewed_metadata', reviewed), ('human_role', role)]:
            vs = [val(table[b].get('scrublet_score')) for b in universe]
            coverage.append({'scope': name, 'version': version, 'cells': len(vs), 'numeric_scores': sum(v is not None for v in vs), 'high_gt_0_2': sum(v is not None and v > .2 for v in vs), 'low_le_0_2': sum(v is not None and v <= .2 for v in vs), 'missing': sum(v is None for v in vs)})
    post = {k: digest(ROOT / p) for k, p in PATHS.items()}
    assert all(post[k] == pre[k]['sha256'] for k in PATHS)
    result = {
        'task': 'HUMAN-SCRUBLET-PROVENANCE-01',
        'verdict': 'CONFIRMED_METADATA_EXPORT_LOSS_AND_AVAILABILITY_FLAG_CONFLATION',
        'RDS_reads': 0, 'SSH_calls': 0, 'Scrublet_runs': 0, 'scientific_input_changes': 0,
        'source_export_md5': md5,
        'source_bound_to_historical_manifest': True,
        'barcode_universe_zero_loss_zero_gain': 16323,
        'dataset_sample_cluster_matches': 16323,
        'candidate127': len(target127), 'supporting473': len(supporting473),
        'trace_total_rows': len(trace), 'trace_high_CD8_exact_match': len(high),
        'high_trace_scores_exact_within_tolerance': 159,
        'all_reviewed_rows_reproduced_by_existing_R1_field_rule': simulated_matches,
        'missing_reviewed_keys_exactly_equal_source_low_score_keys': all(val(reviewed[b]['scrublet_score']) is None for b in low),
        'old_M2_export_has_no_score_column': True,
        'reviewed_and_run02_snapshot_identical': True,
        'full_local_score_source_available': True,
        'coverage': coverage,
        'B1_membership_rows': len(b1), 'B1_unique_GSE314596_cells': len(b1g314),
        'B1_unique_GSE314596_numeric_scores': sum(s is not None for s in b1g314.values()),
        'B1_scores_match_full_source': source_match,
        'earliest_source_coverage_saved_evidence': rows('upstream_distribution'),
        'inputs_pre': pre, 'inputs_post_sha256': post, 'all_pre_post_unchanged': True,
        'limits': ['Author Scrublet implementation/version not established by metadata field names.', 'No restoration or sensitivity computation authorized/performed.'],
    }
    with OUT.open('x', encoding='utf-8') as f:
        json.dump(result, f, ensure_ascii=False, indent=2)
    print(json.dumps({k: v for k, v in result.items() if k not in ('inputs_pre', 'inputs_post_sha256', 'earliest_source_coverage_saved_evidence')}, ensure_ascii=False, indent=2))

if __name__ == '__main__':
    main()
