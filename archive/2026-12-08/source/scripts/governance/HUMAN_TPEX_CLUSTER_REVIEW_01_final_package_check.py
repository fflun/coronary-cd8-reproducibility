"""Controller's bounded delivery/semantic checks; never reads RDS or computes scores."""
import csv
import datetime
import hashlib
import json
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / 'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/resume01'
TAB = RUN / 'tables'
DEST = ROOT / 'results/tables/HUMAN-TPEX-CLUSTER-REVIEW-01_controller_final_checks_v1.json'
checks = []

def sha(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()

def readj(path):
    return json.loads(Path(path).read_text(encoding='utf-8-sig'))

def rows(path):
    with Path(path).open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))

def check(name, success, detail=''):
    checks.append(dict(check=name, passed=bool(success), detail=detail))

def same_csv_value(left, right):
    if left == right or (left in ('', 'NA') and right in ('', 'NA')):
        return True
    try:
        return float(left) == float(right)
    except ValueError:
        return False

def bound(record, prefix):
    path = ROOT / record['path']
    okay = path.is_file() and path.stat().st_size == int(record['bytes']) and sha(path) == record['sha256']
    check(prefix + ':' + record['path'], okay)

def main():
    assert not DEST.exists(), 'Exclusive new Controller result required'
    manifest = readj(RUN / 'manifest.json')
    artifacts = manifest['artifacts']
    names = [x['path'] for x in artifacts]
    check('manifest_nonempty_unique', bool(names) and len(names) == len(set(names)))
    for item in artifacts:
        bound(item, 'delivery')
    old = readj(ROOT / 'results/tables/HUMAN-TPEX-CLUSTER-REVIEW-01_controller_checks_v1.json')
    check('previous_independent_checks_130', old['passed'] == 130 and old['failed'] == 0)
    freeze = readj(ROOT / 'results/tables/HUMAN-TPEX-CLUSTER-REVIEW-01_input_freeze_v1.json')
    for item in freeze['inputs']:
        bound(dict(path=item.get('relative_path', item['path']), bytes=item['bytes'], sha256=item['sha256']), 'frozen_input')
    for item in readj(RUN.parent / 'manifest.json')['artifacts']:
        bound(item, 'original_return')

    genes = set(freeze['fixed_genes'])
    ledger = rows(TAB / 'canonical_feature_test_ledger.csv')
    check('ledger_full93x11_unique', len(ledger) == 1023 and {(int(x['cluster']), x['gene']) for x in ledger} == {(cl, gene) for cl in range(11) for gene in genes})
    check('no_raw_or_HVG_claims', all(x['counts_status'] == 'NOT_EXTRACTED' and x['data_status'] == 'NOT_EXTRACTED' and x['complete_HVG_membership'] == 'TEST_UNIVERSE_UNKNOWN' for x in ledger))
    oldmarkers = rows(ROOT / 'results/tables/atlas_CD8_only_provisional_v1_cluster_markers.csv')
    hist = rows(TAB / 'historical_positive_HVG_markers.csv')
    check('historical3307_statistics_unchanged', len(hist) == len(oldmarkers) == 3307 and all(all(same_csv_value(left[k], right[k]) for k in left) for left, right in zip(oldmarkers, hist)))
    positives = {(int(x['cluster']), x['gene']) for x in oldmarkers}
    check('positive_return_ledger_exact', all((x['historical_positive_return'] == 'RETURNED_POSITIVE_MARKER') == ((int(x['cluster']), x['gene']) in positives) for x in ledger))
    pairs = rows(TAB / 'same_cell_pair_descriptions.csv')
    check('8pairs11clusters_unavailable_not_zero', len(pairs) == 88 and all(x['status'] == 'NOT_EVALUABLE' and all(x[k] == 'NA' for k in ['n_pair_measured','n_both_detected','n_a_only','n_b_only','n_neither_detected','joint_fraction']) for x in pairs))
    can = rows(TAB / 'canonical_cluster_summary.csv')
    check('canonical_missing_stats_not_zero', len(can) == 2046 and all(x['status'] == 'NOT_EVALUABLE' and all(x[k] == 'NA' for k in ['n_measured','n_detected','detection_fraction','mean','median','q25','q75']) for x in can))
    check('no_expression_sidecar_fabricated', not list(RUN.rglob('canonical_cell_values*')) and not list(RUN.rglob('HVG_full_list.csv')))

    prop = rows(TAB / 'cluster_interpretation_proposed.csv')
    decisions = {int(x['cluster']): x for x in rows(ROOT / 'results/tables/atlas_CD8_only_reviewed_partition_v1_cluster_decisions.csv')}
    check('proposal11clusters_5dimensions', len(prop) == 55 and len({x['proposal_id'] for x in prop}) == 55 and {int(x['cluster']) for x in prop} == set(range(11)))
    check('reviewed_annotation_preserved', all(x['reviewed_broad'] == decisions[int(x['cluster'])]['broad_annotation_reviewed_v1'] and x['reviewed_state'] == decisions[int(x['cluster'])]['state_reviewed_v1'] for x in prop))
    check('target_identity_not_evaluable', all(x['proposed_status'] == 'NOT_EVALUABLE' for x in prop if x['dimension'] == 'target_specific_identity'))
    dep = rows(TAB / 'definition_and_independence_ledger.csv')
    check('four_evidence_types_every_proposal', len(dep) == 220 and all(len({x['evidence_type'] for x in dep if x['proposal_id'] == pid}) == 4 for pid in {x['proposal_id'] for x in prop}))
    seal = readj(RUN / 'logs/M2_interpretation_proposal_seal.json')
    bound(seal['proposal'], 'proposal_seal')
    bound(seal['dependency_ledger'], 'proposal_seal')
    bound(seal['script'], 'proposal_seal')
    receipt = readj(RUN / 'logs/legacy_crosswalk_receipt.json')
    check('seal_precedes_legacy_read', receipt['membership_values_opened_utc'] > seal['time_utc'] and not seal['membership_values_read_before_seal'] and not seal['shadow_used_for_interpretation'])
    cross = rows(TAB / 'legacy_membership_crosswalk.csv')
    preserved = {x['barcode']: x['legacy_membership'] for x in rows(RUN / 'isolation/legacy_membership_preservation_only.csv')}
    partition = {x['barcode']: x['cluster'] for x in rows(TAB / 'descriptive_anchor.csv')}
    check('16323_crosswalk_exact', len(cross) == len(preserved) == 16323 and len({x['barcode'] for x in cross}) == 16323 and all(x['barcode'] in preserved and x['legacy_membership'] == preserved[x['barcode']] and x['cluster'] == partition[x['barcode']] for x in cross))
    check('127_473_unchanged', sum(x['legacy_membership'] == 'candidate127' for x in cross) == 127 and sum(x['legacy_membership'] == 'supporting473' for x in cross) == 473)
    fig1 = rows(TAB / 'figure01_data.csv')
    distributions = {(x['cluster'], x['feature']): x for x in rows(TAB / 'existing_program_cluster_distributions.csv')}
    check('figure1_existing132_program_rows', len(fig1) == 132 and all(all(same_csv_value(x[k], distributions[(x['cluster'], x['feature'])][k]) for k in x) for x in fig1))
    anchor = rows(TAB / 'descriptive_anchor.csv')
    src = Counter((x['cluster'], x['dataset']) for x in anchor)
    fig2 = rows(TAB / 'figure02_source_counts.csv')
    check('figure2_source_cells_exact', len(fig2) == 11 and all(all(int(x[k]) == src[x['cluster'], k] for k in x if k != 'cluster') for x in fig2))
    cov = rows(TAB / 'figure02_ADT_cell_counts.csv')
    expected = {'Value available (including zero)': 7149, 'Not mapped in authorized source': 1586, 'No authorized source route': 2530, 'Outside old query: not evaluated': 5058}
    clcounts = Counter(x['cluster'] for x in anchor)
    check('figure2_availability_totals_and_cluster_denominators', len(cov) == 11 and all(sum(int(x[k]) for x in cov) == value for k, value in expected.items()) and all(sum(int(x[k]) for k in expected) == clcounts[x['cluster']] for x in cov))
    reconnect = readj(RUN / 'logs/reconnect_check01_result.json')
    check('remote_stopped_no_second_read', not reconnect['related_processes'] and reconnect['new_readRDS'] == 0 and not reconnect['analysis_launched'])

    result = dict(task='HUMAN-TPEX-CLUSTER-REVIEW-01', checked_at=datetime.datetime.now(datetime.timezone.utc).isoformat(), manifest_sha256=sha(RUN/'manifest.json'), checks=checks, passed=sum(x['passed'] for x in checks), failed=sum(not x['passed'] for x in checks), boundary='CSV and delivery review only; no RDS, scoring, identity upgrade or independent donor inference', visual_QA='Recorded separately in Controller report')
    with DEST.open('x', encoding='utf-8') as stream:
        json.dump(result, stream, ensure_ascii=False, indent=2)
    print(json.dumps({k: result[k] for k in ['passed','failed','manifest_sha256']}))
    if result['failed']:
        print(json.dumps([x for x in checks if not x['passed']], ensure_ascii=False))
        raise SystemExit(1)

if __name__ == '__main__':
    main()
