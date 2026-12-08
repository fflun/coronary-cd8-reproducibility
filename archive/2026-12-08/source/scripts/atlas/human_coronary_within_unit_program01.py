"""Aggregate only two frozen score columns. No expression, scoring or inference."""
import argparse
import csv
import hashlib
import json
import math
import platform
import shutil
import statistics
import sys
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = Path('C:/Users/CYZ20/Documents/Codex/2026-10-11/task')
OUT = ROOT / 'results/HUMAN_CORONARY_WITHIN_UNIT_PROGRAM_01_v1'
PREFIX = 'HUMAN-CORONARY-WITHIN-UNIT-PROGRAM-01_v1'
PLAN = ROOT / 'reports/tasks/HUMAN-CORONARY-WITHIN-UNIT-PROGRAM-01_plan_v1.md'
AXES = ('activation_HLAII', 'IFN_response')
INPUTS = {
    'scores': ROOT / 'results/tables/atlas_CD8_state01_cell_program_scores.csv',
    'context': BASE / 'review_snapshot_20261011_v4/repair/output/annotation_v2/cell_context.csv',
    'donors': BASE / 'feasibility_inventory_20261011_v1/known_donor_condition_group_counts.csv',
    'units': BASE / 'feasibility_inventory_20261011_v1/unresolved_and_pooled_unit_group_counts.csv',
    'dictionary': ROOT / 'results/tables/atlas_CD8_state01_marker_program_dictionary.csv',
    'old_code': ROOT / 'scripts/atlas/08_cd8_state01.R',
    'scope': ROOT / 'reports/HUMAN-CORONARY-STATE-COMPARABLE-SCOPE-20261014.md',
    'plan': PLAN,
    'executor': Path(__file__).resolve(),
}

def digest(p, algorithm='sha256'):
    h = hashlib.new(algorithm)
    with p.open('rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()

def read(p):
    with p.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

def write_csv(name, rows):
    p = ROOT / 'results/tables' / (PREFIX + '_' + name + '.csv')
    if p.exists():
        raise RuntimeError('Refusing overwrite: ' + str(p))
    with p.open('w', encoding='utf-8-sig', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows({k: 'NA' if v is None else v for k, v in r.items()} for r in rows)
    return p

def unique_index(rows, key):
    d = {}
    for r in rows:
        assert r[key] and r[key] not in d, 'Missing/duplicate key'
        d[r[key]] = r
    return d

def alternate_median(v):
    if not v:
        return None
    s = sorted(v)
    mid = (len(s) - 1) / 2
    lo, hi = math.floor(mid), math.ceil(mid)
    return s[lo] + (s[hi] - s[lo]) * (mid - lo)

def median(v):
    return statistics.median(v) if v else None

def direction(d):
    return 'NOT_EVALUABLE' if d is None else ('EQUAL' if abs(d) <= 1e-12 else ('GROUP0_HIGHER' if d > 0 else 'GROUP8_HIGHER'))

def preflight():
    cases = [([], None), ([0], 0), ([3, 1, 2], 2), ([4, 1, 3, 2], 2.5), ([-2, -1], -1.5)]
    for v, expected in cases:
        assert median(v) == expected == alternate_median(v)
    assert direction(None) == 'NOT_EVALUABLE'
    assert direction(0) == 'EQUAL'
    assert direction(.01) == 'GROUP0_HIGHER'
    assert direction(-.01) == 'GROUP8_HIGHER'
    try:
        unique_index([{'key': 'a'}, {'key': 'a'}], 'key')
        raise RuntimeError('Duplicate-key test failed')
    except AssertionError:
        pass
    OUT.mkdir(parents=True, exist_ok=True)
    receipt = dict(status='PASS', synthetic_tests=10, python=sys.version, platform=platform.platform(),
                   script_sha256=digest(Path(__file__)), plan_sha256=digest(PLAN), real_inputs_read=False,
                   utc=datetime.now(timezone.utc).isoformat(), workers=1, dependencies='standard library only')
    (OUT / 'environment_preflight.json').write_text(json.dumps(receipt, indent=2), encoding='utf-8')
    print(json.dumps(receipt))

def run():
    receipt = json.loads((OUT / 'environment_preflight.json').read_text(encoding='utf-8'))
    assert receipt['status'] == 'PASS' and receipt['script_sha256'] == digest(Path(__file__))
    assert receipt['plan_sha256'] == digest(PLAN)
    assert not (OUT / 'numeric_complete.json').exists(), 'Completed run exists'
    pre = {k: digest(p) for k, p in INPUTS.items()}
    (OUT / 'input_pre.json').write_text(json.dumps(pre, indent=2), encoding='utf-8')
    for n in ('PROJECT_CURRENT.md', 'STATUS.md'):
        shutil.copy2(ROOT / n, OUT / (n + '.before'))
    assert digest(INPUTS['scores'], 'md5') == '0555e5908365e90793ae02c6d0ba4881'
    scores = unique_index(read(INPUTS['scores']), 'barcode')
    context = unique_index(read(INPUTS['context']), 'barcode')
    assert len(scores) == len(context) == 16323 and scores.keys() == context.keys()
    assert {r['working_cluster'] for r in context.values()} == {'SNN_WORK_' + str(i) for i in range(15)}
    expected = {}
    for r in read(INPUTS['donors']):
        if r['dataset'] == 'GSE198750':
            assert r['unit_type'] == 'VERIFIED_DONOR'
            expected[(r['dataset'], r['donor_id'])] = (int(r['g0']), int(r['g8']))
    for r in read(INPUTS['units']):
        if r['dataset'] == 'GSE314596':
            expected[(r['dataset'], r['sample_batch'])] = (int(r['g0']), int(r['g8']))
    assert len(expected) == 29
    assert [expected[('GSE198750', 'patient' + str(i))] for i in (1, 2, 3)] == [(93, 94), (153, 15), (25, 20)]
    groups = defaultdict(list)
    for barcode, ctx in context.items():
        s = scores[barcode]
        assert ctx['dataset'] == s['dataset'] and ctx['sample_batch'] == s['sample_batch']
        if ctx['dataset'] not in ('GSE198750', 'GSE314596') or ctx['working_cluster'] not in ('SNN_WORK_0', 'SNN_WORK_8'):
            continue
        unit = ctx['donor_id'] if ctx['dataset'] == 'GSE198750' else ctx['sample_batch']
        key = (ctx['dataset'], unit)
        assert key in expected
        for axis in AXES:
            v = float(s['score_' + axis])
            assert math.isfinite(v) and 0 <= v <= 1
        groups[key + (ctx['working_cluster'],)].append((s, ctx))
    comparisons, group_rows, checks = [], [], 0
    for (dataset, unit), counts in sorted(expected.items()):
        gs = [groups[(dataset, unit, 'SNN_WORK_' + str(g))] for g in (0, 8)]
        assert tuple(map(len, gs)) == counts
        semantics = 'VERIFIED_DONOR' if dataset == 'GSE198750' else 'WORKING_SAMPLE_DONOR_UNCERTIFIED'
        for g, members in zip((0, 8), gs):
            for axis in AXES:
                values = [float(s['score_' + axis]) for s, c in members]
                m, alt = median(values), alternate_median(values)
                assert m is None and alt is None or m is not None and abs(m - alt) < 1e-12
                checks += 1
                row = dict(dataset=dataset, unit=unit, unit_semantics=semantics, working_cluster='SNN_WORK_' + str(g),
                           program=axis, n_cells=len(members), median_score=m,
                           sample_batches=';'.join(sorted({c['sample_batch'] for s, c in members})))
                for quality in ('nCount_RNA', 'nFeature_RNA'):
                    v = [float(s[quality]) for s, c in members]
                    row[quality + '_median'] = median(v)
                    row[quality + '_min'] = min(v) if v else None
                    row[quality + '_max'] = max(v) if v else None
                group_rows.append(row)
        for axis in AXES:
            vs = [[float(s['score_' + axis]) for s, c in g] for g in gs]
            ms = [median(v) for v in vs]
            d = ms[0] - ms[1] if all(m is not None for m in ms) else None
            alt = alternate_median(vs[0]) - alternate_median(vs[1]) if all(vs) else None
            assert d is None and alt is None or d is not None and abs(d - alt) < 1e-12
            checks += 1
            comparisons.append(dict(dataset=dataset, unit=unit, unit_semantics=semantics, program=axis,
                                    n_group0=counts[0], n_group8=counts[1], median_group0=ms[0], median_group8=ms[1],
                                    delta_group0_minus_group8=d, direction=direction(d),
                                    status='EVALUABLE' if d is not None else 'NA_GROUP8_ABSENT'))
    summaries = []
    for dataset in ('GSE198750', 'GSE314596'):
        for axis in AXES:
            rows = [r for r in comparisons if r['dataset'] == dataset and r['program'] == axis]
            ds = [r['delta_group0_minus_group8'] for r in rows if r['status'] == 'EVALUABLE']
            assert len(ds) == (3 if dataset == 'GSE198750' else 24)
            summaries.append(dict(dataset=dataset, program=axis, units_evaluable=len(ds), units_NA=len(rows)-len(ds),
                                  group0_higher=sum(direction(d) == 'GROUP0_HIGHER' for d in ds),
                                  group8_higher=sum(direction(d) == 'GROUP8_HIGHER' for d in ds),
                                  equal=sum(direction(d) == 'EQUAL' for d in ds),
                                  equal_unit_mean_delta=statistics.mean(ds), median_delta=median(ds), min_delta=min(ds), max_delta=max(ds)))
    outputs = [write_csv('unit_comparisons', comparisons), write_csv('group_scores_and_quality', group_rows), write_csv('direction_summary', summaries)]
    integrity = [dict(input=k, path=str(p), sha256_pre=pre[k], sha256_post=digest(p), unchanged=pre[k] == digest(p)) for k, p in INPUTS.items()]
    assert all(r['unchanged'] for r in integrity)
    outputs.append(write_csv('input_integrity', integrity))
    complete = dict(status='NUMERIC COMPLETE / DESCRIPTIVE ONLY', comparisons=len(comparisons), evaluable_comparisons=54,
                    alternate_arithmetic_checks=checks, preserved_inputs=len(integrity), scored_again=False,
                    selected_again=False, p_values_computed=False, summary=summaries,
                    utc=datetime.now(timezone.utc).isoformat())
    (OUT / 'numeric_complete.json').write_text(json.dumps(complete, indent=2), encoding='utf-8')
    (OUT / 'numeric_outputs.json').write_text(json.dumps([str(p) for p in outputs], indent=2), encoding='utf-8')
    print(json.dumps(complete, indent=2))

if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--preflight', action='store_true')
    args = parser.parse_args()
    if args.preflight:
        preflight()
    else:
        log = ROOT / 'logs' / (PREFIX + '.log')
        with log.open('a', encoding='utf-8') as f:
            f.write(datetime.now(timezone.utc).isoformat() + ' START stdlib local summary; no expression read\n')
            try:
                run()
                f.write(datetime.now(timezone.utc).isoformat() + ' NUMERIC COMPLETE\n')
            except Exception:
                import traceback
                f.write(traceback.format_exc())
                raise
