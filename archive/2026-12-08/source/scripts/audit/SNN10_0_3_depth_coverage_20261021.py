"""Coverage-only audit; no score summaries, effect estimates, tests or new membership."""
import csv
import hashlib
import json
import math
import sys
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'results/tables/SNN10_0_3_DEPTH_COVERAGE_20261021'
PATHS = {
    'cells': ROOT / 'results/CD8_SNN10_EXISTING_CODETECTION_20261021/cell_evidence.csv',
    'cell_manifest': ROOT / 'results/CD8_SNN10_EXISTING_CODETECTION_20261021/output_manifest.csv',
    'coverage': ROOT / 'results/HUMAN_GSE314596_SNN10_CLINICAL_CONTEXT_01_v1/tables/eligibility_and_coverage.csv',
    'clinical': ROOT / 'results/HUMAN_GSE314596_CLINICAL_01_v1/inputs/clinical.csv',
    'depth': ROOT / 'results/HUMAN_GSE314596_SNN10_CLINICAL_CONTEXT_01_v1/tables/depth_by_donor_group.csv',
    'prior_depth': ROOT / 'results/HUMAN_GSE314596_SNN10_WITHIN_DONOR_FUNCTION_01_v1/run01/tables/depth_context.csv',
    'method_precedent': ROOT / 'reports/tasks/HUMAN-GSE253903-COMBINED-STATE-COMPARISON-01_executor_task.md',
}

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def read(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

def q(values, p):
    """Linear/type-7 quantile, used only for depth coverage."""
    a = sorted(values)
    if not a:
        return None
    h = (len(a)-1)*p
    lo = math.floor(h)
    hi = math.ceil(h)
    return a[lo] + (a[hi]-a[lo])*(h-lo)

def inside(cell, bounds):
    return all(lo <= cell[k] <= hi for k, (lo, hi) in bounds.items())

def write(name, rows):
    with (OUT/name).open('w', encoding='utf-8-sig', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def main():
    # Synthetic checks before reading study rows; no new dependencies.
    assert q([0, 10], .1) == 1 and q([0, 10], .9) == 9
    assert q([7], .1) == 7 and q([], .1) is None
    assert inside({'x': 1, 'y': 9}, {'x': (1, 2), 'y': (8, 9)})
    assert not inside({'x': 1, 'y': 10}, {'x': (1, 2), 'y': (8, 9)})
    assert not inside({'x': 1}, {'x': (2, 1)})
    assert not OUT.exists(), 'Existing audit output: inspect, do not overwrite.'
    pre = {k: digest(p) for k, p in PATHS.items()}
    rec = next(r for r in read(PATHS['cell_manifest']) if r['file'] == 'cell_evidence.csv')
    assert pre['cells'] == rec['sha256']
    assert PATHS['cells'].stat().st_size == int(rec['bytes'])
    # Author table also contains four out-of-atlas records; use its existing flag.
    clinical = [r for r in read(PATHS['clinical']) if r['in_frozen_CD8'] == 'True']
    bridge = {r['Seurat sampleID']: r['Label'] for r in clinical}
    assert len(bridge) == len(clinical) == len(set(bridge.values())) == 26
    expected = read(PATHS['coverage'])
    assert set(bridge) == {r['sample'] for r in expected}
    expected = {r['sample']: r for r in expected}
    cells = defaultdict(list)
    seen = set()
    with PATHS['cells'].open(encoding='utf-8-sig', newline='') as f:
        for r in csv.DictReader(f):
            assert r['barcode'] not in seen
            seen.add(r['barcode'])
            if r['dataset'] != 'GSE314596' or r['working_cluster'] not in ('SNN_WORK_10', 'SNN_WORK_0', 'SNN_WORK_3'):
                continue
            s = r['sample_id']
            c = int(r['working_cluster'].removeprefix('SNN_WORK_'))
            assert s in bridge and r['sample_batch'] == 'GSE314596_'+s
            d = {k: float(r[k]) for k in ('nFeature_RNA', 'nCount_RNA')}
            assert all(math.isfinite(v) and v > 0 and v.is_integer() for v in d.values())
            # Check availability ONLY; do not aggregate or compare program values.
            d['score_available'] = math.isfinite(float(r['score_memory_preserving_candidate']))
            cells[s, c].append(d)
    assert {c: sum(len(cells[s, c]) for s in bridge) for c in (10, 0, 3)} == {10: 240, 0: 2338, 3: 1713}
    for s, r in expected.items():
        assert bridge[s] == r['patient']
        for c in (10, 0, 3):
            assert len(cells[s, c]) == int(r['n'+str(c)])
    # Verify existing depth summaries correspond to exactly the same cells.
    checked = 0
    for r in read(PATHS['depth']):
        c = int(r['cluster'])
        if c not in (10, 0, 3):
            continue
        subset = cells[r['sample'], c]
        assert len(subset) == int(r['n'])
        for k in ('nFeature_RNA', 'nCount_RNA'):
            for suffix, p in (('q25', .25), ('median', .5), ('q75', .75)):
                assert math.isclose(q([x[k] for x in subset], p), float(r[k+'_'+suffix]), abs_tol=1e-8)
                checked += 1
    rows = []
    for s in bridge:
        for ref in (0, 3):
            a, b = cells[s, 10], cells[s, ref]
            row = dict(sample=s, patient=bridge[s], reference=ref, original_n10=len(a), original_nref=len(b), original_ge5=min(len(a), len(b)) >= 5, original_ge3=min(len(a), len(b)) >= 3)
            bounds = {}
            for k in ('nFeature_RNA', 'nCount_RNA'):
                a10, a90 = q([x[k] for x in a], .1), q([x[k] for x in a], .9)
                b10, b90 = q([x[k] for x in b], .1), q([x[k] for x in b], .9)
                lo = max(a10, b10) if a and b else None
                hi = min(a90, b90) if a and b else None
                row.update({k+'_q10_10': a10, k+'_q90_10': a90, k+'_q10_ref': b10, k+'_q90_ref': b90, k+'_common_low': lo, k+'_common_high': hi})
                if lo is not None:
                    bounds[k] = (lo, hi)
            valid = len(bounds) == 2 and all(lo <= hi for lo, hi in bounds.values())
            aa = [x for x in a if inside(x, bounds)] if valid else []
            bb = [x for x in b if inside(x, bounds)] if valid else []
            row.update(common_rectangle_exists=valid, common_n10=len(aa), common_nref=len(bb), common_score_available10=sum(x['score_available'] for x in aa), common_score_available_ref=sum(x['score_available'] for x in bb), common_ge5=min(len(aa), len(bb)) >= 5, common_ge3=min(len(aa), len(bb)) >= 3, reason=('NO_GROUP10' if not a else 'NO_COMMON_RECTANGLE' if not valid else 'BOTH_GE5' if min(len(aa),len(bb)) >= 5 else 'BOTH_GE3_ONLY' if min(len(aa),len(bb)) >= 3 else 'FEWER_THAN3_ON_ONE_SIDE'))
            rows.append(row)
    summary = []
    for ref in (0, 3):
        rr = [r for r in rows if r['reference'] == ref]
        for original_min in (5, 3):
            base = [r for r in rr if r['original_ge'+str(original_min)]]
            for residual_min in (5, 3):
                ready = [r for r in base if r['common_ge'+str(residual_min)]]
                summary.append(dict(reference=ref, original_min_each=original_min, common_min_each=residual_min, original_donors=len(base), common_donors=len(ready), common_cells10=sum(r['common_n10'] for r in ready), common_cells_ref=sum(r['common_nref'] for r in ready), samples=';'.join(r['sample'] for r in ready), sample37_present=any(r['sample']=='sample37' for r in ready)))
    prior = read(PATHS['prior_depth'])
    old = []
    for ref in (0, 3):
        rr = [r for r in prior if int(r['reference']) == ref and r['eligible5'] == 'True']
        old.append(dict(reference=ref, original_donors=len(rr), nFeature_IQR_overlap=sum(r['nFeature_RNA_IQR_overlap']=='True' for r in rr), nCount_IQR_overlap=sum(r['nCount_RNA_IQR_overlap']=='True' for r in rr)))
    post = {k: digest(p) for k,p in PATHS.items()}
    assert pre == post
    OUT.mkdir(parents=True)
    write('donor_depth_coverage.csv', rows)
    write('coverage_summary.csv', summary)
    write('existing_IQR_summary.csv', old)
    receipt = dict(status='COVERAGE_AUDIT_COMPLETE_NO_MEMORY_EFFECT_TEST', executed_at=datetime.now(timezone.utc).isoformat(), python=sys.version, rule='Within donor and separate reference 0/3; linear type7 Q10-Q90 intersection on both depth metrics; closed boundaries. No score value used to select cells. Counts only; not balanced matching or final analysis eligibility.', missing_memory_scores=sum(not x['score_available'] for group in cells.values() for x in group), checked_existing_depth_values=checked, input_hashes={k:dict(path=str(PATHS[k]),sha256=pre[k],pre_post_same=True) for k in pre}, no_model_or_score_comparison=True, no_membership_written=True, no_RDS_or_expression_matrix=True, project_current_and_status_not_written=True)
    (OUT/'receipt.json').write_text(json.dumps(receipt, ensure_ascii=False, indent=2), encoding='utf-8')
    write('output_manifest.csv', [dict(file=p.name, bytes=p.stat().st_size, sha256=digest(p)) for p in sorted(OUT.iterdir()) if p.is_file()] + [dict(file=str(Path(__file__).relative_to(ROOT)),bytes=Path(__file__).stat().st_size,sha256=digest(Path(__file__)))])
    print(json.dumps(dict(summary=summary, prior_IQR=old, sample37=[r for r in rows if r['sample']=='sample37'], checks=dict(depth_values=checked,missing_scores=receipt['missing_memory_scores'])),ensure_ascii=False,indent=2))

if __name__ == '__main__':
    main()
