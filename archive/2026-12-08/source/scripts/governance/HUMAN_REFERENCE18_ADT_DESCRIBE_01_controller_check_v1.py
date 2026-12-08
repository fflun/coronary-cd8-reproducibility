"""Independent acceptance checks of delivered descriptive effects; no analysis rerun."""
from pathlib import Path
import csv, json, hashlib, math, collections, datetime

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / 'results/HUMAN_REFERENCE18_ADT_DESCRIBE_01_v1/run01'
COV = ROOT / 'results/HUMAN_REFERENCE18_ADT_COVERAGE_01_v1/run01'
SOURCE = ROOT / 'results/HUMAN_ADT_EXACT127_INPUT_01_v1/run02/delivery_recovery02/writer_scope_v2/collected/original/tables'
OUT = RUN.parent / 'controller_review_v1'
MARKERS = 'CD8A CD4 CD45RA CD45RO CCR7 SELL IL7R CD27 CD28 PDCD1 TIGIT LAG3 HAVCR2 CTLA4 TNFRSF9 KLRD1 KLRF1 NCAM1 SLAMF6'.split()
VIEWS = ['N', 'M', 'A', 'SAME_FROZEN_CLUSTER']
CHECKS = []
def read(p):
    with p.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))
def js(p): return json.loads(p.read_text(encoding='utf-8-sig'))
def sha(p):
    with p.open('rb') as f: return hashlib.file_digest(f, 'sha256').hexdigest()
def check(name, value, detail=None):
    CHECKS.append(dict(check=name, passed=bool(value), detail=detail))
    assert value, (name, detail)
def unique(rows, key):
    d = {key(r): r for r in rows}
    assert len(d) == len(rows), 'Duplicate keys'
    return d
def manual_median(xs):
    a = sorted(xs)
    if not a: return None
    n = len(a)
    return a[n//2] if n % 2 else (a[n//2-1] + a[n//2]) / 2
def close(a, b): return math.isclose(float(a), float(b), rel_tol=0, abs_tol=1e-12)

def main():
    freeze = js(ROOT / 'results/tables/HUMAN-REFERENCE18-ADT-DESCRIBE-01_authorization_freeze_v1.json')
    check('authorization_inputs_unique', len({x['path'] for x in freeze['inputs']}) == 19)
    for x in freeze['inputs']:
        p = Path(x['path'])
        check('frozen_input:' + p.name, p.stat().st_size == x['bytes'] and sha(p) == x['sha256'])
    for name in ['input_pre', 'input_post']:
        observed = js(RUN / f'logs/{name}.json')['inputs']
        check(name + '_closure', len(observed) == 19 and all(x['unchanged'] for x in observed))
    targets = unique(read(RUN/'tables/target_index.csv'), lambda r:r['cell_label'])
    oldtargets = {r['cell_label']:r for r in read(COV/'cell_coverage_trace.csv') if r['coverage_status']=='EXISTING_VALUES_19_BOTH_LAYERS'}
    check('target_original_rows_exact', targets == oldtargets and len(targets)==8)
    refs = unique(read(RUN/'tables/reference_index.csv'), lambda r:r['barcode'])
    oldrefs = {r['barcode']:r for r in read(COV/'reference_barcode_index.csv') if r['legacy_membership']=='neither'}
    check('reference_original_rows_exact', refs == oldrefs and len(refs)==1952)
    author = unique(read(ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/tables/cell_reference_predictions.csv'),lambda r:r['barcode'])
    check('full_query_membership', len(author)==16323 and collections.Counter(r['legacy_membership'] for r in author.values())=={'candidate127':127,'supporting473':473,'neither':15723})
    all18 = {b for b,r in author.items() if r['author_label']=='CD8.TPEX'}
    check('reference_labels_and_exclusions',len(all18)==18 and not set(refs)&all18 and all(author[b]['legacy_membership']=='neither' for b in refs))
    selected = set(refs) | {r['barcode'] for r in targets.values()}
    raw = {}; source_columns = None
    for kind in ['data','counts']:
        with (SOURCE/f'protein_{kind}_long.csv').open(encoding='utf-8-sig',newline='') as f:
            rr = csv.DictReader(f); source_columns=rr.fieldnames
            for r in rr:
                if r['barcode'] not in selected: continue
                k=(r['barcode'],r['requested_marker'],r['layer_kind'])
                assert k not in raw
                raw[k]=r
    delivered = unique(read(RUN/'tables/existing_values_trace.csv'), lambda r:(r['barcode'],r['requested_marker'],r['layer_kind']))
    check('all_74480_raw_keys', set(raw)==set(delivered) and len(raw)==74480)
    check('all_raw_source_fields_preserved',all(all(raw[k][c]==delivered[k][c] for c in source_columns) for k in raw))
    check('counts_152_exact',all(all(raw[(r['barcode'],r['requested_marker'],'counts')][c]==r[c] for c in source_columns) for r in read(RUN/'tables/counts_context.csv')) and len(read(RUN/'tables/counts_context.csv'))==152)
    def val(b,m): return float(raw[(b,m,'data')]['value'])
    traces=unique(read(RUN/'tables/comparison_reference_trace.csv'),lambda r:(r['cell_label'],r['view']))
    refsets={}
    for c,t in targets.items():
        for v in VIEWS:
            kk=(c,v); rr={b for b,r in refs.items() if r['dataset']==t['dataset'] and r['source_unit']==t['source_unit'] and (r['frozen_cluster']==t['cluster'] if v=='SAME_FROZEN_CLUSTER' else r[f'old_{v}_eligible']=='True')}
            refsets[kk]=rr; got=traces[kk]['reference_barcodes'].split(';')
            check('reference_rule:'+c+':'+v,len(set(got))==len(got)==len(rr)==int(traces[kk]['reference_n']) and set(got)==rr)
    effects=unique(read(RUN/'tables/cell_marker_view_deltas.csv'),lambda r:(r['cell_label'],r['marker'],r['view']))
    check('608_effect_keys',set(effects)=={(c,m,v) for c in targets for m in MARKERS for v in VIEWS})
    errors=[]
    for (c,m,v),r in effects.items():
        ref=refsets[(c,v)]; med=manual_median([val(b,m) for b in ref]); y=val(targets[c]['barcode'],m)
        assert int(r['reference_n'])==len(ref) and close(med,r['reference_median_CLR']) and close(y,r['cell_CLR'])
        errors.append(abs((y-med)-float(r['delta_CLR'])))
    check('608_independent_manual_medians_and_deltas',max(errors)<=1e-12,max(errors))
    check('C10_N_single_reference_preserved',all(effects[('C10',m,'N')]['reference_status']=='CASE_REFERENCE' and int(effects[('C10',m,'N')]['reference_n'])==1 for m in MARKERS))
    units=unique(read(RUN/'tables/unit_descriptive_deltas.csv'),lambda r:(r['marker'],r['view'],r['source_unit']))
    check('380_unit_rows',len(units)==380)
    for (m,v,u),r in units.items():
        es=[float(effects[(c,m,v)]['delta_CLR']) for c,t in targets.items() if t['source_unit']==u]
        assert len(es)==int(r['target_n']) and close(manual_median(es),r['unit_median_delta'])
    for r in read(RUN/'tables/equal_unit_summary.csv'):
        es=[float(x['unit_median_delta']) for (m,v,u),x in units.items() if m==r['marker'] and v==r['view']]
        assert len(es)==int(r['unit_n'])==5 and close(manual_median(es),r['median_of_unit_medians'])
        assert (int(r['positive_units']),int(r['negative_units']),int(r['zero_units']))==(sum(x>0 for x in es),sum(x<0 for x in es),sum(x==0 for x in es))
    check('all_unit_summaries_equal_weight',True)
    matrix=unique(read(RUN/'tables/figure01_CLR_matrix.csv'),lambda r:r['cell_label'])
    check('figure01_152_raw_values',all(close(matrix[c][m],val(t['barcode'],m)) for c,t in targets.items() for m in MARKERS))
    points=unique(read(RUN/'tables/figure02_point_trace.csv'),lambda r:(r['barcode'],r['marker']))
    check('figure02_all_7840_raw_points',len(points)==7840 and set(points)=={(b,m) for b in selected for m in ['PDCD1','SLAMF6','CD45RO','CCR7']} and all(close(r['original_CLR'],val(b,m)) for (b,m),r in points.items()))
    worker=js(RUN/'logs/worker_complete.json')
    check('resource_and_no_new_source_read',worker['peak_RSS_bytes']<=2*1024**3 and all(worker[k]==0 for k in ['RDS_reads','SSH_calls','new_extraction','new_normalization']))
    result={'task':'HUMAN-REFERENCE18-ADT-DESCRIBE-01','status':'NUMERIC_AND_INPUT_CHECKS_PASS','utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'checks':CHECKS,'checks_n':len(CHECKS),'max_absolute_delta_error':max(errors),'visual_review':'Controller actually viewed both original PNGs; readable; no revision requested.','scientific_acceptance':'Separate report required; no identity upgrade'}
    OUT.mkdir(parents=True,exist_ok=True)
    out=OUT/'controller_numeric_checks_v1.json'
    assert not out.exists(),'Preserve previous audit'
    out.write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps({k:v for k,v in result.items() if k!='checks'},ensure_ascii=False))

if __name__=='__main__':main()
