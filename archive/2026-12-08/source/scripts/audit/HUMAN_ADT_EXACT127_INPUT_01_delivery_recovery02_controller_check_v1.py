"""Independent local input QA only. No network, RDS, normalization or effects."""
from pathlib import Path
import csv, json, math, collections, sys, re, hashlib

ROOT = Path(__file__).resolve().parents[2]
TABLES = Path(sys.argv[1]).resolve()
OUTPUT = Path(sys.argv[2]).resolve()
checks = []

def check(name, ok, detail=None):
    checks.append(dict(check=name, passed=bool(ok), detail=detail))

def rows(p):
    with Path(p).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

def table(name):
    return rows(TABLES / (name + '.csv'))

def truth(v):
    return str(v).upper() == 'TRUE'

def keyed(rs, key, label):
    d = {r[key]: r for r in rs}
    check(label + '_unique', len(d) == len(rs))
    return d

roles = keyed(rows(ROOT/'results/HUMAN_SCRUBLET_RESTORE_01_v1/run02/tables/reference_role_repaired.csv'), 'barcode', 'role')
pairs = keyed(rows(ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/run05_retry01/tables/frozen_matching_trace.csv'), 'barcode', 'pairs')
q = keyed(rows(ROOT/'results/HUMAN_ADT_EXACT127_INPUT_01_v1/run01/tables/query_membership_prelock.csv'), 'barcode', 'query')
sets = {
    'candidate_full127': {b for b,r in roles.items() if truth(r['candidate_full127'])},
    'primary126': {b for b,r in roles.items() if truth(r['candidate_full127']) and truth(r['primary'])},
    'fixed_reference630': set(pairs),
}
support = {b for b,r in roles.items() if truth(r['supporting473'])}
sets['unmatched1'] = sets['candidate_full127'] - sets['primary126']
for p in 'NMA':
    sets['reference_'+p] = {b for b,r in roles.items() if truth(r['eligible']) and truth(r[p])}
check('frozen_counts', [len(roles),len(sets['candidate_full127']),len(support),len(sets['primary126']),len(pairs)] == [16323,127,473,126,630])
check('reference_role_counts', [len(sets['reference_'+p]) for p in 'NMA']==[500,2343,8284])
check('candidate_support_disjoint', not sets['candidate_full127'] & support)
check('query_union', set(q) == set.union(*sets.values()) and len(q)==11265)
for key,s in sets.items():
    check('query_role_'+key, {b for b,r in q.items() if truth(r[key])} == s)
check('support_not_in_query', not set(q) & support)
check('NMA_overlap_MA74', len(sets['reference_M'] & sets['reference_A'])==74)

src = keyed(table('source_cell_inventory'),'source_barcode','source')
x = keyed(table('exact_cell_crosswalk'),'barcode','crosswalk')
check('crosswalk_query_keys',set(x)==set(q))
layers = collections.defaultdict(set)
layer_rows = table('source_layer_cell_inventory')
layer_keys = set()
for r in layer_rows:
    k=(r['assay'],r['layer'],r['source_barcode'])
    layer_keys.add(k);layers[k[:2]].add(k[2])
check('layer_cell_unique',len(layer_keys)==len(layer_rows))
check('layer_keys_in_source',all(v <= set(src) for v in layers.values()))
rna_keys=set().union(*(v for (a,l),v in layers.items() if a=='RNA'))
kind_layers={kind:{l:v for (a,l),v in layers.items() if a=='ADT' and re.match('^'+kind+r'(\.|$)',l)} for kind in ['counts','data']}
for kind,ls in kind_layers.items():
    check('layer_no_overlap_'+kind,sum(map(len,ls.values()))==len(set().union(*ls.values())))

expected_hits={b for b,r in q.items() if r['dataset']=='GSE314596' and b.removeprefix('atlas_GSE314596_') in src}
check('exact_hit_membership',{b for b,r in x.items() if truth(r['source_cell_hit'])}==expected_hits)
errs=collections.Counter()
for b,r in x.items():
    old=q[b]
    for col in ['dataset','unit_id','unit_level','sample_batch','cluster','stratum_id',*sets.keys()]:
        if r[col] != old[col]: errs['frozen_column_'+col]+=1
    if r['dataset']=='GSE314596':
        if r['source_barcode']!=b.removeprefix('atlas_GSE314596_'):errs['prefix_rule']+=1
    if b in expected_hits:
        sr=src[r['source_barcode']]
        if r['source_unit']!=sr['source_unit'] or r['unit_id']!=sr['source_unit']:errs['unit_mismatch']+=1
        if r['mapping_status']!='EXACT_SOURCE_CELL' or r['unit_check']!='EXACT_UNIT_MATCH':errs['hit_status']+=1
    elif r['mapping_status']!=('NOT_MAPPED_SOURCE_CELL' if r['dataset']=='GSE314596' else 'NO_ADT_ROUTE_IN_AUTHORIZED_SOURCE'):errs['miss_status']+=1
    for kind,ls in kind_layers.items():
        expected=b in expected_hits and any(r['source_barcode'] in v for v in ls.values())
        if truth(r['ADT_'+kind+'_cell_present'])!=expected:errs['layer_flag_'+kind]+=1
    if truth(r['RNA_cell_present'])!=(b in expected_hits and r['source_barcode'] in rna_keys):errs['RNA_key_flag']+=1
check('crosswalk_semantics',not errs,dict(errs))

panel=rows(ROOT/'results/tables/human_ADT_exact127_feasibility01_prior_panel_scope.csv')
features={r['source_feature'] for r in table('source_ADT_feature_names')}
markers={r['documented_feature']:r['prior_marker'] for r in panel if r['prior_marker']!='NCR1'}
check('panel19_and_NCR1',len(markers)==19 and set(markers)<=features and not {'NCR1','NCR1.1'} & features)
pr=table('panel_and_layer_inventory')
check('panel40_unique',len(pr)==40 and len({(r['requested_marker'],r['layer_kind']) for r in pr})==40)
check('NCR1_unmeasured',all(r['status']=='NOT_MEASURED_FEATURE' for r in pr if r['requested_marker']=='NCR1'))

probes=table('authorized_value_probes')
probe_map=collections.defaultdict(list)
for r in probes:probe_map[(r['barcode'],r['source_feature'],r['layer_kind'])].append(r)
probe_count=0
coverage={}
for kind in ['counts','data']:
    seen=set();error=collections.Counter();status_counts=collections.Counter();observed_cells=set();value_count=0
    for r in table('protein_'+kind+'_long'):
        key=(r['barcode'],r['source_feature'],r['layer_kind'])
        if key in seen:error['duplicate_key']+=1
        seen.add(key)
        b,f,k=key
        if b not in q or f not in markers or k!=kind:error['unexpected_key']+=1;continue
        xr=x[b]; sb=xr['source_barcode']
        if r['requested_marker']!=markers[f]:error['marker_alias']+=1
        for col in ['source_barcode','source_unit','dataset','unit_id','cluster']:
            if r[col]!=xr[col]:error['row_identity_'+col]+=1
        possible=[l for l,ids in kind_layers[kind].items() if sb in ids]
        if xr['dataset']!='GSE314596':expected='NO_ADT_ROUTE_IN_AUTHORIZED_SOURCE'
        elif b not in expected_hits:expected='NOT_MAPPED_SOURCE_CELL'
        elif not kind_layers[kind]:expected='LAYER_NOT_AVAILABLE'
        elif not possible:expected='NOT_IN_ADT_LAYER'
        else:expected='OBSERVED'
        s=r['availability_status'];status_counts[s]+=1
        missing=r['value'] in ['', 'NA','NaN','nan']
        val=None if missing else float(r['value'])
        if expected!='OBSERVED':
            if s!=expected or not missing:error['missing_semantics']+=1
        elif s in ['OBSERVED_ZERO','OBSERVED_NONZERO']:
            value_count+=1;observed_cells.add(b)
            if missing or not math.isfinite(val):error['observed_nonfinite']+=1
            elif (val==0)!=(s=='OBSERVED_ZERO'):error['zero_semantics']+=1
            if r['layer'] not in possible:error['actual_layer']+=1
            if kind=='counts' and val is not None and (val<0 or val!=int(val)) and r['scale_status']!='COUNT_SCALE_UNRESOLVED':error['unlabelled_count_scale']+=1
        elif s!='TECHNICAL_NA/NONFINITE' or not missing:error['unexpected_observed_status']+=1
        for pp in probe_map.get(key,[]):
            probe_count+=1
            pv=pp['source_value']
            eq=missing if pv in ['','NA','NaN','nan'] else val is not None and math.isclose(val,float(pv),rel_tol=1e-12,abs_tol=1e-12)
            if not eq or not truth(pp['exact_equal']) or r['layer']!=pp['layer']:error['probe_mismatch']+=1
    check('long_complete_'+kind,len(seen)==len(q)*len(markers))
    check('long_semantics_'+kind,not error,dict(error))
    population={}
    for key,s in sets.items():
        hit=s & observed_cells
        population[key]=dict(total=len(s),observed=len(hit),positive_units=len({q[b]['unit_id'] for b in hit}))
    candidate_units={q[b]['unit_id'] for b in sets['candidate_full127'] & observed_cells}
    same_unit={p:len(candidate_units & {q[b]['unit_id'] for b in sets[p] & observed_cells}) for p in ['fixed_reference630','reference_N','reference_M','reference_A']}
    coverage[kind]=dict(status_counts=dict(status_counts),observed_cells=len(observed_cells),populations=population,same_unit_candidate_coverage=same_unit)
check('all_existing_probes_checked',probe_count==len(probes),dict(checked=probe_count,source_rows=len(probes)))
result=dict(task='Controller independent input QA; no RDS/SSH or biological effects',checks=checks,pass_count=sum(c['passed'] for c in checks),fail_count=sum(not c['passed'] for c in checks),source_cells=len(src),exact_hits=len(expected_hits),coverage=coverage,provenance=table('normalization_and_QC_provenance'))
OUTPUT.parent.mkdir(parents=True,exist_ok=True)
with OUTPUT.open('x',encoding='utf-8') as f:json.dump(result,f,ensure_ascii=False,indent=2)
print(json.dumps(result,ensure_ascii=False))
sys.exit(1 if result['fail_count'] else 0)
