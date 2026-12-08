"""Independent table-only arithmetic QA; never imports executor or models."""
import csv, hashlib, json, math, statistics
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_GSE314596_ICM_NICM_STATE_COMPARISON_01_v1/run01'
T=RUN/'tables'
checks=[]
def rows(p):
    with Path(p).open(encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))
def num(x): return float(x) if x not in ('','NA','NaN','nan') else None
def test(name,ok,details=''):
    checks.append(dict(check=name,passed=bool(ok),details=str(details)))
    if not ok: raise AssertionError(name)
def close(a,b): return (a is None and b is None) or (a is not None and b is not None and abs(a-b)<1e-11)
meta=rows(ROOT/'results/tables/atlas_CD8_metadata_gate01_reviewed_v1_cell_metadata.csv')
meta={r['barcode']:r for r in meta if r['dataset']=='GSE314596'}
score=rows(ROOT/'results/tables/atlas_CD8_state01_cell_program_scores.csv')
store=defaultdict(list)
for r in score:
    if r['barcode'] not in meta: continue
    m=meta[r['barcode']]
    for col,value in r.items():
        if not col.startswith('score_'): continue
        store[(m['sample_id'],'all_CD8',col[6:])].append(float(value))
        if m['in_candidate127']=='TRUE': store[(m['sample_id'],'candidate_absolute',col[6:])].append(float(value))
n=0
for r in rows(T/'all26_unit_endpoints.csv'):
    if r['view'] not in ('candidate_absolute','all_CD8'): continue
    x=store[(r['unit'],r['view'],r['program'])]
    actual=statistics.fmean(x) if x else None
    test('stdlib_unit_mean_'+str(n),close(actual,num(r['value']))); n+=1
us=rows(T/'all_scenario_unit_endpoints.csv'); groups=defaultdict(list)
for r in us: groups[(r['scenario'],r['view'],r['program'],r['group'])].append(r)
summary=rows(T/'all_scenario_group_effects.csv')
coverage=[]
for i,r in enumerate(summary):
    means=[]
    for g in ['ICM','NICM']:
        block=groups[(r['scenario'],r['view'],r['program'],g)]
        ev=[x for x in block if num(x['value']) is not None]
        avg=statistics.fmean(num(x['value']) for x in ev) if ev else None; means.append(avg)
        test('group_mean_'+str(i)+'_'+g,close(avg,num(r[g+'_mean'])))
        test('group_valid_units_'+str(i)+'_'+g,len(ev)==int(r[g+'_n_evaluable']))
        coverage.append({'scenario':r['scenario'],'view':r['view'],'program':r['program'],'group':g,
            'n_units_total':len(block),'n_units_evaluable':len(ev),'evaluable_units':';'.join(x['unit'] for x in ev),
            'candidate_cells_in_evaluable_units':sum(int(x['n_candidate']) for x in ev),
            'CD8_cells_in_evaluable_units':sum(int(x['n_CD8']) for x in ev),
            'note':'unit coverage, NOT exact matched cells; matched pair counts are in scrublet_original_pair_retention'})
    effect=means[0]-means[1] if None not in means else None
    test('group_difference_'+str(i),close(effect,num(r['ICM_minus_NICM'])))
    test('inference_NA_'+str(i),all(r[c]=='NA' for c in ['P_value','CI_lower','CI_upper']))
# Independently verify OLS using centered covariance partial-regression formula, not lstsq.
primary=[r for r in us if r['scenario']=='P17']
for i,r in enumerate(rows(T/'depth_OLS_descriptive_sensitivity.csv')):
    block=[x for x in primary if x['view']==r['view'] and x['program']==r['program'] and num(x['value']) is not None and num(x[r['covariate']]) is not None]
    y=[num(x['value']) for x in block]; a=[float(x['group']=='ICM') for x in block]; b=[num(x[r['covariate']]) for x in block]
    center=lambda z:[v-statistics.fmean(z) for v in z]
    y,a,b=map(center,[y,a,b]); dot=lambda x,z:sum(v*w for v,w in zip(x,z))
    beta=(dot(a,y)-dot(a,b)*dot(b,y)/dot(b,b))/(dot(a,a)-dot(a,b)**2/dot(b,b))
    test('OLS_partial_regression_'+str(i),close(beta,num(r['descriptive_ICM_coefficient'])))
for r in rows(T/'input_pre_post.csv'):
    test('input_current_'+r['path'],hashlib.sha256((ROOT/r['path']).read_bytes()).hexdigest()==r['pre_sha256']==r['post_sha256'])
test('STATUS_unchanged',(ROOT/'STATUS.md').read_bytes()==(RUN/'receipts/STATUS.md.before').read_bytes())
with (T/'endpoint_evaluable_unit_coverage.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=coverage[0]); w.writeheader();w.writerows(coverage)
receipt={'utc':datetime.now(timezone.utc).isoformat(),'status':'PASS','method':'stdlib raw-score mean verification; independent group arithmetic; partial-regression OLS coefficients; current hashes',
    'checks':checks,'n_checks':len(checks),'new_scientific_analysis':False,'independent_research_replication':False}
(RUN/'receipts/independent_arithmetic_QA.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
print('INDEPENDENT_ARITHMETIC_QA_PASS',len(checks))
