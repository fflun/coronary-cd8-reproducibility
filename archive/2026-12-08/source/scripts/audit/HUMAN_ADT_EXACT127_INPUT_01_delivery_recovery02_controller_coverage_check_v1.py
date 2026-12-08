"""Reconcile derived technical coverage; no protein effects or object reads."""
from pathlib import Path
import csv, json, collections, sys, math
root=Path(__file__).resolve().parents[2]
base=Path(sys.argv[1]).resolve();out=Path(sys.argv[2]).resolve()
def read(p):
    with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def yes(v):return str(v).upper()=='TRUE'
raw=base/'collected/original/tables';qa=base/'qa_v1'
q={r['barcode']:r for r in read(raw/'exact_cell_crosswalk.csv')}
pops=['candidate_full127','primary126','unmatched1','fixed_reference630','reference_N','reference_M','reference_A']
groups=collections.defaultdict(set);obs=collections.Counter();zero=collections.Counter();nonzero=collections.Counter();missing=collections.Counter()
for b,r in q.items():
    for p in pops:
        if yes(r[p]):groups[(p,r['dataset'],r['unit_id'],r['cluster'])].add(b)
markers=set()
for kind in ['counts','data']:
    for r in read(raw/('protein_'+kind+'_long.csv')):
        b=r['barcode'];mr=r['requested_marker'];markers.add(mr)
        for p in pops:
            if not yes(q[b][p]):continue
            k=(p,r['dataset'],r['unit_id'],r['cluster'],mr,kind)
            s=r['availability_status']
            if s in ['OBSERVED_ZERO','OBSERVED_NONZERO']:obs[k]+=1
            if s=='OBSERVED_ZERO':zero[k]+=1
            if s=='OBSERVED_NONZERO':nonzero[k]+=1
            if s=='TECHNICAL_NA/NONFINITE':missing[k]+=1
rs=read(qa/'coverage_by_population_unit_marker.csv');seen=set();errors=[]
for r in rs:
    k=tuple(r[c] for c in ['population','dataset','unit_id','cluster','marker','layer'])
    if k in seen:errors.append(['duplicate',k])
    seen.add(k);g=k[:4];n=len(groups[g]);exact=sum(yes(q[b]['source_cell_hit']) for b in groups[g])
    expected=dict(denominator_cells=n,exact_source_cells=exact,finite_cells=obs[k],observed_zero=zero[k],observed_nonzero=nonzero[k],technical_missing=missing[k],unavailable_cells=n-obs[k])
    for col,v in expected.items():
        if int(r[col])!=v:errors.append([col,k,int(r[col]),v])
    if not math.isclose(float(r['finite_proportion']),obs[k]/n,abs_tol=1e-12):errors.append(['finite_proportion',k])
expected_keys={g+(m,l) for g in groups for m in markers for l in ['counts','data']}
if seen!=expected_keys:errors.append(['key_set',len(seen),len(expected_keys)])
pairrows=read(root/'results/HUMAN_ADT_EXACT127_INPUT_01_v1/run01/tables/frozen_pair_trace_prelock.csv')
pairs_both=[]
for r in pairrows:
    b=r['barcode'];c=r['pairing_candidate_barcode']
    if yes(q[b]['source_cell_hit']) and yes(q[c]['source_cell_hit']):pairs_both.append((c,b))
primary={b for b,r in q.items() if yes(r['primary126']) and yes(r['source_cell_hit'])}
direct=dict(fixed_pairs_both_mapped=len(pairs_both),candidate_primary_with_one_or_more_original_ref_mapped=len({c for c,b in pairs_both}),candidate_primary_mapped_no_original_ref=len(primary-{c for c,b in pairs_both}))
a=json.loads((qa/'availability_summary.json').read_text())
for k,v in direct.items():
    if a[k]!=v:errors.append(['availability',k,a[k],v])
result=dict(derived_rows_checked=len(rs),errors=errors,pair_availability=direct,protein_comparisons=0,RDS_reads=0,pass_all=not errors)
out.parent.mkdir(parents=True,exist_ok=True)
with out.open('x',encoding='utf-8') as f:json.dump(result,f,ensure_ascii=False,indent=2)
print(json.dumps(result,ensure_ascii=False));sys.exit(1 if errors else 0)
