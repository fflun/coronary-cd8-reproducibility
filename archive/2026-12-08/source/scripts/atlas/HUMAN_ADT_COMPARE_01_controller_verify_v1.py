"""Controller read-only verification of fixed ADT estimates; no discovery or output repair."""
from pathlib import Path
import csv,json,math,statistics,hashlib
from collections import defaultdict
R=Path(__file__).resolve().parents[2]
O=R/'results/HUMAN_ADT_COMPARE_01_v1/run01'
P=R/'results/HUMAN_ADT_EXACT127_INPUT_01_v1/run02/delivery_recovery02/writer_scope_v2/collected/original/tables'
def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def true(v):return str(v).lower()=='true'
def num(v):return float(v) if v not in ('NA','','nan') else math.nan
def close(a,b):return (math.isnan(a) and math.isnan(b)) or math.isclose(a,b,abs_tol=1e-12,rel_tol=1e-11)
def med(x):return statistics.median(x) if x else math.nan
def quant(x,q):
    if not x:return math.nan
    s=sorted(x);h=(len(s)-1)*q;i=int(h);j=min(i+1,len(s)-1)
    return s[i]+(s[j]-s[i])*(h-i)
def sign(x):return 0 if x==0 else 1 if x>0 else -1
checks=defaultdict(int);fail=[]
def ck(ok,name,detail=''):
    checks[name]+=1
    if not ok:fail.append({'check':name,'detail':detail})
role={x['barcode']:x for x in rows(R/'results/HUMAN_SCRUBLET_RESTORE_01_v1/run02/tables/reference_role_repaired.csv')}
query={x['barcode']:x for x in rows(R/'results/HUMAN_ADT_EXACT127_INPUT_01_v1/run01/tables/query_membership_prelock.csv')}
pair=rows(R/'results/HUMAN_ADT_EXACT127_INPUT_01_v1/run01/tables/frozen_pair_trace_prelock.csv')
vals={};features=set();missing_status=defaultdict(int)
for x in rows(P/'protein_data_long.csv'):
    k=(x['barcode'],x['source_feature']);ck(k not in vals,'unique_protein_key')
    v=num(x['value']);vals[k]=v;features.add(k[1]);missing_status[x['availability_status']]+=1
    ck(math.isfinite(v)==(x['availability_status'] in ('OBSERVED_ZERO','OBSERVED_NONZERO')),'NA_semantics')
    if x['availability_status']=='OBSERVED_ZERO':ck(v==0,'observed_zero')
measured={c for c in query if all(math.isfinite(vals[c,f]) for f in features)}
candidate={c for c,r in role.items() if true(r['candidate_full127'])}
support={c for c,r in role.items() if true(r['supporting473'])}
eligible={c for c,r in role.items() if true(r['eligible']) and c not in candidate|support}
pr=defaultdict(list)
for x in pair:
    if x['barcode'] in measured and x['pairing_candidate_barcode'] in measured:pr[x['pairing_candidate_barcode']].append(x['barcode'])
p99=set(pr);full5={c for c in p99 if len(pr[c])==5}
ck((len(role),len(candidate),len(support),len(candidate&support),len(p99),sum(map(len,pr.values())),len(full5))==(16323,127,473,0,99,422,56),'frozen_counts')
rs=defaultdict(list)
for k in ('N','M','A'):
    for c in sorted(eligible&measured):
        if true(role[c][k]):rs[k,role[c]['dataset'],role[c]['unit_id']].append(c)
base={}
for cmp in ('P','N','M','A'):
    for c in p99:
        base[cmp,c]=pr[c] if cmp=='P' else rs[cmp,role[c]['dataset'],role[c]['unit_id']]
    valid={c for c in p99 if base[cmp,c]};refs=set(r for c in valid for r in base[cmp,c]);units={role[c]['unit_id'] for c in valid}
    ck((len(valid),len(refs),len(units))=={'P':(99,422,19),'N':(98,335,18),'M':(99,1299,19),'A':(99,3943,19)}[cmp],'comparison_denominator',cmp)
unit_values=defaultdict(list);unit_candidates=defaultdict(set);unit_refs=defaultdict(set);seen=set()
for x in rows(O/'tables/candidate_marker_effects.csv'):
    view,cmp,c,f=x['view'],x['comparison'],x['barcode'],x['marker'];key=(view,cmp,c,f)
    ck(key not in seen,'candidate_once',str(key));seen.add(key)
    ck(c in (full5 if view=='full5' else p99),'candidate_view_membership',str(key))
    refs=base[cmp,c]
    if view=='same_cluster':refs=[r for r in refs if role[r]['cluster']==role[c]['cluster']]
    ck(set(refs)==set(x['reference_ids'].split(';'))-{''},'reference_membership',str(key))
    ck(all(r in eligible and role[r]['unit_id']==role[c]['unit_id'] and role[r]['dataset']==role[c]['dataset'] for r in refs),'reference_exclusion_unit',str(key))
    d=vals[c,f]-med([vals[r,f] for r in refs]);ck(close(d,num(x['d'])),'candidate_effect',str(key))
    ck(close(vals[c,f],num(x['candidate_CLR'])) and close(med([vals[r,f] for r in refs]),num(x['reference_CLR_median'])),'source_values',str(key))
    uk=(view,cmp,role[c]['unit_id'],f);unit_candidates[uk].add(c)
    if math.isfinite(d):unit_values[uk].append(d);unit_refs[uk].update(refs)
expected=19*(99*4+56+99*3);ck(len(seen)==expected,'full_candidate_grid')
ue={}
for x in rows(O/'tables/unit_effects.csv'):
    k=(x['view'],x['comparison'],x['unit_id'],x['marker']);ue[k]=med(unit_values[k])
    ck(close(ue[k],num(x['unit_effect'])),'unit_median',str(k))
    ck(int(x['candidate_effect_n'])==len(unit_values[k]) and int(x['reference_unique_n'])==len(unit_refs[k]) and int(x['candidate_requested'])==len(unit_candidates[k]),'unit_denominators',str(k))
summary={}
for x in rows(O/'tables/cohort_summary.csv'):
    k=(x['view'],x['comparison'],x['marker']);vv=[v for uk,v in ue.items() if (uk[0],uk[1],uk[3])==k and math.isfinite(v)]
    summary[k]=med(vv)
    expected={'median':med(vv),'q25':quant(vv,.25),'q75':quant(vv,.75),'minimum':min(vv) if vv else math.nan,'maximum':max(vv) if vv else math.nan}
    ck(all(close(v,num(x[z])) for z,v in expected.items()),'cohort_equal_unit_summary',str(k))
    ck((int(x['positive_units']),int(x['negative_units']),int(x['zero_units']),int(x['units_n']))==(sum(v>0 for v in vv),sum(v<0 for v in vv),sum(v==0 for v in vv),len(vv)),'cohort_direction_denominators',str(k))
for x in rows(O/'tables/leave_one_unit_out.csv'):
    k=(x['view'],x['comparison'],x['marker']);vv=[v for uk,v in ue.items() if (uk[0],uk[1],uk[3])==k and uk[2]!=x['omitted_unit'] and math.isfinite(v)]
    v=med(vv);ck(close(v,num(x['median'])) and len(vv)==int(x['remaining_units']),'LOO_estimate',str(k))
    if math.isfinite(v) and math.isfinite(summary[k]):ck(true(x['direction_changed'])==(sign(v)!=sign(summary[k])),'LOO_direction',str(k))
result={'scope':'independent frozen-input reconstruction of existing estimates, no new scientific analysis','checks':dict(checks),'n_checks':sum(checks.values()),'failures':fail,'fail_count':len(fail),'candidate_effect_rows':len(seen),'unit_rows':len(ue),'cohort_rows':len(summary),'source_missingness':dict(missing_status),'RDS_reads':0,'SSH':0,'frozen_modified':False}
print(json.dumps(result,ensure_ascii=False,indent=2))
if fail:raise SystemExit(1)

