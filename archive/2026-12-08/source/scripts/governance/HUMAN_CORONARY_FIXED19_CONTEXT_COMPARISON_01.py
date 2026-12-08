"""Fixed19 saved-effect aggregation only. No expression, model, matching or scoring."""
from pathlib import Path
import csv, json, math, hashlib, statistics, sys, platform
from collections import defaultdict, Counter
from datetime import datetime, timezone
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/HUMAN_CORONARY_FIXED19_CONTEXT_COMPARISON_01_v1a'
PRE=ROOT/'results/HUMAN_CORONARY_CAROTID_SUPPORT_FEASIBILITY_01_v1b'
TASK=ROOT/'reports/tasks/HUMAN-CORONARY-FIXED19-CONTEXT-COMPARISON-01_executor_task_v1.md'
SCRIPT=Path(__file__)
T=ROOT/'results/tables'
TOL=1e-10
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''): h.update(b)
    return h.hexdigest()
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))
def finite(x): return x is not None and math.isfinite(x)
def med(xs):
    v=[x for x in xs if finite(x)]
    return statistics.median(v) if v else None
def independent_median(xs):
    a=sorted(x for x in xs if finite(x));n=len(a)
    return (a[(n-1)//2]+a[n//2])/2 if n else None
def sign(x): return None if not finite(x) else 1 if x>TOL else -1 if x<-TOL else 0
def number(x): return None if x in ('','NA','NaN','nan',None) else float(x)
def direction(x): return {None:'NA',0:'flat',1:'up',-1:'down'}[sign(x)]
def dump(name,obj):
    p=OUT/name
    assert not p.exists(),p
    p.write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def table(name,rows):
    p=OUT/name;assert rows and not p.exists(),p
    with p.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def main():
    assert not OUT.exists(),'Preserve existing run; do not overwrite'
    OUT.mkdir()
    start=datetime.now(timezone.utc).isoformat()
    checks=[]
    def check(name,ok):
        checks.append({'check':name,'pass':bool(ok)})
        assert ok,name
    for i,(values,expected) in enumerate([([1,3,2],2),([1,3],2),([],None),([None,float('nan')],None),([None,0],0),([-3,-1],-2)]):
        check(f'synthetic_median_{i}',med(values)==expected and independent_median(values)==expected)
    for i,(value,expected) in enumerate([(None,None),(0,0),(1e-11,0),(-1e-11,0),(1e-9,1),(-1e-9,-1)]):
        check(f'synthetic_direction_{i}',sign(value)==expected)
    dump('environment_preflight.json',{'utc':start,'python':sys.version,'executable':sys.executable,'platform':platform.platform(),'workers':1,'threads':1,'science_objects_read':False,'checks':checks.copy()})
    frozen=json.loads((PRE/'source_hashes.json').read_text())
    for p,h in frozen.items(): check('previous_source_hash:'+p,sha(ROOT/p)==h)
    extras=[TASK,SCRIPT,PRE/'fixed19_availability_and_circularity.csv',PRE/'matched_strata.csv',PRE/'source_hashes.json']
    hashes={**frozen,**{str(p.relative_to(ROOT)):sha(p) for p in extras}}
    dump('input_pre_hashes.json',hashes)
    for f in ['PROJECT_CURRENT.md','STATUS.md']:
        (OUT/(f+'.before')).write_bytes((ROOT/f).read_bytes())
    dump('design_freeze.json',{'utc':start,'taskbook_sha256':sha(TASK),'script_sha256':sha(SCRIPT),'candidate':120,'reference':600,'units':21,'strata':54,'direction_tolerance':TOL,'aggregation':'median strata within unit; equal-unit median; no inference','new_candidate_definition':False})
    original=read(T/'HUMAN-GSE246315-PATIENT-PAIRED-REPLICATION-01_fixed19_evidence_summary_v1a.csv')
    genes=[r['gene'] for r in original]; target={r['gene']:float(r['original_logFC']) for r in original}
    check('fixed19_unique',len(genes)==len(set(genes))==19)
    routes={r['gene']:r['current_evidence_route'] for r in read(PRE/'fixed19_availability_and_circularity.csv')}
    check('routes_close',set(routes)==set(genes))
    strata={(r['working_unit'],r['NN_cluster']):r for r in read(PRE/'matched_strata.csv') if r['dataset']=='GSE314596'}
    # Includes author unit WashU2: sort labels without coercing biological keys.
    units=sorted({u for u,c in strata})
    check('frozen_count_closure',len(strata)==54 and len(units)==21 and sum(int(r['candidates']) for r in strata.values())==120 and sum(int(r['references']) for r in strata.values())==600)
    # Stream only fixed features from the existing exported effect table.
    saved=[];seen=set()
    with (T/'atlas_CD8_B1_function01_stratum_unit_gene_effects.csv').open(encoding='utf-8-sig',newline='') as f:
        for r in csv.DictReader(f):
            if r['dataset']!='GSE314596' or r['gene'] not in target:continue
            k=(r['gene'],r['unit_id'],r['cluster']);check('unique_key:'+str(k),k not in seen);seen.add(k)
            st=strata[(r['unit_id'],r['cluster'])]
            check('role_counts:'+str(k),r['reference_ratio']=='primary_1to5' and int(r['n_candidate'])==int(st['candidates']) and int(r['n_reference'])==int(st['references']))
            e=number(r['effect_mean']);mc=number(r['mean_candidate']);mr=number(r['mean_reference'])
            check('saved_subtraction:'+str(k),(e is None and (mc is None or mr is None)) or (finite(e) and math.isclose(e,mc-mr,abs_tol=1e-11,rel_tol=1e-10)))
            check('saved_direction:'+str(k),direction(e)==r['direction'])
            saved.append(dict(gene=r['gene'],unit_id=r['unit_id'],cluster=r['cluster'],n_candidate=int(r['n_candidate']),n_reference=int(r['n_reference']),mean_candidate=mc,mean_reference=mr,effect_mean=e,original_carotid_logFC=target[r['gene']],evidence_route=routes[r['gene']]))
    check('all_fixed_stratum_keys',seen=={(g,u,c) for g in genes for u,c in strata})
    byunit=defaultdict(list);bycluster=defaultdict(list)
    for r in saved: byunit[(r['gene'],r['unit_id'])].append(r);bycluster[(r['gene'],r['cluster'])].append(r)
    unitrows=[]
    for g in genes:
        for u in units:
            rows=byunit[(g,u)];es=[r['effect_mean'] for r in rows];e=med(es)
            check('independent_unit_median:'+g+':'+u,e==independent_median(es))
            s=sign(e);rel='NA' if s is None else 'flat' if s==0 else 'same' if s==sign(target[g]) else 'opposite'
            unitrows.append(dict(gene=g,unit_id=u,evidence_route=routes[g],n_strata=len(rows),n_candidate=sum(r['n_candidate'] for r in rows),n_reference=sum(r['n_reference'] for r in rows),clusters=';'.join(sorted(r['cluster'] for r in rows)),unit_effect=e,unit_direction=direction(e),carotid_direction=direction(target[g]),relative_direction=rel))
    summary=[]
    for g in genes:
        rows=[r for r in unitrows if r['gene']==g];es=[r['unit_effect'] for r in rows];e=med(es);counts=Counter(r['relative_direction'] for r in rows)
        check('independent_overall_median:'+g,e==independent_median(es))
        check('unit_denominator:'+g,len(rows)==21 and sum(counts.values())==21)
        same=counts['same'];opp=counts['opposite'];flat=counts['flat'];na=counts['NA']
        summary.append(dict(gene=g,evidence_route=routes[g],focus12=routes[g].startswith('NO_EXPLICIT'),original_carotid_logFC=target[g],carotid_direction=direction(target[g]),coronary_unit_median_effect=e,coronary_median_direction=direction(e),median_matches_original=sign(e)==sign(target[g]),same_units=same,opposite_units=opp,flat_units=flat,NA_units=na,total_units=21,same_fraction_all_units=same/21,same_fraction_nonflat=same/(same+opp) if same+opp else None,more_than_half_all_units_same=same>21/2,minimum_unit_effect=min(x for x in es if finite(x)),maximum_unit_effect=max(x for x in es if finite(x))))
    clusters=[]
    for g in genes:
        for c in sorted({c for u,c in strata},key=int):
            rs=bycluster[(g,c)];e=med([r['effect_mean'] for r in rs])
            counts=Counter('NA' if sign(r['effect_mean']) is None else 'flat' if sign(r['effect_mean'])==0 else 'same' if sign(r['effect_mean'])==sign(target[g]) else 'opposite' for r in rs)
            clusters.append(dict(gene=g,cluster=c,annotation=strata[(rs[0]['unit_id'],c)]['annotation'],units=len(rs),candidates=sum(r['n_candidate'] for r in rs),references=sum(r['n_reference'] for r in rs),median_effect=e,median_direction=direction(e),same_units=counts['same'],opposite_units=counts['opposite'],flat_units=counts['flat'],NA_units=counts['NA'],evidence_route=routes[g]))
    table('fixed19_stratum_evidence.csv',saved);table('fixed19_by_working_unit.csv',unitrows);table('fixed19_summary.csv',summary);table('fixed19_by_old_cluster.csv',clusters)
    table('fixed19_direction_matrix.csv',[{'gene':g,'evidence_route':routes[g],**{r['unit_id']:r['relative_direction'] for r in unitrows if r['gene']==g}} for g in genes])
    for p,h in hashes.items():check('post_hash:'+p,sha(ROOT/p)==h)
    table('checks.csv',checks);dump('input_post_hashes.json',{p:sha(ROOT/p) for p in hashes})
    focus=[r for r in summary if r['focus12']]
    dump('completion.json',{'started_utc':start,'completed_utc':datetime.now(timezone.utc).isoformat(),'status':'SAVED_RESULT_CONTEXT_COMPARISON_COMPLETE','units':21,'strata':54,'candidate':120,'reference':600,'genes':19,'focus_genes':len(focus),'focus_median_same':[r['gene'] for r in focus if r['median_matches_original']],'focus_majority_same':[r['gene'] for r in focus if r['more_than_half_all_units_same']],'input_hash_count':len(hashes),'checks_passed':len(checks),'no_model_no_expression_no_candidate_change':True})
    print(json.dumps({'completion':json.loads((OUT/'completion.json').read_text()),'summary':summary},ensure_ascii=False,indent=2))
if __name__=='__main__':main()
