"""Read-only independent review of saved checkpoints and summaries; no RDS/SSH/R."""
from pathlib import Path
import csv, json, hashlib, math, statistics, collections
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/run05_retry01'
OLD=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/run05'
OUT=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/retry01_controller_review'
checks=[]
def read(name):
    with (RUN/'tables'/f'{name}.csv').open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def check(ok,name):
    checks.append({'check':name,'pass':bool(ok)})
    if not ok:raise AssertionError(name)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def num(v):return None if v in ('NA','','NaN',None) else float(v)
def istrue(v):return v=='TRUE'
def equal(a,b):return a is None and b is None or a is not None and b is not None and math.isclose(a,b,abs_tol=1e-12,rel_tol=1e-12)
def median(vals):return statistics.median(vals) if vals else None
def sign(v):return (v>0)-(v<0)
def main():
    role=read('reference_role_prelock');scores=read('new_axis_cell_scores');score={r['barcode']:r for r in scores}
    rmap={r['barcode']:r for r in role};pairs=read('frozen_matching_trace')
    target={r['barcode'] for r in role if istrue(r['candidate_full127'])};support={r['barcode'] for r in role if istrue(r['supporting473'])}
    primary={r['barcode'] for r in role if istrue(r['primary'])};refs={r['barcode'] for r in pairs}
    check(len(role)==len(rmap)==len(score)==16323 and set(rmap)==set(score),'16323 unique expression-score and role keys')
    check(len(target)==127 and len(support)==473 and not target&support and len(primary)==126 and primary<target,'frozen 127/473/126 boundaries')
    check(len(pairs)==len(refs)==630 and not refs&(target|support),'630 unique references without target/support')
    check(all(r['population_role']=='primary_reference' and r['reference_ratio']=='primary_1to5' for r in pairs),'only primary1to5 records')
    check(all((rmap[r['barcode']]['dataset'],rmap[r['barcode']]['unit_id'],rmap[r['barcode']]['cluster'])==(rmap[r['pairing_candidate_barcode']]['dataset'],rmap[r['pairing_candidate_barcode']]['unit_id'],rmap[r['pairing_candidate_barcode']]['cluster']) for r in pairs),'exact stratum matching retained')
    samples=read('candidate_proportion_by_sample');cohort=read('cohort_coverage');donor=read('candidate_proportion_by_donor_condition')
    check(len(samples)==54 and sum(float(r['n_cd8'])>0 for r in samples)==49,'54 registered / 49 active units retained')
    check(sum(float(r['n_cd8']) for r in samples)==16323 and sum(float(r['n_candidate127']) for r in samples)==127 and sum(float(r['supporting_n']) for r in samples)==473,'sample denominator closures')
    check(all(equal(num(r['candidate_CD8_proportion']),float(r['n_candidate127'])/float(r['n_cd8']) if float(r['n_cd8']) else None) for r in samples),'sample proportions and 0/0 NA')
    check(all(equal(num(r['proportion']),float(r['candidate_n'])/float(r['CD8_n']) if float(r['CD8_n']) else None) for r in donor),'donor-condition ratio of sums')
    check(all(r['condition_analysis']=='UNKNOWN' and r['donor_id'] in ('NA','') for r in samples if r['dataset']=='GSE314596'),'314596 unknown donor/condition preserved')
    check(all(r['disease_inference']=='FALSE' for r in cohort),'disease inference closed')
    # Recompute the failing boundary from valid saved unit effects, not the R function.
    effects=read('all_unit_effects');group=collections.defaultdict(list)
    keys=('view','contrast','dataset','feature')
    for r in effects:group[tuple(r[k] for k in keys)].append(r)
    summaries=read('cohort_direction_summary');countcols={'nominal_candidates':'n_candidate','nominal_references':'n_reference','measured_candidates':'n_candidate_measured','measured_references':'n_reference_measured','contributing_candidates':'n_candidate_contributing','contributing_references':'n_reference_contributing'}
    bad=[]
    for r in summaries:
        key=tuple(r[k] for k in keys);g=group[key];valid=[z for z in g if istrue(z['applicable']) and num(z['effect']) is not None]
        qual=[z for z in valid if float(z['n_candidate_qualifying'])>=3 and float(z['n_reference_qualifying'])>=5]
        med=median([float(z['effect']) for z in valid]);agreement=sum(sign(float(z['effect']))==sign(med) for z in qual)/len(qual) if qual and med not in (None,0) else None
        expected={'n_units':len(g),'n_evaluable':len(valid),'n_qualified':len(qual),'median_effect':med,'qualified_agreement':agreement,'positive':sum(float(z['effect'])>0 for z in valid),'zero':sum(float(z['effect'])==0 for z in valid),'negative':sum(float(z['effect'])<0 for z in valid)}
        applicable=all(istrue(z['applicable']) for z in g)
        expected.update({name:sum(num(z[source]) or 0 for z in g) if applicable else None for name,source in countcols.items()})
        for name,value in expected.items():
            if not equal(num(r[name]),value):bad.append([key,name,r[name],value])
        consistency='CONSISTENT_WORKING_UNIT_DIRECTION' if len(qual)>=6 and agreement is not None and agreement>=.7 else 'COVERAGE_LIMITED_OR_HETEROGENEOUS'
        if r['descriptive_consistency']!=consistency:bad.append([key,'consistency'])
    check(len(group)==len(summaries)==1530 and not bad,'1530 summary groups independently recomputed; all numeric fields NA and consistency')
    # Spot check all available primary matched strata on the eleven saved new scores.
    tg=collections.defaultdict(list);rg=collections.defaultdict(list)
    for b in primary:tg[rmap[b]['stratum_id']].append(b)
    for b in refs:rg[rmap[b]['stratum_id']].append(b)
    check(len(tg)==len(rg)==60,'60 exact strata preserved')
    tested=0
    for r in read('stratum_function_effects'):
        feature=r['feature']
        if r['view']!='primary' or feature not in scores[0] or not istrue(r['applicable']):continue
        t=[num(score[b][feature]) for b in tg[r['stratum_id']]];q=[num(score[b][feature]) for b in rg[r['stratum_id']]]
        t=[v for v in t if v is not None];q=[v for v in q if v is not None]
        expected=statistics.mean(t)-statistics.mean(q) if t and q else None
        check(equal(num(r['effect']),expected),f'primary stratum score effect {r["stratum_id"]} {feature}');tested+=1
    check(tested>0,'saved cell-score to primary stratum effects spot check nonempty')
    eq=read('summary_storage_type_equivalence')
    check(len(eq)==1530 and all(istrue(r['all_fields_value_NA_identical']) and istrue(r['only_six_storage_types_normalized']) for r in eq),'executor old/new storage-only equivalence')
    copied=[]
    for p in (OLD/'tables').glob('*.csv'):
        name='inherited_failure_QC.csv' if p.name=='failure_QC.csv' else p.name
        check(sha(p)==sha(RUN/'tables'/name),f'checkpoint unchanged {p.name}');copied.append(p.name)
    claims=read('claim_evidence_table')
    check(all(r['identity_upgrade']=='FALSE' and r['disease_inference']=='FALSE' and r['independent_evidence']=='FALSE' for r in claims),'claims forbid identity disease and independence upgrade')
    check(all(istrue(r['passed']) for r in read('execution_QC')),'executor reached recovery QC all pass')
    check(all(r['sha256']==r['post_sha256'] for r in read('input_pre_post')),'49 source pre-post')
    check(read('RDS_pre_post')[0]['post_sha256']=='52cf5371482f82c5d12d9af7dd782252395f3ef00e100611893b40808a134634','RDS posthash matches frozen')
    result={'scope':'SAVED_TABLE_REVIEW_ONLY_NO_RDS_SSH_OR_PRIMARY_ANALYSIS','checks':checks,'summary_groups':1530,'primary_stratum_score_checks':tested,'preserved_checkpoint_tables':len(copied),'cohort':cohort,'new_axes_314596':[ {k:r[k] for k in ('contrast','feature','median_effect','n_evaluable','n_qualified','qualified_agreement','robustness_status','permitted_claim')} for r in claims if r['dataset']=='GSE314596' and r['feature_kind']=='new_axis'],'claim_classes':dict(collections.Counter(r['permitted_claim'] for r in claims))}
    OUT.mkdir(exist_ok=False)
    (OUT/'numeric_checks.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps({'checks':len(checks),'PASS':all(r['pass'] for r in checks),'primary_checks':tested,'output':str(OUT/'numeric_checks.json')},ensure_ascii=False))
if __name__=='__main__':main()
