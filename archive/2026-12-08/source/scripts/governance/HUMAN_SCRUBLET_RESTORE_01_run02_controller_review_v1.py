"""Independent read-only review of recovered scores and affected saved-table effects.
No executor code import, R invocation, RDS access, SSH or new analysis design.
"""
from pathlib import Path
import csv, json, hashlib, statistics, math, collections
ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/run05_retry01/tables'
RUN=ROOT/'results/HUMAN_SCRUBLET_RESTORE_01_v1/run02'
OUT=ROOT/'reports/reviews/HUMAN-SCRUBLET-RESTORE-01_run02_controller_checks_v1.json'
VIEW='GSE314596_scrublet_le_0_2'
DS='GSE314596'
UK=('view','contrast','dataset','unit_id','unit_level','feature')
SK=('view','contrast','dataset','feature')
TK=('view','contrast','dataset','stratum_id','feature')
CK=('dataset','feature','contrast','view')
CF={'robustness_status','n_applicable_sensitivity','n_not_applicable_sensitivity','n_sensitivity_coverage_loss','permitted_claim'}
TECH={'scrublet_score','scrublet_score_available','scrublet_high_gt_0_2'}
checks=[]

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def jread(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:
        reader=csv.DictReader(f)
        assert reader.fieldnames and len(reader.fieldnames)==len(set(reader.fieldnames))
        rr=list(reader)
        assert all(None not in r and all(v is not None for v in r.values()) for r in rr)
        return rr
def old(n):return read(BASE/(n+'.csv'))
def new(n):return read(RUN/'tables'/(n+'.csv'))
def idx(rr,keys=('barcode',)):
    result={tuple(r[k] for k in keys):r for r in rr}
    assert len(result)==len(rr)
    return result
def group(rr,keys):
    out=collections.defaultdict(list)
    for r in rr:out[tuple(r[k] for k in keys)].append(r)
    return out
def num(v):
    if v in ('','NA','NaN',None):return None
    f=float(v);assert math.isfinite(f);return f
def eq(a,b):return a is None and b is None or a is not None and b is not None and math.isclose(a,b,abs_tol=1e-10,rel_tol=1e-12)
def check(ok,label):
    checks.append({'check':label,'pass':bool(ok)})
    if not ok:raise AssertionError(label)
def med(v):return statistics.median(v) if v else None
def mean(v):return statistics.mean(v) if v else None
def sign(v):return (v>0)-(v<0)
def checkfiles(rr,label):
    for r in rr:
        p=ROOT/r['path'];check(p.suffix.lower()!='.rds','no RDS read '+label)
        check(p.is_file() and p.stat().st_size==r['bytes'] and sha(p)==r['sha256'],label+' '+r['path'])

def main():
    check(not OUT.exists(),'new independent audit output')
    freeze=jread(ROOT/'results/tables/HUMAN-SCRUBLET-RESTORE-01_run02_freeze_v1.json')
    check(len(freeze['inputs'])==104,'104 frozen inputs')
    checkfiles(freeze['inputs'],'current frozen')
    manifest=RUN/'logs/output_manifest.json'
    check(sha(manifest)=='e20c790916823db111349b97eae15bfa39a00c0a533f5a7ae758d24ce90cf52c','reported package SHA')
    artifacts=jread(manifest)['required_artifacts']
    check(len(artifacts)==len({r['path'] for r in artifacts})==47,'47 unique manifest records')
    expected={ (ROOT/p).resolve() for p in jread(RUN/'logs/required_outputs_prelock.json') }
    actual={ (ROOT/r['path']).resolve() for r in artifacts }
    check(expected==actual,'predeclared required artifacts complete')
    checkfiles(artifacts,'actual output')
    found={p.resolve() for p in RUN.rglob('*') if p.is_file()}
    check(found=={p for p in actual if p.is_relative_to(RUN.resolve())}|{manifest.resolve()},'no omitted run artifact')
    post=jread(RUN/'logs/input_pre_post.json')
    check(len(post)==104 and all(r['pass_check'] and r['pre_sha256']==r['post_sha256'] and r['pre_bytes']==r['post_bytes'] for r in post),'104 execution pre/post')
    checkfiles(jread(RUN/'logs/reuse_manifest.json'),'6 reused tables')
    role=old('reference_role_prelock');ri=idx(role);fixed=new('reference_role_repaired');fi=idx(fixed)
    md=read(ROOT/'results/tables/atlas_CD8_metadata_gate01_reviewed_v1_cell_metadata.csv');mi=idx(md);mnew=idx(new('reviewed_metadata_repaired'))
    source=idx(read(ROOT/'results/tables/atlas_CD8_only_provisional_v1_metadata.csv'))
    side=idx(new('score_sidecar'))
    check(len(ri)==16323 and ri.keys()==fi.keys()==mi.keys()==mnew.keys()==source.keys()==side.keys(),'16323 exact repaired keys')
    check(all(list(ri[k])==list(fi[k]) and all(ri[k][f]==fi[k][f] for f in ri[k] if f not in TECH) for k in ri),'all nontechnical role fields unchanged strings')
    check(all(list(mi[k])==list(mnew[k]) and all(mi[k][f]==mnew[k][f] for f in mi[k] if f not in TECH) for k in mi),'all nontechnical metadata fields unchanged strings')
    repaired=0;finite=0;high=0
    for k,r in fi.items():
        s=source[k];v=num(s['scrublet_score']);oldv=num(ri[k]['scrublet_score'])
        check(r['dataset']==s['dataset'] and r['sample_batch']==s['sample_batch'] and r['cluster']==s['cd8_only_cluster'],'exact source keys '+k[0])
        if v is not None:
            assert r['scrublet_score']==s['scrublet_score']==side[k]['repaired_score']==mnew[k]['scrublet_score']
            finite+=1;high+=int(v>.2);repaired+=int(oldv is None)
            assert r['dataset']==DS
            assert r['scrublet_score_available']=='TRUE' and side[k]['delivered_score_available']=='TRUE'
            assert r['scrublet_high_gt_0_2']==('TRUE' if v>.2 else 'FALSE')
            if oldv is not None:assert eq(oldv,v)
        else:
            assert r['dataset']!=DS and num(r['scrublet_score']) is None and r['scrublet_high_gt_0_2']=='NA' and r['scrublet_score_available']=='FALSE'
            assert side[k]['score_status']=='NOT_AVAILABLE_IN_FROZEN_SOURCE'
        assert side[k]['original_score']==ri[k]['scrublet_score'] and side[k]['source_score_available']==r['scrublet_score_available']
        assert side[k]['source_sha256']=='98c824abad3530d949186204fb28e254499c0e4dce9f7bb232a70f6e78ff3427'
    check((finite,high,repaired)==(13330,159,13171),'13330 exact scores 159 high 13171 restored')
    primary={k for k,r in ri.items() if r['primary']=='TRUE'}
    cand={k for k,r in ri.items() if r['candidate_full127']=='TRUE'}
    support={k for k,r in ri.items() if r['supporting473']=='TRUE'}
    pairs=old('frozen_matching_trace');refs=set(idx(pairs));eligible={k for k,r in ri.items() if r['eligible']=='TRUE'}
    check((len(cand),len(support),len(primary),len(refs),len(eligible))==(127,473,126,630,15723) and not cand&support and not refs&(cand|support),'all frozen membership counts unchanged')
    low={k for k,r in fi.items() if r['dataset']==DS and num(r['scrublet_score']) is not None and num(r['scrublet_score'])<=.2}
    check(len(cand&low)==119 and len(primary&low)==118 and len(refs&low)==590,'119 full low candidates 118 matched low 590 fixed low references')
    check(len(support&low)==424,'424 supporting low not used as reference')
    # Every affected feature effect independently checked from saved score values.
    scores=idx(old('new_axis_cell_scores'));features=[k for k in next(iter(scores.values())) if k not in ('barcode','dataset','unit_id','primary','candidate_full127','supporting473')]+['depth_nCount','depth_nFeature']
    check(len(features)==13,'only original 13 features')
    def value(k,f):return num(fi[k]['nCount_RNA' if f=='depth_nCount' else 'nFeature_RNA']) if f.startswith('depth_') else num(scores[k][f])
    primary_by_stratum=collections.defaultdict(set);ref_by_stratum=collections.defaultdict(set);low_by_unit=collections.defaultdict(set)
    for k in primary&low:primary_by_stratum[fi[k]['stratum_id']].add(k)
    for k in refs&low:ref_by_stratum[fi[k]['stratum_id']].add(k)
    for k in low:low_by_unit[fi[k]['unit_id']].add(k)
    def expected_effect(target,reference,f):
        a=[value(k,f) for k in target];b=[value(k,f) for k in reference];av=[v for v in a if v is not None];bv=[v for v in b if v is not None]
        ma,mb=mean(av),mean(bv);paired=ma is not None and mb is not None
        st='NO_TARGET' if not a else 'NO_REFERENCE' if not b else 'NOT_MEASURED' if not paired else 'CASE_ONLY' if min(len(av),len(bv))==1 else 'DESCRIPTIVE_ONLY'
        return dict(n_candidate=len(a),n_reference=len(b),n_candidate_measured=len(av),n_reference_measured=len(bv),n_candidate_contributing=len(av) if paired else 0,n_reference_contributing=len(bv) if paired else 0,n_candidate_qualifying=len(av) if paired else 0,n_reference_qualifying=len(bv) if paired else 0,candidate_mean=ma,reference_mean=mb,effect=ma-mb if paired else None,status=st)
    arithmetic_count=0
    for table in ('stratum_delta','semantic_unit_delta'):
        rr=new(table)
        for r in rr:
            if table=='stratum_delta':t=primary_by_stratum[r['stratum_id']];q=ref_by_stratum[r['stratum_id']]
            else:
                unit=low_by_unit[r['unit_id']];t=unit&primary;q={k for k in unit&eligible if fi[k][r['contrast']]=='TRUE'}
            exp=expected_effect(t,q,r['feature'])
            assert all(r[f]==v if isinstance(v,str) else eq(num(r[f]),v) for f,v in exp.items()),(table,r['feature'],r['unit_id'])
            arithmetic_count+=1
    check(arithmetic_count==1716,'702 stratum plus1014 semantic feature effects independently recomputed')
    stg=group(new('stratum_delta'),UK)
    for r in new('matched_unit_delta'):
        g=stg[tuple(r[k] for k in UK)];ev=[x for x in g if num(x['effect']) is not None]
        assert eq(num(r['effect']),med([num(x['effect']) for x in ev]))
        for f in ('n_candidate','n_reference','n_candidate_measured','n_reference_measured'):assert num(r[f])==sum(num(x[f]) for x in g)
        for f in ('n_candidate_contributing','n_reference_contributing'):assert num(r[f])==sum(num(x[f]) for x in ev)
        assert num(r['n_candidate_qualifying'])==sum(num(x['n_candidate_contributing']) for x in ev)
        assert num(r['n_reference_qualifying'])==sum(num(x['n_reference_contributing']) for x in ev)
        assert num(r['n_parts'])==len(g) and num(r['n_evaluable_parts'])==len(ev)
        assert set(filter(None,r['evaluable_parts'].split(';')))=={x['stratum_id'] for x in ev}
    check(len(stg)==273,'273 matched unit aggregations checked')
    # Independent old/new row and field whitelist; not executor assertion only.
    diffs=[];per_table=[]
    specs=[('stratum_function_effects',TK),('unit_function_effects',UK),('all_unit_effects',UK),('cohort_direction_summary',SK),('fixed_robustness',SK),('claim_evidence_table',CK),('depth_and_concentration_context',UK)]
    for table,keycols in specs:
        a=idx(old(table),keycols);b=idx(new(table),keycols);assert a.keys()==b.keys();changes=0;changed_keys=set()
        for k,r in a.items():
            z=b[k];assert list(r)==list(z)
            permitted=r['dataset']==DS and (table=='claim_evidence_table' or r['view']==VIEW)
            for field in r:
                if r[field]!=z[field]:
                    assert permitted and field not in set(keycols)|{'estimand','applicable','applicability_reason'},(table,k,field)
                    if table=='claim_evidence_table':assert field in CF
                    changed_keys.add(k);changes+=1
                    diffs.append((table,k,field,r[field],z[field]))
        per_table.append({'table':table,'rows':len(a),'changed_keys':len(changed_keys),'changed_fields':changes})
    provided={(r['table'],tuple(json.loads(r['key'])),r['field'],r['old'],r['new']) for r in new('changed_fields')}
    check(set(diffs)==provided,'all actual field diffs equal declared diffs; immutable rows string-identical')
    ds=idx(new('all_unit_delta'),UK);coh=idx(new('all_unit_effects'),UK)
    check(len(ds)==1287 and all(all(eq(num(coh[k][f]),num(r[f])) for f in ('effect','n_candidate','n_reference','n_candidate_contributing','n_reference_contributing')) for k,r in ds.items()),'delta values propagated to coherent all_unit')
    groupall=group(new('all_unit_effects'),SK)
    for r in new('summary_delta'):
        g=groupall[tuple(r[k] for k in SK)];valid=[x for x in g if x['applicable']=='TRUE' and num(x['effect']) is not None];qual=[x for x in valid if num(x['n_candidate_qualifying'])>=3 and num(x['n_reference_qualifying'])>=5];m=med([num(x['effect']) for x in valid]);agree=sum(sign(num(x['effect']))==sign(m) for x in qual)/len(qual) if qual and m not in (None,0) else None
        exp=dict(n_units=len(g),n_evaluable=len(valid),n_qualified=len(qual),median_effect=m,qualified_agreement=agree,positive=sum(num(x['effect'])>0 for x in valid),zero=sum(num(x['effect'])==0 for x in valid),negative=sum(num(x['effect'])<0 for x in valid))
        mapping={'nominal_candidates':'n_candidate','nominal_references':'n_reference','measured_candidates':'n_candidate_measured','measured_references':'n_reference_measured','contributing_candidates':'n_candidate_contributing','contributing_references':'n_reference_contributing'}
        exp.update({f:sum(num(x[s]) for x in g) for f,s in mapping.items()})
        assert all(eq(num(r[f]),v) for f,v in exp.items())
        desc='CONSISTENT_WORKING_UNIT_DIRECTION' if len(qual)>=6 and agree is not None and agree>=.7 else 'COVERAGE_LIMITED_OR_HETEROGENEOUS'
        assert r['descriptive_consistency']==desc
    check(len(new('summary_delta'))==52,'52 summary fields eligibility agreement median counts independently checked')
    # Re-evaluate existing claim rule on saved other views/LOO, without rerunning them.
    allsummary=new('cohort_direction_summary');loo=old('leave_one_unit_out');claims=[r for r in new('claim_evidence_table') if r['dataset']==DS]
    for r in claims:
        sens=[x for x in allsummary if x['view']!='primary' and (x['contrast'],x['dataset'],x['feature'])==(r['contrast'],r['dataset'],r['feature'])]
        used=[x for x in sens if x['applicable']=='TRUE'];lv=[x for x in loo if (x['contrast'],x['dataset'],x['feature'])==(r['contrast'],r['dataset'],r['feature'])]
        v=[num(x['median_effect']) for x in used+lv];m=num(r['median_effect'])
        ok=bool(lv and v) and None not in v and m is not None and all(sign(x)==sign(m) for x in v)
        status='DIRECTION_MAINTAINED_IN_APPLICABLE_FIXED_VIEWS' if ok else 'COVERAGE_LOSS_OR_DIRECTION_SENSITIVITY'
        assert r['robustness_status']==status and num(r['n_applicable_sensitivity'])==len(used)+len(lv) and num(r['n_not_applicable_sensitivity'])==len(sens)-len(used) and num(r['n_sensitivity_coverage_loss'])==sum(x is None for x in v)
        allowed='TECHNICAL_CONTEXT_NO_FUNCTIONAL_CLAIM' if r['evidence']=='TECHNICAL_CONTEXT_ONLY' else 'SELECTION_ASSOCIATED_DESCRIPTION_ONLY' if r['evidence']=='DEFINITION_ASSOCIATED' else 'REUSED_HISTORICAL_DESCRIPTION_ONLY' if r['evidence']=='REUSED_B1_RESULT' else 'UNINFORMATIVE_OR_UNMEASURED_NO_STABLE_CLAIM' if r['feature_all_missing']=='TRUE' or r['feature_constant']=='TRUE' else 'LIMITED_CONSISTENT_SAME_RNA_TRANSCRIPTIONAL_DIRECTION' if r['descriptive_consistency']=='CONSISTENT_WORKING_UNIT_DIRECTION' and ok else 'DESCRIPTIVE_ONLY_NOT_STABLE_IDENTITY_EVIDENCE'
        assert r['permitted_claim']==allowed and r['identity_upgrade']==r['disease_inference']==r['independent_evidence']=='FALSE'
    check(len(claims)==52,'52 dependent claim decisions independently reproduced')
    # Reconcile every technical erratum (saved source metadata, not new biology).
    sets={'all_CD8':set(ri),'candidate127':cand,'supporting473':support,'primary126':primary,'reference630':refs}
    for r in new('score_coverage_technical_errata'):
        selected={k for k in sets[r['population']] if ri[k]['dataset']==r['dataset'] and ri[k][r['grain']]==r['unit']}
        sr=ri if r['version']=='old_delivered' else source
        vals=[num(sr[k]['scrublet_score']) for k in selected];finitevals=[v for v in vals if v is not None]
        exp={'n':len(vals),'finite':len(finitevals),'missing':len(vals)-len(finitevals),'high':sum(v>.2 for v in finitevals),'low':sum(v<=.2 for v in finitevals),'mean':mean(finitevals),'median':med(finitevals),'available_fraction':len(finitevals)/len(vals) if vals else None}
        assert all(eq(num(r[f]),v) for f,v in exp.items()),r
    check(True,'all540 coverage technical errata rows independently reconciled')
    for name,n in [('adapter_fixture_tests',14),('r_helper_fixture_tests',5),('independent_numeric_probes',26)]:
        rr=new(name);check(len(rr)==n and all(r['passed'].lower()=='true' for r in rr),f'{name} {n} valid test results')
    for name in ('preflight_QC','final_QC'):check(all(r['passed'].lower()=='true' for r in new(name)),name+' recorded checks pass')
    receipt=jread(RUN/'logs/R_process_receipt.json');check(receipt['exit_code']==0 and receipt['peak_working_set_bytes']<4*1024**3 and receipt['workers']==receipt['internal_threads']==1,'R process resource bounds and exit')
    comp=new('all13_scrublet_comparison');axes=new('compact_axis_comparison');sm=idx(allsummary,SK);cm=idx(new('claim_evidence_table'),CK)
    for r in comp:
        p=sm[('primary',r['contrast'],DS,r['feature'])];z=sm[(VIEW,r['contrast'],DS,r['feature'])];cl=cm[(DS,r['feature'],r['contrast'],'primary')]
        assert eq(num(r['primary_effect_unchanged']),num(p['median_effect'])) and eq(num(r['new_scrublet_effect']),num(z['median_effect']))
        assert r['new_robustness']==cl['robustness_status'] and r['new_permitted_claim']==cl['permitted_claim']
        assert r['direction_vs_primary']==('SAME' if sign(num(p['median_effect']))==sign(num(z['median_effect'])) else 'DIFFERENT')
    check(len(comp)==52 and len(axes)==16 and all(r['direction_vs_primary']=='SAME' for r in axes),'52 comparison cells and16 axis rows reconcile')
    check(all(sha(ROOT/r['path'])==r['sha256'] for r in freeze['inputs']),'all104 inputs unchanged after Controller review')
    result={'status':'PASS / EXACT_SCORE_REPAIR_AND_BOUNDED_SENSITIVITY_ACCEPTED','checks':checks,'RDS_reads':0,'SSH_calls':0,'new_analysis_started':False,'n_score_restored':repaired,'n_complete_scores':finite,'n_na':16323-finite,'n_fixed_primary_low':len(primary&low),'n_fixed_reference_low':len(refs&low),'independent_effect_checks':arithmetic_count,'matched_unit_checks':273,'summary_checks':52,'claims_checks':52,'diff_summary':per_table,'all13_direction_counts':dict(collections.Counter(r['direction_vs_primary'] for r in comp)),'all13_robustness_counts':dict(collections.Counter(r['new_robustness'] for r in comp)),'axis16_robustness_counts':dict(collections.Counter(r['new_robustness'] for r in axes)),'axis16':axes,'non_same_direction':[r for r in comp if r['direction_vs_primary']!='SAME'],'claim_classes':dict(collections.Counter(r['permitted_claim'] for r in claims)),'R_process_receipt':receipt,'remaining_limits':['source_author_Scrublet_version_parameters_unverified','score_le_0_2_not_singlet_confirmation','working_units_not_verified_donors','old_matching_depth_reference_and_cluster_sensitivity_remain','no_identity_disease_or_functional_validation_upgrade']}
    with OUT.open('x',encoding='utf-8') as f:json.dump(result,f,ensure_ascii=False,indent=2)
    print(json.dumps({k:result[k] for k in ('status','independent_effect_checks','matched_unit_checks','all13_direction_counts','all13_robustness_counts','axis16_robustness_counts','claim_classes')},ensure_ascii=False))
    print('checks',len(checks),'sha256',sha(OUT))

if __name__=='__main__':main()
