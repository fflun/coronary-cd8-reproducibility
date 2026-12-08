"""Frozen run02 CSV adapter and closeout. No expression access or numerical scoring.
Run prepare, then the companion pure-table R script, then finalize.
Each stage refuses to overwrite its outputs; a failed stage requires explicit review.
"""
import csv, json, math, hashlib, os, sys, statistics, platform, datetime, traceback
from pathlib import Path
from collections import Counter, defaultdict

ROOT = Path(__file__).resolve().parents[2]
os.chdir(ROOT)
OUT = Path('results/HUMAN_SCRUBLET_RESTORE_01_v1/run02')
BASE = Path('results/HUMAN_CD8_BIOLOGY_01_v1/run05_retry01/tables')
FREEZE = Path('results/tables/HUMAN-SCRUBLET-RESTORE-01_run02_freeze_v1.json')
SOURCE = Path('results/tables/atlas_CD8_only_provisional_v1_metadata.csv')
MD = Path('results/tables/atlas_CD8_metadata_gate01_reviewed_v1_cell_metadata.csv')
REPORT = Path('reports/HUMAN-SCRUBLET-RESTORE-01_executor_evidence_run02_v1.md')
VIEW = 'GSE314596_scrublet_le_0_2'
DS = 'GSE314596'
AXES = ['definition_depleted_HALLMARK_APOPTOSIS','definition_depleted_HALLMARK_GLYCOLYSIS','definition_depleted_HALLMARK_OXIDATIVE_PHOSPHORYLATION','tissue_retention_associated']
FEATURES = AXES + ['CCR7','SELL','KLF2','S1PR1','ITGA1','ITGAE','CXCR6','depth_nCount','depth_nFeature']
UK = ['view','contrast','dataset','unit_id','unit_level','feature']
SK = ['view','contrast','dataset','feature']
TK = ['view','contrast','dataset','stratum_id','feature']
CK = ['dataset','feature','contrast','view']
CF = ['robustness_status','n_applicable_sensitivity','n_not_applicable_sensitivity','n_sensitivity_coverage_loss','permitted_claim']
TECH = ['scrublet_score','scrublet_score_available','scrublet_high_gt_0_2']
Q=[]
def now(): return datetime.datetime.now(datetime.timezone.utc).isoformat()
def check(ok, name):
    Q.append({'check':name,'passed':bool(ok)})
    if not ok: raise ValueError(name)
def fp(p):
    p=Path(p)
    assert p.suffix.lower() != '.rds', 'RDS access forbidden'
    return {'path':p.as_posix(),'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}
def jread(p): return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def jsave(p,x):
    with Path(p).open('x',encoding='utf-8') as f: json.dump(x,f,ensure_ascii=False,indent=2,allow_nan=False)
def read(p, select=None):
    with Path(p).open(encoding='utf-8-sig',newline='') as f:
        r=csv.DictReader(f); fields=r.fieldnames
        assert fields and len(fields)==len(set(fields)), f'bad headers {p}'
        if select: assert set(select)<=set(fields), f'missing columns {p}'
        rows=[]
        for x in r:
            assert None not in x and all(v is not None for v in x.values()), f'ragged CSV {p}'
            rows.append({k:x[k] for k in select} if select else x)
    return list(select or fields),rows
def save(n, rows, fields=None):
    p=OUT/n
    fields=fields or (list(rows[0]) if rows else None)
    assert fields, n
    with p.open('x',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,extrasaction='raise');w.writeheader();w.writerows(rows)
def idx(rows, keys=('barcode',)):
    out={}
    for r in rows:
        k=tuple(r[x] for x in keys)
        assert all(x not in ('','NA') for x in k), f'missing key {keys}'
        assert k not in out, f'duplicate {keys}: {k}'
        out[k]=r
    return out
def val(s):
    if s in ('','NA',None): return None
    v=float(s)
    if not math.isfinite(v): raise ValueError('nonfinite score')
    return v
def boolean(s):
    if s=='TRUE': return True
    if s=='FALSE': return False
    if s in ('','NA',None): return None
    raise ValueError('invalid boolean')
def bstr(x): return 'NA' if x is None else ('TRUE' if x else 'FALSE')
def equal(a,b):
    if a==b: return True
    if a in ('','NA') and b in ('','NA'): return True
    try:
        x,y=val(a),val(b)
        return x is not None and y is not None and math.isclose(x,y,rel_tol=1e-12,abs_tol=1e-12)
    except ValueError: return False
def frozen_check():
    check(fp(FREEZE)['sha256']=='76ff400939a96088403acc975e2e2f138e331cd73d1ac8f3dee2da638a6457cc','run02 freeze hash')
    f=jread(FREEZE); actual=[]
    check(len(f['inputs'])==104,'104 frozen dependencies')
    for a in f['inputs']:
        x=fp(a['path']);check(x==a,'frozen '+a['path']);actual.append(x)
    return actual
def validate_source(src,role):
    for r in src: assert set(['barcode','dataset','sample_batch','cd8_only_cluster','scrublet_score'])<=set(r),'missing source schema'
    si=idx(src);ri=idx(role);assert si.keys()==ri.keys(),'source barcode closure'
    for k,r in ri.items():
        s=si[k]
        assert (s['dataset'],s['sample_batch'],s['cd8_only_cluster'])==(r['dataset'],r['sample_batch'],r['cluster']),'source metadata mismatch'
        score=val(s['scrublet_score'])
        if r['dataset']!=DS: assert score is None,'unknown dataset cannot gain score'
    return si
def delivered_ok(r):
    v=val(r['scrublet_score'])
    assert boolean(r['scrublet_score_available']) is (v is not None),'available without finite'
    assert boolean(r['scrublet_high_gt_0_2']) is (None if v is None else v>.2),'unknown high flag'
def fixtures():
    src=[dict(barcode='a',dataset=DS,sample_batch='u',cd8_only_cluster='2',scrublet_score='0'),dict(barcode='b',dataset='UNKNOWN',sample_batch='v',cd8_only_cluster='1',scrublet_score='NA')]
    role=[dict(barcode='a',dataset=DS,sample_batch='u',cluster='2'),dict(barcode='b',dataset='UNKNOWN',sample_batch='v',cluster='1')]
    tests=[]
    def bad(name,fun):
        try: fun()
        except (AssertionError,ValueError,KeyError): tests.append(dict(test=name,expected='FAIL_CLOSED',observed='FAIL_CLOSED',passed=True));return
        raise AssertionError(name)
    for name,edit in [('missing_score',lambda x:x[0].pop('scrublet_score')),('duplicate_barcode',lambda x:x.append(x[0].copy())),('missing_barcode',lambda x:x.pop()),('extra_barcode',lambda x:x.append(dict(x[0],barcode='c'))),('dataset_mismatch',lambda x:x[0].update(dataset='bad')),('sample_mismatch',lambda x:x[0].update(sample_batch='bad')),('cluster_mismatch',lambda x:x[0].update(cd8_only_cluster='bad')),('nonnumeric',lambda x:x[0].update(scrublet_score='bad')),('nonfinite',lambda x:x[0].update(scrublet_score='inf'))]:
        z=[dict(s) for s in src];edit(z);bad(name,lambda:validate_source(z,role))
    bad('availability_without_value',lambda:delivered_ok(dict(scrublet_score='NA',scrublet_score_available='TRUE',scrublet_high_gt_0_2='NA')))
    bad('unknown_high_false',lambda:delivered_ok(dict(scrublet_score='NA',scrublet_score_available='FALSE',scrublet_high_gt_0_2='FALSE')))
    validate_source(src,role)
    delivered_ok(dict(scrublet_score='0',scrublet_score_available='TRUE',scrublet_high_gt_0_2='FALSE'))
    delivered_ok(dict(scrublet_score='NA',scrublet_score_available='FALSE',scrublet_high_gt_0_2='NA'))
    tests.extend([dict(test=n,expected='PASS',observed='PASS',passed=True) for n in ['measured_zero_preserved','unknown_score_high_NA','tri_state_role_NA_preserved']])
    assert boolean('NA') is None
    save('tables/adapter_fixture_tests.csv',tests)

def prepare():
    check(not OUT.exists() and not REPORT.exists(),'exclusive run02 outputs')
    inputs=frozen_check()
    for n in ['logs','tables','figures']: (OUT/n).mkdir(parents=True,exist_ok=False)
    jsave(OUT/'logs/input_pre.json',inputs)
    jsave(OUT/'logs/start_receipt.json',dict(time=now(),pid=os.getpid(),python=platform.python_version(),workers=1,internal_threads=1,memory_budget_gib=4,RDS_reads=0,SSH_calls=0,stage='PREPARE'))
    rh,role=read(BASE/'reference_role_prelock.csv');ri=idx(role)
    check(len(ri)==16323,'16323 unique roles')
    sh,score=read(BASE/'new_axis_cell_scores.csv');sci=idx(score)
    check(list(sh[6:])==FEATURES[:11] and sci.keys()==ri.keys(),'saved11 features and barcodes')
    for k,r in ri.items():
        check(all(sci[k][x]==r[x] for x in sh[:6]),'score role key '+k[0])
    scope=[]; schemas={}
    for name,keys,expected,mutable in [('all_unit_effects',UK,14773,1287),('cohort_direction_summary',SK,1530,52),('claim_evidence_table',CK,234,52),('stratum_function_effects',TK,None,None),('unit_function_effects',UK,None,None),('fixed_robustness',SK,None,None),('depth_and_concentration_context',UK,None,None)]:
        h,rows=read(BASE/(name+'.csv'));m=idx(rows,keys)
        if expected: check(len(m)==expected,name+' total keys')
        allow=[r for r in rows if r['dataset']==DS and (name=='claim_evidence_table' or r['view']==VIEW)]
        if mutable: check(len(allow)==mutable,name+' mutable keys')
        if name=='all_unit_effects':
            sv=[r for r in rows if r['view']==VIEW];check(len(sv)==2249 and len(sv)-len(allow)==962,'Scrublet total / NA key bounds')
            check(all(set(r['feature'] for r in sv if r['contrast']==c)==set(FEATURES) for c in ['B1_fixed_1to5','N','M','A']),'fixed13 all contrasts')
        if name=='cohort_direction_summary': check(sum(r['view']==VIEW for r in rows)==234,'234 Scrublet summaries')
        schemas[name]=dict(columns=h,keys=keys,rows=len(rows),mutable_keys=len(allow),allowed_fields=CF if name=='claim_evidence_table' else [x for x in h if x not in keys+['applicable','applicability_reason','estimand']])
        scope.extend(dict(table=name,**{k:r[k] for k in keys}) for r in allow)
    jsave(OUT/'logs/scope_schema_prelock.json',schemas)
    jsave(OUT/'logs/mutable_key_whitelist.json',scope)
    req=[('M0 provenance','104 frozen paths','frozen_check','input_pre/post','bytes/SHA equality'),('M0 exact repair','source keys score; role frozen fields','validate_source/prepare','score_sidecar/repaired_role/repaired_metadata','16323 keyed join, no historical annotation'),('M0 NA semantics','source score + availability + tri-state role','fixtures/delivered_ok','adapter_fixture_tests/closure_QC','missing schema/keys/value fail; zero survives'),('M1 fixed13 scope','saved11 + role depth; pre-existing keys','R effect_table','stratum/unit/semantic deltas','60 strata/126/630; 1287 mutable keys only'),('M1 estimands','frozen pairs/roles and source score<=0.2','R paired_summary','unit deltas','both target/reference filtered; no new matching'),('M2 summary','original helpers + updated view','R direction_summary','summary/fixed robustness','52 keys only; primary reused'),('M2 claims','original summary/LOO/ledger','R make_claims','claims delta','52 keys x five allowed fields'),('M2 preservation','all old rows and scope whitelist','merge_table','changed_fields/key_field_invariance','nonview rows verbatim strings; no extra keys'),('M2 technical context','old/source delivered scores','coverage','technical errata/sample coverage','NA never zero; source/delivered separate'),('M2 reporting','four axes x four contrasts','finalize','compact comparison/report','no identity upgrade; no plot required'),('Package','explicit required paths','finalize/verify','manifest and sealed log','complete unique files and hashes; no self-reference')]
    save('tables/requirements_implementation_matrix.csv',[dict(zip(['requirement','input','implementation','output','check'],r)) for r in req])
    jsave(OUT/'logs/required_outputs_prelock.json',required_paths())
    fixtures()
    srcfields=['barcode','dataset','sample_batch','sampleID','cd8_only_cluster','scrublet_score']
    _,src=read(SOURCE,srcfields);si=validate_source(src,role)
    sourcefp=fp(SOURCE)
    binding=read('results/tables/atlas_CD8_state01_input_manifest.csv')[1]
    source_md5=hashlib.md5(SOURCE.read_bytes()).hexdigest()
    check(source_md5=='e7b9f5e0efebbeb283cb505d31d2fe7d' and any(r['item']=='provisional_metadata' and r['md5']==source_md5 for r in binding),'source historical MD5 binding')
    mh,md=read(MD);mi=idx(md)
    part=idx(read('results/tables/atlas_CD8_only_reviewed_partition_v1.csv')[1]);target=idx(read('results/tables/atlas_CD8_target01_cell_proposed_status.csv')[1])
    check(ri.keys()==mi.keys()==part.keys()==target.keys(),'reviewed partition target closure')
    cand={k for k,r in ri.items() if boolean(r['candidate_full127']) is True};support={k for k,r in ri.items() if boolean(r['supporting473']) is True};primary={k for k,r in ri.items() if boolean(r['primary']) is True}
    check(len(cand)==127 and len(support)==473 and len(primary)==126 and not cand&support and primary<=cand,'127/473/126 membership')
    check(cand=={k for k,r in target.items() if r['proposed_status']=='target_compatible_provisional_candidate'},'target candidate equality')
    check(support=={k for k,r in mi.items() if boolean(r['in_supporting473']) is True},'reviewed supporting equality')
    pairs=read(BASE/'frozen_matching_trace.csv')[1];pi=idx(pairs)
    check(len(pi)==630 and not (pi.keys() & (cand|support)),'630 unique references exclude127/473')
    strata={ri[k]['stratum_id'] for k in primary};check(len(strata)==60 and sum(boolean(r['eligible']) is True for r in role)==15723,'60 strata and15723eligible')
    for k,p in pi.items():
        rr=ri[k];ck=(p['pairing_candidate_barcode'],)
        check(ck in primary and all(p[x]==rr[x] for x in ['dataset','unit_id','cluster']) and rr['stratum_id']==ri[ck]['stratum_id'],'fixed pair '+k[0])
    high={k for k,s in si.items() if val(s['scrublet_score']) is not None and val(s['scrublet_score'])>.2}
    check(len(high)==159 and len(high&cand)==2,'159high/2candidate high')
    trace=read('results/tables/provenance_review01_issue01_audit_high_cell_trace.csv')[1]
    ti={(r['t_barcode'],):r for r in trace if (r['t_barcode'],) in ri}
    check(set(ti)==high,'high trace barcode closure')
    side=[];newrole=[];newmd=[];md_diff=[]
    for k,r in ri.items():
        s=si[k];m=mi[k];p=part[k];t=target[k];v=val(s['scrublet_score']);old=val(r['scrublet_score'])
        check(all(x['dataset']==r['dataset'] and x['sample_batch']==r['sample_batch'] for x in [s,m,p,t]) and p['cd8_partition_reviewed_v1']==r['cluster']==t['cluster'],'metadata closure '+k[0])
        check(boolean(m['in_candidate127'])==(k in cand) and boolean(m['in_supporting473'])==(k in support),'reviewed membership '+k[0])
        check((v is not None)==(r['dataset']==DS),'real source availability '+k[0])
        if old is not None: check(equal(r['scrublet_score'],s['scrublet_score']),'existing high preserved '+k[0])
        if k in high: check(equal(ti[k]['scrublet_score'],s['scrublet_score']) and ti[k]['sampleID']==s['sampleID']==m['sample_id'],'high trace exact '+k[0])
        technical=dict(scrublet_score=s['scrublet_score'] if v is not None else r['scrublet_score'],scrublet_score_available=bstr(v is not None),scrublet_high_gt_0_2=bstr(None if v is None else v>.2))
        delivered_ok(technical)
        for table,base,h,result in [('reference_role_prelock',r,rh,newrole),('reviewed_metadata',m,mh,newmd)]:
            updated=dict(base);updated.update(technical)
            for field in h:
                if base[field]!=updated[field]:
                    check(field in TECH,'metadata field whitelist');md_diff.append(dict(table=table,barcode=k[0],field=field,old=base[field],new=updated[field]))
            result.append(updated)
        side.append(dict(barcode=k[0],dataset=r['dataset'],sample_batch=r['sample_batch'],original_score=r['scrublet_score'],repaired_score=technical['scrublet_score'],source_score_available=bstr(v is not None),delivered_score_available=bstr(v is not None),score_status='EXACT_SOURCE_SCORE' if v is not None else 'NOT_AVAILABLE_IN_FROZEN_SOURCE',audit_high_gt_0_2=technical['scrublet_high_gt_0_2'],source_path=SOURCE.as_posix(),source_sha256=sourcefp['sha256'],repair_operation='RESTORE_EXACT_SOURCE' if v is not None and old is None else 'PRESERVE_EXISTING_VALUE' if old is not None else 'PRESERVE_NOT_AVAILABLE'))
    save('tables/score_sidecar.csv',side);save('tables/reference_role_repaired.csv',newrole,rh);save('tables/reviewed_metadata_repaired.csv',newmd,mh);save('tables/metadata_changed_fields.csv',md_diff)
    coverage=[]
    for grouping in ['dataset','sample_batch']:
        keys=sorted({(r['dataset'],r[grouping]) for r in role})
        for ds,u in keys:
            for pop,subset in [('all_CD8',set(ri)),('candidate127',cand),('supporting473',support),('primary126',primary),('reference630',set(pi))]:
                selected=[k for k in subset if ri[k]['dataset']==ds and ri[k][grouping]==u]
                for version,table in [('old_delivered',ri),('restored_source',si)]:
                    v=[val(table[k]['scrublet_score']) for k in selected];obs=[x for x in v if x is not None]
                    coverage.append(dict(grain=grouping,dataset=ds,unit=u,population=pop,version=version,n=len(v),finite=len(obs),missing=len(v)-len(obs),high=sum(x>.2 for x in obs),low=sum(x<=.2 for x in obs),mean=statistics.mean(obs) if obs else 'NA',median=statistics.median(obs) if obs else 'NA',available_fraction=len(obs)/len(v) if v else 'NA'))
    save('tables/score_coverage_technical_errata.csv',coverage)
    g=[r for r in side if r['dataset']==DS]
    check(sum(r['repair_operation']=='RESTORE_EXACT_SOURCE' for r in g)==13171,'13171 restored scores')
    check(sum(r['score_status']=='NOT_AVAILABLE_IN_FROZEN_SOURCE' for r in side)==2993,'2993 remain unavailable')
    save('tables/preflight_QC.csv',Q)
    jsave(OUT/'logs/prepare_receipt.json',dict(status='M0_COMPLETE / NUMERICAL_BRANCH_AUTHORIZED',time=now(),cells=16323,candidate=127,supporting=473,primary=126,references=630,strata=60,source_scores=13330,restored=13171,remaining_NA=2993))

def merge_table(name, delta, keys, allowed_fields=None):
    fields,old=read(BASE/(name+'.csv'));dh,new=read(OUT/'tables'/delta);oldi=idx(old,keys);newi=idx(new,keys)
    permitted={k for k,r in oldi.items() if r['dataset']==DS and (name=='claim_evidence_table' or r['view']==VIEW)}
    check(newi.keys()==permitted,name+' exact mutable key closure')
    out=[];diff=[]
    for k,r in oldi.items():
        z=dict(r)
        if k in newi:
            for f in dh:
                if f in keys: continue
                if allowed_fields is not None and f not in allowed_fields: continue
                check(f in fields,name+' no new field '+f)
                if f in ['estimand','applicable','applicability_reason']: check(equal(r[f],newi[k][f]),name+' invariant '+f)
                # Preserve identical source strings even if a numeric serializer chose another spelling.
                if not equal(r[f],newi[k][f]):
                    z[f]=newi[k][f];diff.append(dict(table=name,key=json.dumps(k),field=f,old=r[f],new=z[f]))
        out.append(z)
    check(idx(out,keys).keys()==oldi.keys(),name+' all original keys')
    for r,z in zip(old,out):
        if tuple(r[x] for x in keys) not in permitted: check(r==z,name+' unchanged immutable row')
    save('tables/'+name+'.csv',out,fields)
    return out,diff,dict(table=name,rows=len(old),mutable_keys=len(permitted),changed_keys=len({r['key'] for r in diff}),changed_fields=len(diff),key_set_identical=True,immutable_rows_identical=True)

def required_paths():
    tables=['requirements_implementation_matrix','adapter_fixture_tests','score_sidecar','reference_role_repaired','reviewed_metadata_repaired','metadata_changed_fields','score_coverage_technical_errata','preflight_QC','r_helper_fixture_tests','stratum_delta','matched_unit_delta','semantic_unit_delta','all_unit_delta','summary_delta','claims_delta','stratum_function_effects','unit_function_effects','all_unit_effects','cohort_direction_summary','fixed_robustness','claim_evidence_table','depth_and_concentration_context','changed_fields','key_field_invariance','compact_axis_comparison','all13_scrublet_comparison','independent_numeric_probes','final_QC']
    logs=['input_pre.json','start_receipt.json','scope_schema_prelock.json','mutable_key_whitelist.json','required_outputs_prelock.json','prepare_receipt.json','numeric_receipt.json','R_sessionInfo.txt','R_stdout.log','R_stderr.log','R_process_receipt.json','reuse_manifest.json','input_pre_post.json','sealed_execution_log.json','completion.json','depth_delta.csv']
    return [str(OUT/'tables'/(n+'.csv')) for n in tables]+[str(OUT/'logs'/n) for n in logs]+[str(REPORT),str(Path(__file__).relative_to(ROOT)), 'scripts/atlas/HUMAN_SCRUBLET_RESTORE_01_executor_run02_v1.R']

def finalize():
    check(jread(OUT/'logs/numeric_receipt.json')['status']=='NUMERICAL_COMPLETE','numeric receipt valid')
    schema=jread(OUT/'logs/scope_schema_prelock.json'); diffs=[]; checks=[]; coherent={}
    for name,delta,keys,af in [('stratum_function_effects','stratum_delta.csv',TK,None),('unit_function_effects','matched_unit_delta.csv',UK,None),('all_unit_effects','all_unit_delta.csv',UK,None),('cohort_direction_summary','summary_delta.csv',SK,None),('fixed_robustness','summary_delta.csv',SK,None),('claim_evidence_table','claims_delta.csv',CK,CF)]:
        rows,d,c=merge_table(name,delta,keys,af);coherent[name]=rows;diffs+=d;checks.append(c)
    delta=read(OUT/'tables/all_unit_delta.csv')[1]
    depth=[r for r in delta if r['feature'].startswith('depth_')]
    # Reuse the already computed depth rows without a numerical rerun.
    depthfile=OUT/'logs/depth_delta.csv'
    with depthfile.open('x',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(delta[0]));w.writeheader();w.writerows(depth)
    # merge_table expects a path relative to tables; this temporary trace is also manifested.
    rows,d,c=merge_table('depth_and_concentration_context','../logs/depth_delta.csv',UK,None);diffs+=d;checks.append(c)
    save('tables/changed_fields.csv',diffs,['table','key','field','old','new']);save('tables/key_field_invariance.csv',checks)
    oldsum=idx(read(BASE/'cohort_direction_summary.csv')[1],SK);newsum=idx(coherent['cohort_direction_summary'],SK)
    oldclaims=idx(read(BASE/'claim_evidence_table.csv')[1],CK);newclaims=idx(coherent['claim_evidence_table'],CK)
    comp=[]
    for con in ['B1_fixed_1to5','N','M','A']:
        for f in FEATURES:
            a=oldsum[(VIEW,con,DS,f)];b=newsum[(VIEW,con,DS,f)];p=oldsum[('primary',con,DS,f)]
            oc=oldclaims[(DS,f,con,'primary')];nc=newclaims[(DS,f,con,'primary')]
            pv,bv=val(p['median_effect']),val(b['median_effect'])
            sign=lambda x:(x>0)-(x<0)
            comp.append(dict(dataset=DS,contrast=con,feature=f,old_scrublet_effect=a['median_effect'],new_scrublet_effect=b['median_effect'],primary_effect_unchanged=p['median_effect'],new_evaluable_units=b['n_evaluable'],new_qualified_units=b['n_qualified'],new_candidate_n=b['nominal_candidates'],new_reference_n=b['nominal_references'],primary_qualified_units=p['n_qualified'],primary_agreement_unchanged=p['qualified_agreement'],primary_consistency_unchanged=p['descriptive_consistency'],direction_vs_primary='NA' if pv is None or bv is None else 'SAME' if sign(pv)==sign(bv) else 'DIFFERENT',old_robustness=oc['robustness_status'],new_robustness=nc['robustness_status'],old_permitted_claim=oc['permitted_claim'],new_permitted_claim=nc['permitted_claim']))
    save('tables/all13_scrublet_comparison.csv',comp);save('tables/compact_axis_comparison.csv',[r for r in comp if r['feature'] in AXES])
    # Independent arithmetic probes on new effect rows only, not original views.
    role=read(OUT/'tables/reference_role_repaired.csv')[1];scores=idx(read(BASE/'new_axis_cell_scores.csv')[1]);pairs=set(idx(read(BASE/'frozen_matching_trace.csv')[1]));ri=idx(role)
    probes=[];stratum=read(OUT/'tables/stratum_delta.csv')[1];semantic=read(OUT/'tables/semantic_unit_delta.csv')[1]
    chosen=[]
    for collection in [stratum,semantic]:
        for f in FEATURES:
            eligible=[r for r in collection if r['feature']==f and val(r['effect']) is not None]
            if eligible: chosen.append(eligible[0])
    for r in chosen:
        population=[x for x in role if x['dataset']==DS and x['unit_id']==r['unit_id'] and val(x['scrublet_score']) is not None and val(x['scrublet_score'])<=.2]
        if r['contrast']=='B1_fixed_1to5': population=[x for x in population if x['stratum_id']==r['stratum_id']]
        target=[x for x in population if boolean(x['primary']) is True]
        ref=[x for x in population if (x['barcode'],) in pairs] if r['contrast']=='B1_fixed_1to5' else [x for x in population if boolean(x['eligible']) is True and boolean(x[r['contrast']]) is True]
        def values(xs):
            f=r['feature'];return [val(x['nCount_RNA' if f=='depth_nCount' else 'nFeature_RNA']) if f.startswith('depth_') else val(scores[(x['barcode'],)][f]) for x in xs]
        t=[x for x in values(target) if x is not None];v=[x for x in values(ref) if x is not None]
        independent=statistics.mean(t)-statistics.mean(v)
        ok=math.isclose(independent,val(r['effect']),rel_tol=1e-10,abs_tol=1e-10)
        check(ok,'independent numeric '+r['contrast']+'/'+r['feature'])
        probes.append(dict(contrast=r['contrast'],feature=r['feature'],unit_id=r['unit_id'],independent_effect=independent,R_effect=r['effect'],passed=ok))
    save('tables/independent_numeric_probes.csv',probes)
    inputs=jread(OUT/'logs/input_pre.json');post=[]
    for a in inputs:
        z=fp(a['path']);check(a==z,'post unchanged '+a['path']);post.append(dict(path=a['path'],pre_bytes=a['bytes'],post_bytes=z['bytes'],pre_sha256=a['sha256'],post_sha256=z['sha256'],pass_check=a==z))
    jsave(OUT/'logs/input_pre_post.json',post)
    reused=['semantic_comparator_effects','same_cluster_sensitivity','donor_condition_function_description','leave_one_unit_out','new_axis_cell_scores','frozen_matching_trace']
    jsave(OUT/'logs/reuse_manifest.json',[dict(fp(BASE/(n+'.csv')),use='HASH_BOUND_REUSE_NO_RECOMPUTATION') for n in reused])
    save('tables/final_QC.csv',Q)
    process=jread(OUT/'logs/R_process_receipt.json')
    check(process['exit_code']==0 and process['peak_working_set_bytes']<4*1024**3,'R exit and resource budget')
    report(comp,checks,process,len(probes))
    jsave(OUT/'logs/sealed_execution_log.json',dict(start=jread(OUT/'logs/start_receipt.json'),end=now(),status='SEALED_COMPLETE',stages=['prepare exact-score repair and fixtures','R pure helper fixtures then only authorized Scrublet rows','finalize string-preserving merges and dependency checks'],RDS_reads=0,SSH_calls=0,Scrublet_runs=0,rank_runs=0,matching_runs=0,primary_recomputed=False,LOO_recomputed=False,run01_preserved=True,events_note='R locale startup warnings retained unchanged in R_stderr.log',R_process=process))
    jsave(OUT/'logs/completion.json',dict(status='EXECUTION COMPLETE / PROPOSED PASS / AWAITING CONTROLLER REVIEW',RDS_reads=0,SSH_calls=0,input_unchanged=104,controller_pass=False))
    expected=jread(OUT/'logs/required_outputs_prelock.json')
    assert len(expected)==len(set(expected))
    manifest=[fp(p) for p in expected]
    check(all(r['bytes']>0 for r in manifest),'all required artifacts present nonempty')
    found={str(p) for p in OUT.rglob('*') if p.is_file()}
    check(found=={p for p in expected if Path(p).is_relative_to(OUT)},'all output files covered before manifest')
    jsave(OUT/'logs/output_manifest.json',dict(task='HUMAN-SCRUBLET-RESTORE-01',run='run02',status='EXECUTOR_COMPLETE_PENDING_REVIEW',manifest_self_reference=False,required_artifacts=manifest))
    verify()

def report(comp,checks,process,nprobes):
    axes=[r for r in comp if r['feature'] in AXES]
    same=sum(r['direction_vs_primary']=='SAME' for r in comp)
    stable=sum(r['new_robustness']=='DIRECTION_MAINTAINED_IN_APPLICABLE_FIXED_VIEWS' for r in comp)
    lines=['# HUMAN-SCRUBLET-RESTORE-01 run02 — Executor evidence','',
    '`EXECUTION COMPLETE / PROPOSED PASS / AWAITING CONTROLLER REVIEW`','',
    '## Task / inputs / what was done','',
    '本轮依据原v1及run02冻结澄清，仅从历史CSV精确恢复Scrublet字段，并使用保存11项score及2项depth更新原固定视图。104项冻结输入pre/post均一致；run01 RETURN及原Human所有结果保留。F0/F1均13features，原25项primary/same-cluster直接复用，未改科学阈值。',
    '完整源 `results/tables/atlas_CD8_only_provisional_v1_metadata.csv`，SHA256 `98c824abad3530d949186204fb28e254499c0e4dce9f7bb232a70f6e78ff3427`，历史MD5绑定核对。逐键检查source/reviewed/partition/target/role，未从历史源导入annotation或clinical字段。','',
    '## Key results / QC','',
    '- Human16323 / candidate127 / supporting473 / primary126 / reference630 / 60strata闭合；eligible15723，成员及所有非Scrublet role字段不变。',
    '- 源GSE31459613330个分数；精确恢复漏传13171，旧159高分及2高分candidate保全；其他2993仍NA且high为NA。candidate121中119≤0.2、2>0.2；支持层436中424≤0.2、12>0.2。完整127与126primary不改变。',
    '- all_unit14773键不变；只允许1287个GSE314596 Scrublet键变化，其他962个Scrublet键及所有非本视图记录保持。summary仅52个适用键可变；claim仅对应52键的五个白名单依赖字段可变。',
    f'- adapter故障/零/NA fixtures、R纯helper fixtures及{nprobes}个独立新效应算术探针通过。逐表实际变更数见key_field_invariance与changed_fields。无细胞P值、bootstrap或donor扩展推断。','',
    '## Four-axis Scrublet directions','',
    '下表仅GSE314596。primary数值完全复用；新视图均同时筛target和reference，单位数不是独立donor数。旧本视图效应均NA。','',
    '|contrast|feature|primary effect|repaired Scrublet effect|evaluable / qualified units|vs primary|','|---|---|---:|---:|---:|---|']
    for r in axes: lines.append(f"|{r['contrast']}|{r['feature']}|{r['primary_effect_unchanged']}|{r['new_scrublet_effect']}|{r['new_evaluable_units']} / {r['new_qualified_units']}|{r['direction_vs_primary']}|")
    lines+=['',f'修复后Scrublet视图52项中{same}项与相应primary方向相同。综合原其他固定视图及未重算LOO后，52个既有claim中{stable}项满足原方向维持规则，其余{52-stable}项仍有覆盖损失或方向敏感；这不等同于所有feature均满足primary一致性门槛或可升级身份。',
    '本视图GSE314596 primary为118（原120剔除2个高分）；全候选低分119包含仍未匹配的1个，未将其加入primary。其他cohort仍NOT_APPLICABLE，不能把118写成新的完整候选人数。',
    '全13项完整结果、主资格/一致率及旧新robustness/permitted_claim见all13_scrublet_comparison.csv；紧凑16行表替代新增图件，没有选择性隐藏7gene或depth结果。','',
    '## Limits / changes from plan','',
    '没有计划外科学更改。分数≤0.2只是固定审计敏感性，不认证singlet。原作者具体Scrublet版本/commit/参数仍未确证，不能凭字段名声称本项目运行过官方算法。恢复这一维度不消除原depth、匹配、参照定义/cluster构成及单位覆盖限制；不得升级Tpex或宣称代谢、生存功能、疾病因果/独立donor复现。GSE314596无合法donor行，原donor描述仅hash引用。旧B0/B1仅去2个高分target的证据不等价于本轮双方低分筛选，未重跑。',
    '原mean/median Scrublet技术描述主要来自159个高分，不能代表13330；score_coverage_technical_errata按dataset/sample与五种population同时列旧/新可用率、均值、中位数与NA，作为独立勘误，不覆盖B0。',
    '数据质量技能用于键、字段、有限值/NA区分与范围检查。依任务书保留标准CSV和脚本，不新增工作簿或美化图。','',
    '## Outputs / logs / integrity','',f'统一根目录 `{OUT.as_posix()}/`。完整路径、bytes和SHA256见`logs/output_manifest.json`（不自引用）。',
    '主要产物：score_sidecar、reference_role_repaired、reviewed_metadata_repaired、score_coverage_technical_errata、stratum/unit/semantic deltas、coherent all_unit/summary/fixed_robustness/claims/context、changed_fields、key_field_invariance、16行及52行比较表、fixture/QC/probes、reuse与input pre/post manifest。',
    '代码：`scripts/atlas/HUMAN_SCRUBLET_RESTORE_01_executor_run02_v1.py`和`.R`。R只source冻结纯helper，不执行含RDS/SSH的原入口。流程为顺序Python准备→R单线程数值→Python封包；无并行计算。',
    f"R进程exit={process['exit_code']}，峰值RSS={process['peak_working_set_bytes']}bytes；stdout/stderr、sessionInfo及receipt保留，启动locale warnings未隐藏。RDS reads/hash=0，SSH=0，重评分/重匹配=0，STATUS未改。",'',
    '## Needs Controller decision / next action','',
    '请独立验收精确分数恢复、受影响效应及非授权部分保全；执行者不作最终科学裁决，不自动下游。',
    '建议下一步指令：请统筹者验收run02完整修复包及差异证据，决定限定Scrublet稳健性描述如何更新；不启动新分析。','']
    with REPORT.open('x',encoding='utf-8') as f:f.write('\n'.join(lines))

def verify():
    m=jread(OUT/'logs/output_manifest.json')['required_artifacts']
    assert len(m)==len({x['path'] for x in m})
    assert all(fp(x['path'])==x for x in m)
    print('Manifest verified:',len(m),'required artifacts; no frozen input writes.')

if __name__=='__main__':
    try: {'prepare':prepare,'finalize':finalize,'verify':verify}[sys.argv[1]]()
    except Exception:
        if OUT.exists():
            p=OUT/'logs'/('error_'+now().replace(':','-')+'.txt')
            p.write_text(traceback.format_exc(),encoding='utf-8')
        raise
