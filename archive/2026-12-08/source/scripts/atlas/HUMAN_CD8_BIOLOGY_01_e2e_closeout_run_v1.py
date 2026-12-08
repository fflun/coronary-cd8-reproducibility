"""Exclusive local engineering run. No network, RDS, science main or full numerical chain."""
import sys
sys.dont_write_bytecode=True
from pathlib import Path
import csv,json,copy,difflib,subprocess,datetime,traceback
import HUMAN_CD8_BIOLOGY_01_e2e_closeout_delivery_v1 as d
ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/e2e_ir1_preflight01'
OUT=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/e2e_ir1_closeout01'
FREEZE=ROOT/'results/tables/HUMAN-CD8-BIOLOGY-01-E2E-IR1-CLOSEOUT-01_task_freeze_v1.json'
REPORT=ROOT/'reports/HUMAN-CD8-BIOLOGY-01-E2E-IR1-CLOSEOUT-01_executor_evidence_v1.md'
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def write(p,x):
    p.parent.mkdir(parents=True,exist_ok=True)
    p.write_text(json.dumps(x,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
def csvwrite(p,rows,fields=None):
    with p.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields or list(rows[0]));w.writeheader();w.writerows(rows)
def record(p):return {'path':p.relative_to(ROOT).as_posix(),'bytes':p.stat().st_size,'sha256':d.hash_file(p)}
def local(p):
    q=Path(p);q=(q if q.is_absolute() else ROOT/q).resolve()
    assert q.is_relative_to(ROOT) and q.suffix.lower()!='.rds',str(q)
    return q
def main():
    assert not OUT.exists() and not REPORT.exists(),'EXISTING_CLOSEOUT_STOP'
    assert d.hash_file(FREEZE)=='48953ab2866d1bd95a21b45d71436495756a5817673e6008b668217fb7d35dbe'
    freeze=read(FREEZE)
    pre={};historical=[]
    def check(r,source):
        p=local(r['path']);now=record(p);expected=r.get('expected_sha256',r.get('sha256'))
        ok=now['sha256']==expected and now['bytes']==r['bytes']
        state='UNCHANGED'
        if not ok and p==ROOT/'STATUS.md':
            a=freeze['status_admin_transition']
            assert expected==a['old_sha256'] and now['sha256']==a['current_sha256']
            state='AUTHORIZED_CONTROLLER_ADMIN_UPDATE';ok=True
        assert ok,(source,r['path'],'INPUT_CONFLICT')
        pre[now['path']]=now
        historical.append(dict(source=source,path=now['path'],expected_sha256=expected,current_sha256=now['sha256'],status=state,freeze_basis=FREEZE.relative_to(ROOT).as_posix()))
    for r in freeze['inputs']:check(r,'TASK_FREEZE')
    for name,n in [('output_manifest.json',74),('protection_pre.json',204),('historical_manifest_baseline_post.json',317)]:
        records=read(BASE/'logs'/name);assert len(records)==n
        for r in records:check(r,name)
    for p in [FREEZE,ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/run04/logs/PKEY_fixture_results.csv',ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/run02/local_pre.json']:
        pre[record(p)['path']]=record(p)
    OUT.mkdir()
    for sub in ['tables','logs','fixtures']:(OUT/sub).mkdir()
    write(OUT/'logs/input_pre.json',list(pre.values()))
    csvwrite(OUT/'tables/historical_integrity_and_status_exception.csv',historical)
    log=['SYNTHETIC LOCAL CLOSEOUT ONLY',datetime.datetime.now(datetime.timezone.utc).isoformat(),'workers=1; R threads=1; no server; RDS reads/hash=0; no main/full chain']
    try:
        run_tests(log)
        fields,rows=d.csv_rows(BASE/'tables/cohort_direction_summary.csv')
        cols=['nominal_candidates','nominal_references','measured_candidates','measured_references','contributing_candidates','contributing_references']
        keys=['view','contrast','dataset','feature'];assert len(rows)==798
        assert len({tuple(r[k] for k in keys) for r in rows})==798
        revised=copy.deepcopy(rows);changes=[];unchanged=[]
        for old,new in zip(rows,revised):
            if old['applicable']=='FALSE':
                for c in cols:
                    assert old[c]=='0'
                    new[c]='NA';changes.append({**{k:old[k] for k in keys},'column':c,'old':old[c],'new':'NA'})
            else:assert old['applicable']=='TRUE'
            unchanged.append({**{k:old[k] for k in keys},'applicable':old['applicable'],'all_non_target_fields_identical':all(old[c]==new[c] for c in fields if c not in cols),'applicable_row_identical':old==new if old['applicable']=='TRUE' else 'NA'})
        assert len(changes)==2028 and sum(r['applicable']=='TRUE' for r in rows)==460
        assert all(x['all_non_target_fields_identical'] for x in unchanged)
        csvwrite(OUT/'tables/cohort_direction_summary_closeout_v1.csv',revised,fields)
        csvwrite(OUT/'tables/H2_six_count_changes.csv',changes)
        csvwrite(OUT/'tables/H2_other_fields_invariance.csv',unchanged)
        old=ROOT/'scripts/atlas/HUMAN_CD8_BIOLOGY_01_e2e_core_v1.R';new=ROOT/'scripts/atlas/HUMAN_CD8_BIOLOGY_01_e2e_closeout_core_v1.R'
        a=old.read_text(encoding='utf-8');b=new.read_text(encoding='utf-8')
        assert b.count('if(all(x$applicable))')-a.count('if(all(x$applicable))')==6
        import re
        reverted=re.sub(r'if\(all\(x\$applicable\)\) (sum\(x\$[^,]+,na.rm=TRUE\)) else NA_real_',r'\1',b)
        assert reverted==a,'NON_SUMMARY_CORE_CHANGE'
        (OUT/'logs/core_minimal.diff').write_text(''.join(difflib.unified_diff(a.splitlines(True),b.splitlines(True),fromfile=old.name,tofile=new.name)),encoding='utf-8')
        oldd=ROOT/'scripts/atlas/HUMAN_CD8_BIOLOGY_01_e2e_delivery_v1.py';newd=Path(d.__file__)
        (OUT/'logs/delivery_revision.diff').write_text(''.join(difflib.unified_diff(oldd.read_text(encoding='utf-8').splitlines(True),newd.read_text(encoding='utf-8').splitlines(True),fromfile=oldd.name,tofile=newd.name)),encoding='utf-8')
        cp=subprocess.run(['C:/Program Files/R/R-4.6.1/bin/x64/Rscript.exe','--vanilla','scripts/atlas/HUMAN_CD8_BIOLOGY_01_e2e_closeout_summary_tests_v1.R'],cwd=ROOT,capture_output=True)
        (OUT/'logs/summary_tests.stdout').write_bytes(cp.stdout);(OUT/'logs/summary_tests.stderr').write_bytes(cp.stderr)
        assert cp.returncode==0,'SUMMARY_PURE_TEST_FAILED'
        _,rtests=d.csv_rows(OUT/'tables/H2_pure_function_cases.csv');assert len(rtests)==4 and all(r['passed']=='TRUE' for r in rtests)
        post=[]
        for r in pre.values():
            x=record(ROOT/r['path']);assert x==r,('POST_DRIFT',r['path']);post.append({**r,'post_sha256':x['sha256'],'unchanged':True})
        write(OUT/'logs/input_pre_post.json',post)
        cases=read(OUT/'logs/H1_cases.json')
        summary={'status':'LOCAL CLOSEOUT COMPLETE / AWAITING CONTROLLER REVIEW','H1_cases':len(cases),'H1_all_passed':all(x['passed'] for x in cases),'H2_summary_rows':798,'H2_not_applicable_rows':338,'H2_applicable_unchanged_rows':460,'H2_changed_entries':2028,'H2_pure_cases':4,'old_manifest_records_preserved':74,'historical_records_checked':521,'fresh_pre_post_files':len(post),'RDS_reads':0,'RDS_hashes':0,'server_connections':0,'full_numerical_chain_rerun':False,'real_scientific_result':'NOT_EXECUTED','controller_pass':False}
        write(OUT/'logs/closeout_summary.json',summary)
        (OUT/'logs/adoption_notes.md').write_text('# Candidate adoption only\nNew closeout core replaces only six direction_summary fields. New delivery.evaluate returns a status dict, not the old (status, required) tuple; future callers must explicitly adopt this API. No production caller changed or run. Real integrity branches tested only with SYNTHETIC metadata; no real execution receipt created. Prior numerical25/package14/guard2 and PKEY13 records are reused immutable evidence, not rerun. Existing figure QA bindings are checked, not newly visually re-reviewed.\n',encoding='utf-8')
        REPORT.write_text('# HUMAN-CD8-BIOLOGY-01-E2E-IR1-CLOSEOUT-01 EXECUTOR EVIDENCE\n\nLOCAL CLOSEOUT COMPLETE / AWAITING CONTROLLER REVIEW\n\n## Execution\nLocal engineering only; H1 contract revision and H2 six-count NA projection. No real scientific result, no RDS read/hash, no server connection, no full numerical chain, no figures regenerated.\n\n## Results\n'+json.dumps(summary,ensure_ascii=False,indent=2)+'\n\n338 non-applicable rows: exactly 2028 count entries 0 to NA. Other fields in all798 rows and all460 applicable rows unchanged; four R pure-function boundary cases cover NA, true zero and missing reference. H1 cases include positive complete/valid-NA packages, manifest uniqueness/coverage/path/hash, full QA bindings, empty/incomplete integrity metadata, unauthorized omission and mode isolation.\n\n## Integrity\nOriginal74 outputs and historical204/317 records checked. Only exact root STATUS old-to-new transition is labeled AUTHORIZED_CONTROLLER_ADMIN_UPDATE under frozen closeout record. All fresh pre/post files unchanged; staged STATUS unchanged. No scientific freeze modified. Old25/14/2 and PKEY13 evidence reused, not rerun.\n\n## Limitations and handoff\nThis is engineering evidence, not Human PASS. Synthetic real-shaped integrity fixtures are not real RDS receipts. New implementation remains an independent candidate; adoption needs explicit API integration (see adoption_notes.md). No new science or next-stage authorization.\n\n## Evidence paths\nAll case inputs/results, changes, invariance checks, pre/post records, diffs and sealed log: `results/HUMAN_CD8_BIOLOGY_01_v1/e2e_ir1_closeout01/`. Exact paths/bytes/SHA256 including scripts and this report are in `logs/output_manifest.json`; self-hash in `logs/seal.json`.\n\n建议下一步指令：统筹者验收本地closeout证据包；不启动真实分析。\n',encoding='utf-8')
        log.append(json.dumps(summary));(OUT/'logs/execution.sealed.log').write_text('\n'.join(log)+'\n',encoding='utf-8')
        outputs=sorted(p for p in OUT.rglob('*') if p.is_file())+sorted((ROOT/'scripts/atlas').glob('HUMAN_CD8_BIOLOGY_01_e2e_closeout_*'))+[REPORT]
        records=[record(p) for p in outputs];idx=d.manifest_index(ROOT,records);d.required_coverage(ROOT,idx,[x['path'] for x in records])
        write(OUT/'logs/output_manifest.json',records)
        write(OUT/'logs/seal.json',{'manifest':record(OUT/'logs/output_manifest.json'),'required_artifacts':len(records),'unique_registered_verified':True,'status':summary['status'],'self_referential_files_excluded':['logs/output_manifest.json','logs/seal.json']})
        print(json.dumps(summary))
    except Exception:
        (OUT/'logs/error.log').write_text(traceback.format_exc(),encoding='utf-8');raise

def run_tests(log):
    cases=[]
    def case(name,expected,fn,scenario):
        try:
            v=fn();actual=v.get('evidence_package_complete') if isinstance(v,dict) else True;detail=v
        except (ValueError,TypeError,KeyError,OSError) as e:actual=False;detail=str(e)
        cases.append(dict(case=name,scope='SYNTHETIC_ONLY',scenario=scenario,expected=expected,actual=actual,passed=actual==expected,detail=detail))
    manifest=read(BASE/'packaging_tests/success_manifest.json');fq=read(BASE/'logs/figure_QA_bound.json');iq=read(BASE/'logs/interpretation_review_bound.json')
    process={'status':'EXIT_CONFIRMED','exit_code':0}
    case('prior_complete_package',True,lambda:d.evaluate(BASE,'synthetic',process,fq,iq,manifest),'Reuse existing numeric receipt and full required QA; no scoring')
    case('empty_manifest',False,lambda:d.evaluate(BASE,'synthetic',process,fq,iq,[]),'Same files; empty registration')
    for label,mut in [('missing_required',lambda m:m[1:]),('duplicate',lambda m:m+[m[0]]),('dot_alias',lambda m:m+[{**m[0],'path':'./'+m[0]['path']}]),('slash_alias',lambda m:m+[{**m[0],'path':m[0]['path'].replace('/','\\')}]),('absolute',lambda m:[{**m[0],'path':str(BASE/m[0]['path'])}]+m[1:]),('traversal',lambda m:[{**m[0],'path':'../'+m[0]['path']}]+m[1:]),('bad_bytes',lambda m:[{**m[0],'bytes':m[0]['bytes']+1}]+m[1:]),('bad_hash',lambda m:[{**m[0],'sha256':'0'*64}]+m[1:]),('invalid_hash',lambda m:[{**m[0],'sha256':'x'}]+m[1:]),('missing_field',lambda m:[{'path':m[0]['path']}]+m[1:])]:
        mm=mut(copy.deepcopy(manifest));case(label,False,lambda mm=mm:d.evaluate(BASE,'synthetic',process,fq,iq,mm),{'manifest':mm})
    for label,q in [('pass_only',{'pass':True}),('empty_bindings',{'pass':True,'file_hashes':[]}),('subset',{'pass':True,'file_hashes':fq['file_hashes'][:1]}),('stale',{'pass':True,'file_hashes':[{**x,'sha256':'0'*64} for x in fq['file_hashes']]})]:
        case('figure_'+label,False,lambda q=q:d.evaluate(BASE,'synthetic',process,q,iq,manifest),q)
    case('interpretation_subset',False,lambda:d.evaluate(BASE,'synthetic',process,fq,{'pass':True,'file_hashes':iq['file_hashes'][:1]},manifest),'Missing required interpretation binding')
    case('mode_isolation',False,lambda:d.validate_package(BASE,manifest,d.SYN_REQUIRED,[],[],fq,iq,mode='real',artifact_mode='synthetic',process=process,numerical_complete=True),'SYNTHETIC artifact requested as real')
    case('process_not_exit',False,lambda:d.evaluate(BASE,'synthetic',{'status':'RUNNING','exit_code':None},fq,iq,manifest),'Process still running')
    # No RDS file is created or accessed. This metadata-only contract is explicitly fake.
    exp=[{'path':'SYNTHETIC/input_a.csv','bytes':10,'sha256':'a'*64},{'path':'SYNTHETIC/input_b.csv','bytes':20,'sha256':'b'*64}]
    ir=[{**x,'post_sha256':x['sha256']} for x in exp]
    er={'path':'SYNTHETIC_METADATA_ONLY/not_an_actual_object','sha256':'c'*64,'bytes':100}
    rr=[{'path':er['path'],'pre_sha256':'c'*64,'post_sha256':'c'*64,'RDS_saved':'FALSE','bytes':100}]
    write(OUT/'fixtures/SYNTHETIC_integrity_contract.json',{'not_real_receipt':True,'expected_inputs':exp,'input_rows':ir,'expected_object_metadata':er,'object_metadata_rows':rr})
    for label,rows,expected in [('valid',ir,True),('empty',[],False),('missing_record',ir[:1],False),('missing_fields',[{'path':ir[0]['path']}],False),('wrong_hash',[{**ir[0],'sha256':'d'*64,'post_sha256':'d'*64},ir[1]],False),('duplicate',[ir[0],ir[0]],False),('malformed_hash',[{**ir[0],'post_sha256':'NA'},ir[1]],False)]:
        case('input_'+label,expected,lambda rows=rows:d.input_integrity(rows,exp),rows)
    for label,rows,expected in [('valid',rr,True),('empty',[],False),('multiple',rr*2,False),('missing_fields',[{'path':er['path']}],False),('wrong_path',[{**rr[0],'path':'SYNTHETIC/wrong'}],False),('wrong_hash',[{**rr[0],'post_sha256':'d'*64}],False),('saved',[{**rr[0],'RDS_saved':'TRUE'}],False)]:
        case('object_metadata_'+label,expected,lambda rows=rows:d.rds_integrity(rows,er),rows)
    fixture=OUT/'fixtures/SYNTHETIC_package';fixture.mkdir();(fixture/'logs').mkdir()
    (fixture/'result.txt').write_text('SYNTHETIC executed coverage NA\n',encoding='utf-8')
    result={'path':'result.txt','bytes':(fixture/'result.txt').stat().st_size,'sha256':d.hash_file(fixture/'result.txt')}
    def outcome_test(state='VALID_NA',executed=True,reason='SYNTHETIC insufficient coverage',outcome='VALID_NA',missing=False,optional=None):
        proof=[{'path':'result.txt','state':state,'executed':executed,'reason':reason,'sha256':result['sha256']}]
        write(fixture/'logs/output_outcomes.json',proof)
        m=[result,{'path':'logs/output_outcomes.json','bytes':(fixture/'logs/output_outcomes.json').stat().st_size,'sha256':d.hash_file(fixture/'logs/output_outcomes.json')}]
        idx=d.manifest_index(fixture,m)
        outcomes={'result.txt':{'status':outcome}}
        if optional:outcomes.update(optional)
        return d.outcome_coverage(fixture,idx,['missing.txt' if missing else 'result.txt'],outcomes,('redundant',) if optional and 'redundant' in optional else ())
    for name,expect,args in [('valid_NA',True,{}),('not_executed_NA',False,{'executed':False}),('NOT_EXECUTED_state',False,{'state':'NOT_EXECUTED'}),('NA_no_reason',False,{'reason':''}),('missing_NA_file',False,{'missing':True}),('required_omitted',False,{'outcome':'OMITTED_REDUNDANT'}),('unauthorized_omission',False,{'optional':{'unknown':{'status':'OMITTED_REDUNDANT','reason':'x'}}}),('permitted_omission',True,{'optional':{'redundant':{'status':'OMITTED_REDUNDANT','reason':'frozen redundancy'}}}),('omission_no_reason',False,{'optional':{'redundant':{'status':'OMITTED_REDUNDANT','reason':''}}})]:
        case(name,expect,lambda args=args:outcome_test(**args),args)
    write(OUT/'logs/H1_cases.json',cases)
    csvwrite(OUT/'tables/H1_cases.csv',[{k:json.dumps(v,ensure_ascii=False) if isinstance(v,(dict,list)) else v for k,v in r.items()} for r in cases])
    assert all(r['passed'] for r in cases),'H1_CASE_FAILURE'
    log.append(f'H1 local contract cases passed: {len(cases)}')
if __name__=='__main__':main()
