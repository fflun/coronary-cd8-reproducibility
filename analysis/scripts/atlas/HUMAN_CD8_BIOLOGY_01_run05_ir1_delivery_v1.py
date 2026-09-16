"""CLOSEOUT-01 H1. File-contract validation only; never opens an RDS or launches a process."""
from pathlib import Path, PureWindowsPath, PurePosixPath
import csv,json,re,os,hashlib
SHA=re.compile(r'^[0-9a-f]{64}$')
class ContractError(ValueError):pass
def need(ok,msg):
    if not ok:raise ContractError(msg)
def hash_file(p):
    p=Path(p);need(p.suffix.lower()!='.rds','RDS_OPEN_FORBIDDEN')
    return hashlib.sha256(p.read_bytes()).hexdigest()
def logical_path(name):
    need(isinstance(name,str) and bool(name.strip()) and '\x00' not in name,'INVALID_PATH')
    s=name.replace('\\','/')
    need(not PureWindowsPath(s).drive and not s.startswith('/') and ':' not in s,'ABSOLUTE_OR_DRIVE_PATH')
    p=PurePosixPath(s);need('..' not in p.parts and str(p)!='.','PATH_TRAVERSAL')
    return p.as_posix()
def contained(root,name):
    root=Path(root).resolve();p=(root/logical_path(name)).resolve()
    need(p.is_relative_to(root) and p!=root,'RESOLVED_OUTSIDE_ROOT')
    key=p.relative_to(root).as_posix()
    return key.casefold() if os.name=='nt' else key,p
def valid_hash(h):return isinstance(h,str) and bool(SHA.fullmatch(h))
def nonnegative_int(n):return type(n) is int and n>=0
def manifest_index(root,manifest):
    need(isinstance(manifest,list) and bool(manifest),'EMPTY_MANIFEST')
    seen={}
    for r in manifest:
        need(isinstance(r,dict) and {'path','bytes','sha256'}<=r.keys(),'MANIFEST_FIELDS_MISSING')
        need(nonnegative_int(r['bytes']) and valid_hash(r['sha256']),'MANIFEST_TYPES_OR_HASH_INVALID')
        key,p=contained(root,r['path']);need(key not in seen,'DUPLICATE_NORMALIZED_PATH')
        need(p.is_file(),'MANIFEST_FILE_MISSING')
        need(p.stat().st_size==r['bytes'] and hash_file(p)==r['sha256'],'MANIFEST_BYTES_OR_HASH_MISMATCH')
        seen[key]=r
    return seen
def required_coverage(root,index,paths):
    keys=[]
    for name in paths:
        key,p=contained(root,name);need(key not in keys,'DUPLICATE_REQUIRED_PATH');keys.append(key)
        need(p.is_file() and key in index,'REQUIRED_FILE_NOT_REGISTERED')
    return keys
def qa_coverage(root,index,qa,required):
    need(isinstance(qa,dict) and qa.get('pass') is True,'QA_NOT_PASSED')
    entries=qa.get('file_hashes');need(isinstance(entries,list) and bool(entries),'EMPTY_QA_BINDINGS')
    seen=set()
    for x in entries:
        need(isinstance(x,dict) and {'path','sha256'}<=x.keys() and valid_hash(x['sha256']),'QA_FIELDS_INVALID')
        k,p=contained(root,x['path']);need(k not in seen,'DUPLICATE_QA_PATH');seen.add(k)
        need(k in index and p.is_file() and x['sha256']==index[k]['sha256']==hash_file(p),'QA_HASH_OR_REGISTRATION_MISMATCH')
    expected={contained(root,n)[0] for n in required};need(bool(expected) and expected<=seen,'QA_REQUIRED_COVERAGE_MISSING')
def csv_rows(p):
    with Path(p).open(encoding='utf-8-sig',newline='') as f:
        reader=csv.DictReader(f);return reader.fieldnames or [],list(reader)
def input_integrity(rows,expected):
    need(isinstance(rows,list) and bool(rows),'EMPTY_INPUT_INTEGRITY')
    need(isinstance(expected,list) and bool(expected),'EMPTY_FROZEN_INPUT_CONTRACT')
    exp={}
    for x in expected:
        need({'path','bytes','sha256'}<=x.keys() and valid_hash(x['sha256']) and nonnegative_int(x['bytes']),'INVALID_FROZEN_INPUT_CONTRACT')
        k=logical_path(x['path']);need(k not in exp,'DUPLICATE_FROZEN_INPUT');exp[k]=x
    seen=set()
    for x in rows:
        need({'path','bytes','sha256','post_sha256'}<=x.keys(),'INPUT_INTEGRITY_FIELDS_MISSING')
        k=logical_path(x['path']);need(k not in seen and k in exp,'INPUT_KEY_CONFLICT');seen.add(k)
        need(valid_hash(x['sha256']) and valid_hash(x['post_sha256']),'INPUT_HASH_INVALID')
        need(str(x['bytes']).isdigit() and int(x['bytes'])==exp[k]['bytes'],'INPUT_BYTES_CONFLICT')
        need(x['sha256']==x['post_sha256']==exp[k]['sha256'],'INPUT_HASH_CONFLICT')
    need(seen==set(exp),'FROZEN_INPUT_COVERAGE_MISSING')
def rds_integrity(rows,expected):
    # Compare receipt fields only; expected.path is a string, never opened/stat'ed.
    need(isinstance(rows,list) and len(rows)==1,'RDS_INTEGRITY_SINGLE_RECORD_REQUIRED')
    need(isinstance(expected,dict) and {'path','sha256'}<=expected.keys() and valid_hash(expected['sha256']),'RDS_FROZEN_CONTRACT_INVALID')
    x=rows[0];need({'path','pre_sha256','post_sha256','RDS_saved'}<=x.keys(),'RDS_FIELDS_MISSING')
    need(x['path']==expected['path'],'RDS_OBJECT_IDENTITY_CONFLICT')
    need(valid_hash(x['pre_sha256']) and valid_hash(x['post_sha256']),'RDS_HASH_INVALID')
    need(x['pre_sha256']==x['post_sha256']==expected['sha256'],'RDS_HASH_CONFLICT')
    need(x['RDS_saved'] is False or x['RDS_saved']=='FALSE','RDS_SAVED_OR_UNKNOWN')
    if 'bytes' in x:need(str(x['bytes']).isdigit() and int(x['bytes'])==expected['bytes'],'RDS_BYTES_CONFLICT')
def outcome_coverage(root,index,required,outcomes=None,omittable=()):
    outcomes=outcomes or {};allowed=set(required)|set(omittable)
    need(set(outcomes)<=allowed,'UNKNOWN_OR_UNAUTHORIZED_OMISSION')
    proofpath='logs/output_outcomes.json';proof={}
    if (Path(root)/proofpath).exists():
        required_coverage(root,index,[proofpath]);raw=json.loads((Path(root)/proofpath).read_text(encoding='utf-8'))
        need(isinstance(raw,list) and bool(raw),'EMPTY_EXECUTION_OUTCOMES')
        for x in raw:
            need(isinstance(x,dict) and {'path','state','executed','sha256'}<=x.keys(),'OUTCOME_FIELDS_MISSING')
            k=logical_path(x['path']);need(k not in proof,'DUPLICATE_EXECUTION_OUTCOME');proof[k]=x
    for name in required:
        state=outcomes.get(name,{}).get('status','RESULT');need(state in ('RESULT','VALID_NA'),'REQUIRED_NOT_EXECUTED_OR_OMITTED')
        required_coverage(root,index,[name])
        k,_=contained(root,name);e=proof.get(name)
        if state=='VALID_NA' or e is not None:
            need(e is not None and e['state']==state and e['executed'] is True,'NA_NOT_BACKED_BY_EXECUTED_OUTCOME')
            need(valid_hash(e['sha256']) and e['sha256']==index[k]['sha256'],'OUTCOME_HASH_MISMATCH')
            if state=='VALID_NA':need(isinstance(e.get('reason'),str) and bool(e['reason'].strip()),'VALID_NA_REASON_MISSING')
    for name in omittable:
        item=outcomes.get(name,{});need(item.get('status')=='OMITTED_REDUNDANT' and isinstance(item.get('reason'),str) and bool(item['reason'].strip()),'OPTIONAL_OMISSION_NOT_EXPLAINED')
def validate_package(root,manifest,required,figures,interpretation,figure_qa,interpretation_qa,*,mode,artifact_mode,process,numerical_complete,outcomes=None,omittable=(),input_rows=None,expected_inputs=None,rds_rows=None,expected_rds=None):
    try:
        need(mode in ('synthetic','real') and mode==artifact_mode,'MODE_ISOLATION_CONFLICT')
        need(process.get('status')=='EXIT_CONFIRMED' and process.get('exit_code')==0,'PROCESS_NOT_SUCCESSFUL')
        need(numerical_complete is True,'NUMERICAL_NOT_COMPLETE')
        idx=manifest_index(root,manifest);need(bool(required),'EMPTY_REQUIRED_CONTRACT')
        outcome_coverage(root,idx,required,outcomes,omittable)
        qa_coverage(root,idx,figure_qa,figures);qa_coverage(root,idx,interpretation_qa,interpretation)
        if mode=='real':input_integrity(input_rows,expected_inputs);rds_integrity(rds_rows,expected_rds)
        return {'status':'SYNTHETIC_PACKAGE_COMPLETE' if mode=='synthetic' else 'EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW','evidence_package_complete':True,'controller_pass':False,'error':None}
    except (ContractError,OSError,ValueError,TypeError,KeyError) as e:
        return {'status':'RETURN / INCOMPLETE_EVIDENCE','evidence_package_complete':False,'controller_pass':False,'error':str(e)}
SYN_REQUIRED=['tables/synthetic_tests.csv','tables/new_axis_cell_scores.csv','tables/stratum_function_effects.csv','tables/all_unit_effects.csv','tables/cohort_direction_summary.csv','tables/claim_evidence_table.csv','tables/fixed_robustness.csv','tables/leave_one_unit_out.csv','tables/sensitivity_applicability_prelock.csv','tables/donor_condition_function_description.csv','tables/synthetic_proportions.csv','figures/SYNTHETIC_proportions_qa2.png','figures/SYNTHETIC_unit_effects.png','figures/SYNTHETIC_sensitivity.png','SYNTHETIC_chain_report.md','logs/numerical_receipt.json']
def evaluate(run,mode,process,figure_qa,interpretation_review,manifest,outcomes=None):
    """Explicit dict-returning adopted successor; real contract uses the frozen49 snapshot list, not caller-chosen rows."""
    run=Path(run);project=Path(__file__).resolve().parents[2]
    try:
        if mode=='synthetic':
            required=SYN_REQUIRED;figures=[n for n in required if n.startswith('figures/')];interpretation=['SYNTHETIC_chain_report.md','tables/claim_evidence_table.csv']
            n=json.loads((run/'logs/numerical_receipt.json').read_text(encoding='utf-8'))
            _,tests=csv_rows(run/'tables/synthetic_tests.csv')
            complete=n.get('status')=='SYNTHETIC_NUMERICAL_COMPLETE' and n.get('RDS_reads')==0 and n.get('main_invoked') is False and bool(tests) and all(x.get('passed')=='TRUE' for x in tests)
            return validate_package(run,manifest,required,figures,interpretation,figure_qa,interpretation_review,mode=mode,artifact_mode='synthetic',process=process,numerical_complete=complete,outcomes=outcomes)
        need(mode=='real','UNKNOWN_MODE')
        cp=project/'scripts/atlas/HUMAN_CD8_BIOLOGY_01_run05_ir1_required_v1.json'
        need(hash_file(cp)=='e9138045f277aec977744b52ad0e9cf3adee4201b739caad083ae4931962a875','REQUIRED_CONTRACT_HASH_CONFLICT')
        c=json.loads(cp.read_text(encoding='utf-8'))
        required=['tables/'+x+'.csv' for x in c['tables']]+['tables/reused_'+x+'.csv' for x in c['reused_tables']]+['figures/'+x for x in c['figures']]+c['reports']+['logs/'+x for x in c['logs']]
        frozen=project/'results/HUMAN_CD8_BIOLOGY_01_v1/run02/local_pre.json'
        need(hash_file(frozen)=='6f69dab379d3f8f0e383c494c491c76bcb2a4e7a1aafc8e194d4fae07859e781','FROZEN49_CONTRACT_HASH_CONFLICT')
        expected=json.loads(frozen.read_text(encoding='utf-8'));need(len(expected)==49,'FROZEN49_COUNT_CONFLICT')
        n=json.loads((run/'logs/completion.json').read_text(encoding='utf-8'))
        _,ir=csv_rows(run/'tables/input_pre_post.csv');_,rr=csv_rows(run/'tables/RDS_pre_post.csv')
        combined=dict(outcomes or {});combined.setdefault('figure4',c['figure4'])
        return validate_package(run,manifest,required,['figures/'+x for x in c['figures']],c['reports']+['tables/claim_evidence_table.csv'],figure_qa,interpretation_review,mode=mode,artifact_mode='synthetic' if (run/'logs/numerical_receipt.json').exists() else 'real',process=process,numerical_complete=str(n.get('status','')).startswith('NUMERICAL_COMPLETE'),outcomes=combined,omittable=('figure4',),input_rows=ir,expected_inputs=expected,rds_rows=rr,expected_rds={'path':'__MACHINE_ROOT_TO_CONFIGURE__/coronary_Tcell/atlas/objects/atlas_CD8_only_provisional_v1.rds','sha256':'52cf5371482f82c5d12d9af7dd782252395f3ef00e100611893b40808a134634','bytes':212601105})
    except (OSError,ValueError,TypeError,KeyError) as e:return {'status':'RETURN / INCOMPLETE_EVIDENCE','evidence_package_complete':False,'controller_pass':False,'error':str(e)}
