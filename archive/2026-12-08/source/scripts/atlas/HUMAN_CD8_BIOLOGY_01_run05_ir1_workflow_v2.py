"""IR1 complete caller chain. Each CLI phase is one explicit, auditable action."""
from pathlib import Path
import sys,json,base64,hashlib,subprocess,ast,copy,difflib,inspect
sys.dont_write_bytecode=True
import HUMAN_CD8_BIOLOGY_01_run05_ir1_io_v1 as io
import HUMAN_CD8_BIOLOGY_01_run05_ir1_delivery_v1 as delivery
ROOT=Path(__file__).resolve().parents[2];REL='results/HUMAN_CD8_BIOLOGY_01_v1/'
PRE=ROOT/REL/'resume01_ir1_preflight';RUN=ROOT/REL/'run05'
PREFIX='scripts/atlas/HUMAN_CD8_BIOLOGY_01_run05_ir1_'
# Fixed permission list, never expanded from a directory glob.
SUFFIXES=['science_v2.R','core_v1.R','parallel_v2.R','toy_v2.R','supervise_v2.py','delivery_v1.py','required_v1.json','io_v1.py','remote_v2.py','render_v1.py','workflow_v2.py']
ALLOW=[PREFIX+x for x in SUFFIXES]
FREEZE='results/tables/HUMAN-CD8-BIOLOGY-01-RESUME-01-IR1_authorization_freeze_v1.json'
REPORT=ROOT/'reports/HUMAN-CD8-BIOLOGY-01_run05_ir1_executor_evidence_v1.md'
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def rec(p,**kw):return dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=io.sha(p),**kw)
def request(code,phase,timeout=90):return io.call(code,PRE/'transport'/phase,phase,timeout=timeout)
HEADER="import pathlib,os,json,base64,hashlib,socket,sys\nroot=pathlib.Path('/home/data/t130627/coronary_Tcell/atlas');assert socket.gethostname()=='staru06-server';os.chdir(root);sys.path.insert(0,str(root/'scripts/atlas'))\npre=root/'results/HUMAN_CD8_BIOLOGY_01_v1/resume01_ir1_preflight'\n"
def local_prepare():
    assert not PRE.exists() and not REPORT.exists() and not RUN.exists(),'EXCLUSIVE_OUTPUT_CONFLICT'
    f=ROOT/FREEZE;assert f.stat().st_size==16361 and io.sha(f)=='715f11ae327abc9a7afccc6c67beda0593e298fc0901a6db7fe98e6d233c50c5'
    authority=read(f);records={}
    for key in ['inputs','inherited_current_control','preserved_return_artifacts','preserved_diagnosis_artifacts']:
        for x in authority[key]:
            p=ROOT/x['path'];assert p.suffix.lower()!='.rds' and p.stat().st_size==x['bytes'] and io.sha(p)==x['sha256'],x['path'];records[x['path']]=x
    records[FREEZE]=rec(f);PRE.mkdir();io.save(PRE/'input_pre.json',list(records.values()))
    for path in ALLOW:
        p=ROOT/path;assert p.is_file()
        if p.suffix=='.py':ast.parse(p.read_text(encoding='utf-8'))
    pairs=[('HUMAN_CD8_BIOLOGY_01_run05_'+x,'HUMAN_CD8_BIOLOGY_01_run05_ir1_'+x) for x in ['science_v1.R','core_v1.R','parallel_v1.R','toy_v1.R','supervise_v1.py','delivery_v1.py']]
    pairs.append(('HUMAN_CD8_BIOLOGY_01_e2e_render_v1.py','HUMAN_CD8_BIOLOGY_01_run05_ir1_render_v1.py'))
    for old,new in pairs:
        a=(ROOT/'scripts/atlas'/old).read_text(encoding='utf-8');b=(ROOT/'scripts/atlas'/new).read_text(encoding='utf-8')
        (PRE/(new+'.diff')).write_text(''.join(difflib.unified_diff(a.splitlines(True),b.splitlines(True),fromfile=old,tofile=new)),encoding='utf-8')
    expr=';'.join("invisible(parse('"+PREFIX+x+"',encoding='UTF-8'))" for x in ['science_v1.R','core_v1.R','parallel_v1.R','toy_v1.R'])+";cat('PARSE ONLY PASS\\n')"
    p=subprocess.run(['C:/Program Files/R/R-4.6.1/bin/x64/Rscript.exe','--vanilla','-e',expr],cwd=ROOT,capture_output=True)
    (PRE/'parse.stdout').write_bytes(p.stdout);(PRE/'parse.stderr').write_bytes(p.stderr);assert p.returncode==0
    mock_tests()
    io.save(PRE/'local_adoption_pass.json',{'status':'PASS','RDS_reads':0,'parse_only_R':True,'old_full_chain_rerun':False,'mock_interfaces_only':True})
    print('LOCAL ADOPTION PASS; no SSH/RDS')
def mock_tests():
    from types import SimpleNamespace
    cases=[]
    def test(name,fn,expected=True):
        try:fn();actual=True
        except (RuntimeError,AssertionError,ValueError,OSError) as e:actual=False
        cases.append(dict(case=name,scope='MOCK_ONLY',expected=expected,actual=actual,passed=expected==actual))
    def runmock(name,kind):
        def runner(*args,**kwargs):
            if kind=='timeout':raise subprocess.TimeoutExpired('MOCK',1,output=b'partial',stderr=b'partial error')
            if kind=='oserror':raise OSError('MOCK executable error')
            if kind=='invalid':return SimpleNamespace(returncode=0,stdout=b'{incomplete',stderr=b'')
            if kind=='closed':return SimpleNamespace(returncode=255,stdout=b'',stderr=b'Connection closed MOCK')
            return SimpleNamespace(returncode=0,stdout=b'{"scope":"MOCK"}',stderr=b'')
        return io.call('MOCK',PRE/'mocks'/name,name,runner=runner)
    for k in ['success','timeout','oserror','invalid','closed']:test('transport_'+k,lambda k=k:runmock(k,k),k=='success')
    for k in ['timeout','oserror','invalid','closed']:
        r=read(PRE/'mocks'/k/'transport_receipt.json');assert r['remote_state']=='REMOTE_STATE_UNKNOWN' and r['attempts']==1
    p=PRE/'mocks/staged.txt';data=b'MOCK_ONLY';h=hashlib.sha256(data).hexdigest()
    test('partial_stage_missing',lambda:io.stage_file(p,data,h));test('partial_stage_identical',lambda:io.stage_file(p,data,h))
    test('partial_stage_conflict',lambda:io.stage_file(p,b'WRONG',hashlib.sha256(b'WRONG').hexdigest()),False)
    receipt=dict(identity_token='MOCK',pid=123,start_ticks='1',command_sha256='a'*64);ended=dict(receipt,exit_code=0)
    process=io.process_identity(receipt,ended)
    test('identity_mismatch',lambda:io.process_identity(receipt,dict(ended,pid=124)),False)
    base=ROOT/REL/'e2e_ir1_preflight01';manifest=read(base/'packaging_tests/success_manifest.json');fq=read(base/'logs/figure_QA_bound.json');iq=read(base/'logs/interpretation_review_bound.json')
    good=delivery.evaluate(base,'synthetic',process,fq,iq,manifest);bad=delivery.evaluate(base,'synthetic',process,fq,iq,manifest[1:])
    assert isinstance(good,dict) and good['evidence_package_complete'] and not bad['evidence_package_complete']
    cases.append(dict(case='receipt_to_adopted_dict_complete_missing',scope='MOCK_SYNTHETIC',expected=True,actual=True,passed=True))
    # Real-contract validator branch with explicit fake metadata; never an actual RDS receipt.
    inp=[dict(path='MOCK/input',bytes=1,sha256='b'*64)];ir=[dict(inp[0],post_sha256='b'*64)]
    obj=dict(path='MOCK/object_metadata_only',sha256='c'*64);rr=[dict(path=obj['path'],pre_sha256='c'*64,post_sha256='c'*64,RDS_saved='FALSE')]
    kwargs=dict(mode='real',artifact_mode='real',process=process,numerical_complete=True,input_rows=ir,expected_inputs=inp,rds_rows=rr,expected_rds=obj)
    figs=[x for x in delivery.SYN_REQUIRED if x.startswith('figures/')];interpret=['SYNTHETIC_chain_report.md','tables/claim_evidence_table.csv']
    g=delivery.validate_package(base,manifest,delivery.SYN_REQUIRED,figs,interpret,fq,iq,**kwargs);b=delivery.validate_package(base,manifest[1:],delivery.SYN_REQUIRED,figs,interpret,fq,iq,**kwargs)
    assert g['evidence_package_complete'] and not b['evidence_package_complete']
    cases.append(dict(case='real_shaped_contract_MOCK_only',scope='MOCK_METADATA_NOT_REAL_RECEIPT',expected=True,actual=True,passed=True))
    # Check mapping from frozen sample-table schema without using expression or scoring.
    import pandas as pd
    sample=ROOT/REL/'run02/inputs/results/tables/atlas_CD8_metadata_gate01_reviewed_v1_sample_manifest.csv'
    cols=set(pd.read_csv(sample,nrows=0).columns);assert {'dataset','sample_id','n_cd8','n_candidate127'}<=cols
    cases.append(dict(case='real_sample_schema_mapping',scope='HEADER_ONLY',expected=True,actual=True,passed=True))
    assert all(x['passed'] for x in cases);io.save(PRE/'bounded_interface_tests.json',cases)
def remote_prepare():
    assert read(PRE/'local_adoption_pass.json')['status']=='PASS'
    payload=[dict(rec(ROOT/p),data=base64.b64encode((ROOT/p).read_bytes()).decode()) for p in ALLOW]
    contract=read(ROOT/REL/'e2e_ir1_preflight01/logs/remote_invocation_contract.json')
    code=HEADER+'FILES='+repr(payload)+'\nCONTRACT='+repr(contract)+'\n'+r'''
assert not (root/'results/HUMAN_CD8_BIOLOGY_01_v1/run05').exists(),'RUN05_ALREADY_EXISTS'
inventory={str(p):p.exists() for p in [pre,root/'results/HUMAN_CD8_BIOLOGY_01_v1/resume01_preflight',root/'results/HUMAN_CD8_BIOLOGY_01_v1/run05']}
active=[]
for p in pathlib.Path('/proc').glob('[0-9]*/cmdline'):
 try:
  if b'HUMAN_CD8_BIOLOGY_01_run05' in p.read_bytes() and p.parent.name!=str(os.getpid()):active.append(p.parent.name)
 except OSError:pass
assert not active,active
pre.mkdir(exist_ok=True)
staged=[]
for x in FILES:
 p=root/x['path'];data=base64.b64decode(x['data']);assert hashlib.sha256(data).hexdigest()==x['sha256']
 if p.exists():
  assert hashlib.sha256(p.read_bytes()).hexdigest()==x['sha256'],'STAGED_HASH_CONFLICT'
  state='REUSED_IDENTICAL'
 else:
  with p.open('xb') as f:f.write(data)
  state='CREATED_MISSING'
 staged.append(dict(path=x['path'],sha256=x['sha256'],status=state))
from HUMAN_CD8_BIOLOGY_01_run05_ir1_io_v1 import save
save(pre/'path_inventory_v2.json',dict(paths=inventory,related_processes=active,staged=staged))
from HUMAN_CD8_BIOLOGY_01_run05_ir1_remote_v2 import preflight
print(json.dumps(preflight(CONTRACT)))
'''
    result=request(code,'01c_remote_preflight_fixed_trace',120)
    for x in result['artifacts']:
        p=PRE/('remote_'+Path(x['path']).name);p.write_bytes(base64.b64decode(x['data']));assert io.sha(p)==x['sha256']
    assert result['result']['status']=='PASS'
    records=[rec(ROOT/p) for p in ALLOW]
    # Both evaluator's required contract and fixed49 contract are explicit dependencies.
    records.append(rec(ROOT/REL/'run02/local_pre.json'))
    lock=dict(status='IMPLEMENTATION_LOCK_BEFORE_REAL_VALUES',files=records,workers=4,internal_threads=1,memory_limit_bytes=16*1024**3,authorization_sha256='715f11ae327abc9a7afccc6c67beda0593e298fc0901a6db7fe98e6d233c50c5',scientific_rules_changed=False)
    io.save(PRE/'implementation_lock.json',lock);io.save(PRE/'preflight_pass.json',dict(status='PASS',remote=result['result'],local_adoption='PASS',RDS_reads=0))
    print('REMOTE PREFLIGHT PASS; IMPLEMENTATION LOCK CREATED BEFORE NUMERICAL VALUES')
def launch():
    assert read(PRE/'preflight_pass.json')['status']=='PASS'
    files=[PRE/'implementation_lock.json',PRE/'preflight_pass.json',ROOT/FREEZE]
    payload=[dict(name=p.name,data=base64.b64encode(p.read_bytes()).decode(),sha256=io.sha(p)) for p in files]
    code=HEADER+'FILES='+repr(payload)+'\n'+r'''
from HUMAN_CD8_BIOLOGY_01_run05_ir1_io_v1 import stage_file
for x in FILES:stage_file(pre/x['name'],base64.b64decode(x['data']),x['sha256'])
from HUMAN_CD8_BIOLOGY_01_run05_ir1_remote_v2 import launch
print(json.dumps(launch()))
'''
    print(request(code,'02_launch',30))
def status(label):
    print(request(HEADER+'from HUMAN_CD8_BIOLOGY_01_run05_ir1_remote_v2 import status\nprint(json.dumps(status()))\n',label,30))
def collect():
    z=request(HEADER+'from HUMAN_CD8_BIOLOGY_01_run05_ir1_remote_v2 import collect\nprint(json.dumps(collect()))\n','03_collect',180)
    assert not RUN.exists();RUN.mkdir()
    manifest=[]
    for x in z['files']:
        p=(ROOT/x['path']).resolve();assert p.is_relative_to(RUN.resolve()) and p.suffix.lower()!='.rds'
        p.parent.mkdir(parents=True,exist_ok=True);io.stage_file(p,base64.b64decode(x['data']),x['sha256']);assert p.stat().st_size==x['bytes'];manifest.append({k:v for k,v in x.items() if k!='data'})
    io.save(PRE/'collection_manifest.json',manifest)
    io.process_identity(read(RUN/'logs/receipt.json'),read(RUN/'logs/exit.json'))
    io.save(RUN/'logs/implementation_lock.json',read(PRE/'implementation_lock.json'))
    print('REMOTE NUMERICAL FILES COLLECTED',len(manifest))
def render():
    io.process_identity(read(RUN/'logs/receipt.json'),read(RUN/'logs/exit.json'))
    assert str(read(RUN/'logs/completion.json')['status']).startswith('NUMERICAL_COMPLETE')
    from HUMAN_CD8_BIOLOGY_01_run05_ir1_render_v1 import render as real_render
    paths=real_render(RUN,False);io.save(PRE/'local_render_manifest.json',[rec(p,origin='LOCAL_FROM_HASH_VERIFIED_REMOTE_TABLES') for p in paths]);print('ACTUAL_VISUAL_AND_INTERPRETATION_QA_REQUIRED')
def finalize():
    review=read(PRE/'actual_QA_review.json');assert review['pass'] is True and review['actual_images_viewed'] is True and review['actual_tables_read'] is True
    process=io.process_identity(read(RUN/'logs/receipt.json'),read(RUN/'logs/exit.json'))
    contract=read(ROOT/(PREFIX+'required_v1.json'))
    def bind(paths):return dict(pass_=True,file_hashes=[dict(path=p,sha256=io.sha(RUN/p)) for p in paths])
    fq=bind(['figures/'+p for p in contract['figures']]);iq=bind(contract['reports']+['tables/claim_evidence_table.csv']);fq['pass']=fq.pop('pass_');iq['pass']=iq.pop('pass_')
    assert review['file_hashes']==fq['file_hashes']+iq['file_hashes'],'QA_STALE_BINDINGS'
    io.save(RUN/'logs/figure_QA_bound.json',fq);io.save(RUN/'logs/interpretation_QA_bound.json',iq)
    post=[]
    for x in read(PRE/'input_pre.json'):
        p=ROOT/x['path'];assert io.sha(p)==x['sha256'] and p.stat().st_size==x['bytes'];post.append(dict(x,post_sha256=io.sha(p),unchanged=True))
    io.save(RUN/'logs/authorization_input_pre_post.json',post)
    (RUN/'logs/execution.sealed.log').write_bytes((RUN/'logs/process.stdout').read_bytes())
    manifest=[dict(path=p.relative_to(RUN).as_posix(),bytes=p.stat().st_size,sha256=io.sha(p)) for p in sorted(RUN.rglob('*')) if p.is_file()]
    result=delivery.evaluate(RUN,'real',process,fq,iq,manifest)
    io.save(RUN/'logs/final_output_manifest.json',manifest)
    io.save(RUN/'logs/executor_final_receipt.json',dict(result,manifest_sha256=io.sha(RUN/'logs/final_output_manifest.json'),local_figures_origin='LOCAL; not claimed synced remotely',controller_pass=False))
    assert result['evidence_package_complete'],result
    REPORT.write_text('# HUMAN-CD8-BIOLOGY-01 run05 IR1 executor evidence\n\nEXECUTION COMPLETE / PROPOSED PASS WITH DESCRIPTIVE LIMITATIONS / AWAITING CONTROLLER REVIEW\n\n'+(RUN/'descriptive_companion.md').read_text(encoding='utf-8')+'\n\n## Engineering evidence\nReceipt/exit identity confirmed; collected bytes/hash verified. New implementation lock and four-worker toy preceded RDS loading. See actual_worker_trace.csv and resource_summary.json for actual parallelism, authorization_input_pre_post.json for unchanged frozen controls. Strict adopted delivery dict confirms complete required outputs; no Controller scientific PASS is inferred. Figures and companion generated locally, not represented as server-synchronized. Original 127/473 membership and 126/630/60 matching unchanged.\n\n建议下一步指令：统筹验收真实数值、三图、实际解释及完整性；执行者停止，不进入下一阶段。\n',encoding='utf-8')
    print(result)
def seal_return(reason):
    assert not REPORT.exists()
    post=[]
    for x in read(PRE/'input_pre.json'):
        p=ROOT/x['path'];assert io.sha(p)==x['sha256'];post.append(dict(x,post_sha256=io.sha(p),unchanged=True))
    io.save(PRE/'return_input_pre_post.json',post)
    REPORT.write_text('# HUMAN-CD8-BIOLOGY-01-RESUME-01-IR1 return\n\nRETURN / TRANSPORT CONNECTION CONFLICT\n\n'+reason+'\n\nPrior packages unchanged. Exact transport stage/UTC/elapsed/exception/exit and sanitized -vv evidence are in resume01_ir1_preflight/transport. Do not infer remote absence from failed transport. Check local adoption/preflight receipts to distinguish completed and pending phases. No automatic retries are performed.\n\n建议下一步指令：统筹者核查失败连接协议证据及准确阶段，裁决后续最小恢复；保持停止。\n',encoding='utf-8')
    files=[p for p in PRE.rglob('*') if p.is_file()]+[ROOT/p for p in ALLOW]+[REPORT]
    io.save(PRE/'return_manifest.json',[rec(p) for p in files]);io.save(PRE/'return_seal.json',dict(manifest=rec(PRE/'return_manifest.json'),reason=reason))
if __name__=='__main__':
    phase=sys.argv[1]
    if phase=='local':local_prepare()
    elif phase=='preflight':remote_prepare()
    elif phase=='launch':launch()
    elif phase=='status':status(sys.argv[2])
    elif phase=='collect':collect()
    elif phase=='render':render()
    elif phase=='finalize':finalize()
    elif phase=='return':seal_return(sys.argv[2])
