"""Invocation, process receipts, collection gates and packaging; no default real execution."""
import hashlib,json,os,pathlib,subprocess,uuid,time

THREAD_ENV={'OMP_NUM_THREADS':'1','OPENBLAS_NUM_THREADS':'1','MKL_NUM_THREADS':'1'}
PACKAGES=['data.table','jsonlite','digest','SeuratObject','ggplot2']
def r_command(binary,expression):
    # Default remote R startup, identical for allowlist probe and future source call.
    return [binary,'-e',expression]
def sha(p): return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()
def save(p,x):
    with pathlib.Path(p).open('x',encoding='utf-8',newline='\n') as f:json.dump(x,f,ensure_ascii=False,indent=2);f.write('\n')
def proc_start(pid):
    p=pathlib.Path('/proc')/str(pid)/'stat'
    if not p.exists(): return None
    return p.read_text().rsplit(')',1)[1].split()[19]
def receipt_matches(receipt,exit_record):
    return all(receipt.get(k)==exit_record.get(k) for k in ('identity_token','pid','command_sha256','start_ticks'))
def supervise(argv,cwd,logs,env=None):
    """Run once; outer layer records even top-level package/load failures."""
    logs=pathlib.Path(logs);logs.mkdir(parents=True,exist_ok=False)
    actual_env=dict(os.environ,**THREAD_ENV,**(env or {}))
    with (logs/'process.stdout').open('xb') as out,(logs/'process.stderr').open('xb') as err:
        p=subprocess.Popen(argv,cwd=cwd,env=actual_env,stdout=out,stderr=err,stdin=subprocess.DEVNULL)
        receipt=dict(stage='PROCESS_LAUNCHED',pid=p.pid,start_ticks=proc_start(p.pid),identity_token=str(uuid.uuid4()),command_sha256=hashlib.sha256(json.dumps(argv).encode()).hexdigest(),argv=argv,cwd=str(cwd),env_allowlist={k:actual_env[k] for k in THREAD_ENV},M0_ENTERED=False,RDS_READ=False,ANALYSIS_COMPLETE=False)
        save(logs/'receipt.json',receipt)
        code=p.wait()
    save(logs/'exit.json',dict(receipt,stage='PROCESS_EXITED',exit_code=code))
    return code
def collect_identity(logs):
    """Receipt-owned PID, no hardcoded or guessed future PID."""
    logs=pathlib.Path(logs);receipt=json.loads((logs/'receipt.json').read_text(encoding='utf-8'))
    if not (logs/'exit.json').exists():
        tick=proc_start(receipt['pid'])
        return {'status':'RUNNING_SAME_IDENTITY' if tick is not None and tick==receipt['start_ticks'] else 'IDENTITY_UNCONFIRMED_DO_NOT_COLLECT'}
    ended=json.loads((logs/'exit.json').read_text(encoding='utf-8'))
    if not receipt_matches(receipt,ended):raise ValueError('PROCESS_IDENTITY_CONFLICT')
    return dict(status='EXIT_CONFIRMED',exit_code=ended['exit_code'],identity_token=ended['identity_token'])
def manifest_for(root,paths):
    root=pathlib.Path(root).resolve();result=[]
    for p in paths:
        p=pathlib.Path(p).resolve()
        rel=p.relative_to(root)
        result.append(dict(path=rel.as_posix(),bytes=p.stat().st_size,sha256=sha(p)))
    return result
def verify_manifest(root,manifest):
    root=pathlib.Path(root).resolve()
    for r in manifest:
        p=(root/r['path']).resolve()
        if not p.is_relative_to(root) or not p.is_file() or p.stat().st_size!=r['bytes'] or sha(p)!=r['sha256']:return False
    return True
def package_gate(mode,process,required,checks):
    # No file-less COMPLETE: output outcomes explicitly distinguish NA and not executed.
    bad=[x['id'] for x in required if x['status'] not in ('RESULT','VALID_NA','OMITTED_REDUNDANT') or (x['status']=='OMITTED_REDUNDANT' and not x.get('reason')) or (x['status']!='OMITTED_REDUNDANT' and not x.get('exists'))]
    if process['status']!='EXIT_CONFIRMED' or process['exit_code']!=0 or bad or not all(checks.values()):
        return dict(status='RETURN / INCOMPLETE_EVIDENCE',missing=bad,checks=checks,evidence_package_complete=False)
    return dict(status='SYNTHETIC_PACKAGE_COMPLETE' if mode=='synthetic' else 'EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW',evidence_package_complete=True,controller_pass=False)
def launch_authorized(authorization,contract,script,output):
    """Future candidate only. Current E2E authorization cannot satisfy these fields."""
    if authorization.get('science_allowed') is not True or authorization.get('status')!='CONTROLLER_AUTHORIZED_REAL_RESUME':raise PermissionError('REAL_SCIENCE_NOT_AUTHORIZED')
    output=pathlib.Path(output)
    if output.exists():raise FileExistsError('EXCLUSIVE_OUTPUT_REQUIRED')
    if contract['mode']!='default_Rscript' or contract['probe_passed'] is not True:raise ValueError('EXACT_ENVIRONMENT_PREFLIGHT_REQUIRED')
    # Must run on same host/cwd/binary/env as recorded read-only probe. No --vanilla.
    import socket
    if socket.gethostname()!=contract['host'] or str(pathlib.Path.cwd())!=contract['cwd']:raise ValueError('HOST_CWD_CONTRACT_CONFLICT')
    if sha(script)!=authorization['script_sha256']:raise ValueError('SCRIPT_HASH_CONFLICT')
    implementation=authorization.get('implementation_files',[])
    if not implementation:raise ValueError('REVIEWED_IMPLEMENTATION_MANIFEST_REQUIRED')
    for item in implementation:
        if sha(item['path'])!=item['sha256']:raise ValueError('IMPLEMENTATION_DEPENDENCY_HASH_CONFLICT')
    # A historical successful probe is not enough at the time of a future run.
    probe=subprocess.run(r_command(contract['binary'],contract['argv'][2]),cwd=contract['cwd'],env=dict(os.environ,**THREAD_ENV),capture_output=True,text=True)
    if probe.returncode!=0 or probe.stdout!=contract['stdout'] or probe.stderr!=contract['stderr']:raise ValueError('DEPENDENCY_VERSION_OR_LIBRARY_DRIFT')
    expr='source('+json.dumps(str(script))+',encoding="UTF-8")'
    # Guard environment comes from a separate future reviewed authorization only.
    return supervise(r_command(contract['binary'],expr),contract['cwd'],output/'logs',dict(THREAD_ENV,HUMAN_BIOLOGY_REAL_RUN_AUTHORIZED='CONTROLLER_AUTHORIZED',HUMAN_BIOLOGY_AUTHORIZED_OUTPUT_ROOT=str(output)))
