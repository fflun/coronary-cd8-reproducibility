"""Recover existing output only. No R invocation/deserialization. One authenticated session."""
from pathlib import Path
import os,json,datetime,time,hashlib,sys,traceback,csv,io,tarfile,base64,resource
RUN=Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_ADT_EXACT127_INPUT_01_v1/run02')
REC=RUN.parent/'delivery_recovery02'
SRC=Path('/home/data/t130627/coronary_Tcell/GSE314596_CD8_purified.rds')
resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def emit(x):print(json.dumps(x),flush=True)
def digest(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()
def files():
    out=[]
    assert RUN.resolve()==RUN and not RUN.is_symlink()
    for p in sorted(RUN.rglob('*')):
        assert not p.is_symlink(),'SYMLINK_CONFLICT'
        if p.is_file():
            assert p.resolve().is_relative_to(RUN) and p.suffix.lower()!='.rds','SCOPE_CONFLICT'
            assert p.relative_to(RUN).parts[0] in ('inputs','tables','logs'),'SCOPE_CONFLICT'
            out.append(p)
    return out
def snapshot():return [dict(path=str(p.relative_to(RUN)),bytes=p.stat().st_size,mtime_ns=p.stat().st_mtime_ns) for p in files()]
def processes():
    matches=[];gaps=[]
    for d in Path('/proc').iterdir():
        if not d.name.isdigit() or int(d.name)==os.getpid():continue
        try:
            relevant=False;cmd=''
            if d.stat().st_uid!=os.getuid():continue
            cmd=(d/'cmdline').read_bytes().replace(b'\0',b' ').decode(errors='replace')
            relevant=str(RUN) in cmd or 'HUMAN_ADT_EXACT127_INPUT_01_run02_supervisor_v1.py' in cmd
            writers=[]
            for fd in (d/'fd').iterdir():
                try:
                    target=os.readlink(fd)
                    if target.startswith(str(RUN)+'/'):
                        info=(d/'fdinfo'/fd.name).read_text()
                        flag=int(next(x.split()[1] for x in info.splitlines() if x.startswith('flags:')),8)
                        if flag & 3: writers.append(target)
                except FileNotFoundError:pass
            if relevant or writers:matches.append(dict(pid=int(d.name),command=cmd,stat=(d/'stat').read_text(),writers=writers))
        except FileNotFoundError:pass
        except PermissionError:
            if locals().get('relevant',False):matches.append(dict(pid=int(d.name),confirmed_same_run=True,writer='UNKNOWN_PERMISSION'))
            else:gaps.append(dict(pid=int(d.name),status='PERMISSION_LIMITATION',command_scope='UNKNOWN' if not locals().get('cmd','') else 'NOT_CONFIRMED_SAME_RUN'))
    return dict(matches=matches,same_uid_permission_gaps=gaps,utc=now())
def write_once(name,obj):
    p=REC/name;b=(json.dumps(obj,indent=2)+'\n').encode()
    if p.exists():assert p.read_bytes()==b,'RECOVERY_EXISTING_DIFFERENT'
    else:
        with p.open('xb') as f:f.write(b)
def main():
    emit(dict(type='start',utc=now(),hostname=os.uname().nodename,new_readRDS_calls=0))
    assert os.uname().nodename=='staru06-server','HOST_CONFLICT'
    originals=files();receipts={}
    for p in originals:
        if p.parent==RUN/'logs' and p.suffix in ('.json','.log','.txt'):
            assert p.stat().st_size<20*1024**2,'OVERSIZE_LOG'
            data=p.read_bytes()
            emit(dict(type='original_log',path=str(p.relative_to(RUN)),bytes=len(data),sha256=hashlib.sha256(data).hexdigest(),data=base64.b64encode(data).decode()))
            if p.suffix=='.json':receipts[p.name]=json.loads(data)
    ps=processes();emit(dict(type='process_check',**ps))
    if ps['matches']:
        emit(dict(type='terminal',status='RUNNING / SAME JOB NOT RESTARTED'));return
    original_pid_state={str(pid):Path('/proc',str(pid)).exists() for pid in [662968,662970]}
    assert not any(original_pid_state.values()),'ORIGINAL_PID_STILL_PRESENT_UNRESOLVED'
    assert 'extraction_complete.json' in receipts and 'R_error.json' not in receipts,'R_COMPLETION_CONFLICT'
    lock=json.loads((RUN/'inputs/implementation_lock.json').read_text())
    for a in lock:
        p=RUN/a['remote'];assert p.resolve().is_relative_to(RUN)
        assert p.stat().st_size==a['bytes'] and digest(p)==a['sha256'],'IMPLEMENTATION_HASH_CONFLICT'
    before=snapshot();t=time.monotonic();time.sleep(2);after=snapshot();interval=time.monotonic()-t
    ps2=processes();assert before==after and not ps2['matches'] ,'WRITER_OR_FILE_INSTABILITY'
    parsed=[]
    for p in originals:
        if p.suffix=='.csv':
            with p.open(newline='') as f:
                reader=csv.reader(f);header=next(reader);n=0
                for row in reader:
                    assert len(row)==len(header),'CSV_FIELD_CONFLICT';n+=1
            parsed.append(dict(path=str(p.relative_to(RUN)),rows=n,columns=len(header)))
        elif p.suffix=='.json':json.loads(p.read_text())
    st=SRC.stat();md=hashlib.md5();sh=hashlib.sha256()
    with SRC.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):md.update(b);sh.update(b)
    assert (st.st_size,st.st_mtime_ns)==(SRC.stat().st_size,SRC.stat().st_mtime_ns),'SOURCE_CHANGED_DURING_HASH'
    assert st.st_size==619846545 and md.hexdigest()=='c50a5dab489cba5480310782128843c5' and sh.hexdigest()=='5926ffed7450df0473e6c802c5ed9b85896ab01a728934171bd9ce557396c300','SOURCE_HASH_CONFLICT'
    manifest=[dict(**a,sha256=digest(RUN/a['path'])) for a in after]
    assert after==snapshot(),'FILES_CHANGED_DURING_RECOVERY'
    REC.mkdir(exist_ok=True);assert not REC.is_symlink()
    receipt=dict(writer_evidence_scope='Known run processes plus original PID absence; consistent read-only snapshot; NOT whole-system writer exclusion',permission_limitations=ps['same_uid_permission_gaps']+ps2['same_uid_permission_gaps'],original_pid_state=original_pid_state,original_exit_code=receipts.get('exit_receipt.json',{}).get('exit_code','UNKNOWN'),recovery_observed_utc=now(),evidence_of_R_completion=receipts['extraction_complete.json'],original_readRDS_calls=receipts['read_started.json']['readRDS_calls'],new_readRDS_calls=0,protein_comparisons=0,process_checks=[ps,ps2],snapshot_interval_monotonic=interval,original_snapshot=after,parsed=parsed,source_post=dict(status='POST_OBSERVED_AT_RECOVERY',path=str(SRC),bytes=st.st_size,mtime_ns=st.st_mtime_ns,md5=md.hexdigest(),sha256=sh.hexdigest()),supervisor_error_evidence='original/logs/supervisor_stderr.log',resource=dict(workers=1,threads=1,RLIMIT_AS_bytes=2*1024**3,CPU_hard_limit=False))
    if (REC/'recovery_receipt.json').exists():
        old=json.loads((REC/'recovery_receipt.json').read_text());assert old['original_snapshot']==after and old['source_post']['sha256']==sh.hexdigest(),'RECOVERY_RECEIPT_CONFLICT'
    else:write_once('recovery_receipt.json',receipt)
    write_once('original_manifest.json',manifest)
    b=io.BytesIO()
    with tarfile.open(fileobj=b,mode='w:gz') as tar:
        for p in originals:tar.add(p,arcname='original/'+str(p.relative_to(RUN)),recursive=False)
        for name in ['recovery_receipt.json','original_manifest.json']:tar.add(REC/name,arcname='recovery/'+name,recursive=False)
    assert after==snapshot(),'FILES_CHANGED_DURING_PACK'
    assert all(digest(RUN/a['path'])==a['sha256'] for a in manifest),'HASH_CHANGED_DURING_PACK'
    payload=b.getvalue();emit(dict(type='archive_start',bytes=len(payload),sha256=hashlib.sha256(payload).hexdigest()))
    for i in range(0,len(payload),512*1024):emit(dict(type='archive_chunk',offset=i,data=base64.b64encode(payload[i:i+512*1024]).decode()))
    emit(dict(type='terminal',status='COLLECTED_FOR_LOCAL_QA',utc=now(),original_files=len(originals),archive_sha256=hashlib.sha256(payload).hexdigest()))
try:main()
except Exception as e:
    emit(dict(type='terminal',status='RETURN / SPECIFIC INPUT-IMPLEMENTATION CONFLICT',error=str(e),traceback=traceback.format_exc()));sys.exit(2)
