"""Persistent bounded attempt ledger, one SSH process per attempt, no science reruns."""
from pathlib import Path
import json,hashlib,subprocess,time,datetime,sys,base64,tarfile,io
ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/HUMAN_ADT_EXACT127_INPUT_01_v1/run02/delivery_recovery02'
OUT=BASE/'writer_scope_v2'
DEADLINE=datetime.datetime(2026,9,10,14,13,11,tzinfo=datetime.timezone.utc)
assert hashlib.sha256((ROOT/'reports/tasks/HUMAN-ADT-EXACT127-INPUT-01_delivery_recovery02_writer_scope_correction_v1.md').read_bytes()).hexdigest()=='d4266db0e389eef2b7cd94040b8462e9e973865db6a333ee32263227c7725463'
assert (BASE/'transport/attempt01/receipt.json').exists()
def remaining():return (DEADLINE-datetime.datetime.now(datetime.timezone.utc)).total_seconds()
PAY=Path(__file__).with_name('HUMAN_ADT_EXACT127_INPUT_01_delivery_recovery02_remote_v2.py')
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,obj):
    b=(json.dumps(obj,indent=2)+'\n').encode()
    if p.exists():assert p.read_bytes()==b,'EXISTING_FILE_CONFLICT'
    else:
        p.parent.mkdir(parents=True,exist_ok=True)
        with p.open('xb') as f:f.write(b)
freeze=json.loads((ROOT/'results/tables/HUMAN-ADT-EXACT127-INPUT-01_delivery_recovery02_task_freeze_v1.json').read_text())
for key in ['taskbook','connection_protocol']:
    a=freeze[key];p=ROOT/a['path'];assert p.stat().st_size==a['bytes'] and sha(p)==a['sha256']
compile(PAY.read_text(encoding='utf-8'),str(PAY),'exec')
assert not OUT.exists(),'Existing cycle: do not reset attempt budget; inspect ledger'
OUT.mkdir();(OUT/'transport').mkdir()
protected={}
old=json.loads((ROOT/'results/tables/HUMAN-ADT-EXACT127-INPUT-01_run02_freeze_v1.json').read_text())
for a in old['inputs']:
    p=ROOT/a['path'];assert p.stat().st_size==a['bytes'] and sha(p)==a['sha256'];protected[str(p)]=a
for pattern in ['reports/HUMAN-ADT-*.md','scripts/atlas/HUMAN_ADT_EXACT127_INPUT_01_run02*','results/HUMAN_ADT_EXACT127_INPUT_01_v1/run02/logs/*','results/HUMAN_ADT_EXACT127_INPUT_01_v1/run02/inputs/*']:
    for p in ROOT.glob(pattern):
        if p.is_file():protected[str(p)]=dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p))
for p in [ROOT/'STATUS.md',ROOT/'AGENTS.md',ROOT/ freeze['taskbook']['path'],ROOT/freeze['connection_protocol']['path'],ROOT/'results/tables/HUMAN-ADT-EXACT127-INPUT-01_delivery_recovery02_task_freeze_v1.json']:
    protected[str(p)]=dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p))
save(OUT/'input_pre.json',list(protected.values()))
save(OUT/'implementation_lock.json',[dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)) for p in [Path(__file__).resolve(),PAY]])
argv=['ssh','-vvv','-p','8061','-o','BatchMode=yes','-o','ConnectionAttempts=1','-o','ConnectTimeout=12','-o','StrictHostKeyChecking=yes','-o','UpdateHostKeys=no','t130627@biotrainee.cn','python3 -']
cycle=time.monotonic();save(OUT/'cycle_start.json',dict(utc=now(),inherited_original_cycle=str(BASE/'cycle_start.json'),deadline_utc=DEADLINE.isoformat(),already_used_attempts=1,max_attempts=3,total_seconds=900,per_attempt_seconds=180,resource='1 SSH/network worker; remote 2GiB RLIMIT_AS; local target 2GiB not hard limited'))
terminal='HOLD / CONNECTION BUDGET EXHAUSTED'
for attempt in range(2,4):
    assert remaining()>180,'ORIGINAL_CYCLE_BUDGET_INSUFFICIENT'
    d=OUT/'transport'/f'attempt{attempt:02}';d.mkdir();start=now();tick=time.monotonic();timeout=False
    save(d/'started.json',dict(start=start,argv=argv,payload_sha256=sha(PAY)))
    with (d/'stdout').open('xb') as so,(d/'stderr_vvv').open('xb') as se:
        try:p=subprocess.run(argv,input=PAY.read_bytes(),stdout=so,stderr=se,timeout=min(180,remaining()));code=p.returncode
        except subprocess.TimeoutExpired:code=None;timeout=True
    elapsed=time.monotonic()-tick
    receipt=dict(start=start,end=now(),elapsed_monotonic=elapsed,ssh_exit=code,wrapper_exit=0 if code==0 else 1,timeout=timeout,argv=argv)
    save(d/'receipt.json',receipt)
    frames=[];archive=bytearray();archive_meta=None
    with (d/'stdout').open('rb') as f:
        for line in f:
            try:a=json.loads(line)
            except Exception:continue
            if a['type']=='archive_start':archive_meta=a
            elif a['type']=='archive_chunk':assert len(archive)==a['offset'];archive.extend(base64.b64decode(a['data']))
            elif a['type']=='original_log':
                p=OUT/'early_logs'/a['path'];b=base64.b64decode(a['data']);assert hashlib.sha256(b).hexdigest()==a['sha256']
                assert p.resolve().is_relative_to((OUT/'early_logs').resolve())
                p.parent.mkdir(parents=True,exist_ok=True)
                if p.exists():assert p.read_bytes()==b
                else:
                    with p.open('xb') as dest:dest.write(b)
                frames.append({k:v for k,v in a.items() if k!='data'})
            else:frames.append(a)
    save(d/'frames.json',frames)
    endframe=next((a for a in reversed(frames) if a['type']=='terminal'),None)
    if code==0 and endframe:
        terminal=endframe['status']
        if terminal=='COLLECTED_FOR_LOCAL_QA':
            assert archive_meta and len(archive)==archive_meta['bytes'] and hashlib.sha256(archive).hexdigest()==archive_meta['sha256']==endframe['archive_sha256']
            dest=OUT/'collected';dest.mkdir()
            with tarfile.open(fileobj=io.BytesIO(archive),mode='r:gz') as tar:
                seen=set()
                for m in tar.getmembers():
                    p=dest/m.name;assert m.isfile() and p.resolve().is_relative_to(dest.resolve()) and m.name not in seen
                    seen.add(m.name);p.parent.mkdir(parents=True,exist_ok=True)
                    with p.open('xb') as f:f.write(tar.extractfile(m).read())
            manifest=json.loads((dest/'recovery/original_manifest.json').read_text())
            for a in manifest:
                p=dest/'original'/a['path'];assert p.stat().st_size==a['bytes'] and sha(p)==a['sha256']
            save(OUT/'collection_receipt.json',dict(archive=archive_meta,original_files_verified=len(manifest),new_readRDS_calls=0,protein_comparisons=0,ssh_attempts=attempt))
        break
    if endframe or code not in (255,None):terminal='RETURN / SPECIFIC INPUT-IMPLEMENTATION CONFLICT';break
    stderr=(d/'stderr_vvv').read_text(errors='replace')
    hard=any(s in stderr for s in ['REMOTE HOST IDENTIFICATION HAS CHANGED','Host key verification failed','Permission denied (','Could not resolve hostname'])
    transient=timeout or any(s in stderr for s in ['Connection closed','Connection reset','Connection timed out','Operation timed out','Exceeded MaxStartups'])
    if hard or not transient:terminal='RETURN / SPECIFIC INPUT-IMPLEMENTATION CONFLICT';break
    if attempt<3:
        delay=[60,180][attempt-1];wait=time.monotonic();ws=now()
        if remaining()<delay+180:break
        time.sleep(delay)
        save(d/'backoff.json',dict(start=ws,end=now(),planned_seconds=delay,elapsed_monotonic=time.monotonic()-wait))
save(OUT/'transport_terminal.json',dict(status=terminal,utc=now(),elapsed=time.monotonic()-cycle))
post=[]
for a in protected.values():
    p=ROOT/a['path'];post.append(dict(path=a['path'],bytes=p.stat().st_size,sha256=sha(p),unchanged=p.stat().st_size==a['bytes'] and sha(p)==a['sha256']))
save(OUT/'input_post_transport.json',post);assert all(a['unchanged'] for a in post)
print(json.dumps(dict(status=terminal,attempts=attempt,preserved=len(post))))
