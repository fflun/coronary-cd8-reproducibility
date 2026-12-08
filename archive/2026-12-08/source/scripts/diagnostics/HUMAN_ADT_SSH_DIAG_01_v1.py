"""Single attempt; logs are exclusive-create. No retries or old transport imports."""
from pathlib import Path
import subprocess,datetime,time,json,hashlib,csv,base64,io,tarfile
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'reports/diagnostics/2026-09-10_adt_ssh_diag01'
TASK=ROOT/'reports/tasks/HUMAN-ADT-SSH-DIAG-01_executor_task_v1.md'
PAY=Path(__file__).with_name('HUMAN_ADT_SSH_DIAG_01_remote_v1.py')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(n,x):
    with (OUT/n).open('x',encoding='utf-8') as f:json.dump(x,f,ensure_ascii=False,indent=2)
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
assert sha(TASK)=='ce144477fed91fa81aee18f4e47d37b07f20cc8d7798fb9936f078595fb1bedb'
compile(PAY.read_text(encoding='utf-8'),str(PAY),'exec')
OUT.mkdir(exist_ok=False)
run=ROOT/'results/HUMAN_ADT_EXACT127_INPUT_01_v1/run02'
protected=[ROOT/'STATUS.md',ROOT/'AGENTS.md',TASK,*sorted((ROOT/'scripts/atlas').glob('HUMAN_ADT_EXACT127_INPUT_01_run02*.py')),*sorted((run/'logs').glob('*'))]
protected=[p for p in protected if p.is_file()]
pre=[dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)) for p in protected]
save('input_pre.json',pre)
rows=[]
for p in sorted((run/'logs').glob('*receipt.json')):
    a=json.loads(p.read_text(encoding='utf-8-sig'));start=a.get('start','UNKNOWN');end=a.get('end','UNKNOWN');ex=a.get('exit_code','UNKNOWN')
    elapsed=(datetime.datetime.fromisoformat(end)-datetime.datetime.fromisoformat(start)).total_seconds() if start!='UNKNOWN' and end!='UNKNOWN' else 'UNKNOWN'
    rows.append(dict(event=p.stem,start=start,end=end,elapsed=elapsed,ssh_exit=ex,wrapper_exit=1 if 'status02' in p.name or 'collection_recovery_status' in p.name else 'UNKNOWN',last_layer='REMOTE_EXEC' if ex in [0,1] else 'UNKNOWN_NO_VERBOSE',receipt=str(p),argv_source='transport_v1.py SSH + driver_v1.py request; distinct subprocess per request'))
with (OUT/'timeline.csv').open('x',newline='',encoding='utf-8') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
argv=['ssh','-vvv','-p','8061','-o','BatchMode=yes','-o','ConnectionAttempts=1','-o','ConnectTimeout=12','-o','StrictHostKeyChecking=yes','-o','UpdateHostKeys=no','t130627@biotrainee.cn','python3 -']
start=now();tick=time.monotonic();timed=False
try:
    p=subprocess.run(argv,input=PAY.read_bytes(),capture_output=True,timeout=180);so,se,code=p.stdout,p.stderr,p.returncode
except subprocess.TimeoutExpired as e:so,se,code=e.stdout or b'',e.stderr or b'',None;timed=True
(OUT/'stdout').write_bytes(so);(OUT/'stderr_vvv').write_bytes(se)
save('probe_receipt.json',dict(start=start,end=now(),elapsed_monotonic=time.monotonic()-tick,argv=argv,ssh_exit=code,timeout=timed,attempts=1,payload_sha256=sha(PAY),RDS_reads=0))
frames=[]
for line in so.splitlines():
    try:frames.append(json.loads(line))
    except Exception:pass
for a in frames:
    if a.get('type')=='collection':
        b=base64.b64decode(a['data']);assert len(b)==a['bytes'] and hashlib.sha256(b).hexdigest()==a['sha256']
        dest=run/'diag01_collected_evidence';dest.mkdir(exist_ok=False)
        with tarfile.open(fileobj=io.BytesIO(b),mode='r:gz') as t:
            for m in t.getmembers():
                target=dest/m.name;assert m.isfile() and target.resolve().is_relative_to(dest.resolve())
                target.parent.mkdir(parents=True,exist_ok=True)
                with target.open('xb') as f:f.write(t.extractfile(m).read())
        save('collection_receipt.json',{k:v for k,v in a.items() if k!='data'})
post=[dict(path=a['path'],bytes=Path(a['path']).stat().st_size,sha256=sha(Path(a['path']))) for a in pre]
save('input_post.json',post);assert pre==post
save('frame_summary.json',[{k:v for k,v in a.items() if k!='data'} for a in frames])
print(json.dumps(dict(ssh_exit=code,timeout=timed,frames=[a.get('type') for a in frames],status=next((a['status'] for a in frames if a.get('type')=='job'),'UNKNOWN'),preservation=len(pre))))
