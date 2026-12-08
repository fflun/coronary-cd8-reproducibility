"""One-session read-only diagnostic; never deserialize scientific objects."""
import pathlib, subprocess, datetime, socket, json, hashlib, io, tarfile, base64
R=pathlib.Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_ADT_EXACT127_INPUT_01_v1/run02')
def emit(x): print(json.dumps(x),flush=True)
def command(argv):
    try:
        p=subprocess.run(argv,capture_output=True,text=True,timeout=6)
        return p.returncode,p.stdout,p.stderr[:800]
    except Exception as e:return None,'',str(e)
emit(dict(type='marker',utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),hostname=socket.gethostname(),RDS_reads=0))
c,o,e=command(['/usr/sbin/sshd','-T'])
emit(dict(type='sshd_limits',exit=c,lines=[x for x in o.splitlines() if x.split(' ')[0].lower() in ['maxstartups','persourcemaxstartups','maxsessions','logingracetime']],stderr=e,scope='target sshd, not external forwarding entry'))
for start,end in [('2026-09-10 13:21:14 UTC','2026-09-10 13:25:14 UTC'),('2026-09-10 13:25:43 UTC','2026-09-10 13:29:43 UTC'),('2 minutes ago','now')]:
    c,o,e=command(['journalctl','--utc','--since',start,'--until',end,'-u','ssh.service','--no-pager','-o','short-iso'])
    emit(dict(type='filtered_journal',start=start,end=end,exit=c,lines=[x for x in o.splitlines() if 't130627' in x][:40],stderr=e,absence_does_not_exclude=True))
receipts={}
for name in ['launch_receipt.json','read_started.json','read_finished.json','R_error.json','extraction_complete.json','exit_receipt.json','supervisor_done.json','source_live_post.json']:
    p=R/'logs'/name
    if p.exists():
        assert not p.is_symlink() and p.stat().st_size<200000
        receipts[name]=json.loads(p.read_text())
processes=[]
for pid,needle in [(662968,'HUMAN_ADT_EXACT127_INPUT_01_run02_supervisor_v1.py'),(662970,'run02/inputs/extract_v1.R')]:
    p=pathlib.Path('/proc')/str(pid)
    try:
        cmd=(p/'cmdline').read_bytes().replace(b'\0',b' ').decode(errors='replace')
        matches=needle in cmd
        processes.append(dict(pid=pid,present=True,identity_matches=matches,stat=(p/'stat').read_text() if matches else None,status=[x for x in (p/'status').read_text().splitlines() if x.startswith(('State:','VmRSS:'))] if matches else []))
    except FileNotFoundError: processes.append(dict(pid=pid,present=False,identity_matches=False))
running=any(x['identity_matches'] for x in processes)
done=receipts.get('supervisor_done.json',{})
status='RUNNING' if running else ('EXITED_SUCCESS_NOT_YET_ACCEPTED' if done.get('exit_code')==0 else 'EXITED_ERROR' if 'exit_code' in done else 'UNKNOWN')
emit(dict(type='job',status=status,receipts=receipts,processes=processes))
if not running and done and 'exit_receipt.json' in receipts:
    assert done['exit_code']==receipts['exit_receipt.json']['exit_code']
    files=[]
    for p in sorted(R.rglob('*')):
        assert not p.is_symlink(),str(p)
        if p.is_file():
            assert p.resolve().is_relative_to(R.resolve()) and p.suffix.lower()!='.rds'
            files.append(p)
    manifest=json.loads((R/'logs/remote_manifest.json').read_text())
    for a in manifest:
        p=R/a['path'];assert p.resolve().is_relative_to(R.resolve())
        assert p.stat().st_size==a['bytes'] and hashlib.sha256(p.read_bytes()).hexdigest()==a['sha256']
    before={str(p):[p.stat().st_size,p.stat().st_mtime_ns] for p in files}
    b=io.BytesIO()
    with tarfile.open(fileobj=b,mode='w:gz') as t:
        for p in files:t.add(p,arcname=str(p.relative_to(R)),recursive=False)
    assert before=={str(p):[p.stat().st_size,p.stat().st_mtime_ns] for p in files}
    data=b.getvalue()
    emit(dict(type='collection',sha256=hashlib.sha256(data).hexdigest(),bytes=len(data),data=base64.b64encode(data).decode(),files=len(files)))
