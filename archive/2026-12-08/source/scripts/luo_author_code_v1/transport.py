"""Adapt prior logged SSH transport; task-local stop flag and no silent job retry."""
import sys, subprocess, json, hashlib, time, datetime
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/LUO_AUTHOR_CODE_RUN_v1/run01'
SSH=['ssh','-vv','-p','8061','-o','BatchMode=yes','-o','ConnectionAttempts=1','-o','ConnectTimeout=12','-o','StrictHostKeyChecking=yes','-o','UpdateHostKeys=no','-o','ServerAliveInterval=20','-o','ServerAliveCountMax=2','t130627@biotrainee.cn','python3 -']
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def request(label,code,timeout=90):
    stop=RUN/'CONNECTION_STOP.json'
    if stop.exists():raise RuntimeError('STOP: connection budget exhausted')
    d=RUN/'logs'/label;d.mkdir(parents=True,exist_ok=False)
    for attempt in (1,2):
        start=now();t=time.monotonic();timed=False
        try:
            p=subprocess.run(SSH,input=code.encode(),capture_output=True,timeout=timeout)
            out,err,rc=p.stdout,p.stderr,p.returncode
        except subprocess.TimeoutExpired as e:
            out,err,rc=e.stdout or b'',e.stderr or b'',None;timed=True
        (d/f'{attempt}_stdout.log').write_bytes(out);(d/f'{attempt}_stderr.log').write_bytes(err)
        es=err.decode(errors='replace');remote='Sending command:' in es
        receipt=dict(start=start,end=now(),elapsed=time.monotonic()-t,exit_code=rc,timeout=timed,target='biotrainee.cn:8061',command='SSH python3 stdin',payload_sha256=hashlib.sha256(code.encode()).hexdigest(),stage='REMOTE_EXEC' if remote else 'PRE_REMOTE')
        (d/f'{attempt}_receipt.json').write_text(json.dumps(receipt,indent=2))
        print(label,attempt,rc,flush=True)
        if rc==0:return out
        # Windows OpenSSH may crash during cleanup AFTER receiving remote exit 0.
        # Accept only a complete JSON response plus the explicit remote exit receipt;
        # retain the nonzero local exit and never replay the remote command.
        if rc==3221226356 and 'debug1: Exit status 0' in es:
            try:json.loads(out.decode())
            except (ValueError,UnicodeError):pass
            else:
                receipt.update(stage='REMOTE_EXIT0_CLIENT_CLEANUP_FAILURE',remote_exit_code=0,complete_JSON=True,replayed=False)
                (d/f'{attempt}_receipt.json').write_text(json.dumps(receipt,indent=2))
                return out
        hard=any(x in es for x in ['Permission denied','HOST IDENTIFICATION HAS CHANGED','Host key verification failed','HOST_CONFLICT','UID_CONFLICT'])
        transient=timed or any(x in es.lower() for x in ['connection closed','connection reset','timed out','maxstartups'])
        # If command may have started, stop to reconcile its receipt, never replay automatically.
        if hard or attempt==2 or remote or not transient or rc not in (None,255):
            if hard or transient:stop.write_text(json.dumps(receipt,indent=2))
            raise RuntimeError(f'STOP {label}; see {d}; no job restart')
        print('Transient pre-exec failure; wait 60 seconds for the sole retry',flush=True)
        time.sleep(60)
if __name__=='__main__':
    label,path=sys.argv[1:3]
    out=request(label,Path(path).read_text(encoding='utf-8'),int(sys.argv[3]) if len(sys.argv)>3 else 90)
    print(out.decode(errors='replace'))
