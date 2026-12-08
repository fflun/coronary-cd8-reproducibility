import os,sys,json,time,subprocess,resource
from pathlib import Path
from datetime import datetime,timezone
root=Path(__file__).resolve().parent;phase=sys.argv[1];work=root/phase;work.mkdir(exist_ok=False)
def now():return datetime.now(timezone.utc).isoformat()
def save(p,d):
    with (work/p).open('x') as f:json.dump(d,f,indent=2)
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','VECLIB_MAXIMUM_THREADS']:os.environ[k]='1'
cmd=['/usr/local/bin/Rscript',str(root/({'toy':'executor.R','science':'executor_science.R','recovery01':'recover.R','embedding':'embedding.R'}[phase])),phase]
with (work/'stdout.log').open('xb') as out,(work/'stderr.log').open('xb') as err:
    p=subprocess.Popen(cmd,cwd=work,stdout=out,stderr=err)
    save('start.json',dict(time=now(),pid=p.pid,supervisor_pid=os.getpid(),argv=cmd,internal_threads=1,RAM_limit_gib=24))
    peak=0;resource_stop=False
    while p.poll() is None:
        try:
            s=Path(f'/proc/{p.pid}/status').read_text();rss=next(int(l.split()[1])*1024 for l in s.splitlines() if l.startswith('VmRSS:'));peak=max(peak,rss)
            if rss>24*1024**3:p.terminate();resource_stop=True
        except (OSError,StopIteration):pass
        time.sleep(.5)
    code=p.wait()
save('exit.json',dict(time=now(),pid=p.pid,exit_code=code,peak_R_RSS_bytes=peak,child_os_peak_RSS=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss*1024,resource_stop=resource_stop))
