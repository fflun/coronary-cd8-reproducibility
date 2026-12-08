import os,json,subprocess,time,resource
from pathlib import Path
w=Path(__file__).resolve().parent
root=w.parent
env=os.environ.copy();env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
resource.setrlimit(resource.RLIMIT_AS,(8*1024**3,8*1024**3))
cmd=['/usr/local/bin/Rscript','--vanilla',str(root/'code/g314596_ab_rna01.R'),str(root),w.name]
(w/'start.json').write_text(json.dumps(dict(time=time.time(),cmd=cmd)))
with (w/'stdout.txt').open('wb') as o,(w/'stderr.txt').open('wb') as e:
 p=subprocess.Popen(cmd,env=env,stdout=o,stderr=e,cwd=root)
 (w/'pid.json').write_text(json.dumps(dict(pid=p.pid)))
 rc=p.wait()
r=resource.getrusage(resource.RUSAGE_CHILDREN)
(w/'exit.json').write_text(json.dumps(dict(exit=rc,time=time.time(),maxrss_kB=r.ru_maxrss,user_seconds=r.ru_utime,system_seconds=r.ru_stime)))
