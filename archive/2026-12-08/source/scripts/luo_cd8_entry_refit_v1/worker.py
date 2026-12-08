import os,resource,subprocess,json,time
from pathlib import Path
d=Path.cwd()
resource.setrlimit(resource.RLIMIT_AS,(24*1024**3,24*1024**3))
os.sched_setaffinity(0,sorted(os.sched_getaffinity(0))[:4])
os.environ.update(OPENBLAS_NUM_THREADS='4',MKL_NUM_THREADS='4',OMP_NUM_THREADS='4',NUMBA_NUM_THREADS='1')
phases=[('preflight',['/usr/local/bin/Rscript','pipeline.R','preflight',str(d)]),('adapter_preflight',['/usr/local/bin/Rscript','runner.R','preflight',str(d)]),('compute',['/usr/local/bin/Rscript','runner.R','compute',str(d)])]
for name,cmd in phases:
    start=time.time()
    with open(name+'.log','x') as log:rc=subprocess.call(cmd,stdout=log,stderr=subprocess.STDOUT)
    (d/(name+'_exit.json')).write_text(json.dumps(dict(rc=rc,seconds=time.time()-start,cores=sorted(os.sched_getaffinity(0)),memory_GiB=24)))
    if rc:raise SystemExit(rc)
(d/'worker_finished.json').write_text(json.dumps(dict(complete=True,time=time.time())))
