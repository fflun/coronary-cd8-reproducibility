from pathlib import Path
import os,json,subprocess,resource,sys
from concurrent.futures import ThreadPoolExecutor
d=Path.cwd()
cores=sorted(os.sched_getaffinity(0))
def run(arm,cpus):
    a=d if arm=='preflight' else d/arm
    if a!=d:
        a.mkdir()
        for n in ['task_library','resolved_config.json','pipeline.R','arm.R','environment_install_current.json']:(a/n).symlink_to(d/n)
    env=dict(os.environ,OPENBLAS_NUM_THREADS='4',OMP_NUM_THREADS='4',MKL_NUM_THREADS='4',NUMBA_NUM_THREADS='1')
    # taskset + prlimit avoid use of preexec_fn in a multithreaded supervisor.
    cmd=['taskset','-c',','.join(map(str,cpus)),'prlimit','--as='+str(24*1024**3),'/usr/local/bin/Rscript','arm.R',arm]
    with (a/'run.log').open('x') as log:rc=subprocess.call(cmd,cwd=a,env=env,stdout=log,stderr=subprocess.STDOUT)
    (a/'exit.json').write_text(json.dumps(dict(rc=rc,cores=cpus)))
    return rc
if run('preflight',cores[:4])==0:
    with ThreadPoolExecutor(2) as pool:
        results=list(pool.map(run,['balanced','automatic'],[cores[:4],cores[4:8]]))
    (d/'finished.json').write_text(json.dumps(results))
