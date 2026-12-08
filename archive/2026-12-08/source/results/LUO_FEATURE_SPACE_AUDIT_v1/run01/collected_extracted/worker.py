from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import os,sys,json,subprocess,time
d=Path.cwd();phase=sys.argv[1];cores=sorted(os.sched_getaffinity(0))
env=dict(os.environ,R_LIBS_USER='/home/data/t130627/R_libs',OMP_NUM_THREADS='4',OPENBLAS_NUM_THREADS='4',MKL_NUM_THREADS='4',NUMBA_NUM_THREADS='1')
def run(name,cpus,gb):
    start=time.time()
    cmd=['taskset','-c',','.join(map(str,cpus)),'prlimit','--as='+str(gb*1024**3),'/usr/local/bin/Rscript',str(d/'pipeline.R'),name,str(d)]
    with (d/(name+'.log')).open('x') as f:
        rc=subprocess.call(cmd,cwd=d,env=env,stdout=f,stderr=subprocess.STDOUT)
    rec=dict(phase=name,exit_code=rc,seconds=time.time()-start,cpu=cpus,memory_GiB=gb)
    (d/(name+'_exit.json')).write_text(json.dumps(rec,indent=2))
    if rc:raise RuntimeError(str(rec))
    return rec
if phase=='preflight': run(phase,cores[:4],24)
elif phase=='extract':run(phase,cores[:4],96)
elif phase=='fits':
    assert json.loads((d/'extract_done.json').read_text())['counts_exact']
    with ThreadPoolExecutor(2) as pool:
        out=list(pool.map(lambda t:run(*t),[('COMMON',cores[:4],24),('FULL',cores[4:8],32)]))
    (d/'fits_complete.json').write_text(json.dumps(out,indent=2))
else:raise ValueError(phase)
