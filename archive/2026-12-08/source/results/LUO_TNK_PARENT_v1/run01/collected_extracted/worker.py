"""One supervisor, bounded phases, never automatically retries scientific phases."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import subprocess,os,json,sys,shutil,time
d=Path.cwd();cores=sorted(os.sched_getaffinity(0));env=dict(os.environ,R_LIBS_USER='/home/data/t130627/R_libs',OPENBLAS_NUM_THREADS='4',OMP_NUM_THREADS='4',MKL_NUM_THREADS='4',NUMBA_NUM_THREADS='1')
def run(phase,cpus,gb,cwd=d):
    cmd=['taskset','-c',','.join(map(str,cpus)),'prlimit','--as='+str(gb*1024**3),'/usr/local/bin/Rscript',str(d/'pipeline.R'),phase,str(cwd)]
    start=time.time()
    with (cwd/(phase+'.log')).open('x') as log:
        rc=subprocess.call(cmd,cwd=cwd,env=env,stdout=log,stderr=subprocess.STDOUT)
    (cwd/(phase+'_exit.json')).write_text(json.dumps(dict(rc=rc,seconds=time.time()-start,cpu=cpus,memory_GiB=gb)))
    if rc:raise RuntimeError(f'{phase} failed {rc}; no retry')
    return rc
if sys.argv[1]=='preflight':
    p=d/'preflight01';p.mkdir()
    for f in ['pipeline.R','config.json']:(p/f).symlink_to(d/f)
    run('preflight',cores[:4],32,p)
    shutil.copy2(p/'preflight.json',d/'preflight.json')
elif sys.argv[1]=='science':
    assert json.loads((d/'preflight.json').read_text())['status']=='PREFLIGHT_PASS'
    assert int(next(l for l in Path('/proc/meminfo').read_text().splitlines() if l.startswith('MemAvailable:')).split()[1])>100*1024**2
    run('extract',cores[:8],96)
    with ThreadPoolExecutor(2) as pool:
        results=list(pool.map(lambda pair:run(pair[0],pair[1],32),[('human',cores[:4]),('mouse',cores[4:8])]))
    (d/'science_finished.json').write_text(json.dumps(dict(status='TWO_ARMS_COMPLETE',results=results)))
else:raise ValueError('unknown mode')
