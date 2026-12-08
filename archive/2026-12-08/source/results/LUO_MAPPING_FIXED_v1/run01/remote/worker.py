from pathlib import Path
import os,json,subprocess,time
d=Path.cwd();cores=sorted(os.sched_getaffinity(0))[:4]
env=dict(os.environ,R_LIBS_USER='/home/data/t130627/R_libs',OMP_NUM_THREADS='4',OPENBLAS_NUM_THREADS='4',MKL_NUM_THREADS='4',NUMBA_NUM_THREADS='1')
for phase in ['preflight','fit']:
 start=time.time()
 cmd=['taskset','-c',','.join(map(str,cores)),'prlimit','--as='+str(32*1024**3),'/usr/local/bin/Rscript',str(d/'pipeline.R'),phase,str(d)]
 with (d/(phase+'.log')).open('x') as f:rc=subprocess.call(cmd,cwd=d,env=env,stdout=f,stderr=subprocess.STDOUT)
 (d/(phase+'_exit.json')).write_text(json.dumps(dict(phase=phase,exit_code=rc,seconds=time.time()-start,cpu=cores,memory_GiB=32),indent=2))
 if rc:raise RuntimeError('STOP '+phase)
(d/'complete.json').write_text(json.dumps({'status':'COMPLETE'}))
