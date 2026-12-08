from pathlib import Path
import os,subprocess,json,time,resource
d=Path.cwd();os.sched_setaffinity(0,sorted(os.sched_getaffinity(0))[:4]);env=dict(os.environ,OMP_NUM_THREADS='4',OPENBLAS_NUM_THREADS='4',MKL_NUM_THREADS='4')
resource.setrlimit(resource.RLIMIT_AS,(96*1024**3,96*1024**3))
for phase in ['preflight','extract']:
 t=time.time()
 with (d/(phase+'.log')).open('x') as f:p=subprocess.run(['/usr/local/bin/Rscript','features.R',phase,str(d)],env=env,stdout=f,stderr=subprocess.STDOUT)
 (d/(phase+'_exit.json')).write_text(json.dumps(dict(phase=phase,exit_code=p.returncode,seconds=time.time()-t,cpu=4,memory_GiB=96),indent=2))
 if p.returncode:break
