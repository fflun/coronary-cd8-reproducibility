import os,subprocess,json,time,resource
from pathlib import Path
r=Path(__file__).parent
resource.setrlimit(resource.RLIMIT_AS,(16*1024**3,16*1024**3))
env=dict(os.environ,OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='2',MKL_NUM_THREADS='2',NUMBA_NUM_THREADS='1',MAKEFLAGS='-j2')
with (r/'environment_stdout.log').open('x') as o,(r/'environment_stderr.log').open('x') as e:
 p=subprocess.Popen(['/usr/local/bin/Rscript',str(r/'environment.R'),str(r)],stdout=o,stderr=e,env=env,cwd=r)
 (r/'environment_pid.json').write_text(json.dumps({'pid':p.pid,'start':time.time()}))
 rc=p.wait()
(r/'environment_exit.json').write_text(json.dumps({'exit_code':rc,'end':time.time()}))
