import subprocess,json,resource,os
from pathlib import Path
r=Path(__file__).parent
os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
resource.setrlimit(resource.RLIMIT_AS,(8*1024**3,8*1024**3))
with (r/'preflight_stdout.log').open('x') as o,(r/'preflight_stderr.log').open('x') as e:
 p=subprocess.Popen(['/usr/local/bin/Rscript',str(r/'run.R'),'preflight',str(r)],stdout=o,stderr=e,cwd=r)
 (r/'preflight_pid.json').write_text(json.dumps({'pid':p.pid}))
 rc=p.wait()
(r/'preflight_exit.json').write_text(json.dumps({'exit_code':rc}))
