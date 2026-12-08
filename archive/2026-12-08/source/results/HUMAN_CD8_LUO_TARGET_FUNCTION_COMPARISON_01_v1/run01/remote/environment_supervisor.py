import subprocess,json,os
from pathlib import Path
r=Path(__file__).parent
os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
with (r/'environment_stdout.log').open('w') as o,(r/'environment_stderr.log').open('w') as e:
 p=subprocess.Popen(['/usr/local/bin/Rscript',str(r/'environment.R'),str(r)],stdout=o,stderr=e,cwd=r)
 (r/'environment_pid.json').write_text(json.dumps({'pid':p.pid}))
 rc=p.wait()
(r/'environment_exit.json').write_text(json.dumps({'exit_code':rc}))
