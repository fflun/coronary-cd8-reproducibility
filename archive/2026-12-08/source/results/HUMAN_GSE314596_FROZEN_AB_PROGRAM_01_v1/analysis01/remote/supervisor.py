import os,subprocess,json,time
from pathlib import Path
w=Path(__file__).resolve().parent
e=os.environ.copy();e.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',R_LIBS_USER='/home/data/t130627/R_libs')
with (w/'logs/run.stdout').open('xb') as o,(w/'logs/run.stderr').open('xb') as er:
 p=subprocess.Popen(['/usr/local/bin/Rscript','--vanilla',str(w/'code/g314596_analysis.R'),str(w)],cwd=w,env=e,stdout=o,stderr=er)
 (w/'pid.json').write_text(json.dumps(dict(pid=p.pid,start=time.time())))
 rc=p.wait()
(w/'exit.json').write_text(json.dumps(dict(exit=rc,time=time.time())))
