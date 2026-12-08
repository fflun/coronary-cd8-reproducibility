import os,subprocess,json,time
from pathlib import Path
w=Path(__file__).resolve().parent
e=os.environ.copy();e.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
with (w/'stdout.log').open('xb') as o,(w/'stderr.log').open('xb') as er:
 p=subprocess.Popen(['/usr/local/bin/Rscript','--vanilla',str(w/'adt_inventory_export.R'),str(w)],env=e,stdout=o,stderr=er)
 (w/'pid.json').write_text(json.dumps(dict(pid=p.pid,time=time.time())))
 rc=p.wait()
(w/'exit.json').write_text(json.dumps(dict(exit=rc,time=time.time())))
