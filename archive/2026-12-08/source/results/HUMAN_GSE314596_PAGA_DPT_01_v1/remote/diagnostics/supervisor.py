import os,json,subprocess,time
from pathlib import Path
w=Path(__file__).resolve().parent
e=os.environ.copy();e.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMBA_NUM_THREADS='1')
with (w/'run.stdout').open('xb') as o,(w/'run.stderr').open('xb') as er:
 p=subprocess.Popen(['/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_PAGA_DPT_01_v1/private_env/bin/python', '/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE314596_PAGA_DPT_01_v1/code/graph_diagnostics_v2.py', '/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE314596_PAGA_DPT_01_v1'],cwd=w,env=e,stdout=o,stderr=er)
 (w/'pid.json').write_text(json.dumps(dict(pid=p.pid,time=time.time(),command=['/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_PAGA_DPT_01_v1/private_env/bin/python', '/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE314596_PAGA_DPT_01_v1/code/graph_diagnostics_v2.py', '/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE314596_PAGA_DPT_01_v1'])))
 rc=p.wait()
(w/'exit.json').write_text(json.dumps(dict(exit=rc,time=time.time())))
