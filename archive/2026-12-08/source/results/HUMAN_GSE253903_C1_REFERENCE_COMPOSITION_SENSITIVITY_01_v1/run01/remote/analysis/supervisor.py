import os,subprocess,json,time
from pathlib import Path
w=Path(__file__).resolve().parent
env=os.environ.copy();env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',R_LIBS_USER='/home/data/t130627/R_libs')
cmd=['/usr/local/bin/Rscript', '--vanilla', '/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE253903_C1_REFERENCE_COMPOSITION_SENSITIVITY_01_v1/run01/analysis/HUMAN_GSE253903_C1_reference_composition_analysis_v1.R', '/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE253903_C1_REFERENCE_COMPOSITION_SENSITIVITY_01_v1/run01']
(w/'start.json').write_text(json.dumps(dict(time=time.time(),command=cmd,supervisor_pid=os.getpid(),R_startup='--vanilla',R_LIBS_USER=env['R_LIBS_USER'])))
with (w/'run.stdout').open('wb') as o,(w/'run.stderr').open('wb') as e:
 p=subprocess.Popen(cmd,cwd=w,env=env,stdout=o,stderr=e)
 (w/'pid.json').write_text(json.dumps(dict(pid=p.pid)))
 rc=p.wait()
(w/'exit.json').write_text(json.dumps(dict(exit=rc,time=time.time())))
