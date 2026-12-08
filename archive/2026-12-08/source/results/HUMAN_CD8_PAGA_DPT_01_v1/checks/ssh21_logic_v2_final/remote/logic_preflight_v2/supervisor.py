import os,subprocess,json,time
from pathlib import Path
w=Path(__file__).resolve().parent
env=os.environ.copy()
env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
cmd=['/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_PAGA_DPT_01_v1/private_env/bin/python', '/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_PAGA_DPT_01_v1/logic_preflight_v2/HUMAN_CD8_PAGA_DPT_analysis.py', '/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_PAGA_DPT_01_v1']
(w/'start.json').write_text(json.dumps(dict(time=time.time(),command=cmd,supervisor_pid=os.getpid())))
with (w/'run.stdout').open('wb') as o,(w/'run.stderr').open('wb') as e:
 p=subprocess.Popen(cmd,stdout=o,stderr=e,env=env,cwd=w)
 (w/'pid.json').write_text(json.dumps(dict(pid=p.pid)))
 rc=p.wait()
(w/'exit.json').write_text(json.dumps(dict(exit=rc,time=time.time())))
