import os,subprocess,json,time,resource
from pathlib import Path
r=Path(__file__).parent
resource.setrlimit(resource.RLIMIT_AS,(24*1024**3,24*1024**3))
os.sched_setaffinity(0,sorted(os.sched_getaffinity(0))[:4])
env=dict(os.environ,OMP_NUM_THREADS='4',OPENBLAS_NUM_THREADS='4',MKL_NUM_THREADS='4',NUMBA_NUM_THREADS='1',MAKEFLAGS='-j2',RETICULATE_PYTHON='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_PAGA_DPT_01_v1/private_env/bin/python')
phase='comparison'
with (r/(phase+'_stdout.log')).open('x') as o,(r/(phase+'_stderr.log')).open('x') as e:
 p=subprocess.Popen(['/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_PAGA_DPT_01_v1/private_env/bin/python', 'compare_metrics.py', '/home/data/t130627/coronary_Tcell/atlas/results/LUO_UPSTREAM_RECOMPUTE_v1/run01'],stdout=o,stderr=e,env=env,cwd=r)
 (r/(phase+'_pid.json')).write_text(json.dumps({'pid':p.pid,'start':time.time()}))
 rc=p.wait()
(r/(phase+'_exit.json')).write_text(json.dumps({'exit_code':rc,'end':time.time()}))
