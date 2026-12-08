import os,subprocess,json,time
from pathlib import Path
w=Path(__file__).resolve().parent
env=os.environ.copy()
env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
cmd=['/usr/local/bin/Rscript', '/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE246315_FROZEN41_PROGRAM_REPLICATION_01_v1/environment_repair01/HUMAN_GSE246315_FROZEN41_run.R', '/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE246315_FROZEN41_PROGRAM_REPLICATION_01_v1']
(w/'start.json').write_text(json.dumps(dict(time=time.time(),command=cmd,supervisor_pid=os.getpid())))
with (w/'run.stdout').open('wb') as o,(w/'run.stderr').open('wb') as e:
 p=subprocess.Popen(cmd,stdout=o,stderr=e,env=env,cwd=w)
 (w/'pid.json').write_text(json.dumps(dict(pid=p.pid)))
 rc=p.wait()
(w/'exit.json').write_text(json.dumps(dict(exit=rc,time=time.time())))
