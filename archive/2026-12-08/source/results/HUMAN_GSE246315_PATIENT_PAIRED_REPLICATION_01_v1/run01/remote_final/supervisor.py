import subprocess,os,json,time
from pathlib import Path
r=Path(__file__).resolve().parent
e=os.environ.copy();e.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',R_LIBS_USER='/home/data/t130627/R_libs')
cmd=['/usr/local/bin/Rscript', '--vanilla', '/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE246315_PATIENT_PAIRED_REPLICATION_01_v1/run01/HUMAN_GSE246315_paired_replication_v1b.R', '/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE246315_PATIENT_PAIRED_REPLICATION_01_v1/run01', 'analysis']
with (r/'analysis.stdout').open('xb') as o,(r/'analysis.stderr').open('xb') as err:
 p=subprocess.Popen(cmd,stdout=o,stderr=err,env=e,cwd=r)
 (r/'process.json').write_text(json.dumps(dict(pid=p.pid,command=cmd,start=time.time())))
 rc=p.wait()
(r/'exit.json').write_text(json.dumps(dict(exit=rc,end=time.time())))
