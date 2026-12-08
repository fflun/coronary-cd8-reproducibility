import subprocess,json,time
from pathlib import Path
r=Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE309462_INDEPENDENT_QC_CD8_ENTRY_01_v1/run01')
with (r/"preflight.stdout").open("xb") as o,(r/"preflight.stderr").open("xb") as e:
 p=subprocess.Popen(['/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE253903_INPUT_CD8_FEASIBILITY_01_v1/run01/private_env/bin/python', '/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE309462_INDEPENDENT_QC_CD8_ENTRY_01_v1/run01/gse309462_qc_entry01.py', 'preflight', '/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE309462_INDEPENDENT_QC_CD8_ENTRY_01_v1/run01'],stdout=o,stderr=e)
 (r/"preflight_pid.json").write_text(json.dumps(dict(pid=p.pid,start=time.time(),cmd=['/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE253903_INPUT_CD8_FEASIBILITY_01_v1/run01/private_env/bin/python', '/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE309462_INDEPENDENT_QC_CD8_ENTRY_01_v1/run01/gse309462_qc_entry01.py', 'preflight', '/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE309462_INDEPENDENT_QC_CD8_ENTRY_01_v1/run01'])))
 rc=p.wait()
(r/"preflight_exit.json").write_text(json.dumps(dict(exit=rc,time=time.time())))
