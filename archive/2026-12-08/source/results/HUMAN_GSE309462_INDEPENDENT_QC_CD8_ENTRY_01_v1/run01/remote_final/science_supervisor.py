import subprocess,json,time,os,signal
from pathlib import Path
r=Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE309462_INDEPENDENT_QC_CD8_ENTRY_01_v1/run01')
with (r/"science.stdout").open("xb") as o,(r/"science.stderr").open("xb") as e:
 p=subprocess.Popen(['/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE253903_INPUT_CD8_FEASIBILITY_01_v1/run01/private_env/bin/python', '/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE309462_INDEPENDENT_QC_CD8_ENTRY_01_v1/run01/gse309462_qc_entry01.py', 'run', '/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE309462_INDEPENDENT_QC_CD8_ENTRY_01_v1/run01'],stdout=o,stderr=e,start_new_session=True)
 (r/"science_pid.json").write_text(json.dumps(dict(pid=p.pid,start=time.time(),cmd=['/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE253903_INPUT_CD8_FEASIBILITY_01_v1/run01/private_env/bin/python', '/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE309462_INDEPENDENT_QC_CD8_ENTRY_01_v1/run01/gse309462_qc_entry01.py', 'run', '/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE309462_INDEPENDENT_QC_CD8_ENTRY_01_v1/run01'])))
 peak=0
 while p.poll() is None:
  rows=subprocess.check_output(["ps","-u",str(os.getuid()),"-o","pid=,ppid=,rss="],text=True)
  procs=[list(map(int,line.split())) for line in rows.splitlines() if len(line.split())==3]
  ids={p.pid}
  for _ in range(5): ids.update(pid for pid,ppid,rss in procs if ppid in ids)
  rss=sum(rss for pid,ppid,rss in procs if pid in ids);peak=max(peak,rss)
  if rss>16*1024*1024:
   (r/"resource_stop.json").write_text(json.dumps(dict(RSS_KiB=rss,budget_GiB=16,reason="Memory budget exceeded")))
   os.killpg(p.pid,signal.SIGTERM);break
  time.sleep(5)
 rc=p.wait()
(r/"science_exit.json").write_text(json.dumps(dict(exit=rc,time=time.time(),peak_family_RSS_KiB=peak)))
