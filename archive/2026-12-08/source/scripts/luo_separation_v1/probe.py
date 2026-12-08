from transport import request,RUN
code="""import os,socket,json,subprocess
from pathlib import Path
assert socket.gethostname()=='staru06-server' and os.getuid()==1280
r=Path('/home/data/t130627/coronary_Tcell/atlas/results/LUO_SEPARATION_DIAG_v1/run01')
assert not r.exists(),'EXISTING_DIAGNOSTIC_RUN'
r.mkdir(parents=True)
res=dict(host=socket.gethostname(),uid=os.getuid(),load=os.getloadavg(),affinity=len(os.sched_getaffinity(0)),meminfo=[x for x in Path('/proc/meminfo').read_text().splitlines() if x.startswith(('MemTotal:','MemAvailable:'))],processes=subprocess.check_output(['ps','-u',str(os.getuid()),'-o','pid=,comm=,etime=,rss='],text=True))
(r/'resource_probe.json').write_text(json.dumps(res,indent=2));print(json.dumps(res))
"""
out=request('probe01',code,45);(RUN/'resource_probe.json').write_bytes(out);print(out.decode())
