import json
from transport import RUN,request
code="""import os,socket,json,subprocess
from pathlib import Path
assert socket.gethostname()=='staru06-server' and os.getuid()==1280
r=Path('/home/data/t130627/coronary_Tcell/atlas/results/LUO_HARMONY_MARKER_STABILITY_v1/run01')
assert not r.exists();r.mkdir(parents=True)
print(json.dumps(dict(host=socket.gethostname(),load=os.getloadavg(),affinity_cpus=len(os.sched_getaffinity(0)),memory=Path('/proc/meminfo').read_text().splitlines()[:3],processes=subprocess.check_output(['ps','-u',str(os.getuid()),'-o','pid=,comm=,etime=,rss='],text=True))))
"""
out=request('probe01',code,60);(RUN/'resource_probe.json').write_bytes(out);print(out.decode())
