import sys,json
from transport import request,RUN
label=sys.argv[1]
code="""import os,socket,json,subprocess
from pathlib import Path
assert socket.gethostname()=='staru06-server' and os.getuid()==1280
r=Path('/home/data/t130627/coronary_Tcell/atlas/results/LUO_UPSTREAM_RECOMPUTE_v1/run01')
names=['preflight_exit.json','compute_exit.json','numeric_complete.json','compute_stdout.log','compute_stderr.log','comparison_exit.json','comparison_metrics.json','comparison_stdout.log','comparison_stderr.log']
res={n:(r/n).read_text(errors='replace')[-9000:] for n in names if (r/n).exists()}
res['processes']=subprocess.check_output(['ps','-u',str(os.getuid()),'-o','pid=,comm=,etime=,rss='],text=True)
print(json.dumps(res))
"""
out=request(label,code,45);(RUN/(label+'.json')).write_bytes(out)
print(out.decode())
