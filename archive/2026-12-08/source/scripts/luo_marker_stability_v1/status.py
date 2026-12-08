import sys,json
from transport import RUN,request
code="""import os,socket,json,subprocess
from pathlib import Path
assert socket.gethostname()=='staru06-server' and os.getuid()==1280
r=Path('/home/data/t130627/coronary_Tcell/atlas/results/LUO_HARMONY_MARKER_STABILITY_v1/run01')
names=['preflight_exit.json','preflight.json','run_exit.json','pairs_complete.json','preflight_stderr.log','run_stdout.log','run_stderr.log']
res={n:(r/n).read_text()[-3000:] for n in names if (r/n).exists()}
res['processes']=subprocess.check_output(['ps','-u',str(os.getuid()),'-o','pid=,comm=,etime=,pcpu=,rss='],text=True)
print(json.dumps(res))
"""
label=sys.argv[1];out=request(label,code,60);(RUN/(label+'.json')).write_bytes(out)
for k,v in json.loads(out).items():print(k,v)
