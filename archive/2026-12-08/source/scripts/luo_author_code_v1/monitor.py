import sys,json
from transport import request,RUN
label=sys.argv[1]
code="""import os,socket,json,subprocess
from pathlib import Path
assert socket.gethostname()=='staru06-server' and os.getuid()==1280
r=Path('/home/data/t130627/coronary_Tcell/atlas/results/LUO_AUTHOR_CODE_RUN_v1/run01')
names=['preflight_exit.json','R_preflight.json','preflight.json','science_exit.json','science_started.json','upstream_complete.json','diagnostic_complete.json','preflight_stdout.log','preflight_stderr.log','science_stdout.log','science_stderr.log']
res={n:(r/n).read_text(errors='replace')[-7000:] if n.endswith('.log') else (r/n).read_text() for n in names if (r/n).exists()}
res['processes']=subprocess.check_output(['ps','-u',str(os.getuid()),'-o','pid=,comm=,etime=,time=,pcpu=,rss='],text=True)
res['embeddings']=[p.name for p in (r/'embeddings').glob('*.csv')]
print(json.dumps(res))
"""
out=request(label,code,60);(RUN/(label+'.json')).write_bytes(out)
res=json.loads(out)
for k,v in res.items():
 if k.endswith('.log'):print(k,v[-1800:])
 elif k=='preflight.json':
  obj=json.loads(v);print(k,json.dumps({a:obj[a] for a in ['status','real_research_input_read','versions']}))
 else:print(k,v)
