import sys,json
from transport import request,RUN
label=sys.argv[1]
code="""import os,socket,json,subprocess
from pathlib import Path
assert socket.gethostname()=='staru06-server' and os.getuid()==1280
r=Path('/home/data/t130627/coronary_Tcell/atlas/results/LUO_SEPARATION_DIAG_v1/run01')
names=['preflight_exit.json','R_preflight.json','preflight.json','analysis_exit.json','structure_complete.json','markers_complete.json','diagnostic_complete.json','preflight_stdout.log','preflight_stderr.log','analysis_stdout.log','analysis_stderr.log']
res={n:(r/n).read_text(errors='replace')[-8000:] if n.endswith('.log') else (r/n).read_text(errors='replace') for n in names if (r/n).exists()}
res['processes']=subprocess.check_output(['ps','-u',str(os.getuid()),'-o','pid=,comm=,etime=,rss='],text=True)
res['embeddings']=len(list((r/'embeddings').glob('*.csv'))) if (r/'embeddings').exists() else 0
print(json.dumps(res))
"""
out=request(label,code,60);(RUN/(label+'.json')).write_bytes(out)
res=json.loads(out)
for k,v in res.items():
 if k=='preflight.json':
  p=json.loads(v);print(k,json.dumps({key:p[key] for key in ['status','real_research_input_read','synthetic_umaps','versions']}))
 elif k.endswith('.log'):print(k,v[-2500:])
 else:print(k,v)
