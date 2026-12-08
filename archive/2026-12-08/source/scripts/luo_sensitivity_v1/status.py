import sys,json
from transport import request,RUN
label=sys.argv[1]
code="""import os,socket,json,subprocess,csv
from pathlib import Path
assert socket.gethostname()=='staru06-server' and os.getuid()==1280
r=Path('/home/data/t130627/coronary_Tcell/atlas/results/LUO_UPSTREAM_SENSITIVITY_v1/run01')
names=['preflight03_exit.json','preflight.json','compute_exit.json','upstream_complete.json','analysis_exit.json','diagnostic_complete.json','feature_audit_exit.json','actual_feature_receipt.json','feature_audit_stderr.log','sct_audit_exit.json','SCT_model_audit.json','sct_audit_stderr.log','compute_stdout.log','compute_stderr.log','analysis_stdout.log','analysis_stderr.log']
res={n:(r/n).read_text(errors='replace')[-8000:] if n.endswith('.log') else (r/n).read_text(errors='replace') for n in names if (r/n).exists()}
res['processes']=subprocess.check_output(['ps','-u',str(os.getuid()),'-o','pid=,comm=,etime=,time=,pcpu=,rss='],text=True)
res['embeddings']=len(list((r/'embeddings').glob('*.csv'))) if (r/'embeddings').exists() else 0
log=(r/'compute_stderr.log').read_text(errors='replace') if (r/'compute_stderr.log').exists() else ''
res['SCT_warning_counts']={'native_backend_calls':log.count('Falling back to native'), 'iteration_limit_messages':log.count('iteration limit reached'), 'NaN_messages':log.count('NaNs produced'), 'log_bytes':(r/'compute_stderr.log').stat().st_size if (r/'compute_stderr.log').exists() else 0}
res['cluster_counts']={p.stem:len(set(x['cluster'] for x in csv.DictReader(p.open()))) for p in (r/'labels').glob('*.csv')}
print(json.dumps(res))
"""
out=request(label,code,60);(RUN/(label+'.json')).write_bytes(out)
res=json.loads(out)
for k,v in res.items():
 if k=='preflight.json':
  p=json.loads(v);print(k,json.dumps({key:p[key] for key in ['status','real_research_input_read','versions']}))
 elif k.endswith('.log'):print(k,v[-700:])
 else:print(k,v)
