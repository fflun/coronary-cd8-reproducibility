from pathlib import Path
import json,base64,subprocess,os,resource
root=Path("/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1")
label='IDENTITY_DEPENDENCY_PLAN_01'
assert not (root/"receipts"/(label+"_STARTED.json")).exists(),"Inspect existing stage; do not relaunch"
for rel,val in {'code/gse222318_identity_dependency_plan.R': 'YXJnczwtY29tbWFuZEFyZ3MoVFJVRSk7cm9vdDwtYXJnc1sxXQ0Kb3B0aW9ucyh0aW1lb3V0PTQ1LGRvd25sb2FkLmZpbGUubWV0aG9kPSJsaWJjdXJsIikNCnJlcG9zPC1jKEJpb2M9Imh0dHBzOi8vYmlvY29uZHVjdG9yLm9yZy9wYWNrYWdlcy8zLjIyL2Jpb2MiLEV4cGVyaW1lbnQ9Imh0dHBzOi8vYmlvY29uZHVjdG9yLm9yZy9wYWNrYWdlcy8zLjIyL2RhdGEvZXhwZXJpbWVudCIsQ1JBTj0iaHR0cHM6Ly9jbG91ZC5yLXByb2plY3Qub3JnIikNCmE8LWF2YWlsYWJsZS5wYWNrYWdlcyhyZXBvcz1yZXBvcyx0eXBlPSJzb3VyY2UiKQ0Kc3RvcGlmbm90KGFsbChjKCJTaW5nbGVSIiwiY2VsbGRleCIpJWluJXJvd25hbWVzKGEpKSkNCmRlcHM8LXVuaXF1ZShjKCJTaW5nbGVSIiwiY2VsbGRleCIsdW5saXN0KHRvb2xzOjpwYWNrYWdlX2RlcGVuZGVuY2llcyhjKCJTaW5nbGVSIiwiY2VsbGRleCIpLGRiPWEsd2hpY2g9YygiRGVwZW5kcyIsIkltcG9ydHMiLCJMaW5raW5nVG8iKSxyZWN1cnNpdmU9VFJVRSkpKSkNCmluc3RhbGxlZDwtaW5zdGFsbGVkLnBhY2thZ2VzKCk7bmVlZDwtc2V0ZGlmZihkZXBzLGMocm93bmFtZXMoaW5zdGFsbGVkKSwiUiIpKQ0KcGxhbjwtYVtuZWVkLGludGVyc2VjdChjKCJQYWNrYWdlIiwiVmVyc2lvbiIsIkRlcGVuZHMiLCJJbXBvcnRzIiwiTGlua2luZ1RvIiwiTGljZW5zZSIsIk1ENXN1bSIsIlJlcG9zaXRvcnkiKSxjb2xuYW1lcyhhKSksZHJvcD1GQUxTRV0NCndyaXRlLmNzdihwbGFuLGZpbGUucGF0aChyb290LCJwcmVmbGlnaHQvREVQRU5ERU5DWV9QTEFOLmNzdiIpLHJvdy5uYW1lcz1GQUxTRSkNCnNhdmVSRFMoYSxmaWxlLnBhdGgocm9vdCwicHJlZmxpZ2h0L1JFUE9TSVRPUllfSU5ERVgucmRzIikpDQpqc29ubGl0ZTo6d3JpdGVfanNvbihsaXN0KHN0YXR1cz0iUExBTl9SRUFEWSIsbj1sZW5ndGgobmVlZCksbWlzc2luZz1uZWVkLHZlcnNpb25zPWFbYygiU2luZ2xlUiIsImNlbGxkZXgiKSwiVmVyc2lvbiJdKSxmaWxlLnBhdGgocm9vdCwicmVjZWlwdHMvREVQRU5ERU5DWV9QTEFOLmpzb24iKSxwcmV0dHk9VFJVRSxhdXRvX3VuYm94PVRSVUUpDQo='}.items():
 p=root/rel;data=base64.b64decode(val)
 if p.exists():assert p.read_bytes()==data,"Existing code differs"
 else:p.write_bytes(data)
env=os.environ.copy();env.update(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",NUMEXPR_NUM_THREADS="1")
def limits():
 os.sched_setaffinity(0,set(sorted(os.sched_getaffinity(0))[:4]))
 resource.setrlimit(resource.RLIMIT_AS,(32*1024**3,32*1024**3))
with (root/"logs"/(label+".stdout")).open("xb") as out,(root/"logs"/(label+".stderr")).open("xb") as err:
 p=subprocess.Popen(['Rscript',str(root/"code"/'gse222318_identity_dependency_plan.R'),str(root)],cwd=root,env=env,stdin=subprocess.DEVNULL,stdout=out,stderr=err,start_new_session=True,preexec_fn=limits)
record={"pid":p.pid,"stage":label,"entry":'gse222318_identity_dependency_plan.R'}
(root/"receipts"/(label+"_STARTED.json")).write_text(json.dumps(record))
print(json.dumps(record))
