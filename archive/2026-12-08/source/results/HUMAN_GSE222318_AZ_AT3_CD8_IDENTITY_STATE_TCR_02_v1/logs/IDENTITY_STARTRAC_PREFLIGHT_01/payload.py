from pathlib import Path
import json,base64,subprocess,os,resource
root=Path("/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1")
label='IDENTITY_STARTRAC_PREFLIGHT_01'
assert not (root/"receipts"/(label+"_STARTED.json")).exists(),"Inspect existing stage; do not relaunch"
for rel,val in {'code/gse222318_identity_startrac_preflight.R': 'YXJnczwtY29tbWFuZEFyZ3MoVFJVRSk7cm9vdDwtYXJnc1sxXTtzZXR3ZChyb290KTsubGliUGF0aHMoYyhmaWxlLnBhdGgocm9vdCwicHJpdmF0ZV9SX2xpYnJhcnkiKSwubGliUGF0aHMoKSkpO2xpYnJhcnkoanNvbmxpdGUpO2xpYnJhcnkocGx5cik7bGlicmFyeShkYXRhLnRhYmxlKTtsaWJyYXJ5KGRvUGFyYWxsZWwpDQp2MTwtZmlsZS5wYXRoKGRpcm5hbWUocm9vdCksIkhVTUFOX0dTRTIyMjMxOF9BWl9BVDNfUk5BX1RDUl9ET1dOU1RSRUFNXzAxX3YxIikNCnN5cy5zb3VyY2UoZmlsZS5wYXRoKHYxLCJzb3VyY2VzL1NUQVJUUkFDL1IvZnVuY3Rpb25zLlIiKSxlbnZpcj0uR2xvYmFsRW52KTtzeXMuc291cmNlKGZpbGUucGF0aCh2MSwic291cmNlcy9TVEFSVFJBQy9SL3N0YXJ0cmFjLlIiKSxlbnZpcj0uR2xvYmFsRW52KTtzb3VyY2UoZmlsZS5wYXRoKHYxLCJjb2RlL2dzZTIyMjMxOF9zdGFydHJhY19pbnRlcmZhY2UuUiIpKQ0KZDwtZGF0YS5mcmFtZShDZWxsX05hbWU9cGFzdGUwKCJ4IiwxOjIwKSxjbG9uZS5pZD1yZXAobGV0dGVyc1sxOjEwXSwyKSxwYXRpZW50PSJ0b3kiLG1ham9yQ2x1c3Rlcj1yZXAoYygiczEiLCJzMiIpLGVhY2g9MTApLGxvYz0ib25lIikNCnNldC5zZWVkKDIyMjMyMCk7c3Q8LVN0YXJ0cmFjLnJ1bihkLHByb2o9InRveSIsY29yZXM9MSxuLnBlcm09NCx2ZXJib3NlPTEpO3N0b3BpZm5vdChucm93KHN0QGNsdXN0ZXIuZGF0YSk9PTIpDQp3cml0ZV9qc29uKGxpc3Qoc3RhdHVzPSJQQVNTIixwZXJtdXRhdGlvbnM9NCxvYmplY3RzPWxlbmd0aChzdEBvYmplY3RzW1sxXV1AY2VsbC5wZXJtLmRhdGEpKSwicmVjZWlwdHMvU1RBUlRSQUNfUEVSTV9QUkVGTElHSFQuanNvbiIsYXV0b191bmJveD1UUlVFLHByZXR0eT1UUlVFKQ0K'}.items():
 p=root/rel;data=base64.b64decode(val)
 if p.exists():assert p.read_bytes()==data,"Existing code differs"
 else:p.write_bytes(data)
env=os.environ.copy();env.update(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",NUMEXPR_NUM_THREADS="1")
def limits():
 os.sched_setaffinity(0,set(sorted(os.sched_getaffinity(0))[:4]))
 resource.setrlimit(resource.RLIMIT_AS,(32*1024**3,32*1024**3))
with (root/"logs"/(label+".stdout")).open("xb") as out,(root/"logs"/(label+".stderr")).open("xb") as err:
 p=subprocess.Popen(['Rscript',str(root/"code"/'gse222318_identity_startrac_preflight.R'),str(root)],cwd=root,env=env,stdin=subprocess.DEVNULL,stdout=out,stderr=err,start_new_session=True,preexec_fn=limits)
record={"pid":p.pid,"stage":label,"entry":'gse222318_identity_startrac_preflight.R'}
(root/"receipts"/(label+"_STARTED.json")).write_text(json.dumps(record))
print(json.dumps(record))
