from pathlib import Path
import json,base64,subprocess,os,resource
root=Path("/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1")
label='IDENTITY_PERM_DEPS_01'
assert not (root/"receipts"/(label+"_STARTED.json")).exists(),"Inspect existing stage; do not relaunch"
for rel,val in {'code/gse222318_identity_extras.R': 'YXJnczwtY29tbWFuZEFyZ3MoVFJVRSk7cm9vdDwtYXJnc1sxXTtvcHRpb25zKHRpbWVvdXQ9MTIwLGRvd25sb2FkLmZpbGUubWV0aG9kPSJsaWJjdXJsIikNCmxpYjwtZmlsZS5wYXRoKHJvb3QsInByaXZhdGVfUl9saWJyYXJ5Iik7LmxpYlBhdGhzKGMobGliLC5saWJQYXRocygpKSk7YTwtcmVhZFJEUyhmaWxlLnBhdGgocm9vdCwicHJlZmxpZ2h0L1JFUE9TSVRPUllfSU5ERVgucmRzIikpDQpmb3IocCBpbiBjKCJpdGVyYXRvcnMiLCJmb3JlYWNoIiwiZG9QYXJhbGxlbCIpKXsNCiBmPC1maWxlLnBhdGgocm9vdCwic291cmNlcy9wYWNrYWdlX2NhY2hlIixwYXN0ZTAocCwiXyIsYVtwLCJWZXJzaW9uIl0sIi50YXIuZ3oiKSk7aWYoIWZpbGUuZXhpc3RzKGYpKWRvd25sb2FkLmZpbGUocGFzdGUwKGFbcCwiUmVwb3NpdG9yeSJdLCIvIixiYXNlbmFtZShmKSksZikNCiBzdG9waWZub3QodW5uYW1lKHRvb2xzOjptZDVzdW0oZikpPT1hW3AsIk1ENXN1bSJdKTtpZighcmVxdWlyZU5hbWVzcGFjZShwLHF1aWV0bHk9VFJVRSkpaW5zdGFsbC5wYWNrYWdlcyhmLHJlcG9zPU5VTEwsdHlwZT0ic291cmNlIixsaWI9bGliKQ0KIHN0b3BpZm5vdChyZXF1aXJlTmFtZXNwYWNlKHAscXVpZXRseT1UUlVFKSkNCn0NCmpzb25saXRlOjp3cml0ZV9qc29uKGxpc3Qoc3RhdHVzPSJQQVNTIix2ZXJzaW9ucz1zYXBwbHkoYygiaXRlcmF0b3JzIiwiZm9yZWFjaCIsImRvUGFyYWxsZWwiKSxmdW5jdGlvbih4KWFzLmNoYXJhY3RlcihwYWNrYWdlVmVyc2lvbih4KSkpKSxmaWxlLnBhdGgocm9vdCwicmVjZWlwdHMvUEVSTVVUQVRJT05fREVQRU5ERU5DSUVTLmpzb24iKSxhdXRvX3VuYm94PVRSVUUscHJldHR5PVRSVUUpDQo='}.items():
 p=root/rel;data=base64.b64decode(val)
 if p.exists():assert p.read_bytes()==data,"Existing code differs"
 else:p.write_bytes(data)
env=os.environ.copy();env.update(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",NUMEXPR_NUM_THREADS="1")
def limits():
 os.sched_setaffinity(0,set(sorted(os.sched_getaffinity(0))[:4]))
 resource.setrlimit(resource.RLIMIT_AS,(32*1024**3,32*1024**3))
with (root/"logs"/(label+".stdout")).open("xb") as out,(root/"logs"/(label+".stderr")).open("xb") as err:
 p=subprocess.Popen(['Rscript',str(root/"code"/'gse222318_identity_extras.R'),str(root)],cwd=root,env=env,stdin=subprocess.DEVNULL,stdout=out,stderr=err,start_new_session=True,preexec_fn=limits)
record={"pid":p.pid,"stage":label,"entry":'gse222318_identity_extras.R'}
(root/"receipts"/(label+"_STARTED.json")).write_text(json.dumps(record))
print(json.dumps(record))
