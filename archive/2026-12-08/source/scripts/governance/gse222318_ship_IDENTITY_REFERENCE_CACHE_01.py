from pathlib import Path
import json,base64,subprocess,os,resource
root=Path("/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1")
label='IDENTITY_REFERENCE_CACHE_01'
assert not (root/"receipts"/(label+"_STARTED.json")).exists(),"Inspect existing stage; do not relaunch"
for rel,val in {'code/gse222318_identity_reference_cache.R': 'YXJnczwtY29tbWFuZEFyZ3MoVFJVRSk7cm9vdDwtYXJnc1sxXTsubGliUGF0aHMoYyhmaWxlLnBhdGgocm9vdCwicHJpdmF0ZV9SX2xpYnJhcnkiKSwubGliUGF0aHMoKSkpO2xpYnJhcnkoZ3lwc3VtKTtsaWJyYXJ5KGpzb25saXRlKQ0Kc3RvcGlmbm90KGFzLmNoYXJhY3RlcihwYWNrYWdlVmVyc2lvbigiZ3lwc3VtIikpPT0iMS42LjAiKQ0KdHJ5Q2F0Y2goe3A8LWd5cHN1bTo6c2F2ZVZlcnNpb24oImNlbGxkZXgiLCJtb25hY29faW1tdW5lIiwiMjAyNC0wMi0yNiIsY2FjaGU9ZmlsZS5wYXRoKHJvb3QsInB1YmxpY19yZWZlcmVuY2VfY2FjaGUiKSxvdmVyd3JpdGU9RkFMU0UsY29uY3VycmVudD0xKQ0KZjwtbGlzdC5maWxlcyhwLHJlY3Vyc2l2ZT1UUlVFLGZ1bGwubmFtZXM9VFJVRSxhbGwuZmlsZXM9VFJVRSk7ZjwtZlshZGlyLmV4aXN0cyhmKV0NCndyaXRlLmNzdihkYXRhLmZyYW1lKGZpbGU9ZixieXRlcz1maWxlLmluZm8oZikkc2l6ZSxtZDU9dW5uYW1lKHRvb2xzOjptZDVzdW0oZikpKSxmaWxlLnBhdGgocm9vdCwic291cmNlcy9NT05BQ09fQ0FDSEVfRklMRVMuY3N2Iikscm93Lm5hbWVzPUZBTFNFKQ0Kd3JpdGVfanNvbihsaXN0KHN0YXR1cz0iUFVCTElDX1JFRkVSRU5DRV9DQUNIRV9QQVNTIixwYXRoPXAsZmlsZXM9bGVuZ3RoKGYpLHRpbWU9YXMuY2hhcmFjdGVyKFN5cy50aW1lKCkpKSxmaWxlLnBhdGgocm9vdCwicmVjZWlwdHMvUkVGRVJFTkNFX0NBQ0hFLmpzb24iKSxhdXRvX3VuYm94PVRSVUUscHJldHR5PVRSVUUpDQp9LGVycm9yPWZ1bmN0aW9uKGUpe3dyaXRlX2pzb24obGlzdChzdGF0dXM9IlJFRkVSRU5DRV9DQUNIRV9GQUlMRUQiLGVycm9yPWNvbmRpdGlvbk1lc3NhZ2UoZSksdGltZT1hcy5jaGFyYWN0ZXIoU3lzLnRpbWUoKSkpLGZpbGUucGF0aChyb290LCJyZWNlaXB0cy9SRUZFUkVOQ0VfQ0FDSEUuanNvbiIpLGF1dG9fdW5ib3g9VFJVRSxwcmV0dHk9VFJVRSk7c3RvcChlKX0pDQo='}.items():
 p=root/rel;data=base64.b64decode(val)
 if p.exists():assert p.read_bytes()==data,"Existing code differs"
 else:p.write_bytes(data)
env=os.environ.copy();env.update(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",NUMEXPR_NUM_THREADS="1")
def limits():
 os.sched_setaffinity(0,set(sorted(os.sched_getaffinity(0))[:4]))
 resource.setrlimit(resource.RLIMIT_AS,(32*1024**3,32*1024**3))
with (root/"logs"/(label+".stdout")).open("xb") as out,(root/"logs"/(label+".stderr")).open("xb") as err:
 p=subprocess.Popen(['Rscript',str(root/"code"/'gse222318_identity_reference_cache.R'),str(root)],cwd=root,env=env,stdin=subprocess.DEVNULL,stdout=out,stderr=err,start_new_session=True,preexec_fn=limits)
record={"pid":p.pid,"stage":label,"entry":'gse222318_identity_reference_cache.R'}
(root/"receipts"/(label+"_STARTED.json")).write_text(json.dumps(record))
print(json.dumps(record))
