from pathlib import Path
import json,base64,subprocess,os,resource
root=Path("/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1")
label='IDENTITY_SYNTHETIC_01'
assert not (root/"receipts"/(label+"_STARTED.json")).exists(),"Inspect existing stage; do not relaunch"
for rel,val in {'code/gse222318_identity_synthetic.R': 'YXJnczwtY29tbWFuZEFyZ3MoVFJVRSk7cm9vdDwtYXJnc1sxXTsubGliUGF0aHMoYyhmaWxlLnBhdGgocm9vdCwicHJpdmF0ZV9SX2xpYnJhcnkiKSwubGliUGF0aHMoKSkpO3NldHdkKHJvb3QpDQpsaWJyYXJ5KFNpbmdsZVIpO2xpYnJhcnkoY2VsbGRleCk7bGlicmFyeShTZXVyYXQpO2xpYnJhcnkoanNvbmxpdGUpO2xpYnJhcnkocGx5cik7bGlicmFyeShkYXRhLnRhYmxlKTtsaWJyYXJ5KGRvUGFyYWxsZWwpO2xpYnJhcnkoZnV0aWxlLmxvZ2dlcikNCnNldC5zZWVkKDIyMjMyMCk7bTwtbWF0cml4KHJwb2lzKDYwMCoyNCw1KSw2MDAsMjQsZGltbmFtZXM9bGlzdChwYXN0ZTAoImciLDE6NjAwKSxwYXN0ZTAoImMiLDE6MjQpKSk7bVsxOjUwLDE6MTJdPC1tWzE6NTAsMToxMl0rMzA7bVs1MToxMDAsMTM6MjRdPC1tWzUxOjEwMCwxMzoyNF0rMzANCnByZWQ8LVNpbmdsZVIobG9nMXAobSksbG9nMXAobSksbGFiZWxzPXJlcChjKCJhIiwiYiIpLGVhY2g9MTIpLEJQUEFSQU09QmlvY1BhcmFsbGVsOjpTZXJpYWxQYXJhbSgpKTtzdG9waWZub3QoYWxsKHByZWQkbGFiZWxzPT1yZXAoYygiYSIsImIiKSxlYWNoPTEyKSkpDQpvPC1DcmVhdGVTZXVyYXRPYmplY3QobSk7bzwtTm9ybWFsaXplRGF0YShvLHZlcmJvc2U9RkFMU0UpO288LUFkZE1vZHVsZVNjb3JlKG8sZmVhdHVyZXM9bGlzdChyb3duYW1lcyhtKVsxOjIwXSksbmJpbj02LGN0cmw9MjAsc2VlZD0yMjIzMjAsbmFtZT0idGVzdCIpO3N0b3BpZm5vdChhbGwoaXMuZmluaXRlKG8kdGVzdDEpKSkNCnYxPC1maWxlLnBhdGgoZGlybmFtZShyb290KSwiSFVNQU5fR1NFMjIyMzE4X0FaX0FUM19STkFfVENSX0RPV05TVFJFQU1fMDFfdjEiKQ0Kc3lzLnNvdXJjZShmaWxlLnBhdGgodjEsInNvdXJjZXMvU1RBUlRSQUMvUi9mdW5jdGlvbnMuUiIpLGVudmlyPS5HbG9iYWxFbnYpO3N5cy5zb3VyY2UoZmlsZS5wYXRoKHYxLCJzb3VyY2VzL1NUQVJUUkFDL1Ivc3RhcnRyYWMuUiIpLGVudmlyPS5HbG9iYWxFbnYpO3NvdXJjZShmaWxlLnBhdGgodjEsImNvZGUvZ3NlMjIyMzE4X3N0YXJ0cmFjX2ludGVyZmFjZS5SIikpDQpkPC1kYXRhLmZyYW1lKENlbGxfTmFtZT1wYXN0ZTAoIngiLDE6MjApLGNsb25lLmlkPXJlcChsZXR0ZXJzWzE6MTBdLDIpLHBhdGllbnQ9InRveSIsbWFqb3JDbHVzdGVyPXJlcChjKCJzMSIsInMyIiksZWFjaD0xMCksbG9jPSJvbmUiKQ0Kc2V0LnNlZWQoMjIyMzIwKTtzdDwtU3RhcnRyYWMucnVuKGQscHJvaj0idG95Iixjb3Jlcz0xLG4ucGVybT00LHZlcmJvc2U9MSk7c3RvcGlmbm90KG5yb3coc3RAY2x1c3Rlci5kYXRhKT09MikNCndyaXRlX2pzb24obGlzdChzdGF0dXM9IlNZTlRIRVRJQ19QQVNTIixTaW5nbGVSPWFzLmNoYXJhY3RlcihwYWNrYWdlVmVyc2lvbigiU2luZ2xlUiIpKSxjZWxsZGV4PWFzLmNoYXJhY3RlcihwYWNrYWdlVmVyc2lvbigiY2VsbGRleCIpKSxTZXVyYXQ9YXMuY2hhcmFjdGVyKHBhY2thZ2VWZXJzaW9uKCJTZXVyYXQiKSksU1RBUlRSQUNfcGVybXV0YXRpb25zPTQpLCJyZWNlaXB0cy9TWU5USEVUSUNfUFJFRkxJR0hULmpzb24iLGF1dG9fdW5ib3g9VFJVRSxwcmV0dHk9VFJVRSkNCg=='}.items():
 p=root/rel;data=base64.b64decode(val)
 if p.exists():assert p.read_bytes()==data,"Existing code differs"
 else:p.write_bytes(data)
env=os.environ.copy();env.update(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",NUMEXPR_NUM_THREADS="1")
def limits():
 os.sched_setaffinity(0,set(sorted(os.sched_getaffinity(0))[:4]))
 resource.setrlimit(resource.RLIMIT_AS,(32*1024**3,32*1024**3))
with (root/"logs"/(label+".stdout")).open("xb") as out,(root/"logs"/(label+".stderr")).open("xb") as err:
 runner="import subprocess,sys,json,datetime; from pathlib import Path; p=subprocess.run(sys.argv[2:]); Path(sys.argv[1]).write_text(json.dumps(dict(exit_code=p.returncode,end_UTC=datetime.datetime.now(datetime.timezone.utc).isoformat()))); sys.exit(p.returncode)"
 p=subprocess.Popen(["python3","-c",runner,str(root/"receipts"/(label+"_EXIT.json")),'Rscript',str(root/"code"/'gse222318_identity_synthetic.R'),str(root)],cwd=root,env=env,stdin=subprocess.DEVNULL,stdout=out,stderr=err,start_new_session=True,preexec_fn=limits)
record={"pid":p.pid,"stage":label,"entry":'gse222318_identity_synthetic.R'}
(root/"receipts"/(label+"_STARTED.json")).write_text(json.dumps(record))
print(json.dumps(record))
