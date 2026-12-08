"""Stage inspected task files and start exactly one named detached stage."""
from pathlib import Path
import sys,json,base64,subprocess,shutil
ROOT=Path(__file__).resolve().parents[2]
TASK=ROOT/"results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1"
label,kind,entry,*names=sys.argv[1:]
assert kind in ("Rscript","python3")
files={}
for name in [entry]+names:
    p=ROOT/"scripts/governance"/name
    files["code/"+name]=base64.b64encode(p.read_bytes()).decode()
    dst=TASK/"code"/name
    if dst.exists():assert dst.read_bytes()==p.read_bytes(),"Preserve earlier code; use a new filename"
    else:shutil.copy2(p,dst)
payload=r'''from pathlib import Path
import json,base64,subprocess,os,resource
root=Path("/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1")
label=LABEL
assert not (root/"receipts"/(label+"_STARTED.json")).exists(),"Inspect existing stage; do not relaunch"
for rel,val in FILES.items():
 p=root/rel;data=base64.b64decode(val)
 if p.exists():assert p.read_bytes()==data,"Existing code differs"
 else:p.write_bytes(data)
env=os.environ.copy();env.update(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",NUMEXPR_NUM_THREADS="1")
def limits():
 os.sched_setaffinity(0,set(sorted(os.sched_getaffinity(0))[:4]))
 resource.setrlimit(resource.RLIMIT_AS,(32*1024**3,32*1024**3))
with (root/"logs"/(label+".stdout")).open("xb") as out,(root/"logs"/(label+".stderr")).open("xb") as err:
 runner="import subprocess,sys,json,datetime; from pathlib import Path; p=subprocess.run(sys.argv[2:]); Path(sys.argv[1]).write_text(json.dumps(dict(exit_code=p.returncode,end_UTC=datetime.datetime.now(datetime.timezone.utc).isoformat()))); sys.exit(p.returncode)"
 p=subprocess.Popen(["python3","-c",runner,str(root/"receipts"/(label+"_EXIT.json")),KIND,str(root/"code"/ENTRY),str(root)],cwd=root,env=env,stdin=subprocess.DEVNULL,stdout=out,stderr=err,start_new_session=True,preexec_fn=limits)
record={"pid":p.pid,"stage":label,"entry":ENTRY}
(root/"receipts"/(label+"_STARTED.json")).write_text(json.dumps(record))
print(json.dumps(record))
'''
for key,value in {"LABEL":label,"FILES":files,"KIND":kind,"ENTRY":entry}.items():payload=payload.replace(key,repr(value))
path=ROOT/"scripts/governance"/("gse222318_ship_"+label+".py")
assert not path.exists()
path.write_text(payload,encoding="utf-8")
code=subprocess.call([sys.executable,str(ROOT/"scripts/governance/gse222318_identity_transport.py"),label,str(path.relative_to(ROOT))],cwd=ROOT)
raise SystemExit(code)
