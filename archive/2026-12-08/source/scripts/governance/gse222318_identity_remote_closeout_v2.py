"""Read-only final manifest; tolerate historical STARTED receipts without PID."""
from pathlib import Path
import hashlib,json,datetime
root=Path("/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1")
files=[]
for d in ["objects","sources","code"]:
 for p in (root/d).rglob("*"):
  if p.is_file():files.append({"path":str(p.relative_to(root)),"bytes":p.stat().st_size,"sha256":hashlib.sha256(p.read_bytes()).hexdigest()})
procs=[]
for p in (root/"receipts").glob("*_STARTED.json"):
 r=json.loads(p.read_text())
 if "pid" not in r:
  procs.append({"receipt":p.name,"state":"NO_PID_IN_HISTORICAL_RECEIPT"});continue
 pid=r["pid"];q=Path("/proc")/str(pid)/"stat"
 if q.exists():
  s=q.read_text();state=s[s.rfind(")")+2:].split()[0]
 else:state="ABSENT"
 procs.append({"stage":r.get("stage",p.stem),"pid":pid,"state":state})
result={"status":"PASS","time_UTC":datetime.datetime.now(datetime.timezone.utc).isoformat(),"files":files,"processes":procs,
 "technical_fix":"v1 manifest helper assumed every historical STARTED receipt had pid; v2 records absent field and parses /proc comm robustly. No scientific rerun."}
(root/"receipts/REMOTE_ARTIFACT_MANIFEST.json").write_text(json.dumps(result,indent=2))
print(json.dumps(result))
