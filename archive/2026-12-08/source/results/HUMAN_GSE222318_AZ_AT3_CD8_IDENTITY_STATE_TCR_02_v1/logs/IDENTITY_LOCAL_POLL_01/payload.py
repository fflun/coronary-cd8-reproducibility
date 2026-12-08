from pathlib import Path
import json,datetime
r=Path("/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1")
o={"time_UTC":datetime.datetime.now(datetime.timezone.utc).isoformat()}
for name in ["ENVIRONMENT_REFERENCE_PASS","RNA_IDENTITY_COMPLETE","TCR_COMPLETE","PIPELINE_LOCAL_COMPLETE","PIPELINE_LOCAL_STOP"]:
 p=r/"receipts"/(name+".json")
 if p.exists():o[name]=json.loads(p.read_text())
for name in ["IDENTITY_PIPELINE_LOCAL_01","IDENTITY_REFERENCE_VALIDATE_01","IDENTITY_RNA_01","IDENTITY_TCR_01"]:
 p=r/"receipts"/(name+"_STARTED.json")
 if not p.exists():continue
 x=json.loads(p.read_text());q=Path("/proc")/str(x["pid"])/"stat"
 if q.exists():
  stat=q.read_text();state=stat[stat.rfind(")")+2:].split()[0]
 else:state="ABSENT"
 x["state"]=state
 e=r/"receipts"/(name+"_EXIT.json")
 if e.exists():x["exit"]=json.loads(e.read_text())
 for ext in ["stdout","stderr"]:
  f=r/"logs"/(name+"."+ext)
  if f.exists():x[ext]=f.read_text(errors="replace")[-2000:]
 o[name]=x
o["table_count"]=len(list((r/"tables").glob("*")))
print(json.dumps(o))
