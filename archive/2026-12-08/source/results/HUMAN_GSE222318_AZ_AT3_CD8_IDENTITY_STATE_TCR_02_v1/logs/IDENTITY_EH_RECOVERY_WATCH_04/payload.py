from pathlib import Path
import json,time
r=Path("/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1");o={}
for n in ["EH_RECOVERY_STARTED.json","EH_RECOVERY_PROGRESS.json","EH_RECOVERY_DOWNLOAD_COMPLETE.json","EH_RECOVERY_STOP.json",
          "LEGACY_REFERENCE_OFFLINE_STOP.json","LEGACY_REFERENCE_PASS.json","IDENTITY_EH_RECOVERY_01_EXIT.json"]:
 p=r/"receipts"/n
 if p.exists():o[n]=json.loads(p.read_text())
p=r/"receipts/IDENTITY_EH_RECOVERY_01_STARTED.json"
if p.exists():
 x=json.loads(p.read_text());q=Path("/proc")/str(x["pid"])/"stat"
 o["process"]={"pid":x["pid"],"state":q.read_text().rsplit(")",1)[1].split()[0] if q.exists()else"ABSENT"}
for ext in ["stdout","stderr"]:
 p=r/"logs"/("IDENTITY_EH_RECOVERY_01."+ext)
 if p.exists():o[ext]=p.read_text(errors="replace")[-2000:]
o["partial_files"]=[{"path":str(p.relative_to(r)),"bytes":p.stat().st_size,"seconds_since_write":round(time.time()-p.stat().st_mtime,1)}
                    for p in (r/"sources").glob("*EH*") if p.is_file()]
print(json.dumps(o))
