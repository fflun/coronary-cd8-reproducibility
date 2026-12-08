from pathlib import Path
import json,datetime
r=Path("/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1")
out={"time":datetime.datetime.now(datetime.timezone.utc).isoformat(),"receipts":{},"logs":{}}
for p in sorted((r/"receipts").glob("*.json")):
    data=json.loads(p.read_text())
    if "pid" in data:data["pid_exists"]=(Path("/proc")/str(data["pid"])).exists()
    out["receipts"][p.name]=data
for p in sorted((r/"logs").glob("DOWNSTREAM*")):
    if p.is_file():
        with p.open("rb") as h:
            h.seek(max(0,p.stat().st_size-800))
            out["logs"][p.name]=h.read().decode(errors="replace")
print(json.dumps(out))
