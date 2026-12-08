from pathlib import Path
import json,datetime
root=Path("/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1")
result={"time":datetime.datetime.utcnow().isoformat()+"Z","receipts":{},"logs":{}}
for p in sorted((root/"receipts").glob("*.json"))+list((root/"preflight").glob("RESULT.json")):
    if p.stat().st_size<100000:
        data=json.loads(p.read_text())
        if "pid" in data:data["pid_exists_now"]=(Path("/proc")/str(data["pid"])).exists()
        result["receipts"][str(p.relative_to(root))]=data
for p in sorted((root/"logs").glob("*")):
    if p.is_file():
        with p.open("rb") as h:
            h.seek(max(0,p.stat().st_size-2200))
            result["logs"][p.name]=h.read().decode(errors="replace")
print(json.dumps(result))
