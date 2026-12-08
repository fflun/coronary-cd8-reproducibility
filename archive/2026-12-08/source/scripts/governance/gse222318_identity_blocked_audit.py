"""Read-only terminal-state check; no download or scientific execution."""
from pathlib import Path
import hashlib,json,datetime
r=Path("/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1")
procs=[]
for p in (r/"receipts").glob("*_STARTED.json"):
    x=json.loads(p.read_text());q=Path("/proc")/str(x["pid"])/"stat"
    procs.append({"stage":x["stage"],"pid":x["pid"],"state":q.read_text().split()[2] if q.exists() else "ABSENT"})
partials=[]
for p in (r/"sources").glob("MONACO*.partial"):
    partials.append({"path":str(p),"bytes":p.stat().st_size,"sha256":hashlib.sha256(p.read_bytes()).hexdigest()})
receipts={}
for name in ["PIPELINE_STOP.json","IDENTITY_PIPELINE_01_EXIT.json","REFERENCE_CACHE_RETRY.json","IDENTITY_REFERENCE_RETRY_01_EXIT.json"]:
    p=r/"receipts"/name
    receipts[name]=json.loads(p.read_text()) if p.exists() else None
science_starts=[p.name for p in (r/"receipts").glob("*_STARTED.json") if any(t in p.name for t in ["IDENTITY_RNA_","IDENTITY_TCR_","IDENTITY_REFERENCE_VALIDATE_"])]
print(json.dumps({"time_UTC":datetime.datetime.now(datetime.timezone.utc).isoformat(),"processes":procs,"partials":partials,"receipts":receipts,"scientific_stage_starts":science_starts,"rna_outputs":[p.name for p in (r/"tables").glob("*")]}))
