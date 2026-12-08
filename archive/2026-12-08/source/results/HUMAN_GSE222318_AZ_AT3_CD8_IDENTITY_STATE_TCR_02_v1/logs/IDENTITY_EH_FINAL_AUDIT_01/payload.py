from pathlib import Path
import json,hashlib,datetime
r=Path("/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1")
o={"time_UTC":datetime.datetime.now(datetime.timezone.utc).isoformat(),"processes":[],"partial_files":[]}
for p in (r/"receipts").glob("*_STARTED.json"):
 x=json.loads(p.read_text())
 if "pid" not in x:continue
 q=Path("/proc")/str(x["pid"])/"stat"
 o["processes"].append({"stage":x.get("stage",p.name),"pid":x["pid"],
     "state":q.read_text().rsplit(")",1)[1].split()[0] if q.exists()else"ABSENT"})
for p in (r/"sources").glob("*.partial"):
 o["partial_files"].append({"path":str(p.relative_to(r)),"bytes":p.stat().st_size,"sha256":hashlib.sha256(p.read_bytes()).hexdigest()})
for name in ["EH_RECOVERY_STOP.json","IDENTITY_EH_RECOVERY_01_EXIT.json","LEGACY_REFERENCE_STOP.json",
             "IDENTITY_LEGACY_REFERENCE_01_EXIT.json","IDENTITY_LEGACY_GUARD_01_EXIT.json","IDENTITY_LEGACY_GUARD_02_EXIT.json"]:
 p=r/"receipts"/name
 if p.exists():o[name]=json.loads(p.read_text())
o["scientific_stage_starts"]=[p.name for p in (r/"receipts").glob("*_STARTED.json") if any(s in p.name for s in ["IDENTITY_RNA_","IDENTITY_TCR_"])]
o["scientific_tables"]=[p.name for p in (r/"tables").glob("*")]
print(json.dumps(o))
