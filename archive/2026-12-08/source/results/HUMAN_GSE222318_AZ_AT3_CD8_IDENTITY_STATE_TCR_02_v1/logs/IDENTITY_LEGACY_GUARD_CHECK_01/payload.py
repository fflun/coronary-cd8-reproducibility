from pathlib import Path
import json
r=Path("/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1")
out={}
for name in ["LEGACY_GUARD_ADJUSTMENT.json","LEGACY_GUARD_ADJUSTMENT_COMPLETE.json","IDENTITY_LEGACY_GUARD_01_EXIT.json"]:
 p=r/"receipts"/name
 if p.exists():out[name]=json.loads(p.read_text())
for key in ["old_supervisor","existing_official_reader"]:
 x=out.get("LEGACY_GUARD_ADJUSTMENT.json",{}).get(key)
 if x:
  p=Path("/proc")/str(x["pid"])/"stat"
  out[key+"_current_state"]=p.read_text().split()[2] if p.exists()else"ABSENT"
print(json.dumps(out))
