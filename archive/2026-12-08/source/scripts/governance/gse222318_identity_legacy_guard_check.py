from pathlib import Path
import json
r=Path("/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1")
out={}
out["guard_stderr"]=(r/"logs/IDENTITY_LEGACY_GUARD_01.stderr").read_text()
out["task_processes"]=[]
for p in Path("/proc").iterdir():
 if p.name.isdigit():
  try:
   cmd=(p/"cmdline").read_bytes().replace(b"\x00",b" ").decode(errors="replace")
   if str(r/"code/gse222318_identity_legacy") in cmd:
    st=(p/"stat").read_text().split()
    out["task_processes"].append({"pid":int(p.name),"ppid":st[3],"state":st[2],"cmd":cmd})
  except (FileNotFoundError,PermissionError,ProcessLookupError):pass
for name in ["LEGACY_GUARD_ADJUSTMENT.json","LEGACY_GUARD_ADJUSTMENT_COMPLETE.json","IDENTITY_LEGACY_GUARD_01_EXIT.json"]:
 p=r/"receipts"/name
 if p.exists():out[name]=json.loads(p.read_text())
for key in ["old_supervisor","existing_official_reader"]:
 x=out.get("LEGACY_GUARD_ADJUSTMENT.json",{}).get(key)
 if x:
  p=Path("/proc")/str(x["pid"])/"stat"
  out[key+"_current_state"]=p.read_text().split()[2] if p.exists()else"ABSENT"
print(json.dumps(out))
