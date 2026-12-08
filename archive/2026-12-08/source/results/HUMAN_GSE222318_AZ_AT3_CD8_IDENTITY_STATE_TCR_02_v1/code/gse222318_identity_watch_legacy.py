"""Observe the already-running job with bounded read-only polls; never launch it."""
from pathlib import Path
import subprocess,sys,time,json
root=Path(__file__).resolve().parents[2]
n=root/"results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1"
for i in range(1,21):
    label=f"IDENTITY_LEGACY_WATCH_{i:02d}"
    assert not (n/"logs"/label).exists(),"Use a new observation sequence; preserve existing logs"
    p=subprocess.run([sys.executable,str(root/"scripts/governance/gse222318_identity_transport.py"),
      label,"scripts/governance/gse222318_identity_poll_legacy.py"],capture_output=True,text=True)
    if p.returncode:
        print(p.stdout,p.stderr,flush=True);raise SystemExit(p.returncode)
    x=json.loads((n/"receipts"/(label+".json")).read_text())
    status={k:v for k,v in x.items() if k in ["LEGACY_REFERENCE_PASS.json","LEGACY_REFERENCE_STOP.json","IDENTITY_LEGACY_REFERENCE_01_EXIT.json"]}
    print(json.dumps({"poll":i,"legacy_cache":x.get("legacy_cache"),"terminal":status,
          "active":x.get("IDENTITY_LEGACY_REFERENCE_01")}),flush=True)
    if status:break
    time.sleep(45)
