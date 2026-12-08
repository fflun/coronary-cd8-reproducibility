from pathlib import Path
import subprocess,sys,time,json
root=Path(__file__).resolve().parents[2]
n=root/"results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1"
for i in range(1,81):
    label=f"IDENTITY_EH_RECOVERY_WATCH_{i:02d}"
    assert not (n/"logs"/label).exists()
    p=subprocess.run([sys.executable,str(root/"scripts/governance/gse222318_identity_transport.py"),
        label,"scripts/governance/gse222318_identity_eh_recovery_poll.py"],capture_output=True,text=True)
    if p.returncode:
        print(p.stdout,p.stderr,flush=True);raise SystemExit(p.returncode)
    x=json.loads((n/"receipts"/(label+".json")).read_text())
    terminal={k:v for k,v in x.items() if k in ["EH_RECOVERY_STOP.json","LEGACY_REFERENCE_OFFLINE_STOP.json",
        "LEGACY_REFERENCE_PASS.json","IDENTITY_EH_RECOVERY_01_EXIT.json"]}
    print(json.dumps({"poll":i,"partials":x.get("partial_files"),"process":x.get("process"),"terminal":terminal}),flush=True)
    if terminal:break
    time.sleep(45)
