"""Bounded read-only progress checks using the existing transport/stop policy."""
from pathlib import Path
import datetime,json,subprocess,sys,time
ROOT=Path(__file__).resolve().parents[2]
TASK=ROOT/"results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1"
count=int(sys.argv[1]) if len(sys.argv)>1 else 1
assert 1<=count<=60
for index in range(count):
    label="REF710_MONITOR_"+datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%S")
    proc=subprocess.run([sys.executable,str(ROOT/"scripts/governance/gse222318_pilot_transport.py"),
        label,"scripts/governance/gse222318_ref710_poll.py"],cwd=ROOT,capture_output=True,text=True)
    if proc.returncode:
        print(json.dumps(dict(status="MONITOR_STOP",exit_code=proc.returncode,
              stdout=proc.stdout[-3000:],stderr=proc.stderr[-3000:])),flush=True)
        sys.exit(proc.returncode)
    result=json.loads((TASK/"receipts"/(label+".json")).read_text())
    done=result["receipts"].get("VDJ_WORKER_COMPLETED.json")
    lines=result["logs"].get("vdj.stdout","").splitlines()
    active=[x for x in lines if "(run:local)" in x or "(chunks_complete)" in x or "(failed)" in x or "Pipestance" in x]
    summary=dict(time=result["time"],receipt=label,completed=done,errors=result.get("errors"),
                 assembly_chunks=result.get("assembly_chunks"),
                 progress=active[-5:],processes=result["processes"],
                 stderr=result["logs"].get("vdj.stderr",""),
                 worker_stderr=result["logs"].get("vdj_worker.stderr",""))
    (TASK/"run_ref710_01/receipts/LATEST_VDJ_PROGRESS.json").write_text(json.dumps(summary,indent=2))
    print(json.dumps(summary),flush=True)
    if done or result.get("errors"):break
    if index+1<count:time.sleep(50)
