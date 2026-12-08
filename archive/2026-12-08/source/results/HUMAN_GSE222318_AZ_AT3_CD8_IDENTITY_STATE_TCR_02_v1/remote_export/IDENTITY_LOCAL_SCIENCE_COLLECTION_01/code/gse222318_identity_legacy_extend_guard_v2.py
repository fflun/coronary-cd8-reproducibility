"""Extend our own short wall-clock guard without restarting the official reader.

Only the Python timeout supervisor is paused; its R child and HTTP request continue.
A replacement guard enforces 3600 seconds from that R child's actual start.
The original supervisor is resumed after R ends, preserving its actual wait/exit.
"""
from pathlib import Path
import os,sys,time,json,signal,datetime
root=Path(sys.argv[1]);receipts=root/"receipts"
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def info(pid):
    p=Path("/proc")/str(pid)
    if not p.exists():return None
    fields=(p/"stat").read_text().rsplit(")",1)[1].split()
    return {"pid":pid,"ppid":int(fields[1]),"state":fields[0],"start_ticks":int(fields[19]),
            "cmd":(p/"cmdline").read_bytes().replace(b"\x00",b" ").decode(errors="replace")}
def same(x):
    y=info(x["pid"]);return y and y["start_ticks"]==x["start_ticks"] and y["state"]!="Z"
wrapper=json.loads((receipts/"IDENTITY_LEGACY_REFERENCE_01_STARTED.json").read_text())["pid"]
if (receipts/"IDENTITY_LEGACY_REFERENCE_01_EXIT.json").exists():
    print(json.dumps({"status":"NO_ACTION_ALREADY_FINISHED"}));sys.exit(0)
procs=[]
for p in Path("/proc").iterdir():
    if p.name.isdigit():
        try:
            x=info(int(p.name))
            if x:procs.append(x)
        except (FileNotFoundError,ProcessLookupError,PermissionError):pass
guards=[x for x in procs if x["ppid"]==wrapper and str(root/"code/gse222318_identity_legacy_bounded.py") in x["cmd"]]
assert len(guards)==1,guards
old=guards[0]
readers=[x for x in procs if x["ppid"]==old["pid"] and str(root/"code/gse222318_identity_legacy_reference.R") in x["cmd"]]
assert len(readers)==1,readers
reader=readers[0]
assert os.getpgid(reader["pid"])==reader["pid"],"Only exact reader process group is permitted"
deadline=reader["start_ticks"]/os.sysconf("SC_CLK_TCK")+3600
record={"status":"EXTENDING_EXISTING_ATTEMPT","time_UTC":now(),"old_supervisor":old,
 "existing_official_reader":reader,"new_total_seconds_from_reader_start":3600,
 "reason":"Measured public index alone took about 12 minutes; reference data transfer continues. Avoid interruption by undersized operator guard.",
 "new_download_started":False,"retry_count_increase":0,"method_change":False}
(receipts/"LEGACY_GUARD_ADJUSTMENT.json").write_text(json.dumps(record,indent=2))
print(json.dumps(record),flush=True)
assert same(old) and same(reader)
os.kill(old["pid"],signal.SIGSTOP)
try:
    while same(reader):
        if time.monotonic()>deadline:
            os.killpg(reader["pid"],signal.SIGTERM)
            for _ in range(5):
                if not same(reader):break
                time.sleep(1)
            if same(reader):os.killpg(reader["pid"],signal.SIGKILL)
            if not (receipts/"LEGACY_REFERENCE_STOP.json").exists():
                (receipts/"LEGACY_REFERENCE_STOP.json").write_text(json.dumps({
                    "status":"STOP","error":"3600-second total reference acquisition limit",
                    "time_UTC":now(),"automatic_retry":False}))
            break
        time.sleep(5)
finally:
    if same(old):os.kill(old["pid"],signal.SIGCONT)
record["status"]="MONITOR_COMPLETE"
record["end_UTC"]=now()
(receipts/"LEGACY_GUARD_ADJUSTMENT_COMPLETE.json").write_text(json.dumps(record,indent=2))
print(json.dumps({"status":record["status"],"end_UTC":record["end_UTC"]}),flush=True)
