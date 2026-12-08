"""Reuse frozen project OpenSSH route. No security or credential changes."""
from pathlib import Path
import datetime
import hashlib
import json
import subprocess
import sys
import time

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/"results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1"
SSH=['ssh','-vv','-p','8061','-o','BatchMode=yes','-o','ConnectionAttempts=1',
     '-o','ConnectTimeout=15','-o','StrictHostKeyChecking=yes','-o','UpdateHostKeys=no',
     't130627@biotrainee.cn','python3 -']
def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()
label, script = sys.argv[1:3]
assert "/" not in label and "\\" not in label
assert not (OUT/"receipts/CONNECTION_STOP.json").exists(), "STOP persists until explicit recovery"
folder=OUT/"logs"/label
folder.mkdir(exist_ok=False)
payload=(ROOT/script).read_bytes()
(folder/"payload.py").write_bytes(payload)
for attempt in (1,2):
    began=now(); timedout=False
    try:
        p=subprocess.run(SSH,input=payload,capture_output=True,timeout=55)
        stdout,stderr,rc=p.stdout,p.stderr,p.returncode
    except subprocess.TimeoutExpired as e:
        stdout,stderr,rc=e.stdout or b"",e.stderr or b"",None;timedout=True
    text=stderr.decode(errors="replace")
    stage="REMOTE_EXEC" if "Sending command:" in text else "AUTH" if "Authenticated to " in text else "TCP" if "Connection established" in text else "DNS_OR_TRANSPORT"
    record=dict(start=began,end=now(),target="t130627@biotrainee.cn:8061",
                argv=SSH,payload_sha256=hashlib.sha256(payload).hexdigest(),
                attempt=attempt,exit_code=rc,timeout=timedout,stage=stage)
    (folder/f"attempt{attempt}.stdout").write_bytes(stdout)
    (folder/f"attempt{attempt}.stderr").write_bytes(stderr)
    (folder/f"attempt{attempt}.json").write_text(json.dumps(record,indent=2),encoding="utf-8")
    print(json.dumps(record),flush=True)
    if rc==0:
        parsed=json.loads(stdout.decode())
        (OUT/"receipts"/f"{label}.json").write_text(json.dumps(parsed,indent=2),encoding="utf-8")
        print(json.dumps(parsed),flush=True)
        sys.exit(0)
    if stage=="REMOTE_EXEC" and rc not in (None,255):
        raise RuntimeError("Remote program failed; inspect logs, not a connection retry")
    hard=any(x in text for x in ("Permission denied","Host key verification failed","REMOTE HOST IDENTIFICATION HAS CHANGED"))
    transient=timedout or any(x in text.lower() for x in ("could not resolve hostname","connection closed","connection reset","connection timed out","maxstartups"))
    if hard or not transient or attempt==2 or stage=="REMOTE_EXEC":
        record["uncertain_remote_outcome"]=stage=="REMOTE_EXEC"
        (OUT/"receipts/CONNECTION_STOP.json").write_text(json.dumps(record,indent=2),encoding="utf-8")
        raise RuntimeError("STOP; preserve logs. If remote outcome uncertain inspect task before resending.")
    print("Transient failure: wait 60 seconds, one retry only.",flush=True)
    time.sleep(60)
