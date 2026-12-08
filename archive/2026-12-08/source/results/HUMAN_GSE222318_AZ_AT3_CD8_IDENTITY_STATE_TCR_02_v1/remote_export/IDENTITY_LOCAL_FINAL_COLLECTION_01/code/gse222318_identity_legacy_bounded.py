"""One official legacy acquisition invocation, bounded; no fallback or retry."""
from pathlib import Path
import subprocess,sys,json,os,signal,datetime
root=Path(sys.argv[1])
p=subprocess.Popen(["Rscript",str(root/"code/gse222318_identity_legacy_reference.R"),str(root)],start_new_session=True)
try: rc=p.wait(timeout=900)
except subprocess.TimeoutExpired:
    os.killpg(p.pid,signal.SIGTERM)
    try:p.wait(timeout=5)
    except subprocess.TimeoutExpired:os.killpg(p.pid,signal.SIGKILL);p.wait()
    (root/"receipts/LEGACY_REFERENCE_STOP.json").write_text(json.dumps({
        "status":"STOP","error":"900-second bounded acquisition timeout","automatic_retry":False,
        "time_UTC":datetime.datetime.now(datetime.timezone.utc).isoformat()}))
    raise
sys.exit(rc)
