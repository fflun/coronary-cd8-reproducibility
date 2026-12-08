"""Run frozen stages once after exact official object is materialized offline."""
from pathlib import Path
import sys,json,subprocess,datetime
root=Path(sys.argv[1]);receipts=root/"receipts"
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
try:
 assert json.loads((receipts/"LOCAL_REFERENCE_SERVER_TRANSFER.json").read_text())["status"]=="PASS"
 stages=[("IDENTITY_REFERENCE_VALIDATE_01","gse222318_identity_reference_validate_local.R","ENVIRONMENT_REFERENCE_PASS.json"),
         ("IDENTITY_RNA_01","gse222318_identity_rna.R","RNA_IDENTITY_COMPLETE.json"),
         ("IDENTITY_TCR_01","gse222318_identity_tcr.R","TCR_COMPLETE.json")]
 for label,entry,done in stages:
  assert not (receipts/(label+"_STARTED.json")).exists(),"Existing stage: inspect; do not relaunch"
  with (root/"logs"/(label+".stdout")).open("xb")as out,(root/"logs"/(label+".stderr")).open("xb")as err:
   p=subprocess.Popen(["Rscript",str(root/"code"/entry),str(root)],cwd=root,stdin=subprocess.DEVNULL,stdout=out,stderr=err)
   (receipts/(label+"_STARTED.json")).write_text(json.dumps({"pid":p.pid,"stage":label,"entry":entry,"start_UTC":now()}))
   print(label,"STARTED",p.pid,flush=True);rc=p.wait()
  (receipts/(label+"_EXIT.json")).write_text(json.dumps({"exit_code":rc,"end_UTC":now()}))
  assert rc==0,f"{label} failed exit {rc}; inspect, no automatic retry"
  record=json.loads((receipts/done).read_text());assert record["status"]=="PASS"
  print(label,"COMPLETE",json.dumps(record),flush=True)
 (receipts/"PIPELINE_LOCAL_COMPLETE.json").write_text(json.dumps({"status":"PASS","end_UTC":now()}))
except Exception as e:
 (receipts/"PIPELINE_LOCAL_STOP.json").write_text(json.dumps({"status":"STOP","error":str(e),"time_UTC":now()}));raise
