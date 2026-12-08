from pathlib import Path
import sys,json,subprocess,datetime,hashlib
root=Path(sys.argv[1]);receipts=root/"receipts"
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
try:
    ref=json.loads((receipts/"LEGACY_REFERENCE_PASS.json").read_text())
    assert ref["status"]=="PASS"
    p=root/ref["reference_path"]
    assert p.resolve().is_relative_to((root/"sources").resolve())
    assert hashlib.sha256(p.read_bytes()).hexdigest()==ref["reference_sha256"]
    stages=[("IDENTITY_RNA_01","gse222318_identity_rna_legacy.R","RNA_IDENTITY_COMPLETE.json"),
            ("IDENTITY_TCR_01","gse222318_identity_tcr.R","TCR_COMPLETE.json")]
    for label,entry,done in stages:
        assert not (receipts/(label+"_STARTED.json")).exists(),"Existing scientific stage: inspect before any continuation"
    for label,entry,done in stages:
        with (root/"logs"/(label+".stdout")).open("xb") as out,(root/"logs"/(label+".stderr")).open("xb") as err:
            q=subprocess.Popen(["Rscript",str(root/"code"/entry),str(root)],cwd=root,
                               stdin=subprocess.DEVNULL,stdout=out,stderr=err)
            (receipts/(label+"_STARTED.json")).write_text(json.dumps({"pid":q.pid,"stage":label,"entry":entry,"start_UTC":now()}))
            print(label,"STARTED",q.pid,flush=True);rc=q.wait()
        (receipts/(label+"_EXIT.json")).write_text(json.dumps({"exit_code":rc,"end_UTC":now()}))
        assert rc==0,f"{label} failed exit {rc}; inspect logs, no automatic rerun"
        record=json.loads((receipts/done).read_text());assert record["status"]=="PASS"
        print(label,"COMPLETE",json.dumps(record),flush=True)
    (receipts/"PIPELINE_LEGACY_COMPLETE.json").write_text(json.dumps({"status":"PASS","end_UTC":now()}))
except Exception as e:
    (receipts/"PIPELINE_LEGACY_STOP.json").write_text(json.dumps({"status":"STOP","error":str(e),"time_UTC":now()}))
    raise
