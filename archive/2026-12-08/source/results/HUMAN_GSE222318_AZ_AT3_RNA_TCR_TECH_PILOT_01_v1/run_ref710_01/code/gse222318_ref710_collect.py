"""Collect bounded technical outputs from the approved pilot; no raw FASTQ copy."""
from pathlib import Path
import datetime,hashlib,json,shlex,subprocess,tarfile,time
ROOT=Path(__file__).resolve().parents[2]
TASK=ROOT/"results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1"
RUN=TASK/"run_ref710_01"
assert not (TASK/"receipts/CONNECTION_STOP.json").exists()
remote=r'''
from pathlib import Path
import sys,tarfile,io,json,hashlib
r=Path("/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1/run_ref710_01")
done=json.loads((r/"receipts/VDJ_WORKER_COMPLETED.json").read_text())
assert done["status"]=="VDJ_AND_TECHNICAL_OVERLAP_COMPLETE",done
files=[r/"RUN_CONFIG.json"]
for folder in ["receipts","preflight","code","tables","logs"]:
 for p in (r/folder).rglob("*"):
  if p.is_file() and not p.is_symlink():files.append(p)
out=r/"runs/AZ_AT3_CR501_REF710/outs"
names=["metrics_summary.csv","filtered_contig_annotations.csv","all_contig_annotations.csv",
 "web_summary.html","clonotypes.csv","filtered_contig.fasta","consensus_annotations.csv",
 "consensus.fasta","airr_rearrangement.tsv"]
files += [out/n for n in names if (out/n).is_file()]
if (out/"vdj_reference").exists():
 files += [p for p in (out/"vdj_reference").rglob("*") if p.is_file() and not p.is_symlink()]
pipe=out.parent
files += [pipe/n for n in ["_invocation","_versions","_log","_timestamp","_perf","_finalstate","_complete"] if (pipe/n).is_file()]
manifest=[]
for p in files:
 assert p.stat().st_size<250000000,("Unexpected large technical output",str(p))
 sha=hashlib.sha256()
 with p.open("rb") as f:
  for b in iter(lambda:f.read(8388608),b""):sha.update(b)
 manifest.append(dict(path=str(p.relative_to(r)),bytes=p.stat().st_size,sha256=sha.hexdigest()))
assert sum(x["bytes"] for x in manifest)<750000000
with tarfile.open(fileobj=sys.stdout.buffer,mode="w|") as tf:
 for p in files:tf.add(p,arcname=str(p.relative_to(r)),recursive=False)
 data=json.dumps(dict(status="PASS",files=manifest),indent=2).encode()
 member=tarfile.TarInfo("REMOTE_EXPORT_MANIFEST.json");member.size=len(data)
 tf.addfile(member,io.BytesIO(data))
'''
argv=["ssh","-vv","-p","8061","-o","BatchMode=yes","-o","ConnectionAttempts=1",
      "-o","ConnectTimeout=15","-o","StrictHostKeyChecking=yes","-o","UpdateHostKeys=no",
      "t130627@biotrainee.cn","python3 -c "+shlex.quote(remote)]
folder=TASK/"logs/REF710_OUTPUT_COLLECTION_01";folder.mkdir(exist_ok=False)
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
for attempt in (1,2):
    start=now();timeout=False;partial=folder/("attempt%d.tar.partial"%attempt)
    with partial.open("xb") as out,(folder/("attempt%d.stderr"%attempt)).open("xb") as err:
        proc=subprocess.Popen(argv,stdin=subprocess.DEVNULL,stdout=out,stderr=err)
        try:rc=proc.wait(timeout=600)
        except subprocess.TimeoutExpired:proc.kill();proc.wait();rc=None;timeout=True
    text=(folder/("attempt%d.stderr"%attempt)).read_text(errors="replace")
    stage="REMOTE_EXEC" if "Sending command:" in text else "TRANSPORT"
    receipt=dict(start=start,end=now(),target="t130627@biotrainee.cn:8061",exit_code=rc,
                 timeout=timeout,stage=stage,attempt=attempt,archive_bytes=partial.stat().st_size)
    (folder/("attempt%d.json"%attempt)).write_text(json.dumps(receipt,indent=2))
    if rc==0:
        export=RUN/"remote_export";export.mkdir(exist_ok=False)
        with tarfile.open(partial) as tf:
            for m in tf.getmembers():
                assert m.isfile() and not m.name.startswith("/") and ".." not in Path(m.name).parts
            tf.extractall(export,filter="data")
        manifest=json.loads((export/"REMOTE_EXPORT_MANIFEST.json").read_text())
        for item in manifest["files"]:
            p=export/item["path"]
            assert p.stat().st_size==item["bytes"]
            with p.open("rb") as h:assert hashlib.file_digest(h,"sha256").hexdigest()==item["sha256"]
        final=folder/"technical_outputs.tar";partial.rename(final)
        receipt.update(status="PASS",files=len(manifest["files"]),export=str(export),
                       archive_sha256=hashlib.file_digest(final.open("rb"),"sha256").hexdigest())
        (RUN/"receipts/OUTPUT_COLLECTION_COMPLETE.json").write_text(json.dumps(receipt,indent=2))
        print(json.dumps(receipt),flush=True);break
    hard=any(x in text for x in ["Permission denied","Host key verification failed","REMOTE HOST IDENTIFICATION HAS CHANGED"])
    transient=timeout or any(x in text.lower() for x in ["could not resolve hostname","connection closed","connection reset","connection timed out","maxstartups"])
    if hard or not transient or attempt==2 or (stage=="REMOTE_EXEC" and rc not in (255,None)):
        (TASK/"receipts/CONNECTION_STOP.json").write_text(json.dumps(receipt,indent=2))
        raise RuntimeError("STOP output collection; see retained archive partial and logs")
    print("Transient read-only collection failure: wait 60 seconds for sole retry",flush=True)
    time.sleep(60)
