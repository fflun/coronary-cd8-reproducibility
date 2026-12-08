"""Reuse project OpenSSH transfer, stream only approved complete input files.

No downloads, no overwrites, no VDJ start. Partial transfer means inspect first.
"""
from pathlib import Path
import datetime, hashlib, json, os, shlex, shutil, subprocess, tarfile, time

ROOT = Path(__file__).resolve().parents[2]
TASK = ROOT / "results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1"
RUN = TASK / "run_ref710_01"
REMOTE = "/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1/run_ref710_01"
def now(): return datetime.datetime.now(datetime.timezone.utc).isoformat()
assert not (TASK / "receipts/CONNECTION_STOP.json").exists()
refname = "refdata-cellranger-vdj-GRCh38-alts-ensembl-7.1.0.tar.gz"
src = Path("C:/Users/CYZ20/Downloads") / refname
assert src.stat().st_size == 3370702
with src.open("rb") as h: assert hashlib.file_digest(h, "md5").hexdigest() == "65b5b033723b07fc1bb5375e5645761c"
with tarfile.open(src, "r:gz") as tf:
    members = tf.getmembers()
    assert all(not m.name.startswith("/") and ".." not in Path(m.name).parts and not m.issym() and not m.islnk() for m in members)
    meta = [m for m in members if m.name.endswith("/reference.json")]
    assert len(meta) == 1
    metadata = json.load(tf.extractfile(meta[0]))
    assert str(metadata["version"]) == "7.1.0"
    assert metadata["type"] == "V(D)J Reference"
localref = RUN / "inputs" / refname
assert not localref.exists(), "Inspect existing reference rather than overwrite"
shutil.copyfile(src, localref)
manifest = json.loads((RUN / "receipts/FINAL_INPUT_MANIFEST.json").read_text())["complete_files"]
manifest.append(dict(file=refname, bytes=3370702, md5_actual="65b5b033723b07fc1bb5375e5645761c",
                     sha256=hashlib.sha256(localref.read_bytes()).hexdigest()))
bridge = RUN / "inputs/AZ_AT3_RNA_COLUMN_BRIDGE.csv"
manifest.append(dict(file=bridge.name, bytes=bridge.stat().st_size,
                     md5_actual=hashlib.md5(bridge.read_bytes()).hexdigest(),
                     sha256=hashlib.sha256(bridge.read_bytes()).hexdigest()))
for item in manifest:
    assert (RUN / "inputs" / item["file"]).stat().st_size == item["bytes"]
(RUN / "receipts/REFERENCE_LOCAL_VERIFIED.json").write_text(json.dumps(
    dict(time=now(), source=str(src), library_id="libfile_d6691f65d6588191ad0150f8965192ba",
         reference=manifest[-2], metadata=metadata, tar_members=len(members)), indent=2))
receiver = """
import sys,tarfile,hashlib,json,os,datetime
from pathlib import Path
root=Path(REMOTE)
expected={x['file']:x for x in MANIFEST}
assert not (root/'runs/AZ_AT3_CR501_REF710').exists()
assert not (root/'receipts/INPUT_TRANSFER_COMPLETE.json').exists()
for name in expected:
 assert not (root/'inputs'/name).exists()
 assert not (root/'inputs'/(name+'.transfer.partial')).exists()
results=[]
with tarfile.open(fileobj=sys.stdin.buffer,mode='r|') as tf:
 for member in tf:
  assert member.isfile() and member.name in expected
  assert member.name not in [x['file'] for x in results]
  exp=expected[member.name];assert member.size==exp['bytes']
  dst=root/'inputs'/(member.name+'.transfer.partial')
  md5=hashlib.md5();sha=hashlib.sha256();n=0
  with tf.extractfile(member) as inp,dst.open('xb') as out:
   while True:
    b=inp.read(8388608)
    if not b:break
    out.write(b);md5.update(b);sha.update(b);n+=len(b)
   out.flush();os.fsync(out.fileno())
  receipt=dict(file=member.name,bytes=n,md5=md5.hexdigest(),sha256=sha.hexdigest())
  receipt['pass']=n==exp['bytes'] and receipt['md5']==exp['md5_actual'] and receipt['sha256']==exp['sha256']
  (root/'receipts'/(member.name+'.TRANSFER.json')).write_text(json.dumps(receipt,indent=2))
  print(json.dumps(receipt),flush=True)
  assert receipt['pass']
  dst.rename(root/'inputs'/member.name);results.append(receipt)
assert len(results)==len(expected)
receipt=dict(status='PASS',time=datetime.datetime.utcnow().isoformat()+'Z',files=results)
(root/'receipts/INPUT_TRANSFER_COMPLETE.json').write_text(json.dumps(receipt,indent=2))
print(json.dumps(receipt),flush=True)
""".replace("REMOTE", repr(REMOTE)).replace("MANIFEST", repr(manifest))
argv = ["ssh","-vv","-p","8061","-o","BatchMode=yes","-o","ConnectionAttempts=1",
        "-o","ConnectTimeout=15","-o","StrictHostKeyChecking=yes","-o","UpdateHostKeys=no",
        "t130627@biotrainee.cn","python3 -u -c "+shlex.quote(receiver)]
folder = TASK / "logs/REF710_INPUT_TRANSFER_01"
folder.mkdir(exist_ok=False)
(folder / "receiver.py").write_text(receiver)
for attempt in (1,2):
    start=now();error=None
    with (folder/f"attempt{attempt}.stdout").open("xb") as stdout,(folder/f"attempt{attempt}.stderr").open("xb") as stderr:
        proc=subprocess.Popen(argv,stdin=subprocess.PIPE,stdout=stdout,stderr=stderr)
        try:
            with tarfile.open(fileobj=proc.stdin,mode="w|") as tf:
                for item in manifest:
                    tf.add(RUN/"inputs"/item["file"],arcname=item["file"],recursive=False)
            proc.stdin.close()
            rc=proc.wait(timeout=1800)
        except Exception as exc:
            error=repr(exc)
            if proc.stdin and not proc.stdin.closed:
                try:proc.stdin.close()
                except OSError:pass
            try:rc=proc.wait(timeout=20)
            except subprocess.TimeoutExpired:proc.kill();proc.wait();rc=None
    err=(folder/f"attempt{attempt}.stderr").read_text(errors="replace")
    stage="REMOTE_EXEC" if "Sending command:" in err else "TRANSPORT"
    record=dict(start=start,end=now(),target="t130627@biotrainee.cn:8061",
                action="approved research inputs and user-provided reference upload",
                attempt=attempt,exit_code=rc,error=error,stage=stage)
    (folder/f"attempt{attempt}.json").write_text(json.dumps(record,indent=2))
    print(json.dumps(record),flush=True)
    if rc==0 and error is None:
        receipt=json.loads((folder/f"attempt{attempt}.stdout").read_text().splitlines()[-1])
        (RUN/"receipts/REMOTE_INPUT_TRANSFER_COMPLETE.json").write_text(json.dumps(receipt,indent=2))
        print(json.dumps(receipt),flush=True)
        break
    hard=any(x in err for x in ["Permission denied","Host key verification failed","REMOTE HOST IDENTIFICATION HAS CHANGED"])
    transient=any(x in err.lower() for x in ["could not resolve hostname","connection closed","connection reset","connection timed out","maxstartups"])
    if stage=="REMOTE_EXEC" or hard or not transient or attempt==2:
        record["uncertain_remote_outcome"]=stage=="REMOTE_EXEC"
        (TASK/"receipts/CONNECTION_STOP.json").write_text(json.dumps(record,indent=2))
        raise RuntimeError("STOP; inspect remote partials before recovery")
    print("Transient connection failure; wait 60 seconds for sole retry.",flush=True)
    time.sleep(60)
