"""One bounded upload of already-verified PUBLIC reference to authorized SSH server."""
from pathlib import Path
import json,hashlib,tarfile,subprocess,datetime,base64,time
root=Path(__file__).resolve().parents[2];n=root/"results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1"
assert not (n/"receipts/CONNECTION_STOP.json").exists()
source=n/"sources/MONACO_GYPSUM_LOCAL_20240226"
local=json.loads((n/"receipts/LOCAL_REFERENCE_COMPLETE.json").read_text());assert local["status"]=="PASS"
manifest=json.loads((source/"..manifest").read_text())
archive=n/"sources/MONACO_GYPSUM_LOCAL_20240226.tar"
assert not archive.exists()
with tarfile.open(archive,"w")as tar:
 for rel in list(manifest)+["..manifest","..summary"]:
  tar.add(source/rel,arcname=rel,recursive=False)
sha=hashlib.sha256(archive.read_bytes()).hexdigest()
remote=r'''
from pathlib import Path
import sys,json,tarfile,hashlib,datetime,os
root=Path("/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1")
dst=root/"sources/MONACO_GYPSUM_LOCAL_20240226";assert not dst.exists(),"Existing destination; inspect instead of overwriting"
archive=root/"sources/MONACO_GYPSUM_LOCAL_20240226_UPLOAD.tar"
with archive.open("xb")as f:
 while True:
  data=sys.stdin.buffer.read(1024*1024)
  if not data:break
  f.write(data)
assert archive.stat().st_size==EXPECTED_BYTES
assert hashlib.sha256(archive.read_bytes()).hexdigest()==EXPECTED_SHA
with tarfile.open(archive)as tar:
 members=tar.getmembers()
 assert all(x.isfile() and not Path(x.name).is_absolute() and ".." not in Path(x.name).parts for x in members)
 manifest=json.load(tar.extractfile("..manifest"))
 assert set(x.name for x in members)==set(manifest)|{"..manifest","..summary"}
 staging=root/"sources/MONACO_GYPSUM_LOCAL_20240226_STAGING";staging.mkdir(exist_ok=False)
 for x in members:
  p=staging/x.name;p.parent.mkdir(parents=True,exist_ok=True)
  p.write_bytes(tar.extractfile(x).read())
 rows=[]
 for rel,item in manifest.items():
  data=(staging/rel).read_bytes()
  assert len(data)==item["size"] and hashlib.md5(data).hexdigest()==item["md5sum"],rel
  rows.append(dict(path=rel,bytes=len(data),md5=hashlib.md5(data).hexdigest(),sha256=hashlib.sha256(data).hexdigest(),pass_check=True))
 staging.rename(dst)
record=dict(status="PASS",time_UTC=datetime.datetime.now(datetime.timezone.utc).isoformat(),archive_sha256=EXPECTED_SHA,archive_bytes=EXPECTED_BYTES,components=rows,external_network_download=False)
(root/"receipts/LOCAL_REFERENCE_SERVER_TRANSFER.json").write_text(json.dumps(record,indent=2))
print(json.dumps(record))
'''.replace("EXPECTED_BYTES",str(archive.stat().st_size)).replace("EXPECTED_SHA",repr(sha))
command="python3 -c \"import base64;exec(base64.b64decode('"+base64.b64encode(remote.encode()).decode()+"'))\""
ssh=["ssh","-vv","-p","8061","-o","BatchMode=yes","-o","ConnectionAttempts=1","-o","ConnectTimeout=15",
     "-o","StrictHostKeyChecking=yes","-o","UpdateHostKeys=no","t130627@biotrainee.cn",command]
log=n/"logs/IDENTITY_LOCAL_REFERENCE_UPLOAD_01";log.mkdir(exist_ok=False)
(log/"remote_payload.py").write_text(remote,encoding="utf-8")
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
for attempt in (1,2):
 start=now();timedout=False
 try:
  with archive.open("rb")as f:p=subprocess.run(ssh,stdin=f,capture_output=True,timeout=180)
  out,err,rc=p.stdout,p.stderr,p.returncode
 except subprocess.TimeoutExpired as e:
  out,err,rc=e.stdout or b"",e.stderr or b"",None;timedout=True
 (log/f"attempt{attempt}.stdout").write_bytes(out);(log/f"attempt{attempt}.stderr").write_bytes(err)
 text=err.decode(errors="replace");stage="REMOTE_EXEC" if "Sending command:" in text else "CONNECT"
 record=dict(start=start,end=now(),target="t130627@biotrainee.cn:8061",attempt=attempt,timeout=timedout,exit_code=rc,stage=stage,archive_sha256=sha,archive_bytes=archive.stat().st_size,command="ssh [frozen options] python3 -c [recorded public-reference upload payload]")
 (log/f"attempt{attempt}.json").write_text(json.dumps(record,indent=2));print(json.dumps(record),flush=True)
 if rc==0:
  rec=json.loads(out);(n/"receipts/LOCAL_REFERENCE_SERVER_TRANSFER.json").write_text(json.dumps(rec,indent=2))
  print(json.dumps({"status":rec["status"],"components":len(rec["components"])}));break
 hard=any(s in text for s in ("Permission denied","Host key verification failed","REMOTE HOST IDENTIFICATION HAS CHANGED"))
 transient=timedout or any(s in text.lower() for s in ("could not resolve hostname","connection closed","connection reset","connection timed out","maxstartups"))
 if stage=="REMOTE_EXEC" or hard or not transient or attempt==2:
  record["uncertain_remote_outcome"]=stage=="REMOTE_EXEC" and (rc is None or rc==255)
  (n/"receipts/CONNECTION_STOP.json").write_text(json.dumps(record,indent=2))
  raise RuntimeError("STOP; inspect exact outcome before any resend")
 time.sleep(60)
