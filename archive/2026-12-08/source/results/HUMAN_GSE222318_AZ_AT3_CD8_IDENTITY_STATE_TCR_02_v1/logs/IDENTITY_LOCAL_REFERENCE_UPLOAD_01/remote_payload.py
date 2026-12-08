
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
assert archive.stat().st_size==24258560
assert hashlib.sha256(archive.read_bytes()).hexdigest()=='1e2aea796f25f5cf762c885a3dfea9909562994ba6d161d259a99012336e3189'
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
record=dict(status="PASS",time_UTC=datetime.datetime.now(datetime.timezone.utc).isoformat(),archive_sha256='1e2aea796f25f5cf762c885a3dfea9909562994ba6d161d259a99012336e3189',archive_bytes=24258560,components=rows,external_network_download=False)
(root/"receipts/LOCAL_REFERENCE_SERVER_TRANSFER.json").write_text(json.dumps(record,indent=2))
print(json.dumps(record))
