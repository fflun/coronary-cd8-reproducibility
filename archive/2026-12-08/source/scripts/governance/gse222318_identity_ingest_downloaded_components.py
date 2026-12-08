"""Read user Downloads, match expected official bytes, preserve originals."""
from pathlib import Path
import hashlib,json,shutil,datetime
root=Path(__file__).resolve().parents[2];n=root/"results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1"
d=n/"sources/MONACO_GYPSUM_LOCAL_20240226";manifest=json.loads((d/"..manifest").read_text())
downloads=Path(r"C:\Users\CYZ20\Downloads")
candidates=[p for p in downloads.iterdir() if p.is_file() and "monaco" in p.name.lower()
            and not p.name.endswith((".crdownload",".part"))]
byhash={}
sizes={x["size"]for x in manifest.values()}
for p in candidates:
 if p.stat().st_size in sizes:
  raw=p.read_bytes();byhash.setdefault((len(raw),hashlib.md5(raw).hexdigest()),[]).append(p)
rows=[]
for name,item in manifest.items():
 p=d/name;copied_from=None
 if not p.exists():
  matches=byhash.get((item["size"],item["md5sum"]),[])
  if matches:
   src=max(matches,key=lambda x:x.stat().st_mtime)
   p.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(src,p);copied_from=str(src)
 present=p.is_file()
 raw=p.read_bytes() if present else b""
 ok=present and len(raw)==item["size"] and hashlib.md5(raw).hexdigest()==item["md5sum"]
 if present:assert ok,f"Published checksum mismatch: {name}"
 rows.append({"path":name,"expected_bytes":item["size"],"expected_md5":item["md5sum"],
              "pass":ok,"copied_from":copied_from,"actual_sha256":hashlib.sha256(raw).hexdigest() if present else None})
receipt={"status":"PASS" if all(x["pass"]for x in rows)else"PENDING_SMALL_COMPONENTS",
 "time_UTC":datetime.datetime.now(datetime.timezone.utc).isoformat(),"local_directory":str(d),
 "original_downloads_preserved":True,"components":rows}
path=n/"receipts"/("LOCAL_REFERENCE_COMPLETE.json" if receipt["status"]=="PASS" else "LOCAL_REFERENCE_COMPONENT_STATUS.json")
path.write_text(json.dumps(receipt,indent=2),encoding="utf-8")
print(json.dumps({"status":receipt["status"],"verified":sum(x["pass"]for x in rows),"missing":[x["path"]for x in rows if not x["pass"]]}))
