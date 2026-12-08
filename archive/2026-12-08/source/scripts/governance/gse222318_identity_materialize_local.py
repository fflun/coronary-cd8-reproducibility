"""Materialize published bytes locally; preserve user's downloaded source."""
from pathlib import Path
import json,hashlib,base64,shutil,datetime
root=Path(__file__).resolve().parents[2]
n=root/"results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1"
dest=n/"sources/MONACO_GYPSUM_LOCAL_20240226"
dest.mkdir(exist_ok=False)
audit=json.loads((n/"receipts/IDENTITY_LOCAL_MATERIALIZATION_AUDIT_01.json").read_text())
for name in ["..manifest","..summary"]:(dest/name).write_bytes(base64.b64decode(audit[name]))
manifest=json.loads((dest/"..manifest").read_text())
orig=Path(r"C:\Users\CYZ20\Downloads\celldex_monaco_immune_2024-02-26_assays_0_array.h5")
raw=orig.read_bytes()
assert len(raw)==24050007 and hashlib.md5(raw).hexdigest()=="387ad77c59a41da5129af7653d469b97"
assert raw[:8]==b"\x89HDF\r\n\x1a\n"
p=dest/"assays/0/array.h5";p.parent.mkdir(parents=True);shutil.copy2(orig,p)
records=[{"path":"assays/0/array.h5","materialization":"user browser download, copied locally, original preserved",
          "source_file":str(orig),"bytes":len(raw),"md5":hashlib.md5(raw).hexdigest(),"sha256":hashlib.sha256(raw).hexdigest()}]
for x in audit["existing_components"]:
    assert x["matches_manifest"]
    p=dest/x["path"];p.parent.mkdir(parents=True,exist_ok=True);raw=base64.b64decode(x["base64"])
    assert hashlib.md5(raw).hexdigest()==manifest[x["path"]]["md5sum"]
    p.write_bytes(raw)
    records.append({"path":x["path"],"materialization":"reused previously cached published bytes; no new public download",
                    "bytes":len(raw),"md5":hashlib.md5(raw).hexdigest(),"sha256":hashlib.sha256(raw).hexdigest()})
missing=[k for k in manifest if not(dest/k).is_file()]
receipt={"status":"USER_H5_VERIFIED_SMALL_COMPONENTS_PENDING","time_UTC":datetime.datetime.now(datetime.timezone.utc).isoformat(),
         "local_directory":str(dest),"original_download_preserved":True,"components":records,"missing":missing,
         "public_download_policy":"user PC/network only; scientific server receives files and computes only"}
(n/"receipts/USER_H5_LOCAL_MATERIALIZATION.json").write_text(json.dumps(receipt,indent=2),encoding="utf-8")
print(json.dumps({"status":receipt["status"],"verified":len(records),"missing":missing,"user_H5_sha256":records[0]["sha256"]}))
