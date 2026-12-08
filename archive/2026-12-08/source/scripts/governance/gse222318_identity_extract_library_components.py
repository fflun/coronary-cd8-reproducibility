"""Validate exact authorized Library ZIP and publish only five checksum-matched files."""
from pathlib import Path
import hashlib,json,zipfile,datetime,shutil
root=Path(__file__).resolve().parents[2]
n=root/"results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1"
z=n/"sources/library_components/monaco_immune_2024-02-26_small_components.zip"
raw=z.read_bytes()
assert len(raw)==151178
assert hashlib.sha256(raw).hexdigest()=="310a4a6e333fb8b208f96b113e00e292520ae53909dc68425335311f8d108777"
attrs={key:Path(str(z)+":"+key).read_text() for key in ("user.library-file-id","user.library-file-version")}
assert attrs["user.library-file-id"]=="libfile_fda1695789388191b00167001bbef9aa"
assert attrs["user.library-file-version"]=="0"
m=n/"sources/MONACO_GYPSUM_LOCAL_20240226"
manifest=json.loads((m/"..manifest").read_text())
expected={"assays/names.json","column_data/basic_columns.h5","column_data/OBJECT","row_data/basic_columns.h5","row_data/OBJECT"}
with zipfile.ZipFile(z) as zipf:
    names=zipf.namelist()
    assert all(not Path(x).is_absolute() and ".." not in Path(x).parts and "\\" not in x for x in names)
    assert len(names)==len(set(names))
    assert expected.issubset(names)
    assert all(x in expected or x in ("CHECKSUMS.json","README.md","README.txt") for x in names)
    for rel in sorted(expected):
        data=zipf.read(rel);item=manifest[rel]
        assert len(data)==item["size"] and hashlib.md5(data).hexdigest()==item["md5sum"],rel
        p=m/rel;p.parent.mkdir(parents=True,exist_ok=True)
        if p.exists():assert p.read_bytes()==data
        else:p.write_bytes(data)
rows=[]
for rel,item in manifest.items():
    data=(m/rel).read_bytes()
    assert len(data)==item["size"] and hashlib.md5(data).hexdigest()==item["md5sum"],rel
    rows.append({"path":rel,"bytes":len(data),"md5":hashlib.md5(data).hexdigest(),"sha256":hashlib.sha256(data).hexdigest(),"pass":True})
receipt={"status":"PASS","time_UTC":datetime.datetime.now(datetime.timezone.utc).isoformat(),
 "library_file_id":attrs["user.library-file-id"],"file_id":"file_00000000280881f78a8883218d1b82a9","version":0,
 "zip_path":str(z),"zip_sha256":hashlib.sha256(raw).hexdigest(),"zip_bytes":len(raw),
 "metadata_storage":"Windows NTFS alternate data streams; official helper unchanged, missing os.setxattr/getxattr shim; read-back verified",
 "first_helper_attempt":"Downloaded transient bytes removed by official helper after os.setxattr AttributeError; preserved failure in task log",
 "original_H5_preserved":True,"local_directory":str(m),"components":rows}
(n/"receipts/LOCAL_REFERENCE_COMPLETE.json").write_text(json.dumps(receipt,indent=2),encoding="utf-8")
for name in ("library_file_transfer.py","library_hosted_apps.py","windows_xattr_adapter.py"):
    shutil.copy2(Path(r"C:\Users\CYZ20\AppData\Local\Temp\azat3_library_20261020_1310")/name,n/"code"/name)
print(json.dumps({"status":"PASS","components":len(rows),"zip_sha256":receipt["zip_sha256"],"library_metadata_verified":True}))
