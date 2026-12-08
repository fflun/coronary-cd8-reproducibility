"""Download only missing small official components on this Windows PC."""
from pathlib import Path
import json,hashlib,urllib.request,urllib.parse,datetime,platform
root=Path(__file__).resolve().parents[2];n=root/"results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1"
d=n/"sources/MONACO_GYPSUM_LOCAL_20240226"
manifest=json.loads((d/"..manifest").read_text())
assert platform.system()=="Windows","Public downloads restricted to user's Windows PC"
attempts=[]
for name,item in manifest.items():
    p=d/name
    if p.exists():
        assert p.stat().st_size==item["size"] and hashlib.md5(p.read_bytes()).hexdigest()==item["md5sum"]
        continue
    assert item["size"]<200000,"Do not re-download the user's large H5"
    url="https://gypsum.artifactdb.com/file/"+urllib.parse.quote("celldex/monaco_immune/2024-02-26/"+name,safe="")
    record={"path":name,"url":url,"start_UTC":datetime.datetime.now(datetime.timezone.utc).isoformat(),"attempt":1,"machine":"user Windows PC"}
    attempts.append(record)
    try:
        with urllib.request.urlopen(url,timeout=30) as response:
            raw=response.read(item["size"]+1);record["HTTP_status"]=response.status
        assert len(raw)==item["size"] and hashlib.md5(raw).hexdigest()==item["md5sum"]
        p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(raw)
        record.update(status="PASS",bytes=len(raw),md5=hashlib.md5(raw).hexdigest(),sha256=hashlib.sha256(raw).hexdigest())
    except Exception as e:
        record.update(status="STOP_CLI_NO_RETRY",error=str(e))
    record["end_UTC"]=datetime.datetime.now(datetime.timezone.utc).isoformat()
    (n/"receipts/LOCAL_SMALL_COMPONENT_DOWNLOAD.json").write_text(json.dumps(attempts,indent=2),encoding="utf-8")
    print(json.dumps(record),flush=True)
    if record["status"]!="PASS":break
