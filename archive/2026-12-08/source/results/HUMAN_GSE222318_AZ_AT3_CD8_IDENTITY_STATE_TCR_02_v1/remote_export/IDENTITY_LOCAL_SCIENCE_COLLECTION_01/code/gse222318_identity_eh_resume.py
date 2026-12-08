"""Sole timeout recovery, same official EH resources; preserve partial, no retry.

Resource URLs are resolved from the already-downloaded official SQLite index.
The official celldex reader subsequently runs against the completed offline cache.
"""
from pathlib import Path
import sys,json,sqlite3,urllib.request,datetime,time,hashlib,shutil,subprocess
r=Path(sys.argv[1]);cache=r/"experimenthub_monaco_cache";receipts=r/"receipts"
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
old=json.loads((receipts/"LEGACY_REFERENCE_STOP.json").read_text())
assert old["error"]=="900-second bounded acquisition timeout"
end=datetime.datetime.fromisoformat(old["time_UTC"])
delay=max(0,60-(datetime.datetime.now(datetime.timezone.utc)-end).total_seconds())
if delay:time.sleep(delay)
assert not (receipts/"IDENTITY_LEGACY_REFERENCE_01_EXIT.json").exists() or json.loads((receipts/"IDENTITY_LEGACY_REFERENCE_01_EXIT.json").read_text())["exit_code"]==1
db=next(cache.glob("*experimenthub.sqlite3"))
c=sqlite3.connect(f"file:{db.as_posix()}?mode=ro",uri=True)
rows=c.execute("select resources.ah_id,rdatapaths.id,rdatapaths.rdatapath from resources join rdatapaths on resources.id=rdatapaths.resource_id where resources.ah_id in ('EH3496','EH3497')").fetchall();c.close()
assert len(rows)==2
b=sqlite3.connect(f"file:{(cache/'BiocFileCache.sqlite').as_posix()}?mode=ro",uri=True)
norm=b.execute("select fpath,rpath from resource where rname='EH3496 : 3512'").fetchone();b.close()
assert norm and norm[0]=="https://experimenthub.bioconductor.org/fetch/3512"
partial=cache/norm[1];assert partial.resolve().is_relative_to(cache.resolve())
backup=r/"sources/MONACO_EH3496_attempt1.partial"
assert not backup.exists();shutil.copyfile(partial,backup)
record={"start_UTC":now(),"status":"RUNNING","attempt_for_EH3496":2,"no_further_retry":True,
 "official_index":str(db),"old_partial_bytes":partial.stat().st_size,
 "old_partial_sha256":hashlib.sha256(backup.read_bytes()).hexdigest(),"resources":[]}
(receipts/"EH_RECOVERY_STARTED.json").write_text(json.dumps(record,indent=2))
deadline=time.monotonic()+3600
try:
 for eid,rid,path in sorted(rows):
    assert path==f"celldex/monaco_immune/1.0.0/{'logcounts' if eid=='EH3496' else 'coldata'}.rds"
    url=f"https://experimenthub.bioconductor.org/fetch/{rid}"
    dst=partial if eid=="EH3496" else r/"sources/MONACO_coldata_EH3497.rds"
    tmp=r/"sources"/(eid+"_recovery.partial")
    assert not tmp.exists()
    start=backup.stat().st_size if eid=="EH3496" else 0
    headers={"Range":f"bytes={start}-"} if start else {}
    item={"id":eid,"rdatapath":path,"official_url":url,"request_UTC":now(),"resume_requested":start}
    record["resources"].append(item)
    (receipts/"EH_RECOVERY_PROGRESS.json").write_text(json.dumps(record,indent=2))
    with urllib.request.urlopen(urllib.request.Request(url,headers=headers),timeout=120) as response:
        item["HTTP_status"]=response.status
        item["content_range"]=response.headers.get("Content-Range")
        item["content_length"]=response.headers.get("Content-Length")
        item["etag"]=response.headers.get("ETag")
        if response.status==206:
            cr=response.headers["Content-Range"];assert cr.startswith(f"bytes {start}-"),cr
            expected=int(cr.split("/")[-1]);shutil.copyfile(backup,tmp);mode="ab"
        else:
            assert response.status==200
            expected=int(response.headers["Content-Length"]);mode="wb"
        item["expected_transport_bytes"]=expected
        with tmp.open(mode) as f:
            while True:
                if time.monotonic()>deadline:raise TimeoutError("3600-second recovery limit")
                chunk=response.read1(262144)
                if not chunk:break
                f.write(chunk)
        assert tmp.stat().st_size==expected,(tmp.stat().st_size,expected)
    item.update(bytes=tmp.stat().st_size,actual_sha256=hashlib.sha256(tmp.read_bytes()).hexdigest(),
                actual_md5=hashlib.md5(tmp.read_bytes()).hexdigest(),end_UTC=now())
    # Same task-owned EH cache path; preserved first partial remains in sources.
    tmp.replace(dst)
    item["local_file"]=str(dst)
    print(json.dumps(item),flush=True)
    (receipts/"EH_RECOVERY_PROGRESS.json").write_text(json.dumps(record,indent=2))
 record["status"]="DOWNLOAD_COMPLETE";record["end_UTC"]=now()
 (receipts/"EH_RECOVERY_DOWNLOAD_COMPLETE.json").write_text(json.dumps(record,indent=2))
 p=subprocess.run(["Rscript",str(r/"code/gse222318_identity_legacy_reference_offline.R"),str(r)],
                  timeout=max(60,int(deadline-time.monotonic())))
 assert p.returncode==0,"Offline reference validation failed; inspect receipt; no download retry"
except Exception as e:
 record.update(status="STOP",error=str(e),end_UTC=now())
 (receipts/"EH_RECOVERY_STOP.json").write_text(json.dumps(record,indent=2))
 raise
