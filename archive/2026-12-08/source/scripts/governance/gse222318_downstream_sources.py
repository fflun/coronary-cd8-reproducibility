"""Acquire immutable public method source archives; do not execute downloaded code."""
from pathlib import Path
import urllib.request, json, hashlib, tarfile, io, datetime
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/"results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1"
OUT.mkdir(exist_ok=True)
(OUT/"sources").mkdir(exist_ok=True)
for repo in ["chris-mcginnis-ucsf/DoubletFinder","Japrin/STARTRAC"]:
    name=repo.split("/")[-1]
    dest=OUT/"sources"/name
    if dest.exists():raise RuntimeError("Preserve existing source: "+str(dest))
    def get(url,limit):
        req=urllib.request.Request(url,headers={"User-Agent":"research-code-provenance/1.0"})
        with urllib.request.urlopen(req,timeout=30) as r:
            data=r.read(limit+1)
            assert len(data)<=limit,"Response exceeds frozen limit"
            return data,r.geturl()
    data,url=get("https://api.github.com/repos/"+repo+"/commits/master",1000000)
    commit=json.loads(data)["sha"]
    body,finalurl=get("https://api.github.com/repos/"+repo+"/tarball/"+commit,20000000)
    archive=OUT/"sources"/(name+"_"+commit+".tar.gz")
    archive.write_bytes(body)
    dest.mkdir()
    with tarfile.open(fileobj=io.BytesIO(body),mode="r:gz") as tar:
        for member in tar.getmembers():
            parts=Path(member.name).parts[1:]
            if not parts or not member.isfile():continue
            assert ".." not in parts and not Path(*parts).is_absolute()
            target=dest.joinpath(*parts)
            target.parent.mkdir(parents=True,exist_ok=True)
            target.write_bytes(tar.extractfile(member).read())
    record={"repository":"https://github.com/"+repo,"commit":commit,"archive_final_url":finalurl,
            "archive_sha256":hashlib.sha256(body).hexdigest(),"bytes":len(body),
            "time":datetime.datetime.now(datetime.timezone.utc).isoformat(),"code_executed":False,
            "files":[{"path":str(p.relative_to(dest)),"sha256":hashlib.sha256(p.read_bytes()).hexdigest()}
                     for p in sorted(dest.rglob("*")) if p.is_file()]}
    (OUT/"sources"/(name+"_PROVENANCE.json")).write_text(json.dumps(record,indent=2),encoding="utf-8")
    print(json.dumps({"name":name,"commit":commit,"bytes":len(body),
                     "description":(dest/"DESCRIPTION").read_text()},ensure_ascii=True),flush=True)
