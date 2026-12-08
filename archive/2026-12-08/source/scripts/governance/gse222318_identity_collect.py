"""Read-only collection; adapt the previously verified pilot SSH/tar transport."""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[2]
s=(ROOT/"scripts/governance/gse222318_ref710_collect.py").read_text()
s=s.replace("import datetime,hashlib,json,shlex,subprocess,tarfile,time",
            "import datetime,hashlib,json,shlex,subprocess,tarfile,time,sys")
a=s.index("TASK=");b=s.index("argv=[")
s=s[:a]+'''
TASK=ROOT/"results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1"
RUN=TASK
label=sys.argv[1]
assert label.replace("_","").isalnum()
assert not (ROOT/"results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1/receipts/CONNECTION_STOP.json").exists()
remote=r"""
from pathlib import Path
import sys,tarfile,io,json,hashlib
r=Path("/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1")
files=[p for p in (r/"sources").iterdir() if p.is_file() and p.suffix in {".csv",".json",".txt",".R"}]
for folder in ["receipts","preflight","code","tables","logs","reports","figures","export_correction_01"]:
 for p in (r/folder).rglob("*"):
  if p.is_file() and not p.is_symlink():files.append(p)
manifest=[];snapshots=[]
for p in files:
 assert p.stat().st_size<100000000
 data=p.read_bytes();sha=hashlib.sha256(data).hexdigest()
 rel=str(p.relative_to(r));snapshots.append((rel,data))
 manifest.append(dict(path=rel,bytes=len(data),sha256=sha))
assert sum(x["bytes"] for x in manifest)<250000000
with tarfile.open(fileobj=sys.stdout.buffer,mode="w|") as tf:
 for rel,data in snapshots:
  member=tarfile.TarInfo(rel);member.size=len(data);tf.addfile(member,io.BytesIO(data))
 data=json.dumps(dict(status="PASS",files=manifest),indent=2).encode()
 member=tarfile.TarInfo("REMOTE_EXPORT_MANIFEST.json");member.size=len(data)
 tf.addfile(member,io.BytesIO(data))
"""
'''+s[b:]
s=s.replace('folder=TASK/"logs/REF710_OUTPUT_COLLECTION_01"','folder=TASK/"logs"/label')
s=s.replace('export=RUN/"remote_export";export.mkdir(exist_ok=False)',
            'export=RUN/"remote_export"/label;export.mkdir(parents=True,exist_ok=False)')
s=s.replace('RUN/"receipts/OUTPUT_COLLECTION_COMPLETE.json"','RUN/"receipts"/(label+".json")')
exec(compile(s,__file__,"exec"))
