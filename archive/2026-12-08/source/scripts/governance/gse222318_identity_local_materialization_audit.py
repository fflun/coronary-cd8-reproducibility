"""Read cached public components and installed offline loader; no HTTP."""
from pathlib import Path
import json,base64,hashlib,subprocess
r=Path("/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1")
c=r/"public_reference_cache/bucket/celldex/monaco_immune/2024-02-26"
manifest=json.loads((c/"..manifest").read_text())
out={"existing_components":[],"processes":[]}
for name,item in manifest.items():
 p=c/name
 if p.is_file():
  raw=p.read_bytes()
  assert len(raw)<500000,"Do not retransfer existing large reference through this audit"
  out["existing_components"].append({"path":name,"bytes":len(raw),"md5":hashlib.md5(raw).hexdigest(),
    "matches_manifest":len(raw)==item["size"] and hashlib.md5(raw).hexdigest()==item["md5sum"],
    "base64":base64.b64encode(raw).decode()})
for name in ["..manifest","..summary"]:
 out[name]=base64.b64encode((c/name).read_bytes()).decode()
for p in (r/"receipts").glob("*_STARTED.json"):
 x=json.loads(p.read_text())
 if "pid" not in x:continue
 q=Path("/proc")/str(x["pid"])/"stat"
 out["processes"].append({"stage":x.get("stage",p.name),"pid":x["pid"],
   "state":q.read_text().rsplit(")",1)[1].split()[0] if q.exists() else "ABSENT"})
rcode=r'''
.libPaths(c(file.path(commandArgs(TRUE)[1],"private_R_library"),.libPaths()))
suppressPackageStartupMessages(library(celldex))
cat("FETCH_REFERENCE_IMPLEMENTATION\n")
cat(deparse(celldex::fetchReference),sep="\n")
cat("\nALABASTER_READ_OBJECT\n")
cat(deparse(alabaster.base::readObject),sep="\n")
'''
p=subprocess.run(["Rscript","-e",rcode,str(r)],capture_output=True,text=True,timeout=40)
assert p.returncode==0,p.stderr
out["offline_loader_source"]=p.stdout
print(json.dumps(out))
