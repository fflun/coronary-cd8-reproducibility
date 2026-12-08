"""Read-only server software/reference/resource inventory. No raw data reads."""
from pathlib import Path
import json
import os
import platform
import shutil
import subprocess
import time

BASE = Path("/home/data/t130627/coronary_Tcell")
TASK = BASE / "atlas/results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1/run01"
def cmd(argv, timeout=8):
    try:
        p = subprocess.run(argv, capture_output=True, text=True, timeout=timeout)
        return dict(argv=argv, exit=p.returncode, stdout=p.stdout[:16000], stderr=p.stderr[:2000])
    except Exception as e:
        return dict(argv=argv, error=type(e).__name__ + ": " + str(e))
def small(path):
    p=Path(path)
    return p.read_text()[:16000] if p.is_file() else None
roots = [Path("/opt"), Path("/usr/local"), Path("/home/data/t130627"),
         Path.home()]
hits, scanned, errors = [], 0, []
seen = set()
keywords = ("cellranger", "refdata", "reference", "software", "miniconda", "anaconda", "tools", "apps", "biosoft")
stack = [(p, 0) for p in roots if p.is_dir()]
started=time.monotonic()
while stack and scanned < 1600 and time.monotonic()-started<15:
    directory, depth=stack.pop()
    if str(directory) in seen:
        continue
    seen.add(str(directory));scanned+=1
    try:
        children=list(directory.iterdir())
    except OSError as e:
        errors.append(dict(path=str(directory),error=type(e).__name__));continue
    for p in children:
        name=p.name.lower()
        if any(k in name for k in ("cellranger","refdata")) or name in ("reference.json","fasta","genes"):
            hits.append(dict(path=str(p),is_dir=p.is_dir(),is_link=p.is_symlink()))
        if depth<3 and p.is_dir() and not p.is_symlink() and (
            depth==0 and (any(k in name for k in keywords) or name in ("bin","share","opt","local","coronary_tcell")) or
            depth>0 and not name.startswith(".") and name not in ("node_modules","pkgs","data","raw","results","logs",".git")):
            stack.append((p,depth+1))
paths={k:shutil.which(k) for k in ("cellranger","python3","Rscript","curl","wget","quota","conda")}
versions=[]
if paths["cellranger"]:
    versions.append(cmd([paths["cellranger"],"--version"]))
memory={line.split(":")[0]:line.split(":")[1].strip() for line in Path("/proc/meminfo").read_text().splitlines()
        if line.split(":")[0] in ("MemTotal","MemAvailable","SwapTotal","SwapFree")}
result=dict(time_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ",time.gmtime()),platform=platform.platform(),
            cpu_count=os.cpu_count(),affinity_cpu_count=len(os.sched_getaffinity(0)),
            load=os.getloadavg(),memory=memory,disk=shutil.disk_usage(BASE)._asdict(),
            cgroup_memory_max=small("/sys/fs/cgroup/memory.max"),
            cgroup_cpu_max=small("/sys/fs/cgroup/cpu.max"),paths=paths,versions=versions,
            software_reference_candidates=hits,directories_scanned=scanned,scan_errors=errors,
            scan_truncated=bool(stack),task_exists=TASK.exists(),
            existing_task_files=sorted(p.name for p in TASK.iterdir()) if TASK.exists() else [],
            own_process_summary=cmd(["ps","-u",str(os.getuid()),"-o","pid=,comm=,pcpu=,pmem=,etime="]),
            filesystems=cmd(["df","-h",str(BASE)]),
            quota=cmd([paths["quota"],"-s"]) if paths["quota"] else "quota command unavailable")
print(json.dumps(result))
