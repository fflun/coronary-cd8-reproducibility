"""Read-only process, native stage interface and tiny synthetic-test feasibility probe."""
from pathlib import Path
import json, os, subprocess, hashlib, datetime
root = Path("/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1")
install = root/"run01/software/cellranger-5.0.1"
run = root/"run_ref710_01"
pipe = run/"runs/AZ_AT3_CR501_REF710"
out = {"time": datetime.datetime.utcnow().isoformat()+"Z", "processes": {}, "mro": [], "stage_files": [],
       "synthetic_existing": [], "biological_data_reads": 0, "writes": 0}
for pid in [2007548, 2007549, 2007564]:
    out["processes"][str(pid)] = (Path("/proc")/str(pid)).exists()
out["original_exit_receipt"] = json.loads((run/"receipts/VDJ_WORKER_COMPLETED.json").read_text())["exit_code"]
out["loadavg"] = Path("/proc/loadavg").read_text()
out["memory"] = [x for x in Path("/proc/meminfo").read_text().splitlines() if x.startswith(("MemTotal:","MemAvailable:"))]
for folder, dirs, files in os.walk(install/"mro"):
    for name in files:
        if not name.endswith(".mro"): continue
        p=Path(folder)/name
        t=p.read_text()
        if "stage MAKE_SHARD(" in t or "stage MAKE_SHARD\n" in t:
            out["mro"].append({"path":str(p), "text":t, "sha256":hashlib.sha256(p.read_bytes()).hexdigest()})
stage = pipe/"SC_VDJ_ASSEMBLER_CS/SC_MULTI_CORE/MULTI_GEM_WELL_PROCESSOR/VDJ_T_GEM_WELL_PROCESSOR/SC_VDJ_CONTIG_ASSEMBLER/MAKE_SHARD/fork0"
for d in stage.iterdir():
    if not d.is_dir(): continue
    if d.name.startswith(("chnk0-", "split-", "join-")):
        for name in ["_args", "_log", "_invocation", "_chunk_defs", "_stage_defs"]:
            p=d/name
            if p.is_file() and p.stat().st_size<100000:
                out["stage_files"].append({"path":str(p), "text":p.read_text()})
for p in install.rglob("*"):
    if p.name in ("mrp","mrjob","stage_test.py","test_stage.py"):
        out.setdefault("martian_tools",[]).append(str(p))
for p in run.glob("*q30*"):
    out["synthetic_existing"].append(str(p))
print(json.dumps(out))
