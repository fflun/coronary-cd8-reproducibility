"""Read only the approved pilot's process state, terminal receipts and log tails."""
from pathlib import Path
import datetime,json,os,subprocess
run=Path("/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1/run_ref710_01")
r=dict(time=datetime.datetime.utcnow().isoformat()+"Z",receipts={},logs={})
for name in ["VDJ_LAUNCH.json","VDJ_PROCESS_STARTED.json","VDJ_WORKER_COMPLETED.json","RNA_TCR_TECHNICAL_OVERLAP.json"]:
    p=run/"receipts"/name
    if p.exists():r["receipts"][name]=json.loads(p.read_text())
for name in ["vdj.stdout","vdj.stderr","vdj_worker.stdout","vdj_worker.stderr"]:
    p=run/"logs"/name
    if p.exists():
        with p.open("rb") as handle:
            handle.seek(max(0,p.stat().st_size-9000))
            r["logs"][name]=handle.read().decode(errors="replace")
ps=subprocess.run(["ps","-u",str(os.getuid()),"-o","pid=,ppid=,stat=,etime=,pcpu=,rss=,comm="],capture_output=True,text=True,timeout=8)
selected=set()
for receipt in r["receipts"].values():
    for key in ["worker_pid","vdj_pid"]:
        if key in receipt:selected.add(int(receipt[key]))
rows=[(line,line.split()) for line in ps.stdout.splitlines() if len(line.split())>=7]
while True:
    extra={int(parts[0]) for _,parts in rows if int(parts[1]) in selected}-selected
    if not extra:break
    selected.update(extra)
r["processes"]=[line for line,parts in rows if int(parts[0]) in selected]
pipeline=run/"runs/AZ_AT3_CR501_REF710"
r["pipeline_exists"]=pipeline.exists()
if pipeline.exists():
    r["root_files"]=[p.name for p in pipeline.iterdir()]
    r["errors"]=[]
    r["assembly_chunks"]=dict(observed=0,complete=0,error=0)
    for folder,dirs,files in os.walk(pipeline):
        dirs[:]=[d for d in dirs if d not in ["outs","files"]]
        if Path(folder).name.startswith("chnk") and "ASSEMBLE_VDJ" in Path(folder).parts:
            r["assembly_chunks"]["observed"]+=1
            r["assembly_chunks"]["complete"]+=int("_complete" in files)
            r["assembly_chunks"]["error"]+=int("_errors" in files)
        if "_errors" in files:
            p=Path(folder)/"_errors"
            r["errors"].append(dict(path=str(p),text=p.read_text(errors="replace")[:16000]))
print(json.dumps(r))
