from pathlib import Path
import json,os
r=Path("/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1")
out={}
for p in (r/"receipts").glob("*STARTED.json"):
    d=json.loads(p.read_text());pid=d["pid"];proc=Path("/proc")/str(pid)
    if proc.exists():
        status={}
        for line in (proc/"status").read_text().splitlines():
            if line.split(":")[0] in ("State","VmRSS","VmPeak","Threads","Cpus_allowed_list"):status[line.split(":")[0]]=line.split(":",1)[1].strip()
        st=(proc/"stat").read_text().split()
        status["cpu_seconds"]=(int(st[13])+int(st[14]))/os.sysconf("SC_CLK_TCK")
        out[str(pid)]=status
out["stage"]=json.loads((r/"receipts/RNA_STAGE.json").read_text())
print(json.dumps(out))
