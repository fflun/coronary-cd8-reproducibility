"""Read-only existing-server environment probe; no research object reads or installs."""
from pathlib import Path
import subprocess, json, os, shutil, datetime
base=Path("/home/data/t130627/coronary_Tcell")
out={"time":datetime.datetime.utcnow().isoformat()+"Z","cpu_affinity":len(os.sched_getaffinity(0)),
     "load":os.getloadavg(),"memory":[x for x in Path("/proc/meminfo").read_text().splitlines() if x.startswith(("MemTotal:","MemAvailable:"))]}
out["disk_free"]=shutil.disk_usage(base).free
for key,argv in {
 "R":["Rscript","-e","p<-installed.packages(); n<-c('Seurat','SeuratObject','Matrix','scDblFinder','SingleCellExperiment','scater','scran','scRepertoire','ggplot2','patchwork','data.table','uwot','igraph','harmony','BiocParallel','jsonlite'); write.table(p[p[,1]%in%n,c('Package','Version','LibPath')],stdout(),sep='\\t',row.names=FALSE);cat('\\nLIBS\\n');cat(.libPaths(),sep='\\n')"],
 "python":["python3","-c","import importlib.util,json; print(json.dumps({m:bool(importlib.util.find_spec(m)) for m in ['numpy','scipy','pandas','matplotlib','scanpy','scrublet','scirpy']}))"],
}.items():
 r=subprocess.run(argv,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,timeout=20)
 out[key]={"exit":r.returncode,"stdout":r.stdout,"stderr":r.stderr}
for folder in [base,base/"atlas",base/"atlas/envs",base/"envs",base/"atlas/results"]:
 if folder.is_dir():
  names=[p.name for p in folder.iterdir() if p.is_dir()]
  if folder.name=="results":names=[n for n in names if any(x in n.lower() for x in ["222318","protein","background","environment","env"])]
  out.setdefault("existing_directories",{})[str(folder)]=names[:100]
old=base/"atlas/results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1/run_ref710_01"
out["old_run_completed"]=json.loads((old/"receipts/VDJ_WORKER_COMPLETED.json").read_text())["exit_code"]==0
out["new_task_exists"]=(base/"atlas/results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1").exists()
out["real_scientific_runs_started"]=0
print(json.dumps(out))
