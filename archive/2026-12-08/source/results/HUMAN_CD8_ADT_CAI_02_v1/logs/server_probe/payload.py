
import os,json,subprocess,shutil,sys
from pathlib import Path
root=Path('/home/data/t130627/coronary_Tcell/atlas')
results=root/'results'
patterns=['*GSE253902*','*ADT_CAI_02*']
dirs=sorted(set(p for pat in patterns for p in results.glob(pat)))
files=[]
for d in dirs:
 for p in d.rglob('*'):
  if p.is_file() and (p.name in ['bounded_extraction.rds','background_scales.rds','cell_RNA_ADT_evidence.csv.gz','sample_mapping.json'] or (p.suffix=='.gz' and ('matrix' in p.name or 'features' in p.name or 'barcodes' in p.name))):
   files.append(dict(path=str(p),bytes=p.stat().st_size))
rs=shutil.which('Rscript')
rc='cat(R.version.string,"\n"); cat(paste(.libPaths(),collapse="\n"),"\n"); for(p in c("mixtools","foreach","AdaptGauss","mclust","ggplot2","Matrix","jsonlite","Seurat","data.table","digest")) cat(p,if(requireNamespace(p,quietly=TRUE)) as.character(packageVersion(p)) else "MISSING","\n")'
r=subprocess.run([rs,'--vanilla','-e',rc],capture_output=True,text=True,timeout=40) if rs else None
ps=subprocess.check_output(['ps','-u',str(os.getuid()),'-o','pid=,etime=,comm=,args='],text=True)
related=[s for s in ps.splitlines() if 'ADT_CAI_02' in s or 'adt02' in s]
print(json.dumps(dict(host=os.uname().nodename,cpus=len(os.sched_getaffinity(0)),load=os.getloadavg(),meminfo=[s for s in Path('/proc/meminfo').read_text().splitlines() if s.startswith(('MemTotal:','MemAvailable:'))],project_exists=root.exists(),directories=[str(p) for p in dirs],files=files,Rscript=rs,R_exit=r.returncode if r else None,R_stdout=r.stdout if r else None,R_stderr=r.stderr if r else None,python=sys.version,related_processes=related)))
