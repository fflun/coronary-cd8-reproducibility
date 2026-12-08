from transport import request,RUN
code="""import os,socket,json,subprocess
from pathlib import Path
assert socket.gethostname()=='staru06-server' and os.getuid()==1280
r=Path('/home/data/t130627/coronary_Tcell/atlas/results/LUO_AUTHOR_CODE_RUN_v1/run01')
assert not r.exists(),'EXISTING_RUN';r.mkdir(parents=True)
res=dict(host=socket.gethostname(),uid=os.getuid(),load=os.getloadavg(),affinity=len(os.sched_getaffinity(0)),meminfo=[s for s in Path('/proc/meminfo').read_text().splitlines() if s.startswith(('MemTotal:','MemAvailable:'))],processes=subprocess.check_output(['ps','-u',str(os.getuid()),'-o','pid=,comm=,etime=,rss='],text=True))
rcode='''.libPaths(c('/home/data/t130627/coronary_Tcell/atlas/results/LUO_UPSTREAM_RECOMPUTE_v1/run01/task_library',.libPaths()));for(p in c('Seurat','harmony','Matrix','data.table','jsonlite','digest','reticulate')) {cat(p,requireNamespace(p,quietly=TRUE),if(requireNamespace(p,quietly=TRUE))as.character(packageVersion(p)) else 'MISSING','\\n')};library(Seurat);library(harmony);capture.output(getS3method('RunHarmony','Seurat'),file='RunHarmony_installed.R');capture.output(getS3method('NormalizeData','Seurat'),getS3method('FindNeighbors','Seurat'),getS3method('FindClusters','Seurat'),getS3method('RunUMAP','Seurat'),file='Seurat_interfaces.R')'''
p=subprocess.run(['/usr/local/bin/Rscript','-e',rcode],cwd=r,capture_output=True,text=True,timeout=50,env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1'))
res.update(R_exit=p.returncode,R_stdout=p.stdout,R_stderr=p.stderr,harmony_interface=(r/'RunHarmony_installed.R').read_text() if (r/'RunHarmony_installed.R').exists() else '')
(r/'resource_probe.json').write_text(json.dumps(res,indent=2));print(json.dumps(res))
"""
out=request('probe01',code,75);(RUN/'resource_probe.json').write_bytes(out);print(out.decode())
