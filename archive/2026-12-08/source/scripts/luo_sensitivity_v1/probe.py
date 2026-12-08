from transport import request,RUN
code="""import os,socket,json,subprocess
from pathlib import Path
assert socket.gethostname()=='staru06-server' and os.getuid()==1280
r=Path('/home/data/t130627/coronary_Tcell/atlas/results/LUO_UPSTREAM_SENSITIVITY_v1/run01')
assert not r.exists(),'EXISTING_RUN';r.mkdir(parents=True)
res=dict(host=socket.gethostname(),uid=os.getuid(),load=os.getloadavg(),affinity=len(os.sched_getaffinity(0)),meminfo=[x for x in Path('/proc/meminfo').read_text().splitlines() if x.startswith(('MemTotal:','MemAvailable:'))],processes=subprocess.check_output(['ps','-u',str(os.getuid()),'-o','pid=,comm=,etime=,rss='],text=True))
rcode='''.libPaths(c('/home/data/t130627/coronary_Tcell/atlas/results/LUO_UPSTREAM_RECOMPUTE_v1/run01/task_library',.libPaths()));for(p in c('Seurat','harmony','sctransform','glmGamPoi','Matrix','data.table','jsonlite','digest')) {cat(p,requireNamespace(p,quietly=TRUE),if(requireNamespace(p,quietly=TRUE))as.character(packageVersion(p)) else 'MISSING','\\n')};library(Seurat);print(args(RPCAIntegration));print(args(SCTransform));capture.output(Seurat::RPCAIntegration,file='RPCAIntegration_installed.R')'''
env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
p=subprocess.run(['/usr/local/bin/Rscript','-e',rcode],cwd=r,capture_output=True,text=True,env=env,timeout=50)
res.update(R_exit=p.returncode,R_stdout=p.stdout,R_stderr=p.stderr)
(r/'resource_probe.json').write_text(json.dumps(res,indent=2));print(json.dumps(res))
"""
out=request('probe01',code,70);(RUN/'resource_probe.json').write_bytes(out);print(out.decode())
