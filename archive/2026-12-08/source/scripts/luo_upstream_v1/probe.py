import os,socket,subprocess,json,glob
from pathlib import Path
assert socket.gethostname()=='staru06-server','HOST_CONFLICT'
assert os.getuid()==1280,'UID_CONFLICT'
root=Path('/home/data/t130627/coronary_Tcell/atlas')
run=root/'results/LUO_UPSTREAM_RECOMPUTE_v1/run01'
ps=subprocess.check_output(['ps','-u',str(os.getuid()),'-o','pid=,comm='],text=True)
rcode='cat(R.version.string,"\\n");cat(.libPaths(),sep="\\n");for(p in c("Seurat","SeuratObject","Matrix","harmony","reticulate","jsonlite","digest","data.table","ggplot2","patchwork","RANN","presto")){cat("\\nPKG",p,requireNamespace(p,quietly=TRUE));if(requireNamespace(p,quietly=TRUE))cat(as.character(packageVersion(p)),find.package(p))};if(requireNamespace("harmony",quietly=TRUE))print(args(harmony::RunHarmony));'
env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
r=subprocess.run(['/usr/local/bin/Rscript','-e',rcode],capture_output=True,text=True,timeout=60,env=env)
envs=[]
for pattern in ['results/*/private_env/bin/python','results/*/run01/private_env/bin/python','results/*/run01/environment/private_env/bin/python']:
    envs.extend(str(p) for p in root.glob(pattern))
print(json.dumps(dict(host=socket.gethostname(),run_exists=run.exists(),process_summary=ps,R_exit=r.returncode,R_stdout=r.stdout,R_stderr=r.stderr,python_env_paths=envs,other_R=glob.glob('/opt/R/*/bin/Rscript'),memory=Path('/proc/meminfo').read_text().splitlines()[:4],cpus=os.cpu_count(),load=os.getloadavg(),input_stat={'exists':(root/'objects/atlas_CD8_only_provisional_v1.rds').exists()},research_object_read=False)))
