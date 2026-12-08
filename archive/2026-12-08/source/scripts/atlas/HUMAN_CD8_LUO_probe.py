import os,socket,subprocess,json,hashlib
from pathlib import Path
assert socket.gethostname()=='staru06-server','HOST_CONFLICT'
root=Path('/home/data/t130627/coronary_Tcell/atlas')
run=root/'results/HUMAN_CD8_LUO_STATE_ANNOTATION_REPLICATION_01_v1/run01'
ps=subprocess.check_output(['ps','-u',str(os.getuid()),'-o','pid=,lstart=,args='],text=True)
related=[x for x in ps.splitlines() if 'HUMAN_CD8_LUO' in x or 'SNN10_DEPTH_MEMORY' in x]
rcode='cat(R.version.string,"\\n");cat(.libPaths(),sep="\\n"); for(p in c("SeuratObject","Matrix","UCell","BiocParallel","data.table","jsonlite","digest")){cat("\\nPKG",p,requireNamespace(p,quietly=TRUE));if(requireNamespace(p,quietly=TRUE))cat(as.character(packageVersion(p)))};if(requireNamespace("UCell",quietly=TRUE)){print(args(UCell::ScoreSignatures_UCell));print(packageDescription("UCell")[c("Version","URL","RemoteRepo","RemoteSha")])}'
p=subprocess.run(['/usr/local/bin/Rscript','-e',rcode],capture_output=True,text=True,timeout=45)
print(json.dumps(dict(host=socket.gethostname(),run_exists=run.exists(),processes=related,R_exit=p.returncode,R_stdout=p.stdout,R_stderr=p.stderr,memory=Path('/proc/meminfo').read_text().splitlines()[:3],load=os.getloadavg())))
