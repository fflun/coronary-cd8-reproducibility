import os,socket,subprocess,json
from pathlib import Path
assert socket.gethostname()=='staru06-server'
root=Path('/home/data/t130627/coronary_Tcell/atlas')
run=root/'results/HUMAN_CD8_LUO_TARGET_FUNCTION_COMPARISON_01_v1/run01'
ps=subprocess.check_output(['ps','-u',str(os.getuid()),'-o','pid=,lstart=,args='],text=True)
rcode='cat(R.version.string,"\\n");cat(.libPaths(),sep="\\n");for(p in c("Seurat","SeuratObject","Matrix","clusterProfiler","org.Hs.eg.db","GO.db","AnnotationDbi","presto","jsonlite","digest","data.table")){cat("\\nPKG",p,requireNamespace(p,quietly=TRUE));if(requireNamespace(p,quietly=TRUE))cat(as.character(packageVersion(p)),find.package(p))}'
p=subprocess.run(['/usr/local/bin/Rscript','-e',rcode],capture_output=True,text=True,timeout=50)
print(json.dumps({'host':socket.gethostname(),'run_exists':run.exists(),'processes':[x for x in ps.splitlines() if 'LUO_function' in x or 'LUO_TARGET_FUNCTION' in x],'R_exit':p.returncode,'R_stdout':p.stdout,'R_stderr':p.stderr,'memory':Path('/proc/meminfo').read_text().splitlines()[:3],'load':os.getloadavg()}))
