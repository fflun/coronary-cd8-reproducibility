"""Read existing R package versions, provenance, and task-specific library candidates."""
import subprocess,json
from pathlib import Path
code="""p<-installed.packages();n<-c('DoubletFinder','scDblFinder','SingleCellExperiment','scuttle','scater','scran','ROCR','fields','KernSmooth','dplyr','reshape2','R6','entropy','vegan','STARTRAC','Startrac','Rcpp','patchwork');write.table(p[p[,1]%in%n,c('Package','Version','LibPath','License')],stdout(),sep='\\t',row.names=FALSE);if(requireNamespace('DoubletFinder',quietly=TRUE)){print(packageDescription('DoubletFinder')[c('Version','License','RemoteRepo','RemoteUsername','RemoteSha','GithubSHA1')])}"""
r=subprocess.run(["Rscript","-e",code],capture_output=True,text=True,timeout=20)
print(json.dumps({"exit":r.returncode,"stdout":r.stdout,"stderr":r.stderr,"research_data_read":False}))
