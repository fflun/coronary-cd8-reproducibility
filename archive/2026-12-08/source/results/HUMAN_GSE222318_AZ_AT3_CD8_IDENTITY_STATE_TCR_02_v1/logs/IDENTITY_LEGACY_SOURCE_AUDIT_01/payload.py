"""Read installed official package functions/help only; no public HTTP requests."""
from pathlib import Path
import subprocess,json
r=Path("/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1")
code=r'''
.libPaths(c(file.path(commandArgs(TRUE)[1],"private_R_library"),.libPaths()))
library(celldex)
cat("VERSION ",as.character(packageVersion("celldex")),"\n")
ns<-asNamespace("celldex")
for(n in ls(ns,all.names=TRUE)){
 x<-get(n,ns)
 if(is.function(x)){
  txt<-deparse(x)
  if(n=="MonacoImmuneData" || any(grepl("ExperimentHub|\\.loadReference|\\.create_se",txt))){
   cat("\nFUNCTION ",n,"\n");cat(txt,sep="\n")
  }
 }
}
cat("\nEXPERIMENTHUB_INSTALLED ",requireNamespace("ExperimentHub",quietly=TRUE),"\n")
h<-utils:::.getHelpFile(help("MonacoImmuneData",package="celldex"))
cat("\nOFFICIAL_INSTALLED_HELP\n");tools::Rd2txt(h)
'''
p=subprocess.run(["Rscript","-e",code,str(r)],capture_output=True,text=True,timeout=40)
assert p.returncode==0,p.stderr
print(json.dumps({"status":"READ_ONLY_SOURCE_AUDIT","exit_code":p.returncode,"stdout":p.stdout,"stderr":p.stderr}))
