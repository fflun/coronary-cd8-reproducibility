from pathlib import Path
import subprocess,json
r=Path("/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1")
code=r'''
.libPaths(c(file.path(commandArgs(TRUE)[1],"private_R_library"),.libPaths()))
suppressPackageStartupMessages(library(celldex))
suppressPackageStartupMessages(library(ExperimentHub))
cat("HUB_URL ",getExperimentHubOption("URL"),"\n")
for(pkg in c("celldex","ExperimentHub","AnnotationHub","BiocFileCache")){
 cat("\nPACKAGE ",pkg," ",as.character(packageVersion(pkg)),"\n")
 ns<-asNamespace(pkg)
 for(n in ls(ns,all.names=TRUE)){
  x<-get(n,ns)
  if(is.function(x)){
   txt<-deparse(x)
   selected<-if(pkg=="celldex") n%in%c(".add_ontology",".convert_to_ensembl") else
       n%in%c("ExperimentHub","setExperimentHubOption",".Hub",".createHub",".util_download",".httr_download",".download_cache","getHubOption") ||
       any(grepl("RETRY\\(|retry|retry_max",txt))
   if(selected){cat("\nFUNCTION ",n,"\n");cat(txt,sep="\n")}
  }
 }
}
'''
p=subprocess.run(["Rscript","-e",code,str(r)],capture_output=True,text=True,timeout=40)
assert p.returncode==0,p.stderr
print(json.dumps({"status":"READ_ONLY_TRANSPORT_IMPLEMENTATION_AUDIT","stdout":p.stdout,"stderr":p.stderr}))
