args<-commandArgs(TRUE);root<-args[1]
options(timeout=120,download.file.method="libcurl")
lib<-file.path(root,"private_R_library");dir.create(lib,showWarnings=FALSE);.libPaths(c(lib,.libPaths()))
cache<-file.path(root,"sources/package_cache");dir.create(cache,recursive=TRUE,showWarnings=FALSE)
a<-readRDS(file.path(root,"preflight/REPOSITORY_INDEX.rds"));plan<-read.csv(file.path(root,"preflight/DEPENDENCY_PLAN.csv"),stringsAsFactors=FALSE)
tryCatch({
for(i in seq_len(nrow(plan))){
 x<-plan[i,];f<-file.path(cache,paste0(x$Package,"_",x$Version,".tar.gz"));url<-paste0(x$Repository,"/",basename(f))
 cat("DOWNLOAD",x$Package,url,"\n");flush.console()
 if(!file.exists(f))download.file(url,f,quiet=FALSE)
 stopifnot(unname(tools::md5sum(f))==x$MD5sum)
}
write.csv(data.frame(file=list.files(cache,full.names=TRUE),md5=tools::md5sum(list.files(cache,full.names=TRUE))),file.path(root,"preflight/DOWNLOAD_VERIFIED.csv"),row.names=FALSE)
need<-plan$Package;deps<-tools::package_dependencies(need,db=a,which=c("Depends","Imports","LinkingTo"))
while(length(need)){
 ready<-need[vapply(need,function(p)!any(deps[[p]]%in%need),logical(1))];stopifnot(length(ready)>0)
 cat("INSTALL LEVEL",paste(ready,collapse=","),"\n");flush.console()
 for(p in ready){v<-a[p,"Version"];f<-file.path(cache,paste0(p,"_",v,".tar.gz"));install.packages(f,lib=lib,repos=NULL,type="source",Ncpus=2);stopifnot(requireNamespace(p,quietly=TRUE),as.character(packageVersion(p))==v)}
 need<-setdiff(need,ready)
}
jsonlite::write_json(list(status="INSTALL_PASS",library=lib,versions=sapply(c("SingleR","celldex"),function(x)as.character(packageVersion(x)))),file.path(root,"receipts/INSTALL.json"),auto_unbox=TRUE,pretty=TRUE)
},error=function(e){jsonlite::write_json(list(status="INSTALL_FAILED",error=conditionMessage(e)),file.path(root,"receipts/INSTALL.json"),auto_unbox=TRUE,pretty=TRUE);stop(e)})
