args<-commandArgs(TRUE);root<-args[1];.libPaths(c(file.path(root,"private_R_library"),.libPaths()));library(gypsum);library(jsonlite)
stopifnot(as.character(packageVersion("gypsum"))=="1.6.0")
tryCatch({p<-gypsum::saveVersion("celldex","monaco_immune","2024-02-26",cache=file.path(root,"public_reference_cache"),overwrite=FALSE,concurrent=1)
f<-list.files(p,recursive=TRUE,full.names=TRUE,all.files=TRUE);f<-f[!dir.exists(f)]
write.csv(data.frame(file=f,bytes=file.info(f)$size,md5=unname(tools::md5sum(f))),file.path(root,"sources/MONACO_CACHE_FILES.csv"),row.names=FALSE)
write_json(list(status="PUBLIC_REFERENCE_CACHE_PASS",path=p,files=length(f),time=as.character(Sys.time())),file.path(root,"receipts/REFERENCE_CACHE.json"),auto_unbox=TRUE,pretty=TRUE)
},error=function(e){write_json(list(status="REFERENCE_CACHE_FAILED",error=conditionMessage(e),time=as.character(Sys.time())),file.path(root,"receipts/REFERENCE_CACHE.json"),auto_unbox=TRUE,pretty=TRUE);stop(e)})
