args<-commandArgs(TRUE);root<-args[1];options(timeout=120,download.file.method="libcurl")
lib<-file.path(root,"private_R_library");.libPaths(c(lib,.libPaths()));a<-readRDS(file.path(root,"preflight/REPOSITORY_INDEX.rds"))
for(p in c("iterators","foreach","doParallel")){
 f<-file.path(root,"sources/package_cache",paste0(p,"_",a[p,"Version"],".tar.gz"));if(!file.exists(f))download.file(paste0(a[p,"Repository"],"/",basename(f)),f)
 stopifnot(unname(tools::md5sum(f))==a[p,"MD5sum"]);if(!requireNamespace(p,quietly=TRUE))install.packages(f,repos=NULL,type="source",lib=lib)
 stopifnot(requireNamespace(p,quietly=TRUE))
}
jsonlite::write_json(list(status="PASS",versions=sapply(c("iterators","foreach","doParallel"),function(x)as.character(packageVersion(x)))),file.path(root,"receipts/PERMUTATION_DEPENDENCIES.json"),auto_unbox=TRUE,pretty=TRUE)
