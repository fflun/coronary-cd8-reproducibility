args<-commandArgs(TRUE);out<-normalizePath(args[1]);setwd(out)
options(warn=1,timeout=120);Sys.setenv(MAKEFLAGS='-j2',OMP_NUM_THREADS=2,OPENBLAS_NUM_THREADS=2,MKL_NUM_THREADS=2,NUMBA_NUM_THREADS=1)
dir.create('task_library',showWarnings=FALSE);.libPaths(c(file.path(out,'task_library'),.libPaths()))
library(jsonlite);library(digest)
archives<-c('Seurat_5.1.0.tar.gz','harmony_1.2.3.tar.gz')
deps<-list()
for(fn in archives){
 p<-file.path(out,'package_cache',fn);pkg<-sub('_.*','',fn)
 td<-file.path(out,'package_descriptions',pkg);dir.create(td,recursive=TRUE,showWarnings=FALSE)
 untar(p,files=paste0(pkg,'/DESCRIPTION'),exdir=td)
 d<-read.dcf(file.path(td,pkg,'DESCRIPTION'))
 fields<-intersect(c('Depends','Imports','LinkingTo'),colnames(d))
 for(v in strsplit(paste(d[1,fields],collapse=','),',')[[1]]){
  v<-trimws(v);nm<-sub(' .*','',v);if(!nzchar(nm)||nm=='R')next
  ok<-requireNamespace(nm,quietly=TRUE);minimum<-if(grepl('>=',v,fixed=TRUE))sub('.*>= *([^ )]+).*','\\1',v) else NA_character_
  ver<-if(ok)as.character(packageVersion(nm))else NA_character_
  deps[[length(deps)+1]]<-data.frame(owner=pkg,dependency=nm,required=v,installed=ver,load_ok=ok,version_ok=ok&&(is.na(minimum)||packageVersion(nm)>=minimum))
 }
}
dd<-do.call(rbind,deps);write.csv(dd,'dependency_precheck.csv',row.names=FALSE)
if(any(!dd$version_ok))stop(paste('MISSING_DEPENDENCIES',paste(unique(dd$dependency[!dd$version_ok]),collapse=',')))
for(fn in archives){
 pkg<-sub('_.*','',fn);expected<-sub('.*_','',sub('.tar.gz','',fn,fixed=TRUE))
 # A fresh R subprocess installs into the private library only; prior shared packages stay untouched.
 install.packages(file.path(out,'package_cache',fn),lib=file.path(out,'task_library'),repos=NULL,type='source',Ncpus=2)
 installed<-read.dcf(file.path(out,'task_library',pkg,'DESCRIPTION'))[1,'Version']
 stopifnot(installed==expected)
}
write_json(list(status='PRIVATE_INSTALL_COMPLETE_LOAD_TEST_NEXT',time=as.character(Sys.time()),research_input_read=FALSE),'environment_install.json',auto_unbox=TRUE,pretty=TRUE)
