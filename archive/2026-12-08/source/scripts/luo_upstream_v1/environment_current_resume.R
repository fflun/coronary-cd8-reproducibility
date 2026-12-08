args<-commandArgs(TRUE);out<-normalizePath(args[1]);setwd(out)
options(warn=1,timeout=120);Sys.setenv(MAKEFLAGS='-j2',OMP_NUM_THREADS=2,OPENBLAS_NUM_THREADS=2,MKL_NUM_THREADS=2,NUMBA_NUM_THREADS=1)
dir.create('task_library',showWarnings=FALSE);.libPaths(c(file.path(out,'task_library'),.libPaths()))
library(jsonlite);library(digest)
install.packages(file.path(out,'package_cache/RcppThread_2.4.0.tar.gz'),lib=file.path(out,'task_library'),repos=NULL,type='source')
p<-file.path(out,'package_cache/Seurat_5.6.0.tar.gz')
td<-file.path(out,'package_descriptions/current');dir.create(td,recursive=TRUE,showWarnings=FALSE)
untar(p,files='Seurat/DESCRIPTION',exdir=td);d<-read.dcf(file.path(td,'Seurat/DESCRIPTION'))
fields<-intersect(c('Depends','Imports','LinkingTo'),colnames(d));deps<-list()
for(v in strsplit(paste(d[1,fields],collapse=','),',')[[1]]){
 v<-trimws(gsub('[[:space:]]+',' ',v));nm<-regmatches(v,regexpr('^[[:alnum:].]+',v));if(!length(nm)||nm=='R')next
 ok<-requireNamespace(nm,quietly=TRUE);minimum<-if(grepl('>=',v,fixed=TRUE))sub('.*>= *([^ )]+).*','\\1',v)else NA_character_
 ver<-if(ok)as.character(packageVersion(nm))else NA_character_
 deps[[length(deps)+1]]<-data.frame(dependency=nm,required=v,installed=ver,load_ok=ok,version_ok=ok&&(is.na(minimum)||packageVersion(nm)>=minimum))
}
dd<-do.call(rbind,deps);write.csv(dd,'dependency_precheck_current_resume.csv',row.names=FALSE)
if(any(!dd$version_ok))stop(paste('MISSING_DEPENDENCIES',paste(unique(dd$dependency[!dd$version_ok]),collapse=',')))
install.packages(p,lib=file.path(out,'task_library'),repos=NULL,type='source',Ncpus=2)
stopifnot(read.dcf(file.path(out,'task_library/Seurat/DESCRIPTION'))[1,'Version']=='5.6.0')
write_json(list(status='PRIVATE_CURRENT_INSTALL_COMPLETE_LOAD_TEST_NEXT',time=as.character(Sys.time()),research_input_read=FALSE),'environment_install_current.json',auto_unbox=TRUE,pretty=TRUE)
