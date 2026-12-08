args<-commandArgs(TRUE);run<-args[1];d<-file.path(run,'env_ir2/resume01/version01');lib<-file.path(run,'environment/R-library');.libPaths(c(lib,.libPaths()))
options(warn=1,Ncpus=1,repos=NULL)
Sys.setenv(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',MAKEFLAGS='-j1')
phase<-'dependency_dag'
tryCatch({
 source(file.path(d,'scripts/audit.R'),local=TRUE)
 phase<-'offline_install';done<-character();install_records<-list()
 install_one<-function(pkg){
  if(pkg %in% done || pkg=='R')return(invisible(NULL))
  needed<-Filter(function(e)e$from==pkg,edges)
  for(e in needed)install_one(e$to)
  node<-nodes[[pkg]]
  if(isTRUE(node$install_needed)){
   stopifnot(pkg %in% names(m));src<-file.path(run,'env_ir2/sources',paste0(pkg,'_',m[[pkg]]$version,'.tar.gz'))
   stopifnot(file.exists(src),digest::digest(file=src,algo='sha256')==m[[pkg]]$sha256)
   # R CMD INSTALL consumes exactly one local tar and does not resolve/download dependencies.
   rc<-system2(file.path(R.home('bin'),'R'),c('CMD','INSTALL',paste0('--library=',shQuote(lib)),shQuote(src)),stdout=file.path(d,'logs',paste0('install_',pkg,'.stdout')),stderr=file.path(d,'logs',paste0('install_',pkg,'.stderr')))
   install_records[[pkg]]<<-list(package=pkg,exit=rc,version=m[[pkg]]$version,source_sha256=m[[pkg]]$sha256)
   jsonlite::write_json(install_records,file.path(d,'preflight/install_receipts.json'),pretty=TRUE,auto_unbox=TRUE)
   if(rc!=0)stop(paste('OFFLINE_INSTALL_FAILED',pkg,rc))
  }
  if(!requireNamespace(pkg,quietly=TRUE))stop(paste('PACKAGE_LOAD_FAILED',pkg))
  if(pkg %in% names(m))stopifnot(packageDescription(pkg)$Package==pkg,version_ok(packageDescription(pkg)$Version,as.character(packageVersion(pkg)),m[[pkg]]$version),startsWith(find.package(pkg),lib))
  done<<-c(done,pkg)
 }
 for(pkg in names(nodes))install_one(pkg)
 phase<-'environment_load'
 actual<-lapply(done,function(pkg)list(package=pkg,version=as.character(packageVersion(pkg)),path=find.package(pkg)))
 jsonlite::write_json(list(status='PASS',actual=actual,offline_only=TRUE,RDS_reads=0),file.path(d,'preflight/environment_load_pass.json'),auto_unbox=TRUE,pretty=TRUE)
 writeLines(capture.output(sessionInfo()),file.path(d,'preflight/resolved_sessionInfo.txt'))
 phase<-'toy_then_science'
 source(file.path(d,'scripts/science.R'),local=TRUE)
},error=function(e){jsonlite::write_json(list(phase=phase,error=conditionMessage(e),calls=capture.output(sys.calls()),utc=as.character(Sys.time())),file.path(d,'logs/driver_error.json'),auto_unbox=TRUE,pretty=TRUE);quit(status=1)})
