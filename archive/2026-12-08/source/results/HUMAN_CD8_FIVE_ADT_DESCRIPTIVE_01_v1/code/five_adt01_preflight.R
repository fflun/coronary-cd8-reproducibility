# Independent synthetic preflight. No research object reads.
w<-normalizePath(commandArgs(TRUE)[1]);.libPaths(c('/home/data/t130627/R_libs',.libPaths()))
suppressPackageStartupMessages({library(Matrix);library(jsonlite);library(digest)})
x<-Matrix(matrix(c(0,1,2,3,4,0,8,2,0,1,4,5,0,2,1,3,0,4,2,9,1,0,2,3,4,5,0,2,1,3),nrow=5),sparse=TRUE)
den<-exp(Matrix::colSums(log1p(x))/5)
y<-log1p(sweep(as.matrix(x),2,den,'/'))
stopifnot(max(abs(den-exp(colMeans(log1p(as.matrix(x))))))<1e-12,all(is.finite(y)),all(y[as.matrix(x)==0]==0))
invisible(parse(file=file.path(w,'export.R')))
write_json(list(status='PASS',time=as.character(Sys.time()),real_object_reads=0,R=R.version.string,
 packages=lapply(setNames(c('Matrix','jsonlite','digest'),c('Matrix','jsonlite','digest')),function(p)as.character(packageVersion(p))),
 package_paths=lapply(setNames(c('Matrix','jsonlite','digest'),c('Matrix','jsonlite','digest')),find.package),
 tests=c('sparse raw counts','fixed denominator','multi-target CLR','zero preservation','export syntax')),
 file.path(w,'ENVIRONMENT_PREFLIGHT.json'),auto_unbox=TRUE,pretty=TRUE,digits=NA)
