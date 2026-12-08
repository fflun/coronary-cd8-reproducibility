Sys.setlocale('LC_ALL','.UTF-8')
args<-commandArgs(TRUE); root<-normalizePath(args[1],winslash='/',mustWork=TRUE)
out<-file.path(root,'results/HUMAN_FIXED19_INDEPENDENT_ANCHOR_RESOURCE_FIT_01_supplement_v2')
lib<-file.path(out,'R_library');cache<-file.path(out,'package_cache');dir.create(lib,showWarnings=FALSE);dir.create(cache,showWarnings=FALSE)
.libPaths(c(lib,.libPaths()));options(timeout=120,Ncpus=1)
repos<-c(BioC='https://bioconductor.org/packages/3.23/bioc',BioCanno='https://bioconductor.org/packages/3.23/data/annotation',CRAN='https://cloud.r-project.org')
ap<-available.packages(contriburl=contrib.url(repos,type='win.binary'),type='win.binary')
stopifnot('MAST'%in%rownames(ap),ap['MAST','Version']=='1.38.0')
dep<-tools::package_dependencies('MAST',db=ap,which=c('Depends','Imports','LinkingTo'),recursive=TRUE)[[1]]
needed<-setdiff(unique(c('MAST',dep)),c('R',rownames(installed.packages())))
stopifnot(all(needed%in%rownames(ap)))
write.csv(ap[needed,c('Package','Version','MD5sum','Repository'),drop=FALSE],file.path(out,'environment_package_plan.csv'),row.names=FALSE)
for(p in needed){
 dest<-file.path(cache,paste0(p,'_',ap[p,'Version'],'.zip')); url<-paste0(ap[p,'Repository'],'/',basename(dest))
 verify_package<-function(f){
  stopifnot(file.info(f)$size>0,nrow(unzip(f,list=TRUE))>0)
  expected<-ap[p,'MD5sum']
  if(!is.na(expected)&&nzchar(expected))stopifnot(tolower(tools::md5sum(f))==tolower(expected))
  cat('PACKAGE_INTEGRITY',p,'publisher_MD5',ifelse(is.na(expected),'NOT_PUBLISHED',expected),'local_MD5',tools::md5sum(f),'\n')
 }
 recovered<-paste0(dest,'.attempt1.partial')
 if(!file.exists(dest)&&file.exists(recovered)){verify_package(recovered);stopifnot(file.rename(recovered,dest))}
 if(!file.exists(dest))for(attempt in 1:2){
  cat(format(Sys.time(),tz='UTC'),p,attempt,url,'\n');flush.console()
  part<-paste0(dest,'.attempt',attempt,'.partial')
  stopifnot(!file.exists(part))
  result<-tryCatch(download.file(url,part,mode='wb',quiet=FALSE,method='libcurl'),error=function(e)e)
  if(is.numeric(result)&&result==0){verify_package(part);file.rename(part,dest);break}
  if(attempt==2)stop('Network retry exhausted: ',p)
  Sys.sleep(60)
 }
 verify_package(dest)
 install.packages(dest,repos=NULL,type='win.binary',lib=lib)
}
stopifnot(requireNamespace('MAST',quietly=TRUE))
library(Seurat);library(MAST);set.seed(196330)
x<-matrix(rpois(8*80,3),8,80,dimnames=list(paste0('g',1:8),paste0('c',1:80))); x[1,41:80]<-x[1,41:80]+8
obj<-CreateSeuratObject(x);obj<-NormalizeData(obj,verbose=FALSE);obj$state<-rep(c('A','B'),each=40);obj$batch.sequence<-factor(rep(1:4,20));Idents(obj)<-'state'
res<-FindMarkers(obj,ident.1='B',ident.2='A',test.use='MAST',latent.vars='batch.sequence',features=rownames(x),logfc.threshold=0,min.pct=0,verbose=FALSE)
stopifnot('g1'%in%rownames(res),is.finite(res['g1','p_val']),res['g1','avg_log2FC']>0)
write.csv(data.frame(package=c('R','Seurat','MAST','Matrix'),version=c(as.character(getRversion()),as.character(packageVersion('Seurat')),as.character(packageVersion('MAST')),as.character(packageVersion('Matrix')))),file.path(out,'environment_actual_versions.csv'),row.names=FALSE)
jsonlite::write_json(list(status='PASS',synthetic_MAST_call=TRUE,real_expression_read=FALSE,library=lib),file.path(out,'environment_receipt.json'),pretty=TRUE,auto_unbox=TRUE)
cat('ENVIRONMENT_PREFLIGHT_PASS\n')
