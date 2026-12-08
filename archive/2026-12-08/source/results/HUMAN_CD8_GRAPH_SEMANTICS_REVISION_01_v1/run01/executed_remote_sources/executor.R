# Frozen graph semantics sensitivity. No upstream recalculation or object mutation.
args <- commandArgs(trailingOnly=TRUE); phase <- args[1]
suppressPackageStartupMessages({library(Seurat);library(Matrix);library(jsonlite);library(digest)})
future::plan('sequential');options(mc.cores=1)
utc <- function() format(Sys.time(),'%Y-%m-%dT%H:%M:%SZ',tz='UTC')
jnew <- function(x,p) {stopifnot(!file.exists(p));write_json(x,p,auto_unbox=TRUE,pretty=TRUE,null='null',na='null',digits=17)}
csvnew <- function(x,p) {stopifnot(!file.exists(p));write.csv(x,p,row.names=FALSE,na='NA')}
sha <- function(x) digest(x,algo='sha256')
eqpart <- function(a,b) {if(length(a)!=length(b)||anyNA(a)||anyNA(b)) return(FALSE);z<-table(a,b);all(rowSums(z>0)==1L)&&all(colSums(z>0)==1L)}
nnindex <- function(g,k=20L) {
 stopifnot(all(g@x==1),all(Matrix::rowSums(g)!=0),all(Matrix::rowSums(g)==k))
 ss<-summary(as(g,'dgCMatrix'));sp<-split(ss$j,factor(ss$i,levels=seq_len(nrow(g))))
 stopifnot(all(lengths(sp)==k),all(vapply(sp,function(x)length(unique(x))==k,logical(1))))
 idx<-do.call(rbind,sp);storage.mode(idx)<-'integer'
 back<-sparseMatrix(i=rep(seq_len(nrow(g)),each=k),j=as.vector(t(idx)),x=1,dims=dim(g),dimnames=dimnames(g))
 stopifnot(nnzero(back-g)==0);idx
}
if(phase=='toy') {
 vers<-c(Seurat='5.5.1',SeuratObject='5.4.0',Matrix='1.7.4',RcppAnnoy='0.0.23',igraph='2.3.3')
 stopifnot(as.character(getRversion())=='4.5.3')
 for(p in names(vers))stopifnot(as.character(packageVersion(p))==vers[[p]])
 actual<-lapply(c(names(vers),'jsonlite','digest','future'),function(p)list(package=p,version=as.character(packageVersion(p)),path=find.package(p)))
 dir.create('functions',showWarnings=FALSE)
 for(n in c('FindNeighbors.default','FindNeighbors.Seurat','FindClusters.default','FindClusters.Seurat','ComputeSNN','RunModularityClustering')) {
   fn<-getFromNamespace(n,'Seurat');writeLines(capture.output(print(fn)),file.path('functions',paste0(n,'.R')))
 }
 set.seed(20260827);m<-matrix(rpois(10*60,4),10,60,dimnames=list(paste0('g',1:10),paste0('c',1:60)))
 ob<-CreateSeuratObject(m);em<-matrix(rnorm(60*5),60,5,dimnames=list(colnames(ob),paste0('toy_',1:5)))
 ob[['toy']]<-CreateDimReducObject(em,key='toy_',assay='RNA')
 single<-FindNeighbors(ob,reduction='toy',dims=1:5,k.param=20,graph.name='named_snn',verbose=FALSE)
 both<-FindNeighbors(ob,reduction='toy',dims=1:5,k.param=20,graph.name=c('toy_nn','toy_snn'),verbose=FALSE)
 a<-single[['named_snn']];b<-both[['toy_nn']];true<-both[['toy_snn']]
 idx<-nnindex(a);recovered<-Seurat:::ComputeSNN(idx,prune=1/15)
 tests<-list(single_name_is_NN=nnzero(a-b)==0,single_name_not_SNN=nnzero(a-true)>0,recovered_SNN_equals_official=max(abs(recovered-true))<1e-14,
  label_permutation_accepted=eqpart(c(0,0,1,2),c('b','b','a','c')),split_rejected=!eqpart(c(0,0,1,2),c('b','a','a','c')),NA_rejected=!eqpart(c(0,NA),c(1,2)),duplicate_keys_rejected=anyDuplicated(c('a','a'))>0)
 jnew(list(toy=TRUE),'toy_exclusive.json');tests$overwrite_rejected<-inherits(try(jnew(list(toy=FALSE),'toy_exclusive.json'),silent=TRUE),'try-error')
 cl<-FindClusters(a,algorithm=1,resolution=.6,random.seed=20260827,modularity.fxn=1,n.start=10,n.iter=10,group.singletons=TRUE,verbose=FALSE)
 tests$official_clustering_callable<-nrow(cl)==60&&!anyNA(cl[,1])
 jnew(list(time=utc(),pid=Sys.getpid(),R=R.version.string,packages=actual,tests=tests,all_passed=all(unlist(tests)),RDS_reads=0),'environment_receipt.json')
 stopifnot(all(unlist(tests)));writeLines(capture.output(sessionInfo()),'sessionInfo.txt');jnew(list(status='M0_ENV_TOY_PASS',time=utc()),'toy_PASS.json')
 cat('M0_ENV_TOY_PASS\n')
} else stop('Unknown phase')
