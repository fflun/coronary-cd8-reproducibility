args<-commandArgs(TRUE)
task<-"LUO_SIZE_MAPS_v1"
out<-file.path("results",task,"run01"); tab<-file.path("results","tables",task)
options(warn=1);pk<-c("uwot","Rtsne","FNN","Matrix")
stopifnot(all(vapply(pk,requireNamespace,logical(1),quietly=TRUE)))
versions<-vapply(pk,function(s)as.character(packageVersion(s)),character(1))
fit<-function(x,seed){set.seed(seed);uwot::umap(x,n_neighbors=30,n_components=2,metric="cosine",min_dist=.3,spread=1,n_epochs=500,init="spectral",n_threads=2,n_sgd_threads=1,verbose=FALSE)}
ts<-function(x){set.seed(20260827);Rtsne::Rtsne(x,dims=2,perplexity=30,theta=.5,pca=FALSE,check_duplicates=FALSE,max_iter=1000,num_threads=2,verbose=FALSE)$Y}
if(args[1]=="preflight"){
 stopifnot(!dir.exists(out));dir.create(out,recursive=TRUE);dir.create(tab,recursive=TRUE)
 set.seed(1);x<-matrix(rnorm(300*30),300);stopifnot(all(is.finite(fit(x,12))),all(is.finite(ts(x))),ncol(FNN::get.knn(x,20)$nn.index)==20)
 write.csv(data.frame(package=pk,version=versions),file.path(out,"preflight.csv"),row.names=FALSE);quit()
}
stopifnot(file.exists(file.path(out,"preflight.csv")),!file.exists(file.path(out,"started")))
file.create(file.path(out,"started"))
src<-"results/LUO_CD4_BOUNDARY_v1/run01/exports/refit.csv";meta<-"results/LUO_UPSTREAM_RECOMPUTE_v1/run01/remote/cell_comparison.csv"
d<-read.csv(src);m<-read.csv(meta);j<-match(d$barcode,m$barcode);stopifnot(!anyNA(j),!anyDuplicated(d$barcode),nrow(d)==15681)
x<-as.matrix(d[,grep("harmony",names(d),ignore.case=TRUE)]);stopifnot(ncol(x)==30,all(is.finite(x)))
cl<-sub("LUO_V1_","",m$new_cluster[j],fixed=TRUE);ds<-m$dataset[j];sb<-m$sample_batch[j]
# Stratified systematic allocation with randomized cell order within each stratum.
take<-function(n,seed){
 set.seed(seed);groups<-split(seq_len(nrow(d)),interaction(sb,cl,drop=TRUE))
 key<-numeric(nrow(d))
 for(ii in groups){key[ii]<-(sample.int(length(ii))-runif(1))/length(ii)}
 sort(order(key)[seq_len(n)])
}
rows<-list();metrics<-list()
measure<-function(v,lab){
 idx<-FNN::get.knn(v,k=20,algorithm="kd_tree")$nn.index
 same<-rowMeans(matrix(lab[as.vector(idx)],nrow=nrow(idx))==lab)
 out<-c(micro=mean(same),macro=mean(tapply(same,lab,mean)))
 for(pr in list(c("C1","C3"),c("C2","C5"),c("C7","C9"))){
  ia<-lab %in% pr; y<-lab[ia];k<-min(20,length(y)-1)
  if(length(unique(y))<2 || k<1){v0<-NA_real_}else{
   ix<-FNN::get.knn(v[ia,,drop=FALSE],k=k)$nn.index
   cross<-rowMeans(matrix(y[as.vector(ix)],nrow=nrow(ix))!=y);v0<-mean(tapply(cross,y,mean))
  };out[paste(pr,collapse="_")]<-v0
 };out
}
emit<-function(idx,v,mode,rep,plot=TRUE){
 stopifnot(nrow(v)==length(idx),all(is.finite(v))); n<-length(idx)
 val<-measure(v,cl[idx]);metrics[[length(metrics)+1L]]<<-data.frame(n=n,draw=rep,method=mode,t(val),check.names=FALSE)
 if(plot)rows[[length(rows)+1L]]<<-data.frame(barcode=d$barcode[idx],n=n,draw=rep,method=mode,old_cluster=cl[idx],dataset=ds[idx],sample_batch=sb[idx],x=v[,1],y=v[,2])
}
for(n in c(15681,4000,1000)){
 for(rr in seq_len(if(n==15681)1 else 3)){
  idx<-if(n==15681)seq_len(n) else take(n,20261104+rr);xx<-x[idx,,drop=FALSE]
  cat("size",n,"draw",rr,"\n");flush.console()
  emit(idx,xx,"Harmony30",rr,FALSE)
  emit(idx,fit(xx,20260827),"UMAP",rr,rr==1)
  if(n==4000 && rr==1){
   emit(idx,ts(xx),"tSNE",rr);emit(idx,xx[,1:2],"Harmony1_2",rr)
   emit(idx,as.matrix(d[idx,3:4]),"original_map_fewer_points",rr)
  }
 }
}
write.csv(do.call(rbind,metrics),file.path(tab,"size_metrics.csv"),row.names=FALSE)
write.csv(do.call(rbind,rows),gzfile(file.path(out,"maps.csv.gz")),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,"session.txt"))
