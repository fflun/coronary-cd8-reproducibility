out<-getwd(); arm<-commandArgs(TRUE)[1]
# Reuse the exact analysis functions from the verified H30 pipeline.
lines<-readLines("pipeline.R")
first<-grep("^if\\(phase=='preflight'",lines)[1]
lines<-lines[2:(first-1)]
tag<-"step('2000_HVG_vst');o<-FindVariableFeatures"
switch_fit<-function(variant) {
 src<-lines
 if(variant=="balanced"){
   ix<-grep(tag,src,fixed=TRUE);stopifnot(length(ix)==1)
   src[ix]<-"VariableFeatures(o)<-balanced_features(o)"
 }else if(variant=="automatic"){
   ix<-grep("sigma=.1,lambda=1,nclust=",src,fixed=TRUE);stopifnot(length(ix)==1)
   src[ix]<-sub("sigma=.1,lambda=1,nclust=","sigma=.1,lambda=NULL,nclust=",src[ix],fixed=TRUE)
 }else stop("unknown variant")
 eval(parse(text=src),.GlobalEnv)
}
balanced_features<-function(o){
  batches<-split(colnames(o),as.character(o$dataset))
  ranked<-lapply(batches,function(b){
    one<-CreateSeuratObject(counts=GetAssayData(o,assay="RNA",layer="counts")[,b,drop=FALSE],min.cells=0,min.features=0)
    one<-FindVariableFeatures(one,selection.method="vst",nfeatures=2000,loess.span=.3,clip.max="auto",verbose=FALSE)
    VariableFeatures(one)
  })
  stopifnot(all(lengths(ranked)==2000));ranks<-as.data.frame(ranked,check.names=FALSE)
  writecsv(ranks,"source_ranks.csv")
  # Merge by rank, cycling across sorted source IDs. Choose unique genes until exactly 2,000.
  genes<-head(unique(as.vector(t(as.matrix(ranks)))),2000);stopifnot(length(genes)==2000)
  genes
}
if(arm=="preflight"){
 for(v in c("balanced","automatic")){
  switch_fit(v);set.seed(seed)
  x<-matrix(rpois(2600*300,1),2600,dimnames=list(paste0('G',1:2600),paste0('cell',1:300)))
  md<-data.frame(dataset=rep(c('A','B','C'),each=100),sample_batch=rep(LETTERS[1:6],each=50),row.names=colnames(x))
  obj<-CreateSeuratObject(counts=Matrix(x,sparse=TRUE),meta.data=md);obj<-fit_upstream(obj);obj<-fit_umap(obj)
  stopifnot(nrow(Embeddings(obj,"luo_umap"))==300)
 }
 write_json(list(status="PASS",arms=c("balanced","automatic"),synthetic_n=300,script_sha=digest(file="arm.R",algo="sha256"),pipeline_sha=digest(file="pipeline.R",algo="sha256")),"preflight.json",auto_unbox=TRUE)
 quit()
}
switch_fit(arm)
pre<-fromJSON("../preflight.json");stopifnot(pre$status=="PASS",pre$script_sha==digest(file="arm.R",algo="sha256"),pre$pipeline_sha==digest(file="pipeline.R",algo="sha256"))
base<-file.path(dirname(dirname(dirname(out))),"LUO_CD4_BOUNDARY_v1/run01/attempt02")
old<-readRDS(file.path(base,"after_graph.rds"));bc<-fread("../cells.csv")
stopifnot(nrow(bc)==15681,identical(colnames(old),bc$barcode),identical(as.character(old$sample_batch),bc$sample_batch))
ori<-fread(file.path(base,"refit.csv"));stopifnot(identical(ori$barcode,bc$barcode),max(abs(as.matrix(ori[,grep("harmony",names(ori)),with=FALSE])-unname(Embeddings(old,"luo_harmony"))))<1e-10)
pc<-Embeddings(old,"luo_pca");hv<-VariableFeatures(old)
counts<-GetAssayData(old,assay="RNA",layer="counts");rc<-digest(counts,algo="sha256")
md<-as.data.frame(bc);rownames(md)<-bc$barcode
o<-CreateSeuratObject(counts=counts,meta.data=md,min.cells=0,min.features=0);rm(old,counts);gc()
set.seed(seed);o<-fit_upstream(o);newpc<-Embeddings(o,"luo_pca")
if(arm=="automatic")stopifnot(identical(hv,VariableFeatures(o)),max(abs(newpc-pc))<1e-7)
o<-fit_umap(o)
writecsv(data.frame(barcode=colnames(o),cluster=o$luo_cluster,Embeddings(o,"luo_umap"),Embeddings(o,"luo_harmony")),"fit.csv")
writecsv(data.frame(gene=VariableFeatures(o),used_in_PCA=VariableFeatures(o)%in%rownames(Loadings(o,"luo_pca"))),"hvg.csv")
stopifnot(digest(GetAssayData(o,assay="RNA",layer="counts"),algo="sha256")==rc)
write_json(list(arm=arm,n=ncol(o),nclusters=length(unique(o$luo_cluster)),shared_hvg=length(intersect(hv,VariableFeatures(o))),counts_sha=rc,pca_max_abs_change=max(abs(newpc-pc))),"done.json",auto_unbox=TRUE,digits=14)
