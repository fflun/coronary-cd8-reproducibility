out<-getwd()
pre<-jsonlite::fromJSON("preflight.json")
stopifnot(pre$status=="PREFLIGHT_PASS",digest::digest(file="pipeline.R",algo="sha256")==pre$pipeline_sha256)
for(line in parse("pipeline.R")){
 if(is.call(line)&&identical(line[[1]],as.name("if")))break
 if(is.call(line)&&identical(line[[1]],as.name("<-"))&&as.character(line[[2]])%in%c("args","phase","out"))next
 eval(line,.GlobalEnv)
}
parent<-file.path(dirname(dirname(out)),"LUO_UPSTREAM_RECOMPUTE_v1/run01/luo_upstream_v1.rds")
h<-digest(file=parent,algo="sha256");stopifnot(h=="691461d12906bd5c969ac31211fe2fcb16543c929bad5cc8a06444ec2d12fa0d")
ids<-read.csv("draw4000.csv")$barcode;orig<-readRDS(parent);stopifnot(length(ids)==4000,!anyDuplicated(ids),all(ids%in%colnames(orig)))
mat<-GetAssayData(orig,assay="RNA",layer="counts")[,ids,drop=FALSE]
md<-data.frame(sample_batch=orig[[]][ids,"sample_batch"],row.names=ids);rm(orig);gc()
o<-CreateSeuratObject(counts=mat,meta.data=md,min.cells=0,min.features=0);set.seed(seed);o<-fit_upstream(o);o<-fit_umap(o)
writecsv(data.frame(barcode=colnames(o),cluster=o$luo_cluster,Embeddings(o,"luo_umap"),Embeddings(o,"luo_harmony")),"fit4000.csv")
write_json(list(n=ncol(o),clusters=length(unique(o$luo_cluster)),same_source=digest(file=parent,algo="sha256")==h,source_sha=h),"subset_receipt.json",auto_unbox=TRUE)
