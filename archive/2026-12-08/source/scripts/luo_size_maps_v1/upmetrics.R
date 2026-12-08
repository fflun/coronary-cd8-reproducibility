# Compare original and subset-specific fits on exactly the same cells. Keep the H30 labels as the evaluation target.
run<-"results/LUO_SIZE_MAPS_v1/run01";tab<-"results/tables/LUO_SIZE_MAPS_v1"
z<-read.csv(file.path(run,"fit4000.csv"));id<-read.csv(file.path(run,"draw4000.csv"))$barcode
b<-read.csv("results/LUO_CD4_BOUNDARY_v1/run01/exports/refit.csv");mt<-read.csv("results/LUO_UPSTREAM_RECOMPUTE_v1/run01/remote/cell_comparison.csv")
stopifnot(identical(id,z$barcode),all(id%in%b$barcode))
b<-b[match(id,b$barcode),];lab<-sub("LUO_V1_","",mt$new_cluster[match(id,mt$barcode)],fixed=TRUE)
for(zx in parse("scripts/luo_size_maps_v1/compare.R"))if(is.call(zx)&&identical(zx[[1]],as.name("<-"))&&identical(zx[[2]],as.name("measure")))eval(zx)
m<-list()
for(nm in c("baseline","subset")){
 q<-if(nm=="baseline")b else z
 for(space in c("Harmony","UMAP")){
  cols<-grep(space,names(q),ignore.case=TRUE);v<-as.matrix(q[,cols]);res<-measure(v,lab);m[[length(m)+1]]<-data.frame(model=nm,space=space,t(res))
 }
}
d<-do.call(rbind,m);write.csv(d,file.path(tab,"upstream4000.csv"),row.names=FALSE);print(d)
