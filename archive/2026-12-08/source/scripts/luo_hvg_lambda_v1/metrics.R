base<-"results/LUO_CD4_BOUNDARY_v1/run01/exports/refit.csv";dir<-"results/LUO_HVG_LAMBDA_v1/run01"
m<-read.csv(file.path(dir,"cells.csv"));orig<-read.csv("results/LUO_UPSTREAM_RECOMPUTE_v1/run01/remote/cell_comparison.csv")
lab<-sub("LUO_V1_","",orig$new_cluster[match(m$barcode,orig$barcode)])
library(FNN);test<-matrix(1:66,22,3);stopifnot(nrow(get.knn(test,20)$nn.index)==22)
for(z in parse("scripts/luo_size_maps_v1/compare.R"))if(is.call(z)&&identical(z[[1]],as.name("<-"))&&identical(z[[2]],as.name("measure")))eval(z)
rows<-list();for(arm in c("baseline","balanced","automatic")){
 d<-read.csv(if(arm=="baseline")base else file.path(dir,arm,"fit.csv"));stopifnot(identical(m$barcode,d$barcode));x<-as.matrix(d[,grep("harmony",names(d),ignore.case=TRUE)])
 metric<-measure(x,lab);nn<-get.knn(x,k=20)$nn.index
 idx<-function(v)matrix(v[as.vector(nn)],nrow=nrow(nn))
 rows[[arm]]<-data.frame(arm=arm,t(metric),same_source=mean(idx(m$dataset)==m$dataset),same_batch=mean(idx(m$sample_batch)==m$sample_batch),C7_same=mean((idx(lab)==lab)[lab=="C7",]),C8_same=mean((idx(lab)==lab)[lab=="C8",]))
};result<-do.call(rbind,rows);dir.create("results/tables/LUO_HVG_LAMBDA_v1",showWarnings=FALSE,recursive=TRUE)
write.csv(result,"results/tables/LUO_HVG_LAMBDA_v1/neighbors.csv",row.names=FALSE);print(result)
