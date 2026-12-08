# Reuse the exact stratum sampler. Input coordinates contain the filtered cells in fitting order.
d<-read.csv("results/LUO_CD4_BOUNDARY_v1/run01/exports/refit.csv")
m<-read.csv("results/LUO_UPSTREAM_RECOMPUTE_v1/run01/remote/cell_comparison.csv");j<-match(d$barcode,m$barcode)
sb<-m$sample_batch[j];cl<-sub("LUO_V1_","",m$new_cluster[j],fixed=TRUE)
expr<-parse("scripts/luo_size_maps_v1/compare.R");for(z in expr) if(is.call(z)&&identical(z[[1]],as.name("<-"))&&identical(z[[2]],as.name("take")))eval(z)
write.csv(data.frame(barcode=d$barcode[take(4000,20261105)]),"results/LUO_SIZE_MAPS_v1/run01/draw4000.csv",row.names=FALSE)
