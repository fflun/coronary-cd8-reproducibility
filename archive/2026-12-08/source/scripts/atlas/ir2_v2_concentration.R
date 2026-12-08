suppressPackageStartupMessages(library(Seurat))
B<-'/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1'
O<-file.path(B,'results/A1_TR1_IR2_v2_run03');D<-file.path(O,'delivery_review')
rows<-list();distributions<-list()
for(sc in c('T','CD8')){
 obj<-readRDS(file.path(O,'objects',paste0('IR2_v2_',sc,'.rds')));md<-obj@meta.data;cc<-md[[paste0(sc,'_IR2_post_cluster')]]
 for(cl in sort(unique(as.character(cc)))){
  z<-md[as.character(cc)==cl,];ds<-table(z$dataset);un<-table(z$biological_unit)
  rows[[length(rows)+1]]<-data.frame(version='IR2_v2_run03',scope=sc,cluster=cl,n_cells=nrow(z),n_cohorts=length(ds),n_units=length(un),max_cohort_fraction=max(ds)/nrow(z),max_unit_fraction=max(un)/nrow(z),cohort_HHI=sum((ds/nrow(z))^2),unit_HHI=sum((un/nrow(z))^2),dominant_cohort=names(ds)[which.max(ds)],dominant_unit=names(un)[which.max(un)],interpretation='descriptive concentration; not a removal criterion')
  for(grain in c('dataset','biological_unit')){tb<-table(z[[grain]]);distributions[[length(distributions)+1]]<-data.frame(version='IR2_v2_run03',scope=sc,cluster=cl,grain=grain,key=names(tb),n=as.integer(tb),fraction=as.numeric(tb)/nrow(z))}
 }
}
write.csv(do.call(rbind,rows),file.path(D,'cluster_concentration.csv'),row.names=FALSE)
write.csv(do.call(rbind,distributions),file.path(D,'cluster_cohort_unit_distribution.csv'),row.names=FALSE)
