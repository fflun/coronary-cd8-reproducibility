args<-commandArgs(TRUE);setwd(args[1]);suppressPackageStartupMessages({library(Seurat);library(jsonlite)})
tab<-'../../tables/COSMX_REFERENCE_20261207_v1/conditional_CD8'
x<-read.csv(file.path(tab,'T11_severe_strict_CD8_region_predictions.csv'),check.names=FALSE);x$C2_predicted<-tolower(as.character(x$C2_predicted))=='true';x<-x[x$section_id==3,]
z<-c('1_Adv_ELS_Aggregate','3_Adv_NonAggregate','5_Plaque_Intima');n<-sapply(z,function(g)sum(x$blind_zone==g));a<-sapply(z,function(g)sum(x$C2_predicted[x$blind_zone==g]));stopifnot(identical(as.numeric(n),c(71,27,77)),identical(as.numeric(a),c(6,0,0)))
out<-list(reference_features=list(),regional_independent_R=list(n=as.list(n),positive=as.list(a),ELS_vs_nonaggregate=fisher.test(matrix(c(6,65,0,27),2,byrow=TRUE))$p.value,ELS_vs_plaque=fisher.test(matrix(c(6,65,0,77),2,byrow=TRUE))$p.value))
for(name in c('reference_panel_model','depthmatch_reference_model','conditional_reference_model')){
 m<-readRDS(paste0(name,'.rds'));features<-VariableFeatures(m);write.csv(data.frame(gene=features),paste0(name,'_features.csv'),row.names=FALSE);out$reference_features[[name]]<-list(cells=ncol(m),features=length(features),PCA_dimensions=ncol(Embeddings(m,'pca')));rm(m);gc()
}
v<-read.csv(file.path(tab,'T03_heldout_validation_cells.csv'),check.names=FALSE);stopifnot(!anyDuplicated(v$barcode));out$validation_independent_R<-list(TP=sum(v$true_label=='C2'&v$predicted.id=='C2'),FP=sum(v$true_label!='C2'&v$predicted.id=='C2'),FN=sum(v$true_label=='C2'&v$predicted.id!='C2'));stopifnot(out$validation_independent_R$TP==363,out$validation_independent_R$FP==24,out$validation_independent_R$FN==119)
write_json(out,'independent_R_verification.json',auto_unbox=TRUE,pretty=TRUE);cat('Independent count and Fisher verification passed\n')
