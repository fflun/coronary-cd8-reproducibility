# Export actual retained PCA features, without recomputation or object mutation.
args<-commandArgs(TRUE);setwd(args[1]);cfg<-jsonlite::fromJSON('config.json')
.libPaths(c(file.path(cfg$parent,'task_library'),.libPaths()))
suppressPackageStartupMessages({library(Seurat);library(data.table);library(jsonlite);library(digest)})
stopifnot(file.exists('SCT_model_audit.json'),!file.exists('SCT_actual_feature_audit.csv'))
o<-readRDS('SCT_rpca.rds');hv<-VariableFeatures(o);used<-rownames(Loadings(o,'pca'));scaled<-rownames(GetAssayData(o,assay='SCT',layer='scale.data'))
tb<-data.table(gene=hv,used_in_global_PCA=hv%in%used,residual_row_present=hv%in%scaled)
for(n in names(o[['SCT']]@SCTModel.list)){
 m<-o[['SCT']]@SCTModel.list[[n]];f<-m@feature.attributes
 tb[[paste0(n,'_feature_present')]]<-hv%in%rownames(f)
}
fwrite(tb,'SCT_actual_feature_audit.csv');fwrite(data.table(gene=used),'features/SCT_actual_PCA_features.csv')
stopifnot(length(used)==1731,all(used%in%hv),digest(file='SCT_rpca.rds',algo='sha256')==fromJSON('SCT_model_audit.json')$object_sha256)
write_json(list(status='ACTUAL_FEATURES_EXPORTED',candidate_hvg=length(hv),actual_global_pca_features=length(used),candidate_without_global_pca=sum(!tb$used_in_global_PCA),reason_boundary='Official SCT/RunPCA feature availability handling, no manual gene deletion; file records per-model availability. Not a controlled fixed-HVG normalization-only experiment.'),'actual_feature_receipt.json',pretty=TRUE,auto_unbox=TRUE)
