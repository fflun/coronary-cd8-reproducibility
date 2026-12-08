# Inspect stored models after native-fit warnings; no refit or data changes.
args<-commandArgs(TRUE);setwd(args[1]);cfg<-jsonlite::fromJSON('config.json')
.libPaths(c(file.path(cfg$parent,'task_library'),.libPaths()))
suppressPackageStartupMessages({library(Seurat);library(data.table);library(jsonlite);library(digest)})
stopifnot(fromJSON('upstream_complete.json')$status=='UPSTREAM_COMPLETE',!file.exists('SCT_model_audit.json'))
before<-digest(file='SCT_rpca.rds',algo='sha256');o<-readRDS('SCT_rpca.rds');ctx<-fread('cell_context.csv')
rows<-list();models<-list()
for(n in names(o[['SCT']]@SCTModel.list)){
 m<-o[['SCT']]@SCTModel.list[[n]];f<-m@feature.attributes;c<-m@cell.attributes
 capture.output(str(m@arguments),file=paste0('SCT_model_',n,'_arguments.txt'))
 models[[n]]<-data.table(model=n,cells=nrow(c),features=nrow(f),source=paste(unique(ctx$dataset[match(rownames(c),ctx$barcode)]),collapse=';'))
 for(k in names(f))if(is.numeric(f[[k]]))rows[[paste(n,k)]]<-data.table(model=n,field=k,n=length(f[[k]]),nan_or_na=sum(is.na(f[[k]])),infinite=sum(is.infinite(f[[k]])),finite=sum(is.finite(f[[k]])),nonpositive=sum(f[[k]]<=0,na.rm=TRUE))
}
fwrite(rbindlist(rows),'SCT_model_parameter_quality.csv');fwrite(rbindlist(models),'SCT_model_sizes.csv')
scaled<-GetAssayData(o,assay='SCT',layer='scale.data');hvg<-VariableFeatures(o)
used_rows<-intersect(hvg,rownames(scaled))
quality<-list(status='SCT_OUTPUT_CHECK_PASS',cells=ncol(o),scaled_genes=nrow(scaled),hvg=length(hvg),hvg_with_residuals=length(used_rows),pca_features=nrow(Loadings(o,'pca')),pca_features_in_residuals=sum(rownames(Loadings(o,'pca'))%in%rownames(scaled)),residual_nonfinite=sum(!is.finite(scaled)),pca_nonfinite=sum(!is.finite(Embeddings(o,'pca'))),rpca_nonfinite=sum(!is.finite(Embeddings(o,'rpca'))),model_cells=sum(vapply(models,function(x)x$cells,numeric(1))),object_sha256=before,warning_interpretation='Finite outputs do not prove every optimizer converged. Infinite theta may represent Poisson genes. No refit or tuning.')
stopifnot(quality$cells==16323,quality$model_cells==16323,quality$residual_nonfinite==0,quality$pca_nonfinite==0,quality$rpca_nonfinite==0,quality$pca_features_in_residuals==quality$pca_features,before==digest(file='SCT_rpca.rds',algo='sha256'))
write_json(quality,'SCT_model_audit.json',pretty=TRUE,auto_unbox=TRUE)
cat('SCT_OUTPUT_CHECK_PASS\n')
