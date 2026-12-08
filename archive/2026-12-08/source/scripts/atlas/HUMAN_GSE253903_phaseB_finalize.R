# Saved-output validation only. Does not reread original source RDS or rerun analysis.
args<-commandArgs(trailingOnly=TRUE);root<-normalizePath(args[1]);out<-getwd()
Sys.setenv(OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,MKL_NUM_THREADS=1)
suppressPackageStartupMessages({library(Seurat);library(Matrix);library(jsonlite);library(digest)})
a<-file.path(root,'analysis');receipt<-fromJSON(file.path(a,'receipt.json'));p<-receipt$new_object$path
q<-list();ck<-function(n,v){q[[length(q)+1]]<<-data.frame(check=n,pass=isTRUE(v));write.csv(do.call(rbind,q),'qc_checks.csv',row.names=FALSE);if(!isTRUE(v))stop(n)}
ck('working_RDS_hash',digest(file=p,algo='sha256')==receipt$new_object$sha256)
s<-readRDS(p);ck('saved_object_valid',isTRUE(validObject(s)))
keys<-readLines(file.path(root,'inputs','CD8_core_ordered_cell_keys.txt'))
ck('saved_core_order_exact',identical(colnames(s),keys))
md<-read.csv(gzfile(file.path(a,'core_cell_metadata_three_resolutions.csv.gz')),check.names=FALSE,stringsAsFactors=FALSE)
ck('saved_and_exported_metadata_keys',identical(md$cell_key,keys))
for(r in c(.2,.4,.6))ck(paste0('saved_partition_',r),identical(as.character(s[[paste0('phaseB_cluster_res',r)]][,1]),as.character(md[[paste0('phaseB_cluster_res',r)]])))
ec<-read.csv(gzfile(file.path(a,'extended_canonical_cell_evidence.csv.gz')),check.names=FALSE,stringsAsFactors=FALSE);rr<-read.csv(file.path(a,'marker_feature_resolution.csv'),stringsAsFactors=FALSE)
c<-LayerData(object=s,assay='RNA',layer='counts');d<-LayerData(object=s,assay='RNA',layer='data');maxc<-0;maxd<-0
for(g in sort(unique(s$gsm))){ii<-which(s$gsm==g);er<-match(keys[ii],ec$cell_key);fm<-rr[rr$gsm==g & rr$status=='EXACT_UNIQUE',];maxc<-max(maxc,max(abs(t(as.matrix(c[fm$feature_id,ii,drop=FALSE]))-as.matrix(ec[er,paste0('count_',fm$gene),drop=FALSE]))));maxd<-max(maxd,max(abs(t(as.matrix(d[fm$feature_id,ii,drop=FALSE]))-as.matrix(ec[er,paste0('existing_logdata_',fm$gene),drop=FALSE]))))}
ck('saved_expression_matches_all_exported_core_panel',maxc==0&&maxd<1e-12)
ck('saved_UMAP_export_exact',max(abs(Embeddings(s,'phaseB_umap')-as.matrix(md[,c('UMAP1','UMAP2')])))<1e-12)
nn<-as(s[['gse253903_cd8_core_nn_v1']],'CsparseMatrix');sn<-as(s[['gse253903_cd8_core_snn_v1']],'CsparseMatrix');e<-tcrossprod(nn);e@x<-e@x/(40-e@x);e@x[e@x<=1/15]<-0;e<-drop0(e)
ck('saved_true_SNN_same_NN',max(abs(sn-e))<1e-12)
ck('saved_n_features_and_HVG',nrow(s)==36601&&length(VariableFeatures(s))==3000)
ck('all_core_sources_12',length(unique(s$gsm))==12)
ck('no_label_transfer_extended_only',sum(read.csv(file.path(a,'extended_membership_no_label_transfer.csv'))$core_cluster=='NA_NOT_IN_CORE')==1390)
ck('working_RDS_unchanged_during_validation',digest(file=p,algo='sha256')==receipt$new_object$sha256)
write_json(list(status='PHASE_B_SAVED_ARTIFACT_VALIDATION_PASS',new_small_RDS_reads=1,original_source_RDS_reads=0,expression_export_max_count_error=maxc,expression_export_max_logdata_error=maxd,checks=nrow(do.call(rbind,q)),new_object_sha256=receipt$new_object$sha256,analysis_rerun=FALSE),'receipt.json',auto_unbox=TRUE,pretty=TRUE)
