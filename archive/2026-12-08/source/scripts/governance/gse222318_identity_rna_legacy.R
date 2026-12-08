args<-commandArgs(TRUE);root<-args[1];setwd(root);.libPaths(c(file.path(root,"private_R_library"),.libPaths()))
library(Seurat);library(SingleR);library(jsonlite);library(Matrix)
stopifnot(fromJSON("receipts/ENVIRONMENT_REFERENCE_PASS.json")$status=="PASS")
v1<-file.path(dirname(root),"HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1")
cfg<-fromJSON("code/gse222318_identity_config.json");set.seed(cfg$seed)
stopifnot(digest::digest(file=file.path(v1,"objects/T_SUBSET_ANNOTATED.rds"),algo="sha256")=="9c01bcf6382093c6172887b718a8347dca853e3d8d9d7a6b41cecd1f916a75ee")
o<-readRDS(file.path(v1,"objects/T_SUBSET_ANNOTATED.rds"));stopifnot(ncol(o)==2190,!anyDuplicated(colnames(o)))
ref<-readRDS(fromJSON("receipts/ENVIRONMENT_REFERENCE_PASS.json")$reference_path)
dat<-GetAssayData(o,assay="RNA",layer="data");counts<-GetAssayData(o,assay="RNA",layer="counts")
common<-intersect(rownames(dat),rownames(ref));write.csv(data.frame(gene=common),"tables/REFERENCE_QUERY_COMMON_GENES.csv",row.names=FALSE);stopifnot(length(common)>10000)
predict<-function(labels)SingleR(test=dat,ref=ref,labels=labels,genes="de",de.method="classic",quantile=0.8,fine.tune=TRUE,prune=TRUE,BPPARAM=BiocParallel::SerialParam())
main<-predict(ref$label.main);fine<-predict(ref$label.fine);stopifnot(identical(rownames(main),colnames(o)),identical(rownames(fine),colnames(o)))
saveRDS(list(main=main,fine=fine),"objects/SINGLER_PREDICTIONS.rds")
write.csv(as.data.frame(main$scores),"tables/SINGLER_MAIN_SCORES.csv");write.csv(as.data.frame(fine$scores),"tables/SINGLER_FINE_SCORES.csv")
panels<-cfg$scores$programs;cov<-do.call(rbind,lapply(names(panels),function(n)data.frame(program=n,gene=panels[[n]],present=panels[[n]]%in%rownames(o))))
write.csv(cov,"tables/PROGRAM_GENE_COVERAGE.csv",row.names=FALSE)
for(n in names(panels)){
 genes<-intersect(panels[[n]],rownames(o));stopifnot(length(genes)/length(panels[[n]])>=0.8)
 o<-AddModuleScore(o,features=list(genes),assay="RNA",nbin=24,ctrl=100,seed=cfg$seed,name=paste0(n,"_score"))
}
markers<-unique(c(unlist(panels),"CD3D","CD3E","TRAC","CD8A","CD8B","RUNX3","CD4","CD40LG","ZBTB7B","TRDC","TRGC1","TRGC2","FCER1G","TYROBP","KLRD1","LST1","FOXP3","GATA3"))
ex<-t(as.matrix(counts[intersect(markers,rownames(counts)),,drop=FALSE]));stopifnot(all(c("CD3D","CD3E","TRAC","CD8A","CD8B","RUNX3","CD4","CD40LG","ZBTB7B","TRDC","TRGC1","TRGC2")%in%colnames(ex)))
nd<-function(gs)rowSums(ex[,intersect(gs,colnames(ex)),drop=FALSE]>0)
z<-data.frame(cell=colnames(o),T_cluster=o$T_cluster,nCount_RNA=o$nCount_RNA,nFeature_RNA=o$nFeature_RNA,main_label=main$labels,main_pruned=main$pruned.labels,main_delta_next=main$delta.next,fine_label=fine$labels,fine_pruned=fine$pruned.labels,fine_delta_next=fine$delta.next)
cd8<-c("Naive CD8 T cells","Central memory CD8 T cells","Effector memory CD8 T cells","Terminal effector CD8 T cells")
z$innate_myeloid_marker_detected<-nd(c("LST1","FCER1G","TYROBP"))
z$T_marker_detected<-nd(c("CD3D","CD3E","TRAC"));z$CD8_marker_detected<-nd(c("CD8A","CD8B","RUNX3"))
z$CD4_multimarker_conflict<-ex[,"CD4"]>0 & nd(c("CD40LG","ZBTB7B"))>=1
z$gamma_delta_conflict<-ex[,"TRDC"]>0 & nd(c("TRGC1","TRGC2"))>=1
z$broad_CD8<-z$main_label=="CD8+ T cells" & z$fine_label%in%cd8 & z$T_marker_detected>=2
z$strict_CD8<-(!is.na(z$main_pruned)) & z$main_pruned=="CD8+ T cells" & z$fine_pruned%in%cd8 & z$T_marker_detected>=2 & z$CD8_marker_detected>=2 & !z$CD4_multimarker_conflict & !z$gamma_delta_conflict
z$strict_CD8[is.na(z$strict_CD8)]<-FALSE
z$identity_status<-ifelse(z$strict_CD8,"Strict_CD8_supported",ifelse(z$broad_CD8,"Broad_CD8_uncertain",ifelse(is.na(z$main_pruned)|is.na(z$fine_pruned),"Unresolved_reference",paste0("Reference_",z$main_pruned))))
z$inclusion_reason<-ifelse(z$strict_CD8,"concordant_pruned_main_fine_T_CD8_multimarker_no_conflict",paste0("main=",z$main_pruned,";fine=",z$fine_pruned,";Tmarkers=",z$T_marker_detected,";CD8markers=",z$CD8_marker_detected,";CD4conflict=",z$CD4_multimarker_conflict,";gdconflict=",z$gamma_delta_conflict))
old<-read.csv(file.path(v1,"tables/CD8_SUBSET_METADATA.csv"),row.names=1);state<-read.csv(file.path(v1,"tables/CD8_STATE_REVIEW.csv"),stringsAsFactors=FALSE)
z$in_original_1331<-z$cell%in%rownames(old)
z$old_state<-state$state[match(as.character(old$seurat_clusters[match(z$cell,rownames(old))]),as.character(state$cluster))]
for(n in names(panels)){z[[paste0(n,"_score")]]<-o[[paste0(n,"_score1")]][,1];z[[paste0(n,"_detected")]]<-nd(panels[[n]])}
z$stemlike_operational_candidate<-z$strict_CD8 & ex[,"TCF7"]>0 & z$naive_memory_detected>=3 & z$checkpoint_detected>=2 & z$naive_memory_score>0 & z$checkpoint_score>0
z$reference_state<-ifelse(z$fine_label%in%cd8,z$fine_label,"Not_CD8_reference_state")
write.csv(cbind(cell=rownames(ex),ex),"tables/MARKER_COUNTS.csv",row.names=FALSE)
write.csv(z,"tables/RNA_IDENTITY_STATE_FROZEN.csv",row.names=FALSE)
write.csv(cbind(cell=colnames(o),as.data.frame(Embeddings(o,"umap"))),"tables/EXISTING_T_UMAP.csv",row.names=FALSE)
write.csv(as.data.frame(table(z$old_state,z$identity_status,useNA="ifany")),"tables/V1_STATE_IDENTITY_CROSSTAB.csv",row.names=FALSE)
write.csv(as.data.frame(table(z$T_cluster,z$fine_label)),"tables/T_CLUSTER_REFERENCE_CROSSTAB.csv",row.names=FALSE)
for(n in names(z)[-1])o[[n]]<-z[[n]]
saveRDS(o,"objects/RNA_IDENTITY_STATE.rds")
write_json(list(status="PASS",cells=nrow(z),strict=sum(z$strict_CD8),broad=sum(z$broad_CD8),strict_in_original=sum(z$strict_CD8 & z$in_original_1331),strict_added=sum(z$strict_CD8 & !z$in_original_1331),stemlike_candidates=sum(z$stemlike_operational_candidate),RNA_table_md5=unname(tools::md5sum("tables/RNA_IDENTITY_STATE_FROZEN.csv")),TCR_read_for_new_labels=FALSE,common_genes=length(common),time=as.character(Sys.time())),"receipts/RNA_IDENTITY_COMPLETE.json",auto_unbox=TRUE,pretty=TRUE)
