# Limited supplement for verified aliases only. Preserves first exact-symbol audit.
options(warn=1);Sys.setlocale("LC_CTYPE","English_United States.utf8")
Sys.setenv(OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,MKL_NUM_THREADS=1)
suppressPackageStartupMessages(library(Matrix));library(jsonlite)
run<-"results/HUMAN_GSE159677_UP32_READINESS_01_v1";pre<-"results/tables/HUMAN-GSE159677-UP32-READINESS-01_v1_"
logevent<-function(action,...) {cat(toJSON(c(list(time=format(Sys.time(),tz="UTC",usetz=TRUE),action=action),list(...)),auto_unbox=TRUE),"\n",file=file.path(run,"alias_detection.jsonl"),append=TRUE);cat(action,"\n");flush.console()}
stopifnot(!file.exists(file.path(run,"final_detection_complete.json")))
old<-readRDS(file.path(run,"fixed_CD8_requested_counts.rds"))
map<-read.csv(paste0(pre,"alias_mapping.csv"),stringsAsFactors=FALSE,check.names=FALSE)
allgenes<-unique(c(map$mapped_symbol[nzchar(map$mapped_symbol)],rownames(old$raw_counts)))
newgenes<-setdiff(allgenes,rownames(old$raw_counts));stopifnot(length(newgenes)==31)
# Alias mapping was frozen before reading these expression rows. No expression-based selection.
write_json(list(extra_features=newgenes,n=length(newgenes),reason="Resolve old symbols through independent NCBI nomenclature",scores_authorized=FALSE),file.path(run,"alias_extraction_scope.json"),pretty=TRUE,auto_unbox=TRUE)
sv<-function(x,n)attr(x,n,exact=TRUE)
ld<-function(x){if(is.list(x)&&!isS4(x))return(x);sv(x,"listData")}
logevent("alias_source_read_start",read_number=2,reason="New verified aliases absent from first minimal cache")
sce<-readRDS("results/HUMAN_GSE159677_PAIRED_CD8_MEASURABILITY_01_v1/run01/sources/GSE159677_filtered_batch_corrected_clustered_annotated.rds")
cnt<-ld(sv(sv(sce,"assays"),"data"))[["raw_counts"]]
bc<-sv(sv(sce,"colData"),"rownames")
rd<-sv(sce,"elementMetadata");if(is.null(rd)||!length(ld(rd)))rd<-sv(sv(sce,"rowRanges"),"elementMetadata")
sym<-as.character(ld(rd)$gene_name)
stopifnot(all(vapply(newgenes,function(g)sum(sym==g),integer(1))==1),!anyNA(match(old$barcodes,bc)))
extra<-as.matrix(cnt[match(newgenes,sym),match(old$barcodes,bc),drop=FALSE]);rownames(extra)<-newgenes
stopifnot(all(extra>=0),all(is.finite(extra)),all(abs(extra-round(extra))<1e-8))
rm(sce,cnt,rd);gc()
small<-rbind(old$raw_counts,extra);small<-small[allgenes,,drop=FALSE]
stopifnot(ncol(small)==6450,nrow(small)==252,!anyDuplicated(rownames(small)))
md<-old$metadata
write.csv(cbind(md,as.data.frame(t(small),check.names=FALSE)),file.path(run,"fixed_CD8_program_counts.csv"),row.names=FALSE)
saveRDS(list(metadata=md,raw_counts=small,source_membership=map),file.path(run,"fixed_CD8_program_counts.rds"))
groups<-list(UP32_unique=unique(map$mapped_symbol[nzchar(map$mapped_symbol)]),memory8=c("TCF7","LEF1","CCR7","SELL","IL7R","LTB","MAL","BCL2"),cytotoxic4=c("PRF1","GZMB","FGFBP2","GNLY"),effector_memory4=c("GZMK","CCL5","NKG7","GZMH"))
groups$UP32_nonoverlap<-setdiff(groups$UP32_unique,unique(unlist(groups[c("memory8","cytotoxic4","effector_memory4")])))
geneout<-list();progout<-list()
for(p in unique(md$patient))for(t in c("PA","AC"))for(s in c("ALL_CD8","CD8_TEM","CD8_TEFF")){
 z<-md$patient==p&md$tissue==t;if(s!="ALL_CD8")z<-z&md$final_low_level_celltypes==s
 for(g in allgenes){k<-sum(small[g,z]>0);geneout[[length(geneout)+1]]<-data.frame(patient=p,tissue=t,state=s,gene=g,n_cells=sum(z),n_detected=k,detected_fraction=k/sum(z))}
 for(nm in names(groups)){g<-groups[[nm]];det<-colSums(small[g,z,drop=FALSE]>0)
 progout[[length(progout)+1]]<-data.frame(patient=p,tissue=t,state=s,program=nm,n_cells=sum(z),n_program_genes=length(g),n_genes_detected_any=sum(rowSums(small[g,z,drop=FALSE]>0)>0),median_genes_detected_per_cell=median(det),q25_genes_detected=unname(quantile(det,.25)),q75_genes_detected=unname(quantile(det,.75)),n_zero_all_genes=sum(det==0))}
}
write.csv(do.call(rbind,geneout),paste0(pre,"resolved_gene_detection_by_tissue_state.csv"),row.names=FALSE)
write.csv(do.call(rbind,progout),paste0(pre,"program_measurability.csv"),row.names=FALSE)
write.csv(data.frame(gene=allgenes,n_CD8=6450,n_detected=rowSums(small>0)),paste0(pre,"resolved_gene_detection_overall.csv"),row.names=FALSE)
write_json(list(status="ALIAS_AWARE_DETECTION_COMPLETE",source_entries=250,mapped_entries=247,unique_UP32_features=246,missing_entries=3,program_sizes=lapply(groups,length),n_CD8=6450,new_scores_computed=FALSE,disease_comparison_run=FALSE,full_source_reads=2,extra_alias_features=31),file.path(run,"final_detection_complete.json"),pretty=TRUE,auto_unbox=TRUE)
logevent("alias_detection_complete",scores_computed=FALSE,comparison_run=FALSE)
