# One read-only source object extraction; no scores, effects, filtering or models.
options(warn=1)
Sys.setlocale("LC_CTYPE","English_United States.utf8")
Sys.setenv(OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,MKL_NUM_THREADS=1)
suppressPackageStartupMessages(library(Matrix));library(jsonlite)
run <- "results/HUMAN_GSE159677_UP32_READINESS_01_v1"
prefix <- "results/tables/HUMAN-GSE159677-UP32-READINESS-01_v1_"
logevent <- function(action,...) {
 cat(toJSON(c(list(time=format(Sys.time(),tz="UTC",usetz=TRUE),action=action),list(...)),auto_unbox=TRUE),"\n",file=file.path(run,"detection.jsonl"),append=TRUE)
 cat(action,"\n");flush.console()
}
slotvalue<-function(x,n)attr(x,n,exact=TRUE)
ld<-function(x){if(is.list(x)&&!isS4(x))return(x);y<-slotvalue(x,"listData");if(!is.null(y))return(y);stop("unsupported container")}
colval<-function(x){if(inherits(x,"Rle"))return(rep(slotvalue(x,"values"),slotvalue(x,"lengths")));if(is.factor(x))return(as.character(x));x}
genes<-read.csv(file.path(run,"UP32_source_members.csv"),stringsAsFactors=FALSE)$source_id
memory<-c("TCF7","LEF1","CCR7","SELL","IL7R","LTB","MAL","BCL2")
cyto<-c("PRF1","GZMB","FGFBP2","GNLY")
eff<-c("GZMK","CCL5","NKG7","GZMH")
requested<-unique(c(genes,memory,cyto,eff))
if(identical(commandArgs(TRUE),"preflight")){
 m<-sparseMatrix(i=c(1,2,1),j=c(1,1,2),x=c(1,2,3),dims=c(3,3))
 stopifnot(identical(as.numeric(rowSums(m>0)),c(2,1,0)),identical(as.numeric(colSums(m)),c(3,3,0)),length(genes)==250,!anyDuplicated(genes))
 write_json(list(status="PASS",R=R.version.string,Matrix=as.character(packageVersion("Matrix")),jsonlite=as.character(packageVersion("jsonlite")),threads=1,workers=1,expression_read=FALSE),file.path(run,"environment_preflight.json"),pretty=TRUE,auto_unbox=TRUE)
 logevent("synthetic_preflight_pass");quit(save="no")
}
stopifnot(file.exists(file.path(run,"environment_preflight.json")),!file.exists(file.path(run,"detection_complete.json")))
ledgerpath<-"results/tables/HUMAN-GSE159677-PAIRED-CD8-MEASURABILITY-01_v1_author_CD8_fixed8_detection_ledger.csv"
ledger<-read.csv(ledgerpath,stringsAsFactors=FALSE,check.names=FALSE)
stopifnot(nrow(ledger)==6450,!anyDuplicated(ledger$barcode))
path<-"results/HUMAN_GSE159677_PAIRED_CD8_MEASURABILITY_01_v1/run01/sources/GSE159677_filtered_batch_corrected_clustered_annotated.rds"
logevent("source_read_start",source=path,anticipated_peak_GiB=24,planned_memory_budget_GiB=28)
sce<-readRDS(path)
logevent("source_read_done",object_bytes=as.numeric(object.size(sce)))
cd<-slotvalue(sce,"colData");fields<-ld(cd);barcodes<-slotvalue(cd,"rownames")
counts<-ld(slotvalue(slotvalue(sce,"assays"),"data"))[["raw_counts"]]
rd<-slotvalue(sce,"elementMetadata");if(is.null(rd)||!length(ld(rd)))rd<-slotvalue(slotvalue(sce,"rowRanges"),"elementMetadata")
rf<-ld(rd);symbols<-as.character(colval(rf$gene_name))
stopifnot(length(symbols)==nrow(counts),length(barcodes)==ncol(counts),!anyDuplicated(barcodes),inherits(counts,"sparseMatrix"))
ix<-match(ledger$barcode,barcodes);stopifnot(!anyNA(ix),identical(as.character(colval(fields$final_low_level_celltypes))[ix],ledger$final_low_level_celltypes))
map<-data.frame(gene=requested,n_rows=vapply(requested,function(g)sum(symbols==g,na.rm=TRUE),integer(1)))
map$status<-ifelse(map$n_rows==1,"EXACT_SYMBOL_UNIQUE",ifelse(map$n_rows==0,"SYMBOL_NOT_PRESENT_NOT_ZERO","DUPLICATE_SYMBOL_UNRESOLVED"))
write.csv(map,paste0(prefix,"gene_mapping.csv"),row.names=FALSE)
write.csv(data.frame(row=seq_along(symbols),gene_symbol=symbols),file.path(run,"source_feature_symbols.csv"),row.names=FALSE)
good<-map$gene[map$n_rows==1];small<-as.matrix(counts[match(good,symbols),ix,drop=FALSE]);rownames(small)<-good
# No changed normalization; verify original full-library depth and fixed-eight raw values.
depth<-as.numeric(colSums(counts[,ix,drop=FALSE]));nf<-as.numeric(colSums(counts[,ix,drop=FALSE]>0))
stopifnot(all(depth==ledger$counts_total),all(nf==ledger$nFeature),all(t(small[memory,,drop=FALSE])==as.matrix(ledger[,memory])),all(is.finite(small)),all(small>=0),all(abs(small-round(small))<1e-8))
rm(sce,counts,cd,fields,rd,rf);gc()
cache<-list(barcodes=ledger$barcode,metadata=ledger[,c("barcode","patient","tissue","GSM","final_low_level_celltypes","counts_total","nFeature")],raw_counts=small,unmapped=map[map$n_rows!=1,],full_gene_denominator=33538)
saveRDS(cache,file.path(run,"fixed_CD8_requested_counts.rds"),compress="gzip")
# Detection only; do not compute mean expression, score, AC-PA effect or significance.
out<-list()
for(p in unique(ledger$patient))for(t in c("PA","AC"))for(s in c("ALL_CD8","CD8_TEM","CD8_TEFF")){
 z<-ledger$patient==p&ledger$tissue==t;if(s!="ALL_CD8")z<-z&ledger$final_low_level_celltypes==s
 for(g in requested){valid<-g %in% good;n<-sum(z);k<-if(valid)sum(small[g,z]>0)else NA_integer_
 out[[length(out)+1]]<-data.frame(patient=p,tissue=t,state=s,gene=g,n_cells=n,n_detected=k,detected_fraction=if(n&&valid)k/n else NA_real_,gene_mapping_status=map$status[match(g,map$gene)])}
}
write.csv(do.call(rbind,out),paste0(prefix,"gene_detection_by_tissue_state.csv"),row.names=FALSE,na="NA")
global<-data.frame(gene=requested,n_CD8=6450,n_detected=vapply(requested,function(g)if(g %in% good)sum(small[g,]>0)else NA_integer_,integer(1)))
write.csv(global,paste0(prefix,"gene_detection_overall.csv"),row.names=FALSE,na="NA")
write_json(list(status="DETECTION_AUDIT_COMPLETE",n_CD8=6450,requested_n=length(requested),exact_mapped_n=length(good),unmapped=map$gene[map$n_rows!=1],fixed8_exact_agreement=TRUE,depth_exact_agreement=TRUE,program_scores_computed=FALSE,paired_comparison_run=FALSE),file.path(run,"detection_complete.json"),pretty=TRUE,auto_unbox=TRUE)
logevent("detection_complete",scores_computed=FALSE,disease_comparison=FALSE)
