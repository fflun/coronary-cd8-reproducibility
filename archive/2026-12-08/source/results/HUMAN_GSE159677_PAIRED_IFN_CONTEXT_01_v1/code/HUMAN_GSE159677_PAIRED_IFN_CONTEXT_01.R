# Minimal I/O adaptation of HUMAN_GSE159677_PAIRED_CD8_MEASURABILITY_01.R.
# No scoring, model, reclustering, synonym mapping or statistical tests.
options(warn=1)
if (.Platform$OS.type == "windows") stopifnot(nzchar(Sys.setlocale("LC_CTYPE","English_United States.utf8")))
Sys.setenv(OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,MKL_NUM_THREADS=1)
suppressPackageStartupMessages(library(Matrix))
suppressPackageStartupMessages(library(jsonlite))
root <- normalizePath(getwd(),winslash="/",mustWork=TRUE)
out <- file.path(root,"results/HUMAN_GSE159677_PAIRED_IFN_CONTEXT_01_v1")
js <- function(x,n) write_json(x,file.path(out,"receipts",n),pretty=TRUE,auto_unbox=TRUE,na="null",null="null")
event <- function(kind,...) {
 cat(toJSON(list(time=format(Sys.time(),tz="UTC",usetz=TRUE),event=kind,...),auto_unbox=TRUE),"\n",file=file.path(out,"logs/extract.jsonl"),append=TRUE)
 cat(kind,"\n");flush.console()
}
slotvalue <- function(x,n) attr(x,n,exact=TRUE)
unlistdata <- function(x) {
 if (is.list(x) && !isS4(x)) return(x)
 y <- slotvalue(x,"listData");if(!is.null(y)) return(y)
 stop("Unsupported stored dataframe/list container")
}
column <- function(x) {
 if(inherits(x,"Rle")) return(rep(slotvalue(x,"values"),slotvalue(x,"lengths")))
 if(is.factor(x)) return(as.character(x))
 x
}
if(identical(commandArgs(TRUE),"preflight")) {
 m <- sparseMatrix(i=c(1,2,1),j=c(1,1,2),x=c(1,2,3),dims=c(3,3))
 stopifnot(identical(as.numeric(colSums(m)),c(3,3,0)),identical(as.numeric(colSums(m>0)),c(2,1,0)))
 setClass("ifnAuditFrame",slots=c(listData="list",rownames="character"))
 z <- new("ifnAuditFrame",listData=list(group=c("CD8","T")),rownames=c("a","b"))
 stopifnot(identical(unlistdata(unserialize(serialize(z,NULL)))$group,c("CD8","T")))
 syn <- as.matrix(m[c(1,3),,drop=FALSE]);stopifnot(all(syn[2,]==0))
 js(list(status="PASS",R=R.version.string,Matrix=as.character(packageVersion("Matrix")),jsonlite=as.character(packageVersion("jsonlite")),real_expression_read=FALSE,threads=1,workers=1,library_paths=.libPaths()),"R_PREFLIGHT.json")
 event("synthetic_preflight_PASS");quit(save="no")
}
stopifnot(identical(commandArgs(TRUE),"extract"))
stopifnot(fromJSON(file.path(out,"receipts/R_PREFLIGHT.json"))$status=="PASS")
stopifnot(!file.exists(file.path(out,"tables/cell_IFN_raw_counts.csv.gz")))
sets <- fromJSON(file.path(out,"inputs/FROZEN_SIX_SETS.json"))
genes <- sort(unique(unlist(sets,use.names=FALSE)))
stopifnot(length(genes)==224,length(sets$gamma_full)==200,length(sets$alpha_full)==97)
source <- file.path(root,"results/HUMAN_GSE159677_PAIRED_CD8_MEASURABILITY_01_v1/run01/sources/GSE159677_filtered_batch_corrected_clustered_annotated.rds")
event("reference_read_start",path=source)
sce <- readRDS(source)
event("reference_read_complete",class=class(sce),object_bytes=as.numeric(object.size(sce)))
cd <- slotvalue(sce,"colData"); fields <- unlistdata(cd)
barcodes <- slotvalue(cd,"rownames")
assayContainer <- slotvalue(sce,"assays"); assays <- unlistdata(slotvalue(assayContainer,"data"))
stopifnot("raw_counts" %in% names(assays)); counts <- assays[["raw_counts"]]
stopifnot(inherits(counts,"sparseMatrix"),identical(as.integer(dim(counts)),c(33538L,40272L)))
rd <- slotvalue(sce,"elementMetadata")
if(is.null(rd)||length(unlistdata(rd))==0) rd <- slotvalue(slotvalue(sce,"rowRanges"),"elementMetadata")
rfields <- unlistdata(rd);stopifnot("gene_name" %in% names(rfields))
symbols <- as.character(column(rfields$gene_name))
obs <- as.data.frame(lapply(fields[c("sample_id","patient","condition","final_low_level_celltypes","final_high_level_celltypes")],column),stringsAsFactors=FALSE)
names(obs)[names(obs)=="patient"] <- "stored_patient"
stopifnot(length(barcodes)==ncol(counts),!anyDuplicated(barcodes),nrow(obs)==length(barcodes))
if(!is.null(colnames(counts))) stopifnot(identical(colnames(counts),barcodes))
suffix <- sub(".*-([1-6])$","\\1",barcodes)
stopifnot(setequal(unique(suffix),as.character(1:6)))
lookup <- data.frame(suffix=as.character(1:6),patient=rep(paste0("Patient_",1:3),each=2),tissue=rep(c("PA","AC"),3),GSM=c("GSM4837524","GSM4837523","GSM4837526","GSM4837525","GSM4837528","GSM4837527"))
obs$barcode <- barcodes
for(k in c("patient","tissue","GSM")) obs[[k]] <- lookup[[k]][match(suffix,lookup$suffix)]
obs$author_CD8 <- obs$final_low_level_celltypes %in% c("CD8_TEM","CD8_TEFF")
stopifnot(sum(obs$author_CD8)==6450,all(obs$final_high_level_celltypes[obs$author_CD8]=="T-cell"))
old <- read.csv(file.path(root,"results/tables/HUMAN-GSE159677-PAIRED-CD8-MEASURABILITY-01_v1_published_label_ledger.csv"),check.names=FALSE)
stopifnot(nrow(old)==nrow(obs),identical(old$barcode,barcodes))
for(k in c("patient","tissue","GSM","final_low_level_celltypes","final_high_level_celltypes","author_CD8")) stopifnot(identical(obs[[k]],old[[k]]))
write.csv(obs,file.path(out,"tables/published_label_ledger.csv"),row.names=FALSE,na="NA")
mapping <- data.frame(gene=genes,n_exact_rows=vapply(genes,function(g)sum(symbols==g,na.rm=TRUE),integer(1)))
mapping$status <- ifelse(mapping$n_exact_rows==1,"EXACT_UNIQUE",ifelse(mapping$n_exact_rows==0,"ABSENT_SYMBOL","AMBIGUOUS_SYMBOL"))
mapping$row_index_1based <- ifelse(mapping$n_exact_rows==1,match(genes,symbols),NA_integer_)
write.csv(mapping,file.path(out,"tables/gene_mapping.csv"),row.names=FALSE,na="NA")
rm(sce,assays,assayContainer,cd,rd,rfields,fields,old);gc()
idx <- which(obs$author_CD8)
cd8 <- counts[,idx,drop=FALSE]
stopifnot(all(is.finite(cd8@x)),all(cd8@x>=0),all(cd8@x==round(cd8@x)))
depth <- as.numeric(colSums(cd8)); features <- as.numeric(colSums(cd8>0))
stopifnot(all(depth>0))
small <- matrix(NA_real_,nrow=length(genes),ncol=length(idx),dimnames=list(genes,barcodes[idx]))
unique_rows <- which(mapping$n_exact_rows==1)
small[unique_rows,] <- as.matrix(cd8[mapping$row_index_1based[unique_rows],,drop=FALSE])
ledger <- obs[idx,c("barcode","patient","tissue","GSM","final_low_level_celltypes"),drop=FALSE]
ledger$counts_total <- depth;ledger$nFeature <- features
old8 <- read.csv(file.path(root,"results/tables/HUMAN-GSE159677-PAIRED-CD8-MEASURABILITY-01_v1_author_CD8_fixed8_detection_ledger.csv"),check.names=FALSE)
stopifnot(identical(old8$barcode,ledger$barcode))
for(k in names(ledger)) stopifnot(identical(as.character(ledger[[k]]),as.character(old8[[k]])))
for(g in c("TCF7","LEF1","CCR7","SELL","IL7R","LTB","MAL","BCL2")) {
 stopifnot(sum(symbols==g,na.rm=TRUE)==1)
 stopifnot(identical(as.numeric(cd8[match(g,symbols),]),as.numeric(old8[[g]])))
}
write.csv(ledger,file.path(out,"tables/cell_metadata.csv"),row.names=FALSE,na="NA")
con <- gzfile(file.path(out,"tables/cell_IFN_raw_counts.csv.gz"),"wt")
write.csv(cbind(ledger,as.data.frame(t(small),check.names=FALSE)),con,row.names=FALSE,na="NA");close(con)
js(list(status="EXTRACTION_COMPLETE",rows=nrow(counts),columns=ncol(counts),author_CD8=length(idx),gene_union=length(genes),exact_unique=sum(mapping$n_exact_rows==1),absent=genes[mapping$n_exact_rows==0],ambiguous=genes[mapping$n_exact_rows>1],old_labels_depth_features_and_memory8_exact=TRUE,all_selected_counts_finite_nonnegative_integer=TRUE,full_object_reads=1,scoring=FALSE,models=FALSE),"EXTRACTION.json")
capture.output(sessionInfo(),file=file.path(out,"receipts/R_SESSION.txt"))
event("extraction_complete",cells=length(idx),unique_mapped=sum(mapping$n_exact_rows==1))
