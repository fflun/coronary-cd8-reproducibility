# Read published labels and fixed gene detection only; no normalization or AC-PA effect.
options(warn=1)
if (.Platform$OS.type == "windows") {
  audit_locale <- Sys.setlocale("LC_CTYPE","English_United States.utf8")
  stopifnot(nzchar(audit_locale))
}
Sys.setenv(OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,MKL_NUM_THREADS=1)
suppressPackageStartupMessages(library(Matrix))
suppressPackageStartupMessages(library(jsonlite))
root <- normalizePath(getwd(),winslash="/",mustWork=TRUE)
run <- file.path(root,"results/HUMAN_GSE159677_PAIRED_CD8_MEASURABILITY_01_v1/run01")
prefix <- file.path(root,"results/tables/HUMAN-GSE159677-PAIRED-CD8-MEASURABILITY-01_v1_")
args <- commandArgs(TRUE)
js <- function(x,path) write_json(x,path,pretty=TRUE,auto_unbox=TRUE,na="null",null="null")
logevent <- function(kind,...) {
  x <- list(time=format(Sys.time(),tz="UTC",usetz=TRUE),action=kind,...)
  cat(toJSON(x,auto_unbox=TRUE,null="null"),"\n",file=file.path(run,"count_audit.jsonl"),append=TRUE)
  cat(kind,"\n");flush.console()
}
# S4 containers are read through their stored slots, not uninstalled analysis methods.
slotvalue <- function(x,n) attr(x,n,exact=TRUE)
unlistdata <- function(x) {
  if (is.list(x) && !isS4(x)) return(x)
  y <- slotvalue(x,"listData")
  if (!is.null(y)) return(y)
  stop("Unsupported stored dataframe/list container; no inferred conversion")
}
column <- function(x) {
  if (inherits(x,"Rle")) return(rep(slotvalue(x,"values"),slotvalue(x,"lengths")))
  if (is.factor(x)) return(as.character(x))
  x
}
matrixdim <- function(x) {
  if(is.matrix(x)) return(dim(x))
  slotvalue(x,"Dim")
}
if (identical(args,"preflight")) {
  m <- sparseMatrix(i=c(1,2,1),j=c(1,1,2),x=c(1,2,3),dims=c(2,3),dimnames=list(c("A","B"),c("cell-1","cell-2","cell-3")))
  stopifnot(identical(as.numeric(colSums(m>0)),c(2,1,0)),identical(as.numeric(rowSums(m>0)),c(2,1)))
  setClass("auditFrame",slots=c(listData="list",rownames="character"))
  z <- new("auditFrame",listData=list(group=c("CD8","T")),rownames=c("a","b"))
  zz <- unserialize(serialize(z,NULL));stopifnot(identical(unlistdata(zz)$group,c("CD8","T")))
  js(list(status="PASS",R=R.version.string,Matrix=as.character(packageVersion("Matrix")),jsonlite=as.character(packageVersion("jsonlite")),synthetic_checks=3,expression_read=FALSE),file.path(run,"R_environment_preflight.json"))
  logevent("synthetic_preflight_pass",expression_read=FALSE);quit(save="no")
}
stopifnot(file.exists(file.path(run,"R_environment_preflight.json")))
path <- file.path(run,"sources/GSE159677_filtered_batch_corrected_clustered_annotated.rds")
logevent("reference_read_start",file=basename(path),expression_read=TRUE,disease_comparison=FALSE)
sce <- readRDS(path)
logevent("reference_read_done",stored_class=class(sce),object_bytes=as.numeric(object.size(sce)))
inspection <- list(class=class(sce),slots=names(attributes(sce)))
cd <- slotvalue(sce,"colData")
fields <- unlistdata(cd);inspection$colData_columns <- names(fields)
inspection$colData_first_values <- lapply(fields,function(x) head(as.character(column(x)),2))
assayContainer <- slotvalue(sce,"assays")
assays <- unlistdata(slotvalue(assayContainer,"data"))
inspection$assays <- lapply(assays,function(x) list(class=class(x),dim=matrixdim(x)))
rd <- slotvalue(sce,"elementMetadata")
if (is.null(rd) || length(unlistdata(rd))==0) {
  rr <- slotvalue(sce,"rowRanges");rd <- slotvalue(rr,"elementMetadata")
}
rfields <- unlistdata(rd)
inspection$rowData_columns <- names(rfields)
inspection$rowData_first_values <- lapply(rfields,function(x) head(as.character(column(x)),3))
js(inspection,file.path(run,"reference_structure.json"))
if (!"raw_counts" %in% names(assays)) stop("No raw_counts assay: report structural evidence before selecting another layer")
counts <- assays[["raw_counts"]]
if (!inherits(counts,"sparseMatrix") && !is.matrix(counts)) stop("Unsupported count storage; no densification")
obs <- as.data.frame(lapply(fields,column),stringsAsFactors=FALSE,check.names=FALSE)
barcodes <- slotvalue(cd,"rownames")
stopifnot(nrow(obs)==ncol(counts),length(barcodes)==ncol(counts),!anyDuplicated(barcodes))
if(!is.null(colnames(counts))) stopifnot(identical(colnames(counts),barcodes))
stopifnot(all(c("final_low_level_celltypes","final_high_level_celltypes") %in% names(obs)))
suffix <- sub(".*-([1-6])$","\\1",barcodes)
stopifnot(all(suffix %in% as.character(1:6)),setequal(unique(suffix),as.character(1:6)))
lookup <- data.frame(suffix=as.character(1:6),patient=rep(paste0("Patient_",1:3),each=2),tissue=rep(c("PA","AC"),3),GSM=c("GSM4837524","GSM4837523","GSM4837526","GSM4837525","GSM4837528","GSM4837527"))
obs$barcode <- barcodes
obs$patient <- lookup$patient[match(suffix,lookup$suffix)]
obs$tissue <- lookup$tissue[match(suffix,lookup$suffix)]
obs$GSM <- lookup$GSM[match(suffix,lookup$suffix)]
obs$author_CD8 <- obs$final_low_level_celltypes %in% c("CD8_TEM","CD8_TEFF")
stopifnot(all(obs$final_high_level_celltypes[obs$author_CD8]=="T-cell"))
write.csv(obs[,c("barcode","patient","tissue","GSM","final_high_level_celltypes","final_low_level_celltypes","author_CD8")],paste0(prefix,"published_label_ledger.csv"),row.names=FALSE,na="NA")
write.csv(as.data.frame(table(obs$final_high_level_celltypes,obs$final_low_level_celltypes)),paste0(prefix,"author_label_inventory.csv"),row.names=FALSE,na="NA")
if (!"gene_name" %in% names(rfields)) stop("gene_name unavailable; no guessed identifier mapping")
symbols <- as.character(column(rfields$gene_name))
stopifnot(length(symbols)==nrow(counts))
# Release unused representations before copying the selected count columns.
rm(sce,assays,assayContainer,cd,rd,rfields,fields);gc()
genes <- c("TCF7","LEF1","CCR7","SELL","IL7R","LTB","MAL","BCL2")
mapping <- data.frame(gene=genes,n_rows=vapply(genes,function(g)sum(symbols==g,na.rm=TRUE),integer(1)))
write.csv(mapping,paste0(prefix,"gene_mapping.csv"),row.names=FALSE)
stopifnot(all(mapping$n_rows==1))
selected <- which(obs$author_CD8)
stopifnot(length(selected)>0)
idx <- match(genes,symbols)
small <- as.matrix(counts[idx,selected,drop=FALSE])
rownames(small) <- genes;colnames(small) <- barcodes[selected]
stopifnot(all(is.finite(small)),all(small>=0),all(abs(small-round(small))<1e-8))
# Per-CD8 depth is diagnostic only, never used to select new cells.
cd8counts <- counts[,selected,drop=FALSE]
depth <- as.numeric(colSums(cd8counts));features <- as.numeric(colSums(cd8counts>0))
value <- if(inherits(cd8counts,"sparseMatrix")) cd8counts@x else as.vector(cd8counts)
stopifnot(all(is.finite(value)),all(value>=0),all(abs(value-round(value))<1e-8))
ledger <- obs[selected,c("barcode","patient","tissue","GSM","final_low_level_celltypes"),drop=FALSE]
ledger$counts_total <- depth;ledger$nFeature <- features;ledger$n_memory_genes_detected <- colSums(small>0)
ledger <- cbind(ledger,as.data.frame(t(small),check.names=FALSE))
write.csv(ledger,paste0(prefix,"author_CD8_fixed8_detection_ledger.csv"),row.names=FALSE,na="NA")
summary <- list(); genetable <- list()
for(i in seq_len(nrow(lookup))) {
  key <- lookup$GSM[i]; allidx <- which(obs$GSM==key); sub <- which(ledger$GSM==key)
  n <- length(sub)
  summary[[i]] <- data.frame(patient=lookup$patient[i],tissue=lookup$tissue[i],GSM=key,retained_all_cells=length(allidx),author_T=sum(obs$final_high_level_celltypes[allidx]=="T-cell"),author_CD8=n,CD8_TEM=sum(ledger$final_low_level_celltypes[sub]=="CD8_TEM"),CD8_TEFF=sum(ledger$final_low_level_celltypes[sub]=="CD8_TEFF"),n_all8_undetected=if(n)sum(ledger$n_memory_genes_detected[sub]==0)else NA,frac_all8_undetected=if(n)mean(ledger$n_memory_genes_detected[sub]==0)else NA,median_genes_detected_of8=if(n)median(ledger$n_memory_genes_detected[sub])else NA,median_nFeature=if(n)median(features[sub])else NA,median_counts=if(n)median(depth[sub])else NA)
  for(g in genes) genetable[[length(genetable)+1]] <- data.frame(patient=lookup$patient[i],tissue=lookup$tissue[i],GSM=key,gene=g,n_CD8=n,n_detected=if(n)sum(ledger[[g]][sub]>0)else NA,detected_fraction=if(n)mean(ledger[[g]][sub]>0)else NA,source_layer="raw_counts",denominator="Pauli_reannotated_author_CD8_TEM_or_CD8_TEFF")
}
coverage <- do.call(rbind,summary);write.csv(coverage,paste0(prefix,"tissue_coverage.csv"),row.names=FALSE,na="NA")
write.csv(do.call(rbind,genetable),paste0(prefix,"gene_detection_by_tissue.csv"),row.names=FALSE,na="NA")
paired <- do.call(rbind,lapply(unique(coverage$patient),function(p) {
  a=coverage[coverage$patient==p,];stopifnot(nrow(a)==2,setequal(a$tissue,c("PA","AC")));data.frame(patient=p,PA_CD8=a$author_CD8[a$tissue=="PA"],AC_CD8=a$author_CD8[a$tissue=="AC"],both_ge20=all(a$author_CD8>=20),both_ge50=all(a$author_CD8>=50))
}))
write.csv(paired,paste0(prefix,"paired_coverage.csv"),row.names=FALSE)
js(list(status="COUNT_AND_DETECTION_AUDIT_COMPLETE",n_cells=nrow(obs),n_genes=nrow(counts),author_CD8=length(selected),source_layer="raw_counts",gene_mapping_one_to_one=TRUE,selected_counts_nonnegative_integer=TRUE,disease_comparison=FALSE,program_score_computed=FALSE,Tpex_selected=FALSE),file.path(run,"numeric_receipt.json"))
logevent("count_audit_complete",author_CD8=length(selected),disease_comparison=FALSE,program_score_computed=FALSE)
print(coverage);print(paired)
