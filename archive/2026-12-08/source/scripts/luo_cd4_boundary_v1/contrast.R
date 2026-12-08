args0 <- commandArgs(TRUE)
root <- normalizePath(args0[1]); prior <- normalizePath(args0[2])
setwd(root)
pre <- jsonlite::fromJSON('preflight.json')
stopifnot(pre$status=='PREFLIGHT_PASS', digest::digest(file='pipeline.R',algo='sha256')==pre$pipeline_sha256)
# Use the tested parent initialization and functions verbatim, stopping before its entry point.
expr <- parse('pipeline.R')
for (line in expr) {
  if (is.call(line) && identical(line[[1]], as.name('if'))) break
  if (is.call(line) && identical(line[[1]], as.name('<-')) && as.character(line[[2]]) %in% c('args','phase','out')) next
  out <- root
  eval(line, .GlobalEnv)
}
spec <- fromJSON(file.path(prior,'config.json')); stopifnot(digest(file=spec$source,algo='sha256')==spec$source_sha256)
o <- readRDS(spec$source); m <- GetAssayData(o,assay='RNA',layer='counts')
a <- read.csv(gzfile(file.path(prior,'gse314596_cd8_adt_clr.csv.gz')),check.names=FALSE)
f <- read.csv(gzfile(file.path(prior,'cd8_qc_flags.csv.gz')),check.names=FALSE)
b <- a$barcode[a$ADT_UMI>=50 & a[['CLR_CD4.1']]>=1.5 & a[['CLR_CD8A.1']]<1]
local <- fread('candidate642.csv')
stopifnot(!anyDuplicated(a$barcode),!anyDuplicated(f$barcode),identical(colnames(m),f$barcode),setequal(b,local$barcode),setequal(b,f$barcode[f$rule_adt_cd4_dominant]),length(b)==642,ncol(m)==16323)
panel <- fread(file.path(spec$parent,'marker_coverage.csv'))$gene
stopifnot(all(panel %in% rownames(m)))
keep <- !colnames(m) %in% b
writecsv(data.frame(barcode=colnames(m),library_size=Matrix::colSums(m),as.matrix(Matrix::t(m[panel,,drop=FALSE])),check.names=FALSE),'marker_counts.csv')
write_json(list(cells=ncol(m),flagged=length(b),retained=sum(keep),CD4_feature=('CD4' %in% rownames(m)),CD4_nonzero=sum(m['CD4',]>0),CD8AB_flagged_detect=sum(Matrix::colSums(m[c('CD8A','CD8B'),!keep])>0),parent_sha256=spec$source_sha256,preflight=pre$status),'identity.json',auto_unbox=TRUE,pretty=TRUE)
meta <- data.frame(sample_batch=o$sample_batch[keep],row.names=colnames(m)[keep])
x <- CreateSeuratObject(counts=m[,keep],meta.data=meta,min.cells=0,min.features=0,project='CD4_sensitivity')
rm(o,m);gc(); set.seed(seed)
x <- fit_upstream(x); x <- fit_umap(x)
writecsv(data.frame(barcode=colnames(x),refit_cluster=x$luo_cluster,Embeddings(x,'luo_umap'),Embeddings(x,'luo_harmony')),'refit.csv')
writecsv(data.frame(gene=VariableFeatures(x)),'refit_HVG.csv')
write_json(list(complete=TRUE,n=ncol(x),n_clusters=length(unique(x$luo_cluster)),source_unchanged=digest(file=spec$source,algo='sha256')==spec$source_sha256),'done.json',auto_unbox=TRUE)
