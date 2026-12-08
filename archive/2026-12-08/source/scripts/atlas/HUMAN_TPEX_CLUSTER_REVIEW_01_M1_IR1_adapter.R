# Shared I0/I1 adapter and exporter: installed official layer API, no transformations.
options(stringsAsFactors=FALSE,digits=17)
suppressPackageStartupMessages(library(SeuratObject))
suppressPackageStartupMessages(library(Matrix))
utc <- function() format(Sys.time(),'%Y-%m-%dT%H:%M:%OS6Z',tz='UTC')
write_json_new <- function(x,p) {stopifnot(!file.exists(p));jsonlite::write_json(x,p,auto_unbox=TRUE,pretty=TRUE,na='null')}
sha256 <- function(p) strsplit(system2('sha256sum',shQuote(p),stdout=TRUE),' ',fixed=TRUE)[[1]][1]
get_original_layer <- function(obj, layer) {
  stopifnot(layer %in% c('counts','data'), 'RNA' %in% Assays(obj))
  a <- obj[['RNA']]
  stopifnot(inherits(a,'Assay') || inherits(a,'Assay5'))
  stopifnot(layer %in% Layers(a))
  GetAssayData(object=obj,assay='RNA',layer=layer)
}
roundtrip_export <- function(cnt,dat,expected,genes,path,inject=FALSE) {
  partial <- paste0(path,'.partial');stopifnot(!file.exists(path),!file.exists(partial))
  z <- gzfile(partial,'wt');closed <- FALSE
  on.exit(if(!closed) close(z),add=TRUE)
  writeLines('barcode,gene,counts,data',z)
  for (i in seq_along(genes)) {
    cval <- cnt[i,];dval <- dat[i,]
    writeLines(paste(expected$barcode,genes[i],ifelse(is.na(cval),'NA',sprintf('%.17g',cval)),ifelse(is.na(dval),'NA',sprintf('%.17g',dval)),sep=','),z)
    if(inject && i==1L) stop('EXPECTED_NEGATIVE_TEST injected exporter failure after first gene')
  }
  close(z);closed <- TRUE
  back <- read.csv(gzfile(partial,'rt'),colClasses=c('character','character','numeric','numeric'),check.names=FALSE,na.strings='NA')
  stopifnot(nrow(back)==nrow(expected)*length(genes),identical(back$barcode,rep(expected$barcode,length(genes))),identical(back$gene,rep(genes,each=nrow(expected))))
  stopifnot(isTRUE(all.equal(back$counts,as.vector(t(cnt)),tolerance=0,check.attributes=FALSE)),isTRUE(all.equal(back$data,as.vector(t(dat)),tolerance=0,check.attributes=FALSE)))
  rm(back);gc()
  stopifnot(file.rename(partial,path))
  list(rows=nrow(expected)*length(genes),bytes=unname(file.info(path)$size),sha256=sha256(path),roundtrip_exact=TRUE,digits=17)
}
export_bundle <- function(obj, expected, genes, outdir, expected_dim=NULL, allow_value_NA=FALSE, inject=NULL) {
  stopifnot(!dir.exists(outdir),!file.exists(outdir),!anyDuplicated(expected$barcode),!anyDuplicated(genes),all(!grepl('[,\r\n]',expected$barcode)),all(!grepl('[,\r\n]',genes)))
  stopifnot(dir.create(outdir,recursive=FALSE))
  if(identical(inject,'getter')) stop('EXPECTED_NEGATIVE_TEST injected getter failure')
  cnt <- get_original_layer(obj,'counts');dat <- get_original_layer(obj,'data')
  stopifnot(!anyDuplicated(rownames(cnt)),!anyDuplicated(colnames(cnt)),identical(dim(cnt),dim(dat)),identical(rownames(cnt),rownames(dat)),identical(colnames(cnt),colnames(dat)))
  if(!is.null(expected_dim))stopifnot(identical(dim(cnt),expected_dim))
  stopifnot(setequal(colnames(cnt),expected$barcode),setequal(colnames(obj),expected$barcode),'cd8_only_cluster' %in% names(obj[[]]))
  ix <- match(expected$barcode,colnames(cnt));mi <- match(expected$barcode,rownames(obj[[]]))
  stopifnot(!anyNA(ix),!anyNA(mi),identical(as.character(obj[[]]$cd8_only_cluster[mi]),as.character(expected$cluster)))
  hvg <- VariableFeatures(obj[['RNA']]);stopifnot(!anyDuplicated(hvg),all(hvg %in% rownames(cnt)))
  present <- genes %in% rownames(cnt)
  sc <- matrix(NA_real_,nrow=length(genes),ncol=nrow(expected),dimnames=list(genes,expected$barcode));sd <- sc
  sc[present,] <- as.matrix(cnt[genes[present],ix,drop=FALSE]);sd[present,] <- as.matrix(dat[genes[present],ix,drop=FALSE])
  cv <- as.vector(sc[present,,drop=FALSE]);dv <- as.vector(sd[present,,drop=FALSE])
  if(!allow_value_NA)stopifnot(all(is.finite(cv)),all(is.finite(dv)))
  stopifnot(all(is.na(cv)|is.finite(cv)),all(is.na(dv)|is.finite(dv)),all(cv[!is.na(cv)]>=0),all(cv[!is.na(cv)]==floor(cv[!is.na(cv)])))
  joint <- !is.na(cv)&!is.na(dv);stopifnot(all((cv[joint]>0)==(dv[joint]>0)))
  write.csv(data.frame(order=seq_along(hvg),gene=hvg),file.path(outdir,'HVG_full_list.csv'),row.names=FALSE)
  write.csv(data.frame(gene=rownames(cnt)),file.path(outdir,'RNA_feature_catalog.csv'),row.names=FALSE)
  write.csv(data.frame(gene=genes,feature_present=present,in_HVG=genes%in%hvg),file.path(outdir,'feature_inventory.csv'),row.names=FALSE)
  write.csv(expected,file.path(outdir,'barcode_cluster_closure.csv'),row.names=FALSE,na='NA')
  writeLines(capture.output(sessionInfo()),file.path(outdir,'R_sessionInfo.txt'))
  dput(obj@commands,file=file.path(outdir,'original_commands_dput.txt'))
  write_json_new(list(assay_class=class(obj[['RNA']]),layers=Layers(obj[['RNA']]),counts_dim=dim(cnt),data_dim=dim(dat),object_version=as.character(obj@version),SeuratObject=as.character(packageVersion('SeuratObject')),HVG_n=length(hvg),project_scale_data_values_read=FALSE),file.path(outdir,'assay_metadata.json'))
  spec <- roundtrip_export(sc,sd,expected,genes,file.path(outdir,'canonical_cell_values.csv.gz'),inject=identical(inject,'writer'))
  files <- list.files(outdir,full.names=TRUE)
  manifest <- list(status='CANONICAL_EXPORT_COMPLETE',time=utc(),pid=Sys.getpid(),requested_genes=length(genes),present_genes=sum(present),cells=nrow(expected),HVG_n=length(hvg),export=spec,files=lapply(files,function(p)list(name=basename(p),bytes=unname(file.info(p)$size),sha256=sha256(p))))
  write_json_new(manifest,file.path(outdir,'canonical_manifest.json'))
  manifest
}
