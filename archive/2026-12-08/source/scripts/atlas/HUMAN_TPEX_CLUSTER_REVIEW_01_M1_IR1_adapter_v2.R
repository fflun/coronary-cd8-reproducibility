# Limited I0 repair: explicitly close both writer and verification reader before rename.
source('../adapter_base.R')
roundtrip_export <- function(cnt,dat,expected,genes,path,inject=FALSE) {
  partial <- paste0(path,'.partial');stopifnot(!file.exists(path),!file.exists(partial))
  z <- gzfile(partial,'wt');closed <- FALSE
  on.exit(if(!closed) close(z),add=TRUE)
  writeLines('barcode,gene,counts,data',z)
  for(i in seq_along(genes)) {
    writeLines(paste(expected$barcode,genes[i],ifelse(is.na(cnt[i,]),'NA',sprintf('%.17g',cnt[i,])),ifelse(is.na(dat[i,]),'NA',sprintf('%.17g',dat[i,])),sep=','),z)
    if(inject && i==1L)stop('EXPECTED_NEGATIVE_TEST injected exporter failure after first gene')
  }
  close(z);closed <- TRUE
  reader <- gzfile(partial,'rt');reader_closed <- FALSE
  on.exit(if(!reader_closed)close(reader),add=TRUE)
  back <- read.csv(reader,colClasses=c('character','character','numeric','numeric'),check.names=FALSE,na.strings='NA')
  close(reader);reader_closed <- TRUE
  stopifnot(nrow(back)==nrow(expected)*length(genes),identical(back$barcode,rep(expected$barcode,length(genes))),identical(back$gene,rep(genes,each=nrow(expected))))
  stopifnot(isTRUE(all.equal(back$counts,as.vector(t(cnt)),tolerance=0,check.attributes=FALSE)),isTRUE(all.equal(back$data,as.vector(t(dat)),tolerance=0,check.attributes=FALSE)))
  rm(back);gc()
  stopifnot(file.rename(partial,path))
  list(rows=nrow(expected)*length(genes),bytes=unname(file.info(path)$size),sha256=sha256(path),roundtrip_exact=TRUE,digits=17,writer_and_verifier_closed_before_rename=TRUE)
}
