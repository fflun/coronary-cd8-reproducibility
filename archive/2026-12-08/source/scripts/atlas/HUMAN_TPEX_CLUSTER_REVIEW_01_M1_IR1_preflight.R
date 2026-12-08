source('../adapter.R')
args <- commandArgs(trailingOnly=TRUE)
make_toy <- function(kind) {
  m <- Matrix(matrix(c(0,1,2,3,4,0,1,2,0,0,2,1),nrow=3,dimnames=list(c('toyA','toyB','toyC'),c('toyCellA','toyCellB','toyCellC','toyCellD'))),sparse=TRUE)
  assay <- if(kind=='Assay') CreateAssayObject(counts=m) else CreateAssay5Object(counts=m)
  obj <- CreateSeuratObject(counts=assay,project='SYNTHETIC_ONLY')
  d <- m;d@x <- d@x/3
  obj[['RNA']] <- SetAssayData(obj[['RNA']],layer='data',new.data=d)
  VariableFeatures(obj[['RNA']]) <- c('toyA','toyC')
  obj$cd8_only_cluster <- c('0','1','0','1')
  obj$working_unit_id <- c('toyUnit',NA,'toyUnit',NA)
  obj
}
expected_toy <- function(obj) {
  ix <- c(4,2,1,3)
  data.frame(barcode=colnames(obj)[ix],cluster=obj$cd8_only_cluster[ix],working_unit_id=obj$working_unit_id[ix])
}
if(length(args) && args[1]=='negative') {
  kind <- args[2];dir <- paste0('expected_negative_',kind)
  obj <- make_toy('Assay5');exp <- expected_toy(obj)
  tryCatch({
    export_bundle(obj,exp,c('toyA','toyB','toyMissing'),dir,inject=kind)
    stop('NEGATIVE_TEST_DID_NOT_FAIL')
  },error=function(e){
    write_json_new(list(status='EXPECTED_NEGATIVE_TEST',time=utc(),pid=Sys.getpid(),message=conditionMessage(e),success_seal_exists=file.exists(file.path(dir,'canonical_manifest.json')),partial_exists=file.exists(file.path(dir,'canonical_cell_values.csv.gz.partial'))),paste0(dir,'_failure_receipt.json'))
    message(conditionMessage(e));quit(save='no',status=23L)
  })
}
checks <- data.frame(check=character(),passed=logical())
test <- function(n,ok) {checks[nrow(checks)+1,]<<-list(n,isTRUE(ok));stopifnot(isTRUE(ok))}
for(kind in c('Assay','Assay5')) {
  obj <- make_toy(kind);exp <- expected_toy(obj)
  res <- export_bundle(obj,exp,c('toyA','toyB','toyMissing'),paste0('positive_',kind))
  test(paste(kind,'export_exact_roundtrip'),res$export$roundtrip_exact)
  test(paste(kind,'assay_class'),inherits(obj[['RNA']],kind))
  test(paste(kind,'zero_missing_feature_and_unit_NA'),sum(is.na(exp$working_unit_id))==2 && res$present_genes==2)
  err <- try(export_bundle(obj,exp,c('toyA'),paste0('positive_',kind)),silent=TRUE)
  test(paste(kind,'existing_directory_rejected'),inherits(err,'try-error'))
  err <- try(export_bundle(obj,exp,c('toyA'),'nonexistent_parent/output'),silent=TRUE)
  test(paste(kind,'invalid_parent_path_rejected'),inherits(err,'try-error'))
  d <- get_original_layer(obj,'data');d[1,1] <- NA_real_
  obj[['RNA']] <- SetAssayData(obj[['RNA']],layer='data',new.data=d)
  resna <- export_bundle(obj,exp,c('toyA','toyMissing'),paste0('NA_',kind),allow_value_NA=TRUE)
  back <- read.csv(gzfile(file.path(paste0('NA_',kind),'canonical_cell_values.csv.gz')))
  test(paste(kind,'legal_value_NA_preserved'),sum(is.na(back$data))==5)
}
for(kind in c('getter','writer')) {
  ex <- system2(file.path(R.home('bin'),'Rscript'),c('../preflight.R','negative',kind),stdout=paste0('expected_negative_',kind,'_stdout.log'),stderr=paste0('expected_negative_',kind,'_stderr.log'))
  f <- jsonlite::read_json(paste0('expected_negative_',kind,'_failure_receipt.json'),simplifyVector=TRUE)
  test(paste(kind,'expected_negative_exit23'),ex==23L && !f$success_seal_exists && grepl('EXPECTED_NEGATIVE_TEST injected',f$message,fixed=TRUE))
  if(kind=='writer')test('writer_closed_partial_retained',f$partial_exists)
}
write.csv(checks,'preflight_checks.csv',row.names=FALSE)
writeLines(capture.output(sessionInfo()),'preflight_sessionInfo.txt')
write_json_new(list(status='I0_PASS',pid=Sys.getpid(),time=utc(),checks=nrow(checks),all_passed=all(checks$passed),project_RDS_reads=0,adapter_sha256=sha256('../adapter.R'),preflight_sha256=sha256('../preflight.R')), 'I0_PASS.json')
cat('I0_PASS',nrow(checks),'checks; project RDS reads=0\n')
