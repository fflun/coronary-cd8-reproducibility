# Frozen design M0. Synthetic interfaces + source integrity only, no real RDS read.
args <- commandArgs(trailingOnly=TRUE); root <- normalizePath(args[1]); out <- getwd()
Sys.setenv(OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,MKL_NUM_THREADS=1)
suppressPackageStartupMessages({library(Seurat);library(Matrix);library(jsonlite);library(digest)})
cfg<-fromJSON(file.path(root,'inputs.json')); qc<-list()
check<-function(n,v){qc[[length(qc)+1]]<<-data.frame(check=n,pass=isTRUE(v));if(!isTRUE(v))stop(n)}
check('R_4.5.3',as.character(getRversion())=='4.5.3')
for(p in c('Seurat','SeuratObject','Matrix')) {
 expected<-c(Seurat='5.5.1',SeuratObject='5.4.0',Matrix='1.7.4')[[p]]
 check(paste0('version_',p),as.character(packageVersion(p))==expected)
}
check('taskbook_SHA256',digest(file=file.path(root,'executor_task.md'),algo='sha256')==cfg$taskbook_sha256)
check('source_bytes',file.info(cfg$source$path)$size==cfg$source$bytes)
source_sha<-digest(file=cfg$source$path,algo='sha256')
check('source_SHA256',source_sha==cfg$source$sha256)
check('upstream_terminal_receipt',fromJSON(file.path(cfg$parent,'coarse_finalize01','receipt.json'))$status=='COARSE_FEASIBILITY_EXECUTION_COMPLETE')
toy<-CreateSeuratObject(matrix(c(1,2,0,4,0,1,2,3,1,0,2,1),nrow=3,dimnames=list(c('g1','g2','g3'),paste0('c',1:4))))
m<-LayerData(object=toy,assay='RNA',layer='counts')
check('named_LayerData_counts',sum(m)==17 && all(dim(m)==c(3,4)))
check('sparse_panel_extract',identical(as.numeric(m['g1',]),c(1,4,2,0)))
check('valid_synthetic_object',isTRUE(validObject(toy)))
check('parallel_4_worker_synthetic',identical(unlist(parallel::mclapply(1:4,function(x)x*x,mc.cores=4L)),c(1L,4L,9L,16L)))
rm(toy,m)
write.csv(do.call(rbind,qc),file.path(out,'qc_checks.csv'),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
write_json(list(status='M0_ENVIRONMENT_AND_SOURCE_PASS',source_sha256=source_sha,source_bytes=cfg$source$bytes,taskbook_sha256=cfg$taskbook_sha256,synthetic_test_pass=TRUE,real_RDS_read=FALSE,phase_b=FALSE,workers=4,threads_per_worker=1,server=Sys.info()[['nodename']]),file.path(out,'receipt.json'),auto_unbox=TRUE,pretty=TRUE)
cat('M0_ENVIRONMENT_AND_SOURCE_PASS; real RDS not read; Phase B not started\n')
