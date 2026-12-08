# Audit-only execution of the existing effect->sensitivity->claims block on
# SYNTHETIC cells. No human expression, no main(), no RDS, no server operation.
library(data.table)
library(jsonlite)
setDTthreads(1L)
out <- 'results/HUMAN_CD8_BIOLOGY_01_v1/e2e_review01'
receipt <- file.path(out,'synthetic_chain_receipt.json')
stopifnot(dir.exists(out),!file.exists(receipt))
ast <- parse('scripts/atlas/HUMAN_CD8_BIOLOGY_01_executor_run04_v1.R',encoding='UTF-8')
assignment <- function(x,name)is.call(x)&&identical(x[[1]],as.name('<-'))&&identical(x[[2]],as.name(name))
for(n in c('mean_na','median_na','collapse')) {
  e <- Filter(function(x)assignment(x,n),as.list(ast))[[1]]
  assign(n,eval(e[[3]],envir=globalenv()))
}
body_ast <- Filter(function(x)assignment(x,'main'),as.list(ast))[[1]][[3]][[3]]
exprs <- as.list(body_ast)[-1]
start <- which(vapply(exprs,function(x)assignment(x,'units'),TRUE))
end <- which(vapply(exprs,function(x)is.call(x)&&identical(x[[1]],as.name('write'))&&length(x)>=3&&identical(x[[3]],'depth_and_concentration_context'),TRUE))
stopifnot(length(start)==1,length(end)==1,start<end)
cells <- rbindlist(lapply(seq_len(7),function(k) {
  ds<-if(k<=4)'GSE314596' else if(k<=6)'GSE198750' else 'GSE184073'
  unit<-c('sample20','sample22','s3','s4','s5','s6','pool7')[k]
  data.table(barcode=paste0('SYNTHETIC_',k,'_',1:10),dataset=ds,unit_id=unit,
    unit_level=if(k<=4)'working_sample_unit' else if(k<=6)'sample_batch' else 'pooled_condition_unit',
    cluster=as.character(c(0,1,1,2,0,1,1,2,2,2)),primary=seq_len(10)<=4,
    eligible=seq_len(10)>4,N=seq_len(10)%in%5:7,M=seq_len(10)%in%7:10,A=seq_len(10)%in%6:9,
    scrublet_score=if(k<=4)c(.1,.25,rep(.1,8)) else NA_real_,
    donor_id=if(k%in%5:6)'SYNTHETIC_d1' else NA_character_,
    donor_status=if(k%in%5:6)'RESOLVED' else 'UNKNOWN',condition_analysis='SYNTHETIC_ONLY')
}))
cells[,stratum_id:=paste(dataset,unit_id,cluster,sep='||')]
failing <- cells[unit_id=='s3'&cluster=='0',unique(stratum_id)]
pairs <- cells[eligible==TRUE,.(barcode)]
newfeatures <- c('SYNTHETIC_AXIS','CCR7','depth_nCount','depth_nFeature')
allfeatures <- c(newfeatures,'SYNTHETIC_OLD_AXIS')
values <- matrix(seq_len(nrow(cells)*length(allfeatures))/100,nrow=nrow(cells),dimnames=list(cells$barcode,allfeatures))
captured <- list()
write <- function(x,n)captured[[n]]<<-copy(x)
check <- function(x,n)if(!isTRUE(x))stop(n)
completed <- character();err <- NULL
for(i in seq.int(start,end)) {
  tryCatch({eval(exprs[[i]],envir=globalenv());completed<-c(completed,paste(deparse(exprs[[i]],width.cutoff=100)[1],collapse=''))},
    error=function(e)err<<-conditionMessage(e))
  if(!is.null(err))break
}
if(is.null(err)) {
  cl <- captured$claim_evidence_table
  fwrite(cl[feature=='CCR7'],file.path(out,'synthetic_selection_related_claims.csv'))
  fwrite(captured$cohort_direction_summary[view=='GSE314596_scrublet_le_0_2'&dataset!='GSE314596'],file.path(out,'synthetic_inapplicable_sensitivity.csv'))
}
write_json(list(status=if(is.null(err))'SYNTHETIC_BLOCK_EXECUTED' else 'SYNTHETIC_BLOCK_ERROR',
  error=err,expressions_completed=length(completed),artifact_names=names(captured),
  human_expression_read=FALSE,main_invoked=FALSE,completion=jsonlite::unbox(FALSE),completed_expressions=completed),receipt,pretty=TRUE,auto_unbox=TRUE,null='null')
cat(if(is.null(err))'SYNTHETIC BLOCK FINISHED' else err,'\n')
