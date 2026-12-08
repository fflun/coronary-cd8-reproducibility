args<-commandArgs(TRUE);stopifnot(length(args)==1)
task<-args[1]
source(file.path(task,'code/ifn_sixset_adapter_REVIEW_ONLY.R'))
cfg<-list(approved=FALSE,status='DRAFT_NOT_EXECUTABLE',new_GSEA_authorized=FALSE,new_DE_allowed=FALSE,selected_family=NULL,
          analysis_ids=c('a','b','c','d'),parameters=list(seed=25390341,nperm=10000,minSize=5,maxSize=500,scoreType='std',gseaParam=1,workers=1))
stopifnot(inherits(try(validate_review(cfg),silent=TRUE),'try-error'))
cfg$approved<-TRUE;cfg$status<-'REVIEWED_FOR_EXECUTION';cfg$new_GSEA_authorized<-TRUE
stopifnot(inherits(try(validate_review(cfg),silent=TRUE),'try-error'))
cfg$selected_family<-'GLOBAL24';stopifnot(isTRUE(validate_review(cfg)))
cfg$selected_family<-'WITHIN_COHORT6';stopifnot(isTRUE(validate_review(cfg)))
cfg$parameters$minSize<-3
stopifnot(inherits(try(validate_review(cfg),silent=TRUE),'try-error'))
writeLines('{"status":"PASS","test_scope":"R syntax and synthetic authorization/parameter guards only","checks":5,"real_research_reads":0,"real_DE":0,"real_GSEA":0}',file.path(task,'receipts/R_GUARD_TEST.json'))
cat('PASS: R syntax and five synthetic guards; no research read, DE or GSEA\n')
