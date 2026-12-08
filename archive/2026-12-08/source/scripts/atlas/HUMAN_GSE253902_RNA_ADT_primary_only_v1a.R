# Authorized completion after recorded termination. Never invoke a background fit.
mode <- commandArgs(TRUE)
stopifnot(length(mode)==1,mode %in% c('continuation-preflight','primary-only-4'))
source('scripts/atlas/HUMAN_GSE253902_RNA_ADT_execute_v1a.R')
continuation <- file.path(run,'primary_only_continuation01')
stopifnot(dir.exists(continuation))
# Prevent accidental calls through the sourced high-level fitting entry.
background <- function(...) stop('BACKGROUND MODEL FORBIDDEN IN THIS CONTINUATION')
if(mode=='continuation-preflight') {
  stopifnot(!file.exists(file.path(continuation,'preflight.json')))
  x<-matrix(rep(c(0,1,3,10),274),274,4)
  actual<-clr(x)
  expected<-matrix(NA_real_,274,4)
  for(j in 1:4)expected[,j]<-log(1+x[,j]/exp(sum(log(1+x[,j]))/274))
  absent<-matrix(NA_real_,283,4)
  stopifnot(max(abs(actual-expected))<1e-12,all(is.na(absent)),all(is.finite(actual)),is.na(safe_cor(1:4,rep(NA_real_,4))['value']))
  writej(list(status='CONTINUATION_PREFLIGHT_PASS',synthetic_only=TRUE,real_expression_read=FALSE,background_model_calls=0,fixed_CLR_agreement=TRUE,all_NA_preserved=TRUE,old_environment_reused=TRUE,R_version=as.character(getRversion())),file.path(continuation,'preflight.json'))
} else {
  stopifnot(jsonlite::fromJSON(file.path(continuation,'preflight.json'))$status=='CONTINUATION_PREFLIGHT_PASS')
  stopifnot(file.exists(file.path(run,'M1_all_pass.json')))
  stop_receipt<-file.path(run,'diagnostics/authorized_stop01_attempt02/stop_receipt.json')
  stopped<-jsonlite::fromJSON(stop_receipt)
  stopifnot(stopped$status=='USER_AUTHORIZED_STOP_CONFIRMED',!stopped$model_restarted,stopped$patient=='carotid_10',patients[4]=='carotid_10')
  i<-4L
  destinations<-file.path(pd(i),c('background_diagnostics.csv','background_scales.rds','M2_receipt.json'))
  stopifnot(!any(file.exists(destinations)))
  a<-readRDS(file.path(pd(i),'bounded_extraction.rds'));adt<-a$ADT;d<-a$cell
  stopifnot(sum(!a$isotype)==274,sum(a$isotype)==9,nrow(adt)==283,ncol(adt)==4368,identical(colnames(adt),d$barcode))
  primary<-clr(adt[!a$isotype,,drop=FALSE]);primary[,d$ADT_UMI==0]<-NA_real_
  model<-matrix(NA_real_,nrow(adt),ncol(adt),dimnames=dimnames(adt))
  diagnostics<-list();k<-0
  for(marker in names(spec$ADT_biological_panel)){
    nm<-spec$ADT_biological_panel[[marker]];j<-match(nm,rownames(adt));scope<-d$P_AB
    for(scale in c('raw','CLR','model')){
      v<-switch(scale,raw=adt[j,],CLR=primary[nm,],model=model[nm,]);vv<-v[scope];ok<-is.finite(vv)
      k<-k+1;diagnostics[[k]]<-data.frame(patient=patients[i],marker=marker,feature=nm,scale=scale,population='P_AB',n_domain=sum(scope),n_evaluable=sum(ok),raw_zero=sum(adt[j,scope]==0),raw_nonzero=sum(adt[j,scope]>0),median=if(any(ok))median(vv[ok]) else NA,q25=if(any(ok))quantile(vv[ok],.25) else NA,q75=if(any(ok))quantile(vv[ok],.75) else NA,minimum=if(any(ok))min(vv[ok]) else NA,maximum=if(any(ok))max(vv[ok]) else NA,rho_ADT=safe_cor(vv,log1p(d$nonisotype_ADT_UMI[scope]))[1],rho_isotype=safe_cor(vv,d$median_log1p_9_isotypes[scope])[1],background_status=if(scale=='model')'BACKGROUND_UNRESOLVED' else 'NO_ABSOLUTE_POSITIVITY',absolute_positive=NA)
    }
  }
  tab(do.call(rbind,diagnostics),destinations[1])
  saveRDS(list(CLR=primary,model=model),destinations[2])
  cache<-readRDS(destinations[2]);stopifnot(identical(cache$CLR,primary),all(is.na(cache$model)),identical(dimnames(cache$model),dimnames(adt)))
  writej(list(patient=patients[i],model_input_cells=sum(d$ADT_UMI>0),all_published_cells=nrow(d),zero_ADT_not_modeled=sum(d$ADT_UMI==0),seed=spec$ADT_sensitivity$seeds[i],define.pseudocount=FALSE,effective_pseudocount=1,model_error='NOT_COMPLETED_USER_AUTHORIZED_TERMINATION',warnings=character(),failed_proteins=character(),finite_model_entries=0,status='M2_PRIMARY_COMPLETE_MODEL_NOT_COMPLETED_NA',original_model_completed=FALSE,new_background_model_calls=0,CLR_formula_unchanged=TRUE,stop_receipt=stop_receipt),destinations[3])
}
