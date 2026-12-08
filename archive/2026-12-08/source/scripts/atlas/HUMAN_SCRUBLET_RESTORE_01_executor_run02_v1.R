# Local pure-table update of the frozen 13-feature Scrublet view only.
Sys.setenv(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
suppressPackageStartupMessages({library(data.table);library(jsonlite)})
setDTthreads(1L)
out<-'results/HUMAN_SCRUBLET_RESTORE_01_v1/run02'
base<-'results/HUMAN_CD8_BIOLOGY_01_v1/run05_retry01/tables'
stopifnot(file.exists(file.path(out,'logs/prepare_receipt.json')),!file.exists(file.path(out,'logs/numeric_receipt.json')))
source('scripts/atlas/HUMAN_CD8_BIOLOGY_01_run05_ir1_retry01_core_v1.R')
read<-function(n)fread(file.path(base,paste0(n,'.csv')),na.strings=c('','NA'))
write<-function(x,n){p<-file.path(out,'tables',paste0(n,'.csv'));stopifnot(!file.exists(p));fwrite(x,p,na='NA')}
viewname<-'GSE314596_scrublet_le_0_2';dsname<-'GSE314596'
main<-function(){
  cat('Pure helper fixture tests before real effects\n')
  v<-cbind(x=c(0,NA,2,4));a<-effect_table(v,1:2,3:4,'x',data.table(test='zero_NA'))
  stopifnot(a$candidate_mean==0,a$effect== -3,a$n_candidate==2L,a$n_candidate_measured==1L)
  z<-effect_table(v,integer(),3:4,'x',data.table(test='no_target'))
  stopifnot(is.na(z$effect),z$n_candidate_contributing==0L,z$status=='NO_TARGET')
  pp<-rbind(copy(a)[,part:='a'],copy(z)[,part:='z'],fill=TRUE);p<-paired_summary(pp,'part')
  stopifnot(p$n_evaluable_parts==1,p$n_reference==4,p$n_reference_contributing==2,p$effect== -3)
  x<-data.table(effect=rep(.1,6),applicable=TRUE,n_candidate_qualifying=3L,n_reference_qualifying=5L,n_candidate=3L,n_reference=5L,n_candidate_measured=3L,n_reference_measured=5L,n_candidate_contributing=3L,n_reference_contributing=5L,unit_level='working_unit',status='DESCRIPTIVE',applicability_reason='WITHIN_FROZEN_SCOPE')
  s<-direction_summary(x);stopifnot(s$descriptive_consistency=='CONSISTENT_WORKING_UNIT_DIRECTION',is.double(s$nominal_candidates))
  x[,`:=`(applicable=FALSE,effect=NA_real_)];s<-direction_summary(x);stopifnot(is.na(s$nominal_candidates),s$coverage_status=='NOT_APPLICABLE')
  write(data.table(test=c('measured_zero_NA','missing_target','paired_contribution','six_unit_qualification_numeric_counts','inapplicable_counts_NA'),passed=TRUE),'r_helper_fixture_tests')
  cells<-fread(file.path(out,'tables/reference_role_repaired.csv'),na.strings=c('','NA'));saved<-read('new_axis_cell_scores')
  stopifnot(!anyDuplicated(cells$barcode),setequal(cells$barcode,saved$barcode));saved<-saved[match(cells$barcode,barcode)]
  features<-c(names(saved)[7:17],'depth_nCount','depth_nFeature')
  values<-cbind(as.matrix(saved[,7:17,with=FALSE]),depth_nCount=cells$nCount_RNA,depth_nFeature=cells$nFeature_RNA)
  stopifnot(length(features)==13L,nrow(cells)==16323,sum(cells$primary)==126,sum(cells$candidate_full127)==127,sum(cells$supporting473)==473)
  oldstr<-read('stratum_function_effects');app<-read('sensitivity_applicability_prelock');pairs<-read('frozen_matching_trace')
  stopifnot(nrow(pairs)==630,!anyDuplicated(pairs$barcode))
  low<-cells$dataset==dsname & !is.na(cells$scrublet_score) & cells$scrublet_score<=.2
  strata<-unique(oldstr[view==viewname & dataset==dsname,.(dataset,unit_id,unit_level,cluster,stratum_id)])
  cat('M1 restricted F0 stratum calculation; no primary/other view computation\n')
  st<-rbindlist(lapply(seq_len(nrow(strata)),function(i){
    s<-strata[i];ti<-which(cells$primary & cells$stratum_id==s$stratum_id & low)
    rr<-which(cells$barcode %in% pairs$barcode & cells$stratum_id==s$stratum_id & low)
    effect_table(values,ti,rr,features,cbind(s,data.table(view=viewname,contrast='B1_fixed_1to5')))
  }))
  write(apply_scope(st,app),'stratum_delta')
  mu<-st[,paired_summary(.SD,'stratum_id'),by=.(view,contrast,dataset,unit_id,unit_level,feature)]
  mu<-apply_scope(mu,app);mu[,estimand:='median_of_stratum_mean_differences'];write(mu,'matched_unit_delta')
  oldall<-read('all_unit_effects')
  units<-unique(oldall[view==viewname & dataset==dsname & contrast!='B1_fixed_1to5',.(dataset,unit_id,unit_level,contrast)])
  cat('M1 restricted F1 unit calculation with inherited eligible N/M/A\n')
  sem<-rbindlist(lapply(seq_len(nrow(units)),function(i){
    u<-units[i];ix<-cells$dataset==u$dataset & cells$unit_id==u$unit_id & low
    ti<-which(ix & cells$primary);rr<-which(ix & cells$eligible & !is.na(cells[[u$contrast]]) & cells[[u$contrast]])
    effect_table(values,ti,rr,features,cbind(u,data.table(view=viewname)))
  }))
  sem<-apply_scope(sem,app);sem[,estimand:='unit_mean_difference_fixed_rank'];write(sem,'semantic_unit_delta')
  allnew<-rbindlist(list(mu,sem),fill=TRUE);stopifnot(nrow(allnew)==1287L)
  # No added keys; missing fields in the mixed-grain schema retain their original meanings.
  write(allnew,'all_unit_delta')
  summarynew<-allnew[,direction_summary(.SD),by=.(view,contrast,dataset,feature)];stopifnot(nrow(summarynew)==52L)
  write(summarynew,'summary_delta')
  oldsummary<-read('cohort_direction_summary')
  summary<-rbindlist(list(oldsummary[!(view==viewname & dataset==dsname)],summarynew),use.names=TRUE)
  stopifnot(nrow(summary)==1530L)
  # Only allowed claim dependencies are exported; primary values are never re-estimated.
  lou<-read('leave_one_unit_out');ledger<-read('contrast_definition_dependency');information<-read('feature_information')
  claims<-make_claims(summary,lou,ledger,cells,information,features)
  fields<-c('dataset','feature','contrast','view','robustness_status','n_applicable_sensitivity','n_not_applicable_sensitivity','n_sensitivity_coverage_loss','permitted_claim')
  write(claims[dataset==dsname,..fields],'claims_delta')
  capture.output(sessionInfo(),file=file.path(out,'logs/R_sessionInfo.txt'))
  write_json(list(status='NUMERICAL_COMPLETE',pid=Sys.getpid(),threads=getDTthreads(),mutable_effects=nrow(allnew),mutable_summaries=nrow(summarynew),mutable_claims=nrow(claims[dataset==dsname]),RDS_reads=0,SSH_calls=0,rank_runs=0,matching_runs=0,primary_recomputed=FALSE,LOO_recomputed=FALSE),file.path(out,'logs/numeric_receipt.json'),auto_unbox=TRUE,pretty=TRUE)
  cat('NUMERICAL_COMPLETE; evidence closeout pending\n')
}
tryCatch(main(),error=function(e){write_json(list(status='RETURN',error=conditionMessage(e)),file.path(out,'logs/R_error.json'),auto_unbox=TRUE,pretty=TRUE);stop(e)})
