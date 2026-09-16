# Authorized checkpoint-only recovery. No RDS load, ranking, matching or effect computation.
suppressPackageStartupMessages({library(data.table);library(jsonlite);library(digest)})
setDTthreads(1L)
root<-'__MACHINE_ROOT_TO_CONFIGURE__/coronary_Tcell/atlas'
oldrun<-file.path(root,'results/HUMAN_CD8_BIOLOGY_01_v1/run05')
run<-file.path(root,'results/HUMAN_CD8_BIOLOGY_01_v1/run05_retry01')
tab<-file.path(run,'tables');logs<-file.path(run,'logs')
source(file.path(root,'scripts/atlas/HUMAN_CD8_BIOLOGY_01_run05_ir1_retry01_core_v1.R'))
hash<-function(p)digest(file=p,algo='sha256',serialize=FALSE)
QC<-list();check<-function(ok,name){QC[[length(QC)+1L]]<<-data.table(check=name,passed=isTRUE(ok));if(!isTRUE(ok))stop(name)}
write<-function(x,n){p<-file.path(tab,paste0(n,'.csv'));check(!file.exists(p),paste('no overwrite',n));fwrite(x,p,na='NA')}
read<-function(n)fread(file.path(oldrun,'tables',paste0(n,'.csv')),na.strings=c('','NA'))
main<-function(){
 check(!dir.exists(tab)&&dir.exists(logs),'exclusive retry01 with supervisor logs');dir.create(tab);dir.create(file.path(run,'figures'))
 manifest<-fromJSON(file.path(root,'results/HUMAN_CD8_BIOLOGY_01_v1/resume01_ir1_restart01/failed_run05_checkpoint_manifest.json'))
 check(nrow(manifest)==50L,'50 failed-run files preserved')
 for(i in seq_len(nrow(manifest))){p<-file.path(root,manifest$path[i]);check(file.info(p)$size==manifest$bytes[i]&&hash(p)==manifest$sha256[i],paste('checkpoint',manifest$path[i]))}
 # Copy only proven completed numeric/checkpoint tables; failure QC remains explicitly failed history.
 for(p in list.files(file.path(oldrun,'tables'),full.names=TRUE)){
  n<-basename(p);if(n=='failure_QC.csv')n<-'inherited_failure_QC.csv'
  check(file.copy(p,file.path(tab,n),overwrite=FALSE),paste('preserve checkpoint',n))
 }
 allunit<-read('all_unit_effects');cells<-read('reference_role_prelock');ledger<-read('contrast_definition_dependency');information<-read('feature_information')
 scorecols<-names(read('new_axis_cell_scores'));newfeatures<-c(setdiff(scorecols,c('barcode','dataset','unit_id','primary','candidate_full127','supporting473')),'depth_nCount','depth_nFeature')
 check(nrow(allunit)==14773L&&uniqueN(allunit,by=c('view','contrast','dataset','feature'))==1530L,'checkpoint effect dimensions')
 check(nrow(cells)==16323L&&uniqueN(cells$barcode)==16323L&&sum(cells$candidate_full127)==127L&&sum(cells$supporting473)==473L&&sum(cells$primary)==126L,'checkpoint frozen membership')
 check(length(newfeatures)==13L&&!anyDuplicated(newfeatures),'fixed11 scores plus2 depth')
 # Pure summary boundary test: verify each old/new group output value and NA, ignoring only six storage modes.
 oldcore<-new.env();sys.source(file.path(root,'scripts/atlas/HUMAN_CD8_BIOLOGY_01_run05_ir1_core_v1.R'),oldcore)
 cols<-c('nominal_candidates','nominal_references','measured_candidates','measured_references','contributing_candidates','contributing_references')
 checks<-allunit[,{
  a<-oldcore$direction_summary(.SD);b<-direction_summary(.SD)
  for(n in names(a))if(n %in% cols)stopifnot(identical(as.numeric(a[[n]]),b[[n]])) else stopifnot(identical(a[[n]],b[[n]]))
  list(all_fields_value_NA_identical=TRUE,only_six_storage_types_normalized=TRUE)
 },by=.(view,contrast,dataset,feature)]
 write(checks,'summary_storage_type_equivalence')
 summary<-allunit[,direction_summary(.SD),by=.(view,contrast,dataset,feature)];write(summary,'cohort_direction_summary')
 lou<-allunit[view=='primary'&feature %in% newfeatures&!is.na(effect),{
  rbindlist(lapply(unit_id,function(drop_unit){z<-.SD[unit_id!=drop_unit];data.table(excluded_unit=drop_unit,n_remaining=nrow(z),median_effect=median_na(z$effect))}))
 },by=.(contrast,dataset,feature)]
 write(lou,'leave_one_unit_out');write(summary[view!='primary'],'fixed_robustness')
 donor_map<-unique(cells[,.(dataset,unit_id,donor_id,donor_status,condition_analysis)])
 check(all(donor_map[,max(.N),by=.(dataset,unit_id)]$V1==1L),'one donor condition per original unit')
 donorfx<-merge(allunit,donor_map,by=c('dataset','unit_id'),all.x=TRUE,allow.cartesian=FALSE)
 donorfx<-donorfx[!is.na(donor_id),.(effect=median_na(effect),samples_all=collapse(unit_id),samples_evaluable=collapse(unit_id[!is.na(effect)]),samples_missing=collapse(unit_id[is.na(effect)]),n_evaluable_samples=sum(!is.na(effect))),by=.(view,contrast,feature,dataset,donor_id,condition_analysis)]
 write(donorfx,'donor_condition_function_description')
 write(make_claims(summary,lou,ledger,cells,information,newfeatures),'claim_evidence_table')
 write(allunit[grepl('^depth_',feature)],'depth_and_concentration_context')
 sem<-read('semantic_comparator_effects');pairs<-read('frozen_matching_trace');sp<-read('candidate_proportion_by_sample')
 check(all(is.na(sem[n_candidate==0|n_reference==0,effect])),'empty comparator remains NA')
 check(!any(pairs$barcode %in% cells[candidate_full127|supporting473,barcode]),'no target supporting in references')
 check(sum(sp$n_candidate127)==127L&&sum(sp$supporting_n)==473L,'proportion totals unchanged')
 snapshots<-read('input_pre');snapshots[,post_sha256:=vapply(resolved,hash,'')]
 check(nrow(snapshots)==49L&&all(snapshots$sha256==snapshots$post_sha256),'49 science snapshot pre post');write(snapshots,'input_pre_post')
 # Raw-file post hash only: no readRDS or object reload. Original frozen/pre-M0 hash is independently fixed.
 rds<-file.path(root,'objects/atlas_CD8_only_provisional_v1.rds');post<-hash(rds);expected<-'52cf5371482f82c5d12d9af7dd782252395f3ef00e100611893b40808a134634'
 check(post==expected&&file.info(rds)$size==212601105,'raw RDS integrity post hash no reload')
 write(data.table(path=rds,pre_sha256=expected,post_sha256=post,RDS_saved=FALSE),'RDS_pre_post')
 write(data.table(stage=c('M0_RDS_extract','cohort_rank','F0_F1_effects','summary_LOO_claims','RDS_post_integrity'),origin=c(rep('run05 preserved checkpoint',3),'run05_retry01','raw-file hash only'),recomputed=c(FALSE,FALSE,FALSE,TRUE,FALSE),RDS_object_reload=FALSE),'retry_stage_provenance')
 # Original successful checks are verified as history, not copied into a fake all-PASS failure_QC.
 historical<-read('failure_QC');check(all(historical$passed),'all reached original QC checks true; numerical exit remains failed history')
 write(rbindlist(QC),'execution_QC');capture.output(sessionInfo(),file=file.path(logs,'sessionInfo.txt'))
 write_json(list(status='NUMERICAL_COMPLETE / EVIDENCE_PACKAGE_PENDING',checkpoint_origin='run05',RDS_object_reads_this_recovery=0,summary_only=TRUE,original_per_job_trace='NOT_SAVED_BEFORE_ORIGINAL_FAILURE',original_resource_trace='PRESERVED_PID_CPU_TIME_EVIDENCE_WITH_GRANULARITY_LIMITATION',n_cells=16323,candidate=127,supporting=473,primary=126,reference=630,strata=60,controller_pass=FALSE),file.path(logs,'completion.json'),auto_unbox=TRUE,pretty=TRUE)
 cat('SUMMARY-ONLY RECOVERY NUMERICAL COMPLETE; DELIVERY PENDING\n')
}
tryCatch(main(),error=function(e){write_json(list(status='RETURN',error=conditionMessage(e),science_completed=FALSE),file.path(logs,'completion.json'),auto_unbox=TRUE);cat(conditionMessage(e),file=stderr());quit(status=1L)})
