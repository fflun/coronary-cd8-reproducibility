# Input/reference feasibility only. No DE, new scores, matching, count aggregation or RDS writes.
args <- commandArgs(trailingOnly=TRUE); root <- normalizePath(args[1]); stage <- basename(getwd())
Sys.setenv(OMP_NUM_THREADS=1, OPENBLAS_NUM_THREADS=1, MKL_NUM_THREADS=1)
suppressPackageStartupMessages({library(Seurat);library(Matrix);library(jsonlite);library(digest)})
set.seed(20260920); cfg <- fromJSON(file.path(root,'inputs.json'))
checks <- list()
ck <- function(check,pass,detail='') {
  checks[[length(checks)+1L]] <<- data.frame(check=check,pass=isTRUE(pass),detail=as.character(detail))
  write.csv(do.call(rbind,checks),'qc_checks.csv',row.names=FALSE,na='NA')
  if(!isTRUE(pass)) stop(check)
}
wt <- function(x,n) {stopifnot(!file.exists(n));write.csv(x,n,row.names=FALSE,na='NA')}
inp <- function(suffix) {
  ix <- which(endsWith(cfg$scientific_inputs$path,suffix));stopifnot(length(ix)==1L)
  file.path(root,'inputs',cfg$scientific_inputs$staged_name[ix])
}
rd <- function(suffix) {
  p<-inp(suffix);f<-if(endsWith(p,'.gz'))gzfile(p,'rt') else p
  if(inherits(f,'connection'))on.exit(close(f))
  read.csv(f,stringsAsFactors=FALSE,check.names=FALSE)
}
msg <- function(x) {cat(format(Sys.time(),tz='UTC'),x,'\n');flush.console()}
vers <- data.frame(package=c('R','Seurat','SeuratObject','Matrix','jsonlite','digest'),version=c(as.character(getRversion()),vapply(c('Seurat','SeuratObject','Matrix','jsonlite','digest'),function(p)as.character(packageVersion(p)),character(1))))
wt(vers,'software_versions.csv');writeLines(capture.output(sessionInfo()),'sessionInfo.txt')
if(stage=='M0') {
  ck('historical_R_Seurat_SeuratObject_Matrix_versions',identical(vers$version[1:4],c('4.5.3','5.5.1','5.4.0','1.7.4')))
  toy<-Matrix(matrix(c(1,0,3,0,2,1,4,0,0,1,2,0),3,4),sparse=TRUE)
  dimnames(toy)<-list(paste0('g',1:3),paste0('c',1:4))
  o<-CreateSeuratObject(toy,min.cells=0,min.features=0);m<-LayerData(o,assay='RNA',layer='counts')
  ck('synthetic_LayerData_counts',all(as.matrix(m)==as.matrix(toy)))
  ck('synthetic_metadata_cell_key',identical(rownames(o@meta.data),colnames(m)))
  ck('synthetic_zero_not_missing',sum(m==0)>0&&!anyNA(m@x))
  rr<-parallel::mclapply(1:2,function(i)list(i=i,sum=sum(m[,i]),pid=Sys.getpid()),mc.cores=2L,mc.set.seed=FALSE)
  ck('two_worker_synthetic_interface',length(unique(vapply(rr,'[[',integer(1),'pid')))==2&&all(vapply(rr,'[[',numeric(1),'sum')==colSums(m)[1:2]))
  ck('existing_analysis_script_parses',length(parse(file.path(getwd(),'HUMAN_GSE253903_FUNCTION_INPUT_REFERENCE_01_v1.R')))>0)
  write_json(list(status='ACTUAL_ENVIRONMENT_PASS',real_RDS_read=FALSE,workers=2,threads_per_worker=1,memory_GiB_budget=4,host=Sys.info()[['nodename']],time=as.character(Sys.time())), 'receipt.json',pretty=TRUE,auto_unbox=TRUE)
  quit(save='no',status=0)
}
stopifnot(stage=='analysis',fromJSON(file.path(root,'M0','receipt.json'))$status=='ACTUAL_ENVIRONMENT_PASS')
pre<-lapply(seq_len(nrow(cfg$scientific_inputs)),function(i){x<-cfg$scientific_inputs[i,];p<-file.path(root,'inputs',x$staged_name);h<-digest(file=p,algo='sha256');data.frame(path=x$path,bytes=file.info(p)$size,sha256=h,expected_sha256=x$sha256,pass=h==x$sha256&&file.info(p)$size==x$bytes)})
pre<-do.call(rbind,pre);wt(pre,'input_pre_integrity.csv');ck('all_staged_inputs_match',all(pre$pass))
ck('source_bytes_hash',file.info(cfg$source$path)$size==cfg$source$bytes&&digest(file=cfg$source$path,algo='sha256')==cfg$source$sha256)
msg('READ_FROZEN_SOURCE_RDS_ONCE');obj<-readRDS(cfg$source$path)
ck('Seurat_validObject',isTRUE(validObject(obj)))
ck('RNA_assay_has_counts_data','RNA'%in%Assays(obj)&&all(c('counts','data')%in%Layers(obj[['RNA']])))
counts<-LayerData(obj,assay='RNA',layer='counts');existing<-LayerData(obj,assay='RNA',layer='data')
ck('fullgene_36601_by_2698',identical(as.integer(dim(counts)),c(36601L,2698L)))
ck('unique_feature_and_cell_ids',!anyDuplicated(rownames(counts))&&!anyDuplicated(colnames(counts)))
ck('counts_finite_nonnegative_integer',all(is.finite(counts@x))&&all(counts@x>=0)&&all(counts@x==floor(counts@x)))
ck('existing_data_dimensions_keys',identical(dimnames(counts),dimnames(existing))&&all(is.finite(existing@x)))
core<-rd('CD8_core_reviewed_v1.csv');ann<-rd('PhaseB_cell_annotations_reviewed_v1.csv');lay<-rd('PhaseCD_core_cell_scores_and_layers.csv.gz')
pat<-rd('patient_mapping_reviewed_v1.csv');roles<-rd('PhaseB_cluster_decisions_reviewed_v1.csv')
keys<-colnames(counts)
ck('core_barcode_zero_loss_zero_gain_order',nrow(core)==2698L&&!anyDuplicated(core$cell_key)&&identical(keys,core$cell_key))
ck('annotation_and_candidate_sidecar_keys',!anyDuplicated(ann$cell_key)&&!anyDuplicated(lay$cell_key)&&setequal(keys,ann$cell_key)&&setequal(keys,lay$cell_key))
ann<-ann[match(keys,ann$cell_key),];lay<-lay[match(keys,lay$cell_key),];md<-obj@meta.data
ck('actual_frozen_state_column',all(as.character(md$phaseB_cluster_res0.4)==as.character(ann$cluster))&&all(as.character(ann$cluster)==as.character(lay$cluster)))
ck('seven_state_counts',identical(as.integer(table(factor(ann$cluster,levels=0:6))),c(946L,708L,404L,303L,241L,76L,20L)))
ck('metadata_keys_and_gsm',identical(rownames(md),keys)&&all(md$gsm==ann$gsm)&&all(md$gsm==lay$gsm))
depth<-as.numeric(colSums(counts));features<-as.numeric(colSums(counts>0))
ck('raw_depth_feature_metadata_closure',all(depth==md$nCount)&&all(features==md$nFeature)&&all(depth==lay$nCount)&&all(features==lay$nFeature))
ck('patient_unique_map',nrow(pat)==12L&&!anyDuplicated(pat$gsm)&&!anyDuplicated(pat$patient_unit_id)&&all(md$gsm%in%pat$gsm))
ix<-match(md$gsm,pat$gsm)
cells<-data.frame(cell_key=keys,gsm=md$gsm,patient_unit_id=pat$patient_unit_id[ix],author_sample_id=pat$author_sample_id[ix],symptom=pat$symptom[ix],cluster=as.character(ann$cluster),base_working_state=ann$base_working_state,overlay=ann$overlay,exploratory_layer=lay$exploratory_layer,nCount=depth,nFeature=features,log_depth=log1p(depth))
cells$is_A<-startsWith(cells$exploratory_layer,'A_');cells$is_B<-startsWith(cells$exploratory_layer,'B_');cells$is_AB<-cells$is_A|cells$is_B
cells$is_C6<-cells$cluster=='6';cells$potential_reference<-!cells$is_AB & !cells$is_C6
ck('candidate_counts_no_reselection',sum(cells$is_A)==90L&&sum(cells$is_B)==222L&&sum(cells$is_AB)==312L&&sum(cells$is_C6)==20L&&!any(cells$is_AB&cells$is_C6))
ck('potential_pool_count',sum(cells$potential_reference)==2366L)
for(n in grep('^score_',names(lay),value=TRUE))cells[[n]]<-lay[[n]]
wt(cells,'analysis_metadata_sidecar.csv')
lookup<-rd('feature_symbol_lookup.csv.gz')
ck('all_feature_ids_traceable',all(rownames(counts)%in%lookup$feature_id))
featurelist<-data.frame(feature_order=seq_len(nrow(counts)),feature_id=rownames(counts),submitted_symbol=lookup$submitted_symbol[match(rownames(counts),lookup$feature_id)])
wt(featurelist,'full_gene_feature_inventory.csv')
inv<-rd('next_selection_evidence_inventory_v1.csv')
inventory<-do.call(rbind,lapply(seq_len(nrow(inv)),function(i){g<-inv$gene[i];rr<-unique(lookup$feature_id[lookup$submitted_symbol==g]);hit<-rr[rr%in%rownames(counts)];data.frame(gene=g,original_programs=inv$original_programs[i],n_source_feature_ids=length(rr),n_in_full_count_layer=length(hit),feature_ids=paste(hit,collapse=';'),status=if(length(hit)==1L)'EXACT_UNIQUE_MEASURED' else if(!length(hit))'NOT_MEASURED' else 'AMBIGUOUS_MULTIPLE_FEATURES',independent_identity_evidence=FALSE,allowed_use='FROZEN_SELECTION_OR_EXISTING_SAME_RNA_DESCRIPTION_ONLY')}))
wt(inventory,'selection_evidence_feature_inventory.csv');ck('25_existing_markers_only',nrow(inventory)==25L&&!anyDuplicated(inventory$gene)&&all(inventory$status=='EXACT_UNIQUE_MEASURED'))
wt(data.frame(layer=c('counts','data'),features=c(nrow(counts),nrow(existing)),cells=c(ncol(counts),ncol(existing)),stored_entries=c(length(counts@x),length(existing@x)),finite=c(all(is.finite(counts@x)),all(is.finite(existing@x))),nonnegative=c(all(counts@x>=0),all(existing@x>=0)),integer=c(all(counts@x==floor(counts@x)),NA),semantics=c('SUBMITTED_UNNORMALIZED_INTEGER_COUNTS_NOT_UNFILTERED_DROPLET_CLAIM','EXISTING_NORMALIZED_DATA_NOT_RECOMPUTED')),'expression_layers.csv')
qu<-function(v)if(length(v))setNames(as.numeric(quantile(v,c(0,.25,.5,.75,1),names=FALSE,type=7)),c('min','q25','median','q75','max'))else setNames(rep(NA_real_,5),c('min','q25','median','q75','max'))
overlap<-function(a,b){if(!length(a)||!length(b))return(c(range=NA_real_,IQR=NA_real_));qa<-qu(a);qb<-qu(b);c(range=as.numeric(max(qa[1],qb[1])<=min(qa[5],qb[5])),IQR=as.numeric(max(qa[2],qb[2])<=min(qa[4],qb[4])))}
patient_work<-function(g){
  d<-cells[cells$gsm==g,];w<-file.path(getwd(),'patients',g);dir.create(w,recursive=TRUE)
  rows<-list();dr<-list();cov<-list();ps<-list();similar<-list()
  for(k in as.character(0:6)){
    z<-d[d$cluster==k,];a<-z[z$is_AB,];b<-z[z$potential_reference,]
    key<-data.frame(patient_unit_id=d$patient_unit_id[1],gsm=g,cluster=k)
    counts_row<-cbind(key,data.frame(n_core=nrow(z),n_A=sum(z$is_A),n_B=sum(z$is_B),n_AB=nrow(a),n_C=sum(startsWith(z$exploratory_layer,'C_')),n_U=sum(startsWith(z$exploratory_layer,'U_')),n_C6=sum(z$is_C6),n_potential_reference=nrow(b),count_pair_constructible=nrow(a)>0&&nrow(b)>0,statistical_replicate_unit='PATIENT_NOT_CELL_OR_PATIENT_CLUSTER',reference_identity='POTENTIAL_NON_CANDIDATE_SAME_STATE_NOT_CERTIFIED_NEGATIVE',status=if(!nrow(z))'NO_CORE_CELLS' else if(k=='6')'C6_MIXED_RNA_NOT_REFERENCE' else if(!nrow(a))'NO_CANDIDATE_IN_STRATUM' else if(!nrow(b))'NO_EXACT_STRATUM_REFERENCE' else 'EXACT_PAIR_PRESENT_NOT_MATCHED'))
    rows[[length(rows)+1L]]<-counts_row
    for(v in c('log_depth','nFeature')){
      qa<-qu(a[[v]]);qb<-qu(b[[v]]);ov<-overlap(a[[v]],b[[v]])
      r<-cbind(key,data.frame(variable=v,n_candidate=nrow(a),n_reference=nrow(b),range_overlap=ov[1],IQR_overlap=ov[2],n_candidates_within_reference_range=if(nrow(a)&&nrow(b))sum(a[[v]]>=qb[1]&a[[v]]<=qb[5]) else if(nrow(a))0L else NA_integer_,interpretation='DESCRIPTIVE_SUPPORT_NOT_BALANCE_PASS_OR_CELL_EXCLUSION'))
      for(n in names(qa)){r[[paste0('candidate_',n)]]<-qa[n];r[[paste0('reference_',n)]]<-qb[n]};dr[[length(dr)+1L]]<-r
    }
    if(nrow(a)){
      qd<-qu(b$log_depth);qf<-qu(b$nFeature)
      cv<-a[,c('cell_key','gsm','patient_unit_id','cluster','exploratory_layer','nCount','nFeature','log_depth')]
      cv$n_exact_reference<-nrow(b);cv$reference_present<-nrow(b)>0
      cv$within_ref_logdepth_range<-if(nrow(b))a$log_depth>=qd[1]&a$log_depth<=qd[5] else NA
      cv$within_ref_nFeature_range<-if(nrow(b))a$nFeature>=qf[1]&a$nFeature<=qf[5] else NA
      cv$within_both_marginal_ranges<-cv$within_ref_logdepth_range & cv$within_ref_nFeature_range
      cv$matching_done<-FALSE;cv$membership_changed<-FALSE;cov[[length(cov)+1L]]<-cv
    }
    for(gr in c('AB','potential_reference')){
      h<-if(gr=='AB')a else b
      for(pr in grep('^score_',names(h),value=TRUE))ps[[length(ps)+1L]]<-cbind(key,data.frame(group=gr,n=nrow(h),existing_program=pr,median_existing_score=if(nrow(h)>=5)median(h[[pr]]) else NA_real_,status=if(nrow(h)>=5)'EXISTING_SCORE_REUSED_DESCRIPTIVE' else 'NA_SPARSE_MEDIAN_DISPLAY_RULE_NOT_PSEUDOBULK_GATE'))
    }
    family<-k%in%cfg$implementation_lock$similar_state_clusters
    add<-if(family)d[d$potential_reference & d$cluster%in%cfg$implementation_lock$similar_state_clusters & d$cluster!=k,] else d[FALSE,]
    similar[[length(similar)+1L]]<-cbind(key,data.frame(n_candidate=nrow(a),n_exact_reference=nrow(b),additional_same_patient_GZMK_family_reference=if(family)nrow(add) else NA_integer_,frozen_family_defined=family,reference_clusters=if(family)paste(setdiff(cfg$implementation_lock$similar_state_clusters,k),collapse=';') else NA_character_,action='FEASIBILITY_ONLY_NOT_SELECTED_NOT_ADDED',confounding=if(family)'HLAII_AND_ACTIVATION_OVERLAYS_DIFFER;FROZEN_CLUSTER_DIFFERENCE_REMAINS' else 'NO_PREEXISTING_EQUIVALENT_BASE_STATE_FAMILY'))
  }
  result<-list(availability=do.call(rbind,rows),depth=do.call(rbind,dr),coverage=do.call(rbind,cov),programs=do.call(rbind,ps),similar=do.call(rbind,similar))
  for(n in names(result))write.csv(result[[n]],file.path(w,paste0(n,'.csv')),row.names=FALSE,na='NA')
  write_json(list(gsm=g,pid=Sys.getpid(),rows=7L,memory=readLines('/proc/self/status')[grepl('VmHWM|VmRSS',readLines('/proc/self/status'))]),file.path(w,'receipt.json'),auto_unbox=TRUE)
  result
}
msg('TWO_WORKER_PATIENT_METADATA_SUMMARIES_NO_GENE_TESTS')
res<-parallel::mclapply(sort(unique(cells$gsm)),patient_work,mc.cores=2L,mc.set.seed=FALSE)
ck('patient_workers_all_returned',length(res)==12L&&all(vapply(res,is.list,logical(1))))
combine<-function(n)do.call(rbind,lapply(res,'[[',n))
av<-combine('availability');dp<-combine('depth');cv<-combine('coverage');sm<-combine('similar')
wt(av,'patient_cluster_reference_availability.csv');wt(dp,'depth_overlap_descriptive.csv');wt(cv,'candidate_reference_coverage.csv');wt(combine('programs'),'existing_program_reference_description.csv');wt(sm,'similar_state_reference_feasibility.csv')
ck('84_complete_strata_no_duplicate',nrow(av)==84L&&!anyDuplicated(paste(av$gsm,av$cluster)))
ck('312_candidates_all_preserved',nrow(cv)==312L&&!anyDuplicated(cv$cell_key)&&setequal(cv$cell_key,cells$cell_key[cells$is_AB]))
pr<-do.call(rbind,lapply(pat$gsm,function(g){
  d<-cells[cells$gsm==g,];a<-av[av$gsm==g,];c<-cv[cv$gsm==g,];pi<-pat[pat$gsm==g,]
  sa<-a$n_AB/sum(a$n_AB);sb<-a$n_potential_reference/sum(a$n_potential_reference)
  data.frame(gsm=g,patient_unit_id=pi$patient_unit_id,symptom=pi$symptom,n_core=nrow(d),n_A=sum(d$is_A),n_B=sum(d$is_B),n_AB=sum(d$is_AB),n_potential_reference=sum(d$potential_reference),n_C6=sum(d$is_C6),n_candidate_states=sum(a$n_AB>0),n_exact_pair_strata=sum(a$count_pair_constructible),n_candidates_with_exact_reference=sum(c$reference_present),n_candidates_without_exact_reference=sum(!c$reference_present),n_candidates_within_both_ref_marginal_ranges=sum(c$within_both_marginal_ranges,na.rm=TRUE),n_candidates_outside_either_ref_marginal_range=sum(!c$within_both_marginal_ranges,na.rm=TRUE),whole_patient_cluster_composition_TV=0.5*sum(abs(sa-sb)),candidate_ge5_descriptive_median_display=sum(d$is_AB)>=5,whole_patient_count_pair_constructible=sum(d$is_AB)>0&&sum(d$potential_reference)>0,whole_patient_unadjusted_comparison='NOT_RECOMMENDED_STATE_COMPOSITION_CONFOUNDED',patient_state_count_pairs='AVAILABLE_COUNTS_ONLY_NO_AGGREGATION_NO_FROZEN_CELL_MINIMUM',pure_naive_Tcm_reference='NOT_CERTIFIED',pure_ordinary_memory_reference='NOT_CERTIFIED',clinical_covariates='INCOMPLETE_NO_CAUSAL_OR_DISEASE_INFERENCE')
}));wt(pr,'patient_function_readiness.csv')
role<-roles;role$potential_reference_eligible<-role$cluster!=6
role$reference_role<-c('GZMK_memory_effector_working_context_not_pure_ordinary_memory','Mixed_Tcm_memory_activation_context_not_pure_naive_Tcm','Mixed_memory_cytotoxic_source_associated','GZMK_memory_HLAII_context','GZMK_memory_immediate_early_activation_context_not_cause_proven','Cycling_overlay_small_GZMK_cytotoxic_background','FORBIDDEN_PURE_REFERENCE_MIXED_MURAL_RNA')
wt(role,'reference_role_limitations.csv')
pb<-av[,c('patient_unit_id','gsm','cluster','n_AB','n_potential_reference','count_pair_constructible')]
pb$level<-'PATIENT_BY_FROZEN_STATE';pb$replicate_unit<-'PATIENT';pb$inference_ready<-'NOT_DECIDED_COUNT_AVAILABILITY_ONLY';pb$pseudobulk_performed<-FALSE
wt(pb,'pseudobulk_level_feasibility.csv')
post<-do.call(rbind,lapply(seq_len(nrow(cfg$scientific_inputs)),function(i){x<-cfg$scientific_inputs[i,];p<-file.path(root,'inputs',x$staged_name);h<-digest(file=p,algo='sha256');data.frame(path=x$path,bytes=file.info(p)$size,sha256=h,pre_post_same=h==x$sha256&&file.info(p)$size==x$bytes)}));wt(post,'input_post_integrity.csv')
ck('staged_inputs_unchanged',all(post$pre_post_same));ck('source_RDS_unchanged',digest(file=cfg$source$path,algo='sha256')==cfg$source$sha256)
ck('no_new_RDS_written',length(list.files(root,pattern='\\.rds$',recursive=TRUE,ignore.case=TRUE))==0L)
wt(do.call(rbind,checks),'expression_input_qc.csv')
write_json(list(status='COMPLETE_WITH_REFERENCE_LIMITATIONS',real_RDS_reads=1L,core=2698L,A=90L,B=222L,AB=312L,C6=20L,potential_reference=2366L,patients=12L,states=7L,strata=84L,candidates_with_exact_reference=sum(cv$reference_present),candidates_without_exact_reference=sum(!cv$reference_present),candidates_within_both_reference_marginal_ranges=sum(cv$within_both_marginal_ranges,na.rm=TRUE),counts_features=nrow(counts),counts_cells=ncol(counts),DE_executed=FALSE,pseudobulk_executed=FALSE,new_scoring_executed=FALSE,matching_executed=FALSE,source_post_sha256=digest(file=cfg$source$path,algo='sha256'),workers=2L,threads_per_worker=1L,main_memory=readLines('/proc/self/status')[grepl('VmHWM|VmRSS',readLines('/proc/self/status'))],time=as.character(Sys.time())), 'receipt.json',pretty=TRUE,auto_unbox=TRUE)
msg('EXECUTION_COMPLETE_AWAITING_CONTROLLER_REVIEW_STOP')
