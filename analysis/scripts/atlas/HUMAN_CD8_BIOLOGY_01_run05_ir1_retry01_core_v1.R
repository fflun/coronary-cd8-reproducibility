# E2E-IR1 shared implementation. Pure table helpers; no I/O, RDS or real scoring.
mean_na <- function(x) if(!length(x)||all(is.na(x))) NA_real_ else mean(x,na.rm=TRUE)
median_na <- function(x) if(!length(x)||all(is.na(x))) NA_real_ else median(x,na.rm=TRUE)
collapse <- function(x) paste(sort(unique(x[!is.na(x)])),collapse=';')
effect_table <- function(values, target_idx, ref_idx, features, base) {
  rbindlist(lapply(features,function(feature){
    v<-values[target_idx,feature];w<-values[ref_idx,feature]
    av<-mean_na(v);bv<-mean_na(w);paired<-!is.na(av)&&!is.na(bv)
    nv<-sum(!is.na(v));nw<-sum(!is.na(w))
    data.table(base,feature=feature,n_candidate=length(v),n_reference=length(w),
      n_candidate_measured=nv,n_reference_measured=nw,
      n_candidate_contributing=if(paired)nv else 0L,n_reference_contributing=if(paired)nw else 0L,
      n_candidate_qualifying=if(paired)nv else 0L,n_reference_qualifying=if(paired)nw else 0L,
      candidate_mean=av,reference_mean=bv,effect=av-bv,
      status=if(!length(v))'NO_TARGET' else if(!length(w))'NO_REFERENCE' else if(!paired)'NOT_MEASURED' else if(min(nv,nw)==1L)'CASE_ONLY' else 'DESCRIPTIVE_ONLY')
  }))
}
paired_summary <- function(x,part) {
  ok<-!is.na(x$effect)
  list(effect=median_na(x$effect),n_candidate=sum(x$n_candidate),n_reference=sum(x$n_reference),
    n_candidate_measured=sum(x$n_candidate_measured),n_reference_measured=sum(x$n_reference_measured),
    n_candidate_contributing=sum(x$n_candidate_contributing[ok]),n_reference_contributing=sum(x$n_reference_contributing[ok]),
    n_candidate_qualifying=sum(x$n_candidate_contributing[ok]),n_reference_qualifying=sum(x$n_reference_contributing[ok]),
    n_parts=nrow(x),n_evaluable_parts=sum(ok),evaluable_parts=collapse(x[[part]][ok]),unevaluable_parts=collapse(x[[part]][!ok]),
    missing_reasons=collapse(x$status[!ok]),status=if(any(ok))'DESCRIPTIVE_PAIRED_PART_MEDIAN' else 'COVERAGE_INSUFFICIENT')
}
make_applicability <- function(cells, failing) {
  z<-CJ(view=c('primary','exclude_6_balance_strata','GSE314596_scrublet_le_0_2','exclude_sample20','exclude_sample22','same_cluster','leave_one_unit_out'),dataset=sort(unique(cells$dataset)),contrast=c('B1_fixed_1to5','N','M','A'))
  affected<-unique(cells[stratum_id %in% failing,dataset])
  z[,`:=`(applicable=TRUE,applicability_reason='WITHIN_FROZEN_SCOPE')]
  z[view %in% c('GSE314596_scrublet_le_0_2','exclude_sample20','exclude_sample22')&dataset!='GSE314596',`:=`(applicable=FALSE,applicability_reason='NOT_APPLICABLE_DATASET_SCOPE')]
  z[view=='exclude_6_balance_strata'&(contrast!='B1_fixed_1to5'|!dataset %in% affected),`:=`(applicable=FALSE,applicability_reason='NOT_APPLICABLE_FROZEN_STRATA_SCOPE')]
  z[view=='same_cluster'&contrast=='B1_fixed_1to5',`:=`(applicable=FALSE,applicability_reason='NOT_APPLICABLE_ALREADY_STRATIFIED')]
  z
}
apply_scope <- function(x,app) {
  x<-copy(x)
  for(n in intersect(c('applicable','applicability_reason'),names(x)))x[,(n):=NULL]
  x<-merge(copy(x),app,by=c('view','dataset','contrast'),all.x=TRUE,sort=FALSE)
  stopifnot(!anyNA(x$applicable))
  # No fabricated zero counts for an inapplicable scenario.
  countcols<-grep('^n_(candidate|reference)',names(x),value=TRUE)
  for(n in countcols)set(x,which(!x$applicable),n,NA_integer_)
  for(n in intersect(c('effect','candidate_mean','reference_mean'),names(x)))set(x,which(!x$applicable),n,NA_real_)
  x[applicable==FALSE,status:=applicability_reason]
  x
}
direction_summary <- function(x) {
  valid<-x[applicable==TRUE&!is.na(effect)]
  qual<-valid[n_candidate_qualifying>=3&n_reference_qualifying>=5]
  med<-median_na(valid$effect)
  agree<-if(nrow(qual)&&!is.na(med)&&med!=0)mean(sign(qual$effect)==sign(med)) else NA_real_
  list(n_units=nrow(x),n_evaluable=nrow(valid),n_qualified=nrow(qual),median_effect=med,
    positive=sum(valid$effect>0),zero=sum(valid$effect==0),negative=sum(valid$effect<0),
    qualified_agreement=agree,applicable=all(x$applicable),applicability_reason=collapse(x$applicability_reason),
    nominal_candidates=if(all(x$applicable)) as.numeric(sum(x$n_candidate,na.rm=TRUE)) else NA_real_,nominal_references=if(all(x$applicable)) as.numeric(sum(x$n_reference,na.rm=TRUE)) else NA_real_,
    measured_candidates=if(all(x$applicable)) as.numeric(sum(x$n_candidate_measured,na.rm=TRUE)) else NA_real_,measured_references=if(all(x$applicable)) as.numeric(sum(x$n_reference_measured,na.rm=TRUE)) else NA_real_,
    contributing_candidates=if(all(x$applicable)) as.numeric(sum(x$n_candidate_contributing,na.rm=TRUE)) else NA_real_,contributing_references=if(all(x$applicable)) as.numeric(sum(x$n_reference_contributing,na.rm=TRUE)) else NA_real_,
    unit_types=collapse(x$unit_level),missing_reasons=collapse(x$status[is.na(x$effect)]),
    coverage_status=if(!any(x$applicable))'NOT_APPLICABLE' else if(!nrow(valid))'COVERAGE_INSUFFICIENT' else 'DESCRIPTIVE_COVERAGE',
    descriptive_consistency=if(nrow(qual)>=6&&!is.na(agree)&&agree>=.7)'CONSISTENT_WORKING_UNIT_DIRECTION' else 'COVERAGE_LIMITED_OR_HETEROGENEOUS')
}
make_claims <- function(summary,lou,ledger,cells,information,newfeatures) {
  claims<-copy(summary[view=='primary'&feature %in% newfeatures])
  stopifnot(!anyDuplicated(ledger[,.(contrast,feature)]))
  claims<-merge(claims,ledger,by=c('contrast','feature'),all.x=TRUE,sort=FALSE)
  depth<-grepl('^depth_',claims$feature)
  stopifnot(!anyNA(claims$evidence[!depth]))
  claims[depth,`:=`(evidence='TECHNICAL_CONTEXT_ONLY',value_source='FROZEN_METADATA',independent_evidence=FALSE)]
  semantics<-cells[,.(unit_qualification=paste0('original_units=',uniqueN(unit_id),'; verified_donor_ids=',uniqueN(donor_id[!is.na(donor_id)])),donor_status=collapse(donor_status),condition_scope=collapse(condition_analysis)),by=dataset]
  claims<-merge(claims,semantics,by='dataset',all.x=TRUE,sort=FALSE)
  claims<-merge(claims,information,by=c('dataset','feature'),all.x=TRUE,sort=FALSE)
  claims[,`:=`(robustness_status='NOT_CERTIFIED',identity_upgrade=FALSE,disease_inference=FALSE,independent_evidence=FALSE,n_applicable_sensitivity=0L,n_not_applicable_sensitivity=0L,n_sensitivity_coverage_loss=0L)]
  for(i in seq_len(nrow(claims))) {
    r<-claims[i];sens<-summary[view!='primary'&contrast==r$contrast&dataset==r$dataset&feature==r$feature]
    used<-sens[applicable==TRUE];lv<-lou[contrast==r$contrast&dataset==r$dataset&feature==r$feature]
    v<-c(used$median_effect,lv$median_effect)
    ok<-nrow(lv)>0&&length(v)>0&&!anyNA(v)&&!is.na(r$median_effect)&&all(sign(v)==sign(r$median_effect))
    claims$n_applicable_sensitivity[i]<-nrow(used)+nrow(lv)
    claims$n_not_applicable_sensitivity[i]<-sum(!sens$applicable)
    claims$n_sensitivity_coverage_loss[i]<-sum(is.na(v))
    claims$robustness_status[i]<-if(ok)'DIRECTION_MAINTAINED_IN_APPLICABLE_FIXED_VIEWS' else 'COVERAGE_LOSS_OR_DIRECTION_SENSITIVITY'
  }
  claims[,reference_interpretation:=fcase(contrast=='N','ordinary_naive_Tcm_compatible',contrast=='M','GZMK_transitional_memory_proxy_not_confirmed_quiescent_memory',contrast=='A','activation_associated_boundary_including_stress_unresolved',default='original_B1_fixed_reference')]
  claims[,permitted_claim:=fcase(evidence=='TECHNICAL_CONTEXT_ONLY','TECHNICAL_CONTEXT_NO_FUNCTIONAL_CLAIM',
    evidence=='DEFINITION_ASSOCIATED','SELECTION_ASSOCIATED_DESCRIPTION_ONLY',
    evidence=='REUSED_B1_RESULT','REUSED_HISTORICAL_DESCRIPTION_ONLY',
    feature_all_missing|feature_constant,'UNINFORMATIVE_OR_UNMEASURED_NO_STABLE_CLAIM',
    descriptive_consistency=='CONSISTENT_WORKING_UNIT_DIRECTION'&robustness_status=='DIRECTION_MAINTAINED_IN_APPLICABLE_FIXED_VIEWS','LIMITED_CONSISTENT_SAME_RNA_TRANSCRIPTIONAL_DIRECTION',
    default='DESCRIPTIVE_ONLY_NOT_STABLE_IDENTITY_EVIDENCE')]
  claims
}
