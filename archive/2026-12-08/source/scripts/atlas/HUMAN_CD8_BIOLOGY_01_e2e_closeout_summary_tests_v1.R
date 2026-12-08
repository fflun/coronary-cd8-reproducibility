# Local summary-only cases. No main, score, rank, expression matrix or RDS.
library(data.table);setDTthreads(1L)
old<-new.env();new<-new.env()
sys.source('scripts/atlas/HUMAN_CD8_BIOLOGY_01_e2e_core_v1.R',old)
sys.source('scripts/atlas/HUMAN_CD8_BIOLOGY_01_e2e_closeout_core_v1.R',new)
cols<-c('nominal_candidates','nominal_references','measured_candidates','measured_references','contributing_candidates','contributing_references')
rows<-list()
for(case in c('not_applicable','applicable_observed_zero','applicable_missing_reference','applicable_zero_effect')) {
  app<-case!='not_applicable';zero<-case=='applicable_observed_zero'
  nc<-if(!app)NA_integer_ else if(zero)0L else 3L;nr<-if(!app)NA_integer_ else if(case %in% c('applicable_missing_reference','applicable_observed_zero'))0L else 5L
  effect<-if(case=='applicable_zero_effect')0 else NA_real_
  x<-data.table(applicable=app,effect=effect,n_candidate=nc,n_reference=nr,n_candidate_measured=nc,n_reference_measured=nr,n_candidate_contributing=if(!is.na(effect))nc else 0L,n_reference_contributing=if(!is.na(effect))nr else 0L,n_candidate_qualifying=if(!is.na(effect))nc else 0L,n_reference_qualifying=if(!is.na(effect))nr else 0L,unit_level='SYNTHETIC_UNIT',applicability_reason=if(app)'WITHIN_FROZEN_SCOPE' else 'NOT_APPLICABLE_DATASET_SCOPE',status=if(app)'COVERAGE_INSUFFICIENT' else 'NOT_APPLICABLE_DATASET_SCOPE')
  a<-old$direction_summary(x);b<-new$direction_summary(x)
  other<-setdiff(names(a),cols);stopifnot(identical(a[other],b[other]))
  if(!app)stopifnot(all(is.na(unlist(b[cols])))) else stopifnot(identical(a[cols],b[cols]))
  rows[[case]]<-data.table(case=case,expected=if(app)'UNCHANGED_ALL_FIELDS' else 'ONLY_SIX_COUNTS_NA',other_fields_identical=TRUE,six_counts_NA=all(is.na(unlist(b[cols]))),passed=TRUE)
}
fwrite(rbindlist(rows),'results/HUMAN_CD8_BIOLOGY_01_v1/e2e_ir1_closeout01/tables/H2_pure_function_cases.csv',na='NA')
cat('H2 SUMMARY ONLY: 4 CASES PASSED; NO FULL CHAIN\n')
