args<-commandArgs(TRUE);setwd(args[1]);suppressPackageStartupMessages({library(data.table);library(jsonlite)})
t<-'../../../results/tables/GSE309462_C2_STAGE_B_20261208_v1';tests<-list()
check<-function(n,v){stopifnot(v);tests[[n]]<<-TRUE}
d<-as.data.table(read.csv(gzfile(file.path(t,'T03_all3999_blind_predictions_and_markers.csv.gz')),check.names=FALSE));d[,high_confidence:=high_confidence%in%c(TRUE,'True','TRUE')];check('3999_unique',nrow(d)==3999&&!anyDuplicated(d$cell_key));check('12_patients',uniqueN(d$patient)==12)
check('score_bounds',all(d$cd8_prediction.score.max>=0 & d$cd8_prediction.score.max<=1+1e-8))
check('primary_score_rule',identical(d$high_confidence,d$cd8_prediction.score.max>=.5))
sm<-fread(file.path(t,'T05_patient_state_counts_scores_depth_coverage.csv'));el<-fread(file.path(t,'T06_blind_8_10_eligibility.csv'))
for(cn in c('C2_only_eligible','paired_eligible'))el[,(cn):=get(cn)%in%c(TRUE,'True','TRUE')]
for(i in seq_len(nrow(sm))){r<-sm[i];z<-d[patient==r$patient & cd8_predicted.id==r$state];if(r$mode=='primary_score_ge0.5')z<-z[high_confidence==TRUE];check(paste0('count_',i),nrow(z)==r$n);check(paste0('UMI_',i),sum(z$RNA_UMI_original)==r$total_UMI)}
for(i in seq_len(nrow(el))){r<-el[i];check(paste0('C2_eligible_',i),r$C2_only_eligible==(r$C2_n>=r$minimum_cells));check(paste0('paired_eligible_',i),r$paired_eligible==(r$C2_n>=r$minimum_cells && r$GZMK_n>=r$minimum_cells))}
md<-fread('inputs/reference_labels.csv');f<-as.data.table(read.csv(gzfile('../../../results/tables/LUO_DISCOVERY_REFINEMENT_v1/M1_pure_cells_6state_DPT_and_FACS.csv.gz'),check.names=FALSE))
check('15973_pure_set',setequal(md[pure_cd8==TRUE]$barcode,f$barcode));check('2153_C2_exact_set',setequal(md[label=='C2']$barcode,f[grepl('^C2[ab]',refined_6state)]$barcode));check('reference_45820',nrow(md)==45820)
lock<-fromJSON('threshold_lock.json');gr<-fread(file.path(t,'T13_group_coverage_counts.csv'));pq<-fread(file.path(t,'T12_locked_patient_eligibility_with_groups.csv'))
for(cn in c('C2_only_eligible','paired_eligible'))pq[,(cn):=get(cn)%in%c(TRUE,'True','TRUE')]
for(i in seq_len(nrow(gr))){r<-gr[i];z<-pq[group==r$group];check(paste0('group_C2_',i),sum(z$C2_only_eligible)==r$C2_only_eligible_n);check(paste0('group_pair_',i),sum(z$paired_eligible)==r$paired_eligible_n)}
write_json(list(pass=TRUE,checks=length(tests),tests=tests,stage_C_started=FALSE),'independent_R_verification.json',auto_unbox=TRUE,pretty=TRUE);cat('INDEPENDENT BASE R / DATA.TABLE CHECKS PASS',length(tests),'\n')
