from pathlib import Path
from g314596_adt_control import W
src=(W/'code/old_adt02_summarize.R').read_text(encoding='utf-8')
s=src.replace("run<-file.path(root,'results/HUMAN_CD8_ADT_CAI_02_v1')","run<-normalizePath(commandArgs(TRUE)[1]);scope<-commandArgs(TRUE)[2]")
s=s.replace("td<-file.path(run,'tables');fd<-file.path(run,'figures')","td<-file.path(run,'tables',scope);dir.create(td,recursive=TRUE,showWarnings=FALSE);fd<-file.path(run,'figures')")
s=s.replace("stopifnot(nrow(cells)==1326,!anyDuplicated(cells$cell_key))","stopifnot(nrow(cells)==13330,!anyDuplicated(cells$cell_key));if(scope=='cluster6')cells<-cells[cells$frozen_naive_Tcm_like_annotation%in%TRUE,];stopifnot(nrow(cells)==if(scope=='cluster6')1435 else 13330);cfg$expected<-as.integer(table(factor(cells$patient,levels=cfg$patients)))")
s=s.replace("features<-c(paste0('ADT_CLR_',names(cfg$core_ADT)),paste0('RNA_log_',names(cfg$core_ADT)),names(cfg$old_programs),paste0('D_',names(cfg$discovery_programs)))","features<-c(paste0('ADT_CLR_',names(cfg$core_ADT)),paste0('RNA_log_',names(cfg$core_ADT)),names(cfg$old_programs),paste0('D_',names(cfg$discovery_programs)),paste0('frozen_',c('memory','terminal','S','effector','cytotoxic')))")
s=s.replace('matrix(NA_real_,6,length(lev)','matrix(NA_real_,length(cfg$patients),length(lev)')
s=s.replace('n_patients_total=6','n_patients_total=length(cfg$patients)')
s=s.replace("file.path(run,'summary_complete.json')","file.path(td,'summary_complete.json')")
# Reference thresholds are shared; operational upper fallback/relative quantiles
s=s.replace('cells$frozen_naive_Tcm_like_annotation%in%TRUE',"tolower(as.character(cells$frozen_naive_Tcm_like_annotation))=='true'")
# must also remain fitted on full frozen CD8, not be re-estimated within cluster6.
s=s.replace("d<-cells[cells$patient==p,];x<-d$ADT_CLR_PD1;y<-d$ADT_CLR_CD127","d<-cells[cells$patient==p,];x<-d$ADT_CLR_PD1;y<-d$ADT_CLR_CD127;full<-read.csv(gzfile(file.path(run,'patients',p,'cell_values_scores.csv.gz')));fullx<-full$ADT_CLR_PD1;fully<-full$ADT_CLR_CD127")
s=s.replace('quantile(x,1/3,type=7)','quantile(fullx,1/3,type=7)').replace('quantile(x,2/3,type=7)','quantile(fullx,2/3,type=7)').replace('yg<-median(y)','yg<-median(fully)').replace('any(x>low)','any(fullx>low)').replace('median(x[x>low])','median(fullx[fullx>low])')
(W/'code/adt_summary.R').write_text(s,encoding='utf-8')
print('ADAPTED_SUMMARY: two scopes; 26 patients; frozen-score features; gates shared across scopes; methods unchanged')
