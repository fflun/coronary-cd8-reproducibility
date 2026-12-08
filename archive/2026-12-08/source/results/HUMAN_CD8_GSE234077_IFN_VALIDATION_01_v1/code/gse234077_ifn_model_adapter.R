# Minimal adapter around unchanged project paired_core.R and Cai runGSEA.
# This entry point runs synthetic preflight only. Real-data call requires an
# author/entry/reference/patient freeze; it is deliberately absent while waiting.
args<-commandArgs(TRUE)
Sys.setlocale('LC_CTYPE','English_United States.utf8')
root<-normalizePath(args[1]);options(stringsAsFactors=FALSE,warn=1)
.libPaths(c(file.path(dirname(root),'HUMAN_CD8_MYC_VALIDATION_01_v1/R-library'),
            'C:/Users/CYZ20/AppData/Local/R/win-library/4.6',.libPaths()))
suppressPackageStartupMessages({library(edgeR);library(limma);library(statmod);library(fgsea);library(BiocParallel);library(jsonlite)})
cfg<-fromJSON(file.path(root,'inputs/EXECUTION_CONFIG.json'))
vers<-sapply(names(cfg$versions),function(p)as.character(packageVersion(p)))
stopifnot(all(vers==unlist(cfg$versions)),all(Sys.getenv(c('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'))=='1'))
source(file.path(root,'code/paired_core.R'));source(file.path(root,'code/cai_runGSEA_adapted.R'))
full_statistics<-function(pb,ds,definition_ids,symbols,sets,configuration,synthetic=FALSE){
 if(!synthetic){
  stopifnot(isTRUE(configuration$scientific_execution_enabled),isTRUE(configuration$freeze_complete),isTRUE(configuration$author_QC_lock),isTRUE(configuration$reference_label_lock),isTRUE(configuration$rule_scope_lock))
  stopifnot(!is.null(configuration$primary_eligible_patients),setequal(unique(ds$patient_unit),configuration$primary_eligible_patients))
 }
 stopifnot(!anyDuplicated(rownames(pb)),!anyDuplicated(ds$library),identical(colnames(pb),ds$library),all(is.finite(pb)),all(pb>=0 & pb==round(pb)),all(table(ds$patient_unit,ds$arm)==1),all(ds$n_cells[ds$arm=='candidate']>=5),all(ds$n_cells[ds$arm=='reference']>=10),length(unique(ds$patient_unit))>=6)
 mask<-filterByExpr(DGEList(pb),group=ds$arm,min.count=10,min.total.count=15,large.n=10,min.prop=.7)
 z<-fit_base(pb,ds,mask);fit<-qlfit(z);test<-glmQLFTest(fit,coef='candidate_statuscandidate')
 tab<-test$table;tab$feature_id<-rownames(tab);tab$symbol<-unname(symbols[tab$feature_id]);tab$definition25<-tab$feature_id%in%definition_ids
 use<-!tab$definition25;stopifnot(!anyNA(tab$symbol[use]),!anyDuplicated(tab$symbol[use]))
 tab$q_BH_full_nondefinition<-NA_real_;tab$q_BH_full_nondefinition[use]<-p.adjust(tab$PValue[use],'BH')
 rank<-tab[use,];rank<-rank[order(-rank$logFC,rank$feature_id,method='radix'),]
 v<-setNames(rank$logFC,rank$symbol);set.seed(configuration$seed);g<-as.data.frame(runGSEA(v,sets,NULL,FALSE))
 coverage<-vapply(sets,function(s)sum(s%in%names(v)),integer(1));eligible<-coverage>=5&coverage<=500
 all<-data.frame(pathway=names(sets),whole_set_n=lengths(sets),size=coverage,eligible=eligible)
 ix<-match(all$pathway,g$pathway);for(k in c('ES','NES','pval'))all[[k]]<-g[[k]][ix]
 all$q_BH_all41<-NA_real_;i<-eligible&is.finite(all$pval);all$q_BH_all41[i]<-p.adjust(all$pval[i],'BH')
 all$leading_edge<-vapply(all$pathway,function(p){j<-match(p,g$pathway);if(is.na(j))'' else paste(g$leadingEdge[[j]],collapse=';')},character(1))
 all$planned_n<-length(sets);all$tested_n<-sum(i)
 lc<-cpm(z$y,log=TRUE,prior.count=2)
 delta<-sapply(unique(ds$patient_unit),function(p)lc[,ds$patient_unit==p&ds$arm=='candidate']-lc[,ds$patient_unit==p&ds$arm=='reference'])
 list(model=list(fit=fit,test=test,y=z$y,mask=mask,ds=ds,design=z$design,definition_ids=definition_ids,versions=vers),all_features=tab,rank=rank,programs=all,logCPM=lc,patient_deltas=delta)
}
if(length(args)<2||args[2]!='--preflight')stop('Only --preflight is dispatched. Author final metadata/reference lock is unresolved; no real-data entrypoint is enabled.')
pass<-file.path(root,'preflight/R_MODEL_PASS.json');stopifnot(!file.exists(pass))
# No reading of any real counts/object. The 6-patient design tests the planned boundary.
set.seed(20261019);ds<-data.frame(library=paste0('toyL',1:12),patient_unit=rep(paste0('toyP',1:6),each=2),arm=rep(c('reference','candidate'),6),n_cells=rep(c(10,5),6))
pb<-matrix(rnbinom(1800*12,mu=100,size=10),1800,12,dimnames=list(paste0('toyG',1:1800),ds$library));pb[1:20,ds$arm=='candidate']<-pb[1:20,ds$arm=='candidate']*4
sets<-list(toy_up=rownames(pb)[1:20],toy_middle=rownames(pb)[100:120],toy_undercoverage=rownames(pb)[101:104])
res<-full_statistics(pb,ds,rownames(pb)[1800],setNames(rownames(pb),rownames(pb)),sets,cfg,synthetic=TRUE)
stopifnot(ncol(res$model$design)==7,nrow(res$model$design)-ncol(res$model$design)==5,res$all_features$logFC[1]>0,!('toyG1800'%in%res$rank$feature_id),ncol(res$patient_deltas)==6,res$programs$NES[res$programs$pathway=='toy_up']>0,is.na(res$programs$pval[res$programs$pathway=='toy_undercoverage']))
# Guard tests stop before any additional fit.
stopifnot(inherits(try(full_statistics(pb,ds,character(),setNames(rownames(pb),rownames(pb)),sets,cfg),silent=TRUE),'try-error'))
stopifnot(inherits(try(full_statistics(pb[,1:10],ds[1:10,],character(),setNames(rownames(pb),rownames(pb)),sets,cfg,synthetic=TRUE),silent=TRUE),'try-error'))
capture.output(sessionInfo(),file=file.path(root,'preflight/sessionInfo_R.txt'))
write_json(list(status='PASS',synthetic_DE_calls=1,synthetic_GSEA_calls=1,real_research_matrix_reads=0,real_models=0,versions=as.list(vers),package_paths=lapply(names(vers),find.package),R=R.version.string,checks=c('6_patient_rank7_df5','positive_candidate_coef','definition_retained_fit_removed_rank','Cai_GSEA_interface','undercoverage_NA','6_patient_delta_export','real_author_gate_closed','5_patients_rejected_before_fit'),configured_resources=list(workers=1,threads=1),real_scientific_readiness='WAITING_AUTHOR_METADATA'),pass,pretty=TRUE,auto_unbox=TRUE)
cat('R_MODEL_SYNTHETIC_PASS\n')
