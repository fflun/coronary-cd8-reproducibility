out <- 'reports/GSE190570与修订汇报独立复核_20261203_v1'
dir.create(out, recursive=TRUE, showWarnings=FALSE)
# Audit-only base-R synthetic check before loading the 40-row research summary.
stopifnot(abs(coef(lm(c(3,5,7,9) ~ c(1,2,3,4)))[2]-2)<1e-12)
writeLines(c(R.version.string,'base stats loaded; synthetic lm PASS; no original output modified'), file.path(out,'statistics_preflight.txt'))
d <- read.csv('results/CLINICAL_CAD_PBMC_CITESEQ_GSE190570_20261203_v1/tables/T2_Patient40_Clinical_Multimodal_Table.csv', check.names=FALSE)
original <- read.csv('results/CLINICAL_CAD_PBMC_CITESEQ_GSE190570_20261203_v1/tables/T3_PreSpecified_Clinical_Tests_All4Layers.csv', check.names=FALSE)
features <- c('EarlyRNA_CD127_minus_bg','EarlyRNA_CD127_CLR','EarlyRNA_CD127_pctPos','AllCD8_CD127_pctPos','pct_Surf_TSCM','pct_Surf_Early_CD95p','pct_Surf_Early_CD69pCD95p')
models <- c('High_CVD + factor(Plate_ID)','High_CVD + Age + factor(Plate_ID)','High_CVD + Age + Diabetes + factor(Plate_ID)','High_CVD + Age + Diabetes + Statin + factor(Plate_ID)')
res <- list()
for (scope in c('All40','Mixed24')) {
  ss <- if(scope=='All40') d else d[d$is_mixed_plate==1,]
  for (f in features) {
    s <- ss[is.finite(ss[[f]]),]
    for (rhs in models) {
      fit <- lm(as.formula(paste0('`',f,'` ~ ',rhs)),data=s)
      cf <- coef(summary(fit))['High_CVD',]
      ci <- confint(fit,'High_CVD',level=.95)
      res[[length(res)+1]] <- data.frame(scope,feature=f,model=rhs,n=nrow(s),rank=fit$rank,beta=cf[1],se=cf[2],p=cf[4],ci_lo=ci[1],ci_hi=ci[2])
    }
  }
}
rr <- do.call(rbind,res)
write.csv(rr,file.path(out,'independent_R_model_checks.csv'),row.names=FALSE)
checks <- list()
for (i in seq_len(nrow(original))) {
  f <- original$feature[i]
  for (scope in c('All40','Mixed24')) {
    ss <- if(scope=='All40') d else d[d$is_mixed_plate==1,]
    fit <- lm(as.formula(paste0('`',f,'` ~ High_CVD + Age + Diabetes + Statin + factor(Plate_ID)')),data=ss)
    cf <- coef(summary(fit))['High_CVD',]
    col <- if(scope=='All40') 'OLS_PlateFE_HighCVD_p' else 'Mixed24_PlateFE_p'
    checks[[length(checks)+1]] <- data.frame(feature=f,scope,p_R=cf[4],p_table=original[[col]][i],delta=cf[4]-original[[col]][i])
  }
}
write.csv(do.call(rbind,checks),file.path(out,'all_67_features_R_vs_T3.csv'),row.names=FALSE)
design <- aggregate(cbind(High_CVD,Diabetes,Statin)~Plate_ID,d,sum)
design$n <- as.vector(table(d$Plate_ID))[match(design$Plate_ID,names(table(d$Plate_ID)))]
write.csv(design,file.path(out,'patient_design_check.csv'),row.names=FALSE)
write.csv(d[,c('Pat_ID','Plate_ID','Group','Diabetes','Statin','Age','n_PureCD8','n_Surf_TSCM','n_Surf_Early_CD69pCD95p')],file.path(out,'patient_support_check.csv'),row.names=FALSE)
cat('Model checks complete. All numeric results in independent audit directory.\n')
print(rr[rr$scope=='Mixed24' & rr$feature %in% c('EarlyRNA_CD127_minus_bg','pct_Surf_TSCM'),],row.names=FALSE)
cat('Max table-vs-R p error: ',max(abs(do.call(rbind,checks)$delta),na.rm=TRUE),'\n')
cat('T3 Diabetes test nonmissing: ',sum(is.finite(original$DM_PlateFE_p)),'/',nrow(original),'\n')
