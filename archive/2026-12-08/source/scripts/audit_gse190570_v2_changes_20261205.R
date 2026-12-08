out <- 'reports/GSE190570修复前后核对_20261205_v1'
dir.create(out,recursive=TRUE,showWarnings=FALSE)
stopifnot(abs(coef(lm(c(3,5,7,9)~c(1,2,3,4)))[2]-2)<1e-12)
# Synthetic assay orientation check: Seurat object = features x cells.
x <- matrix(c(0,1,100,4,10,2,3,40,5,10,0,2), nrow=3)
clrfun <- function(z) log1p(z/exp(sum(log1p(z[z>0]))/length(z)))
seurat_margin1 <- t(apply(x,1,clrfun))
seurat_margin2 <- apply(x,2,clrfun)
python_cells_by_features <- t(x)
v2 <- log1p(sweep(python_cells_by_features,2,exp(colMeans(log1p(python_cells_by_features))),'/'))
orient <- data.frame(comparison=c('v2 versus Seurat margin1','v2 versus Seurat margin2'),max_abs_error=c(max(abs(t(v2)-seurat_margin1)),max(abs(t(v2)-seurat_margin2))))
write.csv(orient,file.path(out,'synthetic_CLR_orientation_check.csv'),row.names=FALSE)
writeLines(c(R.version.string,'base stats synthetic regression PASS; no scientific inputs yet'),file.path(out,'preflight.txt'))
base <- 'results/CLINICAL_CAD_PBMC_CITESEQ_GSE190570_20261205_v2/tables'
d <- read.csv(file.path(base,'T2_Patient40_Unified_Clinical_Table_v2.csv'),check.names=FALSE)
t3 <- read.csv(file.path(base,'T3_AllNestedModels_ExactPerm_And_DM_Audit_v2.csv'),check.names=FALSE)
res <- list()
for(i in seq_len(nrow(t3))) {
  f <- t3$feature[i]
  specs <- list(
    M1_GrpPlate=list(scope='mixed',target='High_CVD',rhs='High_CVD + factor(Plate_ID)'),
    M2_GrpPlateAge=list(scope='mixed',target='High_CVD',rhs='High_CVD + Age + factor(Plate_ID)'),
    M3_GrpPlateAgeDM=list(scope='mixed',target='High_CVD',rhs='High_CVD + Age + Diabetes + factor(Plate_ID)'),
    M4_Mix24Full=list(scope='mixed',target='High_CVD',rhs='High_CVD + Age + Diabetes + Statin + factor(Plate_ID)'),
    M5_All40Full=list(scope='all',target='High_CVD',rhs='High_CVD + Age + Diabetes + Statin + factor(Plate_ID)'),
    DM_NoPlate_AdjAgeCVD=list(scope='all',target='Diabetes',rhs='Diabetes + Age + High_CVD'),
    DM_PlateFE_1ptLeverage=list(scope='all',target='Diabetes',rhs='Diabetes + Age + factor(Plate_ID)'))
  for(nm in names(specs)) {
    sp <- specs[[nm]]; ss <- if(sp$scope=='mixed') d[d$is_mixed_plate==1,] else d
    fit <- lm(as.formula(paste0('`',f,'` ~ ',sp$rhs)),data=ss)
    cf <- coef(summary(fit))[sp$target,]; ci<-confint(fit,sp$target)
    res[[length(res)+1]] <- data.frame(feature=f,model=nm,n=nobs(fit),beta=cf[1],se=cf[2],ci_lo=ci[1],ci_hi=ci[2],p_R=cf[4],p_saved=t3[[paste0(nm,'_p')]][i])
  }
}
r<-do.call(rbind,res);r$p_abs_error<-abs(r$p_R-r$p_saved)
write.csv(r,file.path(out,'independent_217_model_checks.csv'),row.names=FALSE)
cat('Max p error',max(r$p_abs_error),'\n')
print(orient,row.names=FALSE)
print(r[r$feature %in% c('EarlyRNA_CD127_CLR','pct_Surf_TSCM_like','pct_Blood_3Prot_Cand') & r$model %in% c('M1_GrpPlate','M4_Mix24Full'),],row.names=FALSE)
