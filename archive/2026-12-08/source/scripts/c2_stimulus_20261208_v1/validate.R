Sys.setlocale('LC_CTYPE','English_United States.utf8')
.libPaths(c('results/HUMAN_CD8_MYC_VALIDATION_01_v1/R-library',.libPaths()))
library(jsonlite)
tab <- 'results/tables/C2_STIMULUS_REFERENCE_20261208_v1'
run <- 'results/C2_STIMULUS_REFERENCE_20261208_v1/run01'
rd <- function(n) read.csv(file.path(tab,n),check.names=FALSE,fileEncoding='UTF-8-BOM')
p <- rd('T13_patient_scores_and_protein.csv')
groups <- rd('T15_patient_HF_score_comparison.csv')
assoc <- rd('T14_patient_CD127_stimulus_associations.csv')
adj <- rd('T16_protein_HF_adjusted_explanatory.csv')
checks <- list()
add <- function(name,a,b,tol=1e-9) {
  delta <- max(abs(a-b));stopifnot(is.finite(delta),delta<tol)
  checks[[length(checks)+1]] <<- data.frame(check=name,max_error=delta)
}
stopifnot(nrow(p)==25,!anyDuplicated(p$sample_batch),sum(p$HF==0)==5,sum(p$HF==1)==20)
for (cy in groups$cytokine) {
  y <- p[[paste0('z_',cy)]]; g <- groups[groups$cytokine==cy,]
  tt <- t.test(y[p$HF==1],y[p$HF==0],var.equal=FALSE)
  add(paste(cy,'Welch and CI'),c(unname(diff(rev(tt$estimate))),tt$conf.int,tt$p.value),c(g$delta_SD,g$ci_low,g$ci_high,g$p))
  for (v in unique(assoc$predictor)) {
    rr <- cor.test(p[[v]],y,method='spearman',exact=FALSE)
    a <- assoc[assoc$cytokine==cy & assoc$predictor==v,]
    add(paste(cy,v,'Spearman'),c(unname(rr$estimate),rr$p.value),c(a$rho,a$p))
  }
  # Independent base-R HC3 sandwich for the explanatory coefficient.
  X <- cbind(1,as.numeric(scale(p$C2_CD127_mean)),p$HF)
  beta <- solve(crossprod(X),crossprod(X,y));e <- drop(y-X%*%beta)
  bread <- solve(crossprod(X));h <- rowSums((X%*%bread)*X)
  V <- bread%*%crossprod(X,X*as.numeric(e^2/(1-h)^2))%*%bread
  se <- sqrt(V[2,2]);df <- nrow(X)-ncol(X);ci <- beta[2]+c(-1,1)*qt(.975,df)*se
  av <- adj[adj$cytokine==cy,]
  add(paste(cy,'HC3'),c(beta[2],ci,2*pt(-abs(beta[2]/se),df)),c(av$beta,av$ci_low,av$ci_high,av$p))
}
add('Group BH5',p.adjust(groups$p,'BH'),groups$q_BH5)
for (v in unique(assoc$predictor)) {
  aa <- assoc[assoc$predictor==v,];add(paste(v,'BH5'),p.adjust(aa$p,'BH'),aa$q_BH5)
}
pb <- read.csv(gzfile(file.path(tab,'T02_C2_pseudobulk_counts_all26.csv.gz')),check.names=FALSE)
cnt <- as.matrix(pb[,-1]);m <- rd('T06_all26_input_accounting.csv')
stopifnot(all(cnt>=0),all(cnt==round(cnt)),nrow(cnt)==14275,ncol(cnt)==26,sum(cnt)==12935846)
add('Exported count library parity',colSums(cnt)[m$sample_batch],m$C2_pseudobulk_library)
add('Frozen C2 membership counts',m$pure_C2_cells,m$aggregated_C2_cells)
u <- rd('T03_expressed_gene_universe.csv');stopifnot(sum(u$kept_for_model)==4993)
for (model in c('HF_vs_Donor','CD127_continuous','CD127_HF_adjusted')) {
  d <- rd(paste0('T07_edgeR_',model,'.csv'))
  stopifnot(nrow(d)==4993,setequal(d$gene,u$gene[u$kept_for_model]))
  add(paste(model,'direction ranking'),sign(d$logFC)*sqrt(d$F),d$rank)
  add(paste(model,'gene BH'),p.adjust(d$PValue,'BH'),d$FDR)
}
check_table <- do.call(rbind,checks)
write.csv(check_table,file.path(tab,'T23_independent_baseR_numeric_checks.csv'),row.names=FALSE)
write_json(list(status='PASS',checks=nrow(check_table),max_absolute_error=max(check_table$max_error),
  scope='Independent base R patient tests, HC3 estimates, BH, count-library parity and ranking integrity; not an independent reimplementation of GSEA'),
  file.path(run,'independent_numeric_QA.json'),pretty=TRUE,auto_unbox=TRUE)
cat('PASS',nrow(check_table),'checks; max error',max(check_table$max_error),'\n')
