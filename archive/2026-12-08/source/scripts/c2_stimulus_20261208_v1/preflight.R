Sys.setlocale('LC_CTYPE','English_United States.utf8')
.libPaths(c('results/HUMAN_CD8_MYC_VALIDATION_01_v1/R-library',.libPaths()))
options(warn=1,mc.cores=1);Sys.setenv(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
suppressPackageStartupMessages({library(Matrix);library(edgeR);library(data.table);library(jsonlite)})
setDTthreads(1);set.seed(20261208)
run<-'results/C2_STIMULUS_REFERENCE_20261208_v1/run01'
stopifnot(!file.exists(file.path(run,'r_preflight.json')))
# Synthetic 25 patients x 8 cells each, 300 genes. No study object is read.
group<-rep(c(rep(0,5),rep(1,20)),each=8)
m<-matrix(rnbinom(300*200,mu=5,size=8),300,200,dimnames=list(paste0('G',1:300),paste0('c',1:200)))
m[1:30,group==1]<-m[1:30,group==1]*4L
pat<-rep(paste0('P',1:25),each=8)
pb<-sapply(unique(pat),function(p)rowSums(m[,pat==p,drop=FALSE]))
stopifnot(sum(pb)==sum(m))
md<-data.frame(sample_batch=colnames(pb),HF=c(rep(0,5),rep(1,20)),protein=rnorm(25))
d<-DGEList(pb);keep<-filterByExpr(d,group=md$HF);d<-calcNormFactors(d[keep,,keep.lib.sizes=FALSE])
design<-model.matrix(~HF,md);d<-estimateDisp(d,design);fit<-glmQLFit(d,design)
de<-glmQLFTest(fit,coef=2)$table
stopifnot(median(de$logFC[1:30])>1.5,all(is.finite(de$F)))
design2<-model.matrix(~HF+protein,md);d2<-estimateDisp(d,design2);fit2<-glmQLFit(d2,design2);t2<-glmQLFTest(fit2,coef=3)$table
stopifnot(all(is.finite(t2$PValue)))
fwrite(data.frame(gene=rownames(de),rank=sign(de$logFC)*sqrt(de$F)),file.path(run,'synthetic_rank.csv'))
fwrite(data.frame(gene=rownames(d),cpm(d,log=TRUE,prior.count=2)),file.path(run,'synthetic_logcpm.csv'))
write_json(list(status='PASS',real_research_data_read=FALSE,checks=c('patient count aggregation','edgeR filterByExpr/TMM/dispersion/QLF','continuous covariate adjusted for group','logCPM/export'),versions=sapply(c('Matrix','edgeR','limma','data.table','jsonlite'),function(p)as.character(packageVersion(p))),locale=Sys.getlocale(),R=R.version.string),file.path(run,'r_preflight.json'),pretty=TRUE,auto_unbox=TRUE)
capture.output(sessionInfo(),file=file.path(run,'R_sessionInfo.txt'));cat('SYNTHETIC R CHAIN PASS\n')
