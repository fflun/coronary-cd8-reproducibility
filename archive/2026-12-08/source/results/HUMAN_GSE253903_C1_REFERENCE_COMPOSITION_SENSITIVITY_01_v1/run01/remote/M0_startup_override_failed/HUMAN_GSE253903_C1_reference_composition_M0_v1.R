options(warn=1)
root<-commandArgs(TRUE)[[1]]
pkgs<-c('Seurat','SeuratObject','Matrix','edgeR','limma','statmod','jsonlite','digest','parallel','ggplot2')
stopifnot(all(vapply(pkgs,requireNamespace,logical(1),quietly=TRUE)))
cfg<-jsonlite::fromJSON(file.path(root,'inputs.json'))
for(suffix in c('C1_reference_composition_M0_v1.R','C1_reference_composition_analysis_v1.R')){
 z<-cfg$scientific_inputs;ix<-endsWith(z$path,suffix);stopifnot(sum(ix)==1)
 invisible(parse(file.path(root,'inputs',z$staged_name[ix])))
}
versions<-data.frame(package=c('R',pkgs),version=c(as.character(getRversion()),vapply(pkgs,function(p)as.character(packageVersion(p)),character(1))))
write.csv(versions,'software_versions.csv',row.names=FALSE)
for(p in names(cfg$software_expected))stopifnot(versions$version[match(p,versions$package)]==cfg$software_expected[[p]])
stopifnot(all(Sys.getenv(c('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'))=='1'))
capture.output(sessionInfo(),file='sessionInfo.txt')
set.seed(20260921)
ds<-expand.grid(candidate_status=c('Reference','Candidate'),patient_unit_id=paste0('synthetic_',1:6))
ds$candidate_status<-factor(ds$candidate_status,levels=c('Reference','Candidate'));ds$patient_unit_id<-factor(ds$patient_unit_id)
mm<-model.matrix(~patient_unit_id+candidate_status,ds)
mu<-matrix(rep(runif(864,20,150),12),864);mu[1:20,ds$candidate_status=='Candidate']<-mu[1:20,ds$candidate_status=='Candidate']*4
mat<-matrix(rnbinom(length(mu),mu=mu,size=20),864)
y<-edgeR::calcNormFactors(edgeR::DGEList(mat),method='TMM')
tp<-limma::chooseLowessSpan(864*sqrt(5),small.n=20,min.span=.02)
stopifnot(qr(mm)$rank==7,nrow(mm)-qr(mm)$rank==5,abs(tp-.23358454604859899)<1e-12)
fit<-edgeR::glmQLFit(y,mm,dispersion=NULL,robust=TRUE,legacy=FALSE,abundance.trend=TRUE,winsor.tail.p=c(.05,.1),top.proportion=tp)
res<-edgeR::glmQLFTest(fit,coef='candidate_statusCandidate')$table
stopifnot(all(is.finite(res$PValue)),all(is.finite(res$logFC)),median(res[1:20,'logFC'])>1)
ds2<-ds;ds2$candidate_status<-factor(ifelse(ds$candidate_status=='Candidate','Reference','Candidate'),levels=c('Reference','Candidate'))
fit2<-edgeR::glmQLFit(y,model.matrix(~patient_unit_id+candidate_status,ds2),dispersion=NULL,robust=TRUE,legacy=FALSE,abundance.trend=TRUE,winsor.tail.p=c(.05,.1),top.proportion=tp)
res2<-edgeR::glmQLFTest(fit2,coef='candidate_statusCandidate')$table
stopifnot(max(abs(res$logFC+res2$logFC))<1e-6)
# Inclusive min/max and technical NA behavior are tested on synthetic vectors.
inside<-function(a,b) is.finite(a)&a>=min(b)&a<=max(b)
stopifnot(identical(inside(c(0,1,2,3,NA),c(1,2)),c(FALSE,TRUE,TRUE,FALSE,FALSE)))
stopifnot(length(p.adjust(c(.01,.3),n=853))==2)
workers<-parallel::mclapply(1:cfg$available_workers,function(i)Sys.getpid(),mc.cores=cfg$available_workers,mc.set.seed=FALSE)
stopifnot(length(unique(unlist(workers)))==cfg$available_workers)
jsonlite::write_json(list(status='ACTUAL_ENVIRONMENT_PASS',time=as.character(Sys.time()),versions=versions,real_RDS_read=FALSE,synthetic_libraries=12,synthetic_rank=7,synthetic_residual_df=5,top_proportion=tp,sign_reversal_max_error=max(abs(res$logFC+res2$logFC)),workers=cfg$available_workers,threads_per_worker=1), 'receipt.json',pretty=TRUE,auto_unbox=TRUE)
cat('ACTUAL_ENVIRONMENT_PASS\n')
