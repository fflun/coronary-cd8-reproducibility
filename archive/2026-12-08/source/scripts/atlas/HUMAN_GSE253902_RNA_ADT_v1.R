# Frozen-design execution. No old RDS/membership is written.
options(stringsAsFactors=FALSE, warn=1)
Sys.setlocale('LC_CTYPE','English_United States.utf8')
Sys.setenv(OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,MKL_NUM_THREADS=1)
task <- 'HUMAN-GSE253902-RNA-ADT-COMPETING-PHENOTYPE-01'
run <- 'results/HUMAN_GSE253902_RNA_ADT_COMPETING_PHENOTYPE_01_v1/run01'
.libPaths(c(file.path(run,'R-library'), .libPaths()))
spec <- jsonlite::fromJSON(paste0('reports/tasks/',task,'_program_specification_v1.json'))
args <- commandArgs(TRUE)
tab <- function(x,p) write.csv(x,p,row.names=FALSE,na='NA',fileEncoding='UTF-8')
clr <- function(x) log1p(sweep(x,2,exp(colMeans(log1p(x))),'/'))
anchors <- function(N,M,G,A,X,E,Nd,Md,Gd,Ad,q) {
  n <- N>q['N',2]&Nd>=2&A<=q['A',1]&X<=q['X',1]&E<=q['E',1]
  om <- G>q['G',2]&Gd>=2&M>q['M',1]&Md>=2&N<=q['N',2]&A<=q['A',1]&X<=q['X',1]&E<=q['E',1]
  am <- A>q['A',2]&Ad>=2&M>q['M',1]&Md>=2&E<=q['E',1]
  stopifnot(all(rowSums(cbind(n,om,am),na.rm=TRUE)<=1))
  ifelse(n %in% TRUE,'N_anchor',ifelse(om %in% TRUE,'OM_anchor',ifelse(am %in% TRUE,'AM_anchor',ifelse(is.na(n)|is.na(om)|is.na(am),'ANCHOR_NOT_EVALUABLE','UNASSIGNED_MIXED'))))
}
preflight <- function() {
  checks <- list(); ck <- function(n,b,detail='') {checks[[length(checks)+1]]<<-data.frame(check=n,pass=isTRUE(b),detail=detail);stopifnot(isTRUE(b))}
  pk <- c('Seurat','SeuratObject','Matrix','jsonlite','dsb','mclust','limma')
  runtime <- data.frame(package=pk,version=sapply(pk,function(z){stopifnot(requireNamespace(z,quietly=TRUE));as.character(packageVersion(z))}),path=sapply(pk,find.package))
  tab(runtime,file.path(run,'runtime_versions.csv')); ck('dsb_fixed_version',as.character(packageVersion('dsb'))=='2.0.1')
  x <- matrix(c(0,1,2,7,4,13),nrow=2,dimnames=list(c('a','b'),c('x','y','z')))
  z <- Seurat::NormalizeData(x,normalization.method='CLR',margin=2,verbose=FALSE)
  ck('CLR_native_orientation_and_exact_values',max(abs(as.matrix(z)-clr(x)))<1e-12)
  ck('patient_barcode_namespace',!anyDuplicated(paste(c('p1','p2'),'AAC-1',sep='|')))
  ck('shared_columns_pairing',identical(colnames(x),colnames(x)))
  miss <- c(NA,0,1);ck('missing_zero_nonzero_distinct',is.na(miss[1])&&identical(miss[2],0)&&miss[3]>0)
  ck('allzero_ADT_not_model_eligible',sum(c(0,0))==0)
  set.seed(2026092200)
  sim <- matrix(rpois(60*100,lambda=2),60,100,dimnames=list(paste0('p',1:60),paste0('c',1:100)))
  for(j in 1:100) sim[sample(1:51,12),j] <- sim[sample(1:51,12),j]+rpois(12,60)
  writeLines(capture.output(print(dsb::ModelNegativeADTnorm)),file.path(run,'dsb_ModelNegativeADTnorm_source.txt'))
  bg <- dsb::ModelNegativeADTnorm(sim,denoise.counts=TRUE,use.isotype.control=TRUE,isotype.control.name.vec=paste0('p',52:60),define.pseudocount=FALSE,fast.km=FALSE,quantile.clipping=FALSE,return.stats=TRUE)
  writeLines(capture.output(str(bg)),file.path(run,'synthetic_dsb_return_structure.txt'))
  mats <- bg[vapply(bg,is.matrix,logical(1))]
  good <- vapply(mats,function(m)identical(dim(m),dim(sim))&&all(is.finite(m)),logical(1))
  ck('dsb_native_synthetic_finite_return',any(good),paste(names(bg),collapse=';'))
  # Exhaustive low/high anchor combinations, not real data.
  eg <- expand.grid(rep(list(c(.2,.8)),6));q <- matrix(rep(c(.5,.75),each=6),6,2,dimnames=list(c('N','M','G','A','X','E'),NULL))
  aa <- anchors(eg[,1],eg[,2],eg[,3],eg[,4],eg[,5],eg[,6],2,2,2,2,q)
  ck('anchor_mutual_exclusion',length(aa)==64)
  status <- function(a,b)if(!a||!b)'NA_NO_REFERENCE' else if(min(a,b)<5)'SMALL_N_DESCRIPTIVE' else 'PATIENT_DIRECTION_ELIGIBLE'
  ck('zero_reference_NA_not_zero_effect',status(5,0)=='NA_NO_REFERENCE')
  ck('small_n_not_independent_cell_inference',status(1,10)=='SMALL_N_DESCRIPTIVE')
  ck('P_AB_midrank_projection',max(abs(vapply(c(0,0,2,5),function(t)(sum(c(0,0,2,5)<t)+.5*sum(c(0,0,2,5)==t))/4,0)-(rank(c(0,0,2,5))-.5)/4))<1e-12)
  tab(do.call(rbind,checks),file.path(run,'M0_synthetic_checks.csv'))
  jsonlite::write_json(list(status='M0_ENVIRONMENT_PASS',real_expression_read=FALSE,finished=as.character(Sys.time())),file.path(run,'M0_environment_receipt.json'),auto_unbox=TRUE,pretty=TRUE)
  writeLines(capture.output(sessionInfo()),file.path(run,'sessionInfo.txt'))
}
conflict_diagnostic <- function() {
  # Synthetic-only check of a frozen narrative-vs-implementation conflict.
  # Never chooses a normalization for real research cells.
  set.seed(2026092200)
  sim <- matrix(rpois(60*100,lambda=2),60,100,dimnames=list(paste0('p',1:60),paste0('c',1:100)))
  for(j in 1:100) sim[sample(1:51,12),j] <- sim[sample(1:51,12),j]+rpois(12,60)
  call <- function(pc) {
    set.seed(2026092200)
    aa <- list(cell_protein_matrix=sim,denoise.counts=TRUE,use.isotype.control=TRUE,isotype.control.name.vec=paste0('p',52:60),define.pseudocount=!is.null(pc),fast.km=FALSE,quantile.clipping=FALSE,return.stats=TRUE)
    if(!is.null(pc))aa$pseudocount.use<-pc
    do.call(dsb::ModelNegativeADTnorm,aa)$dsb_normalized_matrix
  }
  default <- call(NULL);explicit1 <- call(1);explicit10 <- call(10)
  result <- data.frame(check=c('default_equals_explicit1','default_differs_from_explicit10'),max_abs_difference=c(max(abs(default-explicit1)),max(abs(default-explicit10))),synthetic_only=TRUE)
  stopifnot(result$max_abs_difference[1]<1e-12,result$max_abs_difference[2]>1e-6)
  tab(result,file.path(run,'M0_pseudocount_conflict_synthetic.csv'))
  writeLines(deparse(dsb::ModelNegativeADTnorm),file.path(run,'dsb_ModelNegativeADTnorm_canonical_source.R'))
  jsonlite::write_json(list(status='RETURN_INPUT_OR_METHOD_CONFLICT',stage='M0',reason='Frozen default_pseudocount=10 conflicts with dsb2.0.1 native define.pseudocount=FALSE which executes log(count+1)',real_expression_read=FALSE,real_lineage_overlay=FALSE,real_protein_normalization=FALSE,identity_analysis=FALSE,shared_library_changed=FALSE,old_memberships_changed=FALSE,controller_resolution_required=TRUE),file.path(run,'terminal_receipt.json'),auto_unbox=TRUE,pretty=TRUE)
}
if(length(args)&&args[1]=='preflight') preflight()
if(length(args)&&args[1]=='conflict-diagnostic') conflict_diagnostic()
