args<-commandArgs(TRUE);stopifnot(length(args)==2,args[1]%in%c('preflight','execute'))
mode<-args[1];root<-normalizePath(args[2],mustWork=TRUE)
w<-file.path(root,'results/HUMAN_CD8_RNA_IFN_SIXSET_01_v1')
Sys.setenv(OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,MKL_NUM_THREADS=1)
invisible(Sys.setlocale('LC_CTYPE','English_United States.utf8'))
.libPaths(c(file.path(root,'results/HUMAN_CD8_MYC_VALIDATION_01_v1/R-library'),
            'C:/Users/CYZ20/AppData/Local/R/win-library/4.6',.libPaths()))
suppressPackageStartupMessages({library(fgsea);library(BiocParallel);library(jsonlite);library(digest)})
stopifnot(as.character(packageVersion('fgsea'))=='1.36.2',as.character(packageVersion('BiocParallel'))=='1.44.0')
cfgpath<-file.path(w,'inputs/RUN_CONFIG.json');cfg<-read_json(cfgpath,simplifyVector=TRUE)
source(file.path(w,'code/ifn_sixset_execution_adapter.R'))
validate_review(cfg)
stopifnot(cfg$selected_family=='WITHIN_COHORT6',cfg$BH_planned_n_per_cohort==6)
record<-function(x,path)write_json(x,path,auto_unbox=TRUE,pretty=TRUE,digits=NA)
if(mode=='preflight') {
  # Synthetic vectors only. Do not load any research rank, gene-set or object.
  source(file.path(w,'code/reference/cai_runGSEA_adapted.R'))
  wanted<-c('run_sets','family_BH');found<-character()
  for(e in parse(file.path(w,'code/reference/ifn_sensitivity.R'))) {
    if(is.call(e)&&identical(e[[1]],as.name('<-'))&&as.character(e[[2]])%in%wanted) {
      eval(e);found<-c(found,as.character(e[[2]]))
    }
  }
  stopifnot(setequal(found,wanted))
  reuse_synthetic<-file.exists(file.path(w,'receipts/SYNTHETIC_RESULTS.csv'))
  if(!reuse_synthetic) {
  v<-setNames(seq(4,-4,length.out=1000),paste0('synthetic_',1:1000))
  ss<-list(up=names(v)[1:30],down=names(v)[971:1000],small3=names(v)[1:3],absent='absent',low9=names(v)[1:9],down20=names(v)[981:1000])
  a<-run_sets(v,ss,'synthetic');b<-run_sets(v,ss,'synthetic');stopifnot(identical(a,b))
  d<-family_BH(a);ok<-is.finite(d$pval)
  stopifnot(nrow(d)==6,sum(ok)==4,all(d$BH_family_planned_n==6),all(d$BH_family_tested_n==4),
    all(is.na(d$pval[!ok])),all(is.na(d$q_BH_sensitivity[!ok])),
    isTRUE(all.equal(d$q_BH_sensitivity[ok],p.adjust(d$pval[ok],'BH',n=6))),a$NES[1]>0,a$NES[2]<0,
    a$coverage[5]=='LOW_COVERAGE_5_9')
  bad<-v;names(bad)[2]<-names(bad)[1]
  stopifnot(inherits(try(run_sets(bad,ss,'bad'),silent=TRUE),'try-error'))
  write.csv(d,file.path(w,'receipts/SYNTHETIC_RESULTS.csv'),row.names=FALSE,na='NA')
  } else {
    d<-read.csv(file.path(w,'receipts/SYNTHETIC_RESULTS.csv'));ok<-is.finite(d$pval)
    stopifnot(nrow(d)==6,sum(ok)==4,all(d$BH_family_planned_n==6),
      isTRUE(all.equal(d$q_BH_sensitivity[ok],p.adjust(d$pval[ok],'BH',n=6),tolerance=1e-12)))
    cat('Reused completed synthetic assertions from preflight attempt02; completing SHA/receipt only\n')
  }
  vers<-vapply(c('fgsea','BiocParallel','jsonlite','digest','data.table'),function(x)as.character(packageVersion(x)),character(1))
  paths<-vapply(names(vers),find.package,character(1))
  record(list(status='PASS',time=as.character(Sys.time()),config_sha256=sha_file(cfgpath),
    reused_synthetic_result=reuse_synthetic,real_research_reads=0L,real_DE=0L,real_GSEA=0L,synthetic_GSEA=2L,versions=as.list(vers),package_paths=as.list(paths),
    R=R.version.string,threads=1,parallel='SerialParam',
    checks=c('packages load','frozen function API','deterministic seed','positive/negative NES','six planned with only four testable','NA not zero','BH n6','low coverage flag','duplicate rejection')),
    file.path(w,'receipts/ENVIRONMENT_PREFLIGHT.json'))
  writeLines(capture.output(sessionInfo()),file.path(w,'receipts/SESSION_PREFLIGHT.txt'))
  cat('PREFLIGHT PASS: real research reads=0; real GSEA=0\n')
} else {
  stopifnot(!file.exists(file.path(w,'receipts/SCIENCE_STARTED.json')),!dir.exists(file.path(w,'run')))
  pre<-read_json(file.path(w,'receipts/ENVIRONMENT_PREFLIGHT.json'),simplifyVector=TRUE)
  stopifnot(pre$status=='PASS',pre$config_sha256==sha_file(cfgpath))
  record(list(status='STARTED',time=as.character(Sys.time()),pid=Sys.getpid(),config_sha256=pre$config_sha256,cohorts=cfg$analysis_ids),file.path(w,'receipts/SCIENCE_STARTED.json'))
  ans<-run_reviewed_sixsets(root,w,cfgpath,file.path(w,'receipts/ENVIRONMENT_PREFLIGHT.json'),file.path(w,'run'))
  stopifnot(nrow(ans)==24,all(ans$BH_family_planned_n==6),sum(ans$eligible)==22,
    all(is.na(ans$pval[!ans$eligible])),all(is.na(ans$q_BH_sensitivity[!ans$eligible])))
  record(list(status='COMPLETE',time=as.character(Sys.time()),real_GSEA_calls=4,planned_tests=24,tested_tests=22,
    within_cohort_BH_n=6,global_BH=FALSE,real_DE=0,config_sha256=pre$config_sha256),file.path(w,'receipts/SCIENCE_COMPLETE.json'))
  cat('SCIENCE COMPLETE: four serial calls, 22/24 testable, BH n=6 per cohort\n')
}
