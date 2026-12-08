# Minimal project adapter, NOT an exact Cai author-code rerun.
# Sources: protein_background01_analysis.R:gsea; original_edgeR.R:fit_base/qlfit.
# Cai 2022 runGSEA (Zenodo 7309628, CC-BY-4.0): named fold change, fgsea nperm=10000.
# Changes: explicit frozen parameters, input hashes, NA rows and one separate sensitivity BH family.
args <- commandArgs(TRUE)
stopifnot(length(args)==3, args[1] %in% c('--synthetic','--run-reviewed'))
project <- normalizePath(args[2], mustWork=TRUE)
destination <- args[3]
Sys.setenv(OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,MKL_NUM_THREADS=1)
Sys.setlocale('LC_CTYPE','English_United States.utf8')
.libPaths(c(file.path(project,'results/HUMAN_CD8_MYC_VALIDATION_01_v1/R-library'),
            'C:/Users/CYZ20/AppData/Local/R/win-library/4.6',.libPaths()))
suppressPackageStartupMessages({library(edgeR);library(limma);library(statmod);library(fgsea);library(BiocParallel);library(jsonlite);library(digest)})
versions <- c(edgeR='4.8.2',limma='3.66.0',statmod='1.5.2',fgsea='1.36.2',BiocParallel='1.44.0')
stopifnot(all(vapply(names(versions),function(p)as.character(packageVersion(p)),character(1))==versions))
script_arg <- grep('^--file=',commandArgs(FALSE),value=TRUE)
script_dir <- dirname(normalizePath(sub('^--file=','',script_arg)))
source(file.path(script_dir,'paired_core.R'))
source(file.path(script_dir,'cai_runGSEA_adapted.R'))
sha <- function(p){ con<-file(p,'rb');on.exit(close(con));digest(readBin(con,'raw',n=file.info(p)$size),algo='sha256',serialize=FALSE) }

run_sets <- function(v,sets,label) {
  stopifnot(is.numeric(v),length(v)>0,!is.null(names(v)),all(nzchar(names(v))),
            !anyDuplicated(names(v)),all(is.finite(v)),length(sets)>0,
            all(vapply(sets,function(x)!anyNA(x)&&!anyDuplicated(x)&&all(nzchar(x)),logical(1))))
  v <- v[order(-v,names(v),method='radix')]
  n <- vapply(sets,function(x)length(intersect(x,names(v))),integer(1))
  ok <- n>=5 & n<=500
  d <- data.frame(analysis_id=label,pathway=names(sets),defined_n=lengths(sets),covered_n=n,
       eligible=ok,coverage=ifelse(n<5,'INSUFFICIENT_LT5',ifelse(n>500,'EXCEEDS_MAX500',ifelse(n<10,'LOW_COVERAGE_5_9','GE10'))),
       ES=NA_real_,NES=NA_real_,pval=NA_real_,leading_edge=NA_character_)
  if(any(ok)) {
    set.seed(25390341)
    g <- as.data.frame(runGSEA(stats=v,gene_sets=sets[ok],gene_metadata=NULL,convert_to_entrez=FALSE))
    stopifnot(setequal(g$pathway,names(sets)[ok]),all(is.finite(g$pval)))
    j <- match(d$pathway,g$pathway)
    for(k in c('ES','NES','pval'))d[[k]]<-g[[k]][j]
    d$leading_edge <- vapply(j,function(i)if(is.na(i))NA_character_ else paste(g$leadingEdge[[i]],collapse=';'),character(1))
  }
  d
}
family_BH <- function(d) {
  d$q_BH_sensitivity <- NA_real_; ok <- is.finite(d$pval)
  # Fixed planned family; ineligible rows retained as untested, never relabeled as zero effect.
  d$q_BH_sensitivity[ok] <- p.adjust(d$pval[ok],method='BH',n=nrow(d))
  d$BH_family_planned_n <- nrow(d); d$BH_family_tested_n <- sum(ok); d
}

if(args[1]=='--synthetic') {
  # No real research object, table, gene set or rank is loaded in this branch.
  stopifnot(!dir.exists(destination));dir.create(destination,recursive=TRUE)
  set.seed(20261017)
  ds <- data.frame(patient_unit=rep(paste0('P',1:8),each=2),arm=rep(c('reference','candidate'),8),library=paste0('L',1:16))
  x <- matrix(rnbinom(1000*16,mu=100,size=20),1000,16,dimnames=list(paste0('g',1:1000),ds$library))
  x[1:20,ds$arm=='candidate']<-x[1:20,ds$arm=='candidate']*5
  x[21:40,ds$arm=='reference']<-x[21:40,ds$arm=='reference']*5
  x[999:1000,]<-0
  keep<-filterByExpr(DGEList(x),group=ds$arm,min.count=10,min.total.count=15,large.n=10,min.prop=.7)
  z<-fit_base(x,ds,keep);tt<-glmQLFTest(qlfit(z),coef='candidate_statuscandidate')$table
  stopifnot(sum(keep)==998,qr(z$design)$rank==9,nrow(z$design)-ncol(z$design)==7,
            all(tt[1:20,'logFC']>0),all(tt[21:40,'logFC']<0))
  v<-setNames(tt$logFC,rownames(tt));ss<-list(up=paste0('g',1:20),down=paste0('g',21:40),too_small=paste0('g',1:3),absent='absent')
  a<-run_sets(v,ss,'synthetic');b<-run_sets(v,ss,'synthetic')
  stopifnot(identical(a,b),a$NES[1]>0,a$NES[2]<0,all(is.na(a$NES[3:4])))
  bad<-v;names(bad)[2]<-names(bad)[1]
  stopifnot(inherits(try(run_sets(bad,ss,'bad'),silent=TRUE),'try-error'))
  all_na<-run_sets(v,list(a='absent',b=paste0('g',1:3)),'all_na')
  stopifnot(all(is.na(all_na$pval)))
  res<-family_BH(a);stopifnot(isTRUE(all.equal(res$q_BH_sensitivity[1:2],p.adjust(a$pval[1:2],'BH',n=4))))
  write.csv(res,file.path(destination,'synthetic_results.csv'),row.names=FALSE,na='NA')
  write_json(list(status='PASS',real_research_reads=0,real_models=0,real_GSEA=0,R=R.version.string,
    versions=as.list(versions),package_paths=as.list(setNames(vapply(names(versions),find.package,character(1)),names(versions))),
    checks=c('paired direction and df','frozen expression filter','fgsea direction','deterministic seed','duplicate symbol rejection','LT5 NA','all-ineligible branch','fixed planned BH'),
    workers=1,threads=1),file.path(destination,'PREFLIGHT.json'),pretty=TRUE,auto_unbox=TRUE)
  capture.output(sessionInfo(),file=file.path(destination,'sessionInfo.txt'))
  cat('SYNTHETIC PASS; real research reads=0\n');quit(status=0)
}

# This entry is preparation for a later explicitly authorized run; delivered config has approved=false.
cfg<-fromJSON(destination,simplifyVector=FALSE)
stopifnot(identical(cfg$approved,TRUE),identical(cfg$status,'REVIEWED_FOR_EXECUTION'))
out<-file.path(project,cfg$output_relative)
stopifnot(startsWith(normalizePath(dirname(out),mustWork=TRUE),normalizePath(file.path(project,'results/HUMAN_CD8_IFN_FOLLOWUP_01_v1'),mustWork=TRUE)),!dir.exists(out))
setfile<-file.path(project,cfg$sets_path);stopifnot(sha(setfile)==cfg$sets_sha256)
ss<-fromJSON(setfile);stopifnot(length(ss)==6)
answers<-list()
for(i in seq_along(cfg$analyses)) {
  a<-cfg$analyses[[i]]
  stopifnot(a$contrast=='AB_minus_nonAB_protein_gate',a$rank_scope=='full_branch_tested_nondefinition')
  p<-file.path(project,a$rank_path);stopifnot(sha(p)==a$rank_sha256)
  r<-read.csv(p,check.names=FALSE);stopifnot(nrow(r)==a$expected_rank_n,all(c(a$symbol_column,'logFC')%in%names(r)))
  answers[[i]]<-run_sets(setNames(r$logFC,r[[a$symbol_column]]),ss,a$analysis_id)
}
d<-family_BH(do.call(rbind,answers));stopifnot(nrow(d)==cfg$planned_family_n)
dir.create(out)
write.csv(d,file.path(out,'sensitivity_all_planned.csv'),row.names=FALSE,na='NA')
write_json(list(status='COMPLETE',new_DE_models=0,rank_inputs=cfg$analyses,sets_sha256=cfg$sets_sha256,
  seed=25390341,nperm=10000,minSize=5,maxSize=500,scoreType='std',gseaParam=1,
  original41_results_unchanged=TRUE,versions=as.list(versions)),file.path(out,'RECEIPT.json'),pretty=TRUE,auto_unbox=TRUE)
