args<-commandArgs(TRUE);stopifnot(length(args)==2,args[1]%in%c('preflight','prepare','fit'))
mode<-args[1];root<-normalizePath(args[2],mustWork=TRUE);w<-file.path(root,'results/HUMAN_CD8_STATE_DEPTH_01_v1')
Sys.setenv(OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,MKL_NUM_THREADS=1)
invisible(Sys.setlocale('LC_CTYPE','English_United States.utf8'))
.libPaths(c(file.path(root,'results/HUMAN_CD8_MYC_VALIDATION_01_v1/R-library'),'C:/Users/CYZ20/AppData/Local/R/win-library/4.6',.libPaths()))
suppressPackageStartupMessages({library(edgeR);library(limma);library(statmod);library(fgsea);library(BiocParallel);library(jsonlite);library(digest);library(Matrix)})
versions<-c(edgeR='4.8.2',limma='3.66.0',statmod='1.5.2',fgsea='1.36.2',BiocParallel='1.44.0')
stopifnot(all(vapply(names(versions),function(x)as.character(packageVersion(x)),character(1))==versions))
sha<-function(p){cc<-file(p,'rb');on.exit(close(cc));digest(readBin(cc,'raw',n=file.info(p)$size),algo='sha256',serialize=FALSE)}
put<-function(x,p)write_json(x,p,auto_unbox=TRUE,pretty=TRUE,digits=NA)
rd<-function(p)read.csv(p,check.names=FALSE,stringsAsFactors=FALSE)
src<-function(p)file.path(root,p)
loadfun<-function(p,names){got<-character();for(e in parse(p))if(is.call(e)&&identical(e[[1]],as.name('<-'))&&is.symbol(e[[2]])&&as.character(e[[2]])%in%names){eval(e,envir=.GlobalEnv);got<-c(got,as.character(e[[2]]))};stopifnot(setequal(got,names))}
source(file.path(w,'code/paired_core.R'))
source(file.path(w,'code/cai_runGSEA_adapted.R'))
loadfun(file.path(w,'code/ifn_sensitivity.R'),c('run_sets','family_BH'))
cfgpath<-file.path(w,'inputs/RUN_CONFIG.json');cfg<-read_json(cfgpath,simplifyVector=TRUE);stopifnot(cfg$approved,cfg$BH_n==6)
addD<-function(z,D){
 stopifnot(length(D)==nrow(z$design),all(is.finite(D)))
 z$design<-cbind(z$design,depth_log2_medianUMI=D)
 rank<-qr(z$design)$rank;df<-nrow(z$design)-rank
 stopifnot(rank==ncol(z$design),df>=5)
 z$tp<-chooseLowessSpan(nrow(z$y)*sqrt(df),small.n=20,min.span=.02)
 z
}
if(mode=='preflight') {
 set.seed(20261019);ds<-data.frame(patient_unit=rep(paste0('p',1:8),each=2),arm=rep(c('reference','candidate'),8),library=paste0('l',1:16))
 x<-matrix(rnbinom(1000*16,mu=100,size=20),1000,16,dimnames=list(paste0('g',1:1000),ds$library));x[1:30,ds$arm=='candidate']<-5*x[1:30,ds$arm=='candidate'];x[31:60,ds$arm=='reference']<-5*x[31:60,ds$arm=='reference']
 z<-fit_base(x,ds,rep(TRUE,1000));off<-getOffset(z$y);z<-addD(z,rep(seq(-.2,.2,length.out=8),each=2)*rep(c(-1,1),8))
 stopifnot(qr(z$design)$rank==10,nrow(z$design)-ncol(z$design)==6,identical(off,getOffset(z$y)))
 f<-qlfit(z);tt<-glmQLFTest(f,coef='candidate_statuscandidate')$table
 stopifnot(all(tt$logFC[1:30]>0),all(tt$logFC[31:60]<0))
 v<-setNames(tt$logFC,rownames(tt));s<-list(a=names(v)[1:30],b=names(v)[31:60],c=names(v)[1:3],d='absent',e=names(v)[1:9],f=names(v)[31:39])
 ans<-family_BH(run_sets(v,s,'synthetic'));ok<-is.finite(ans$pval)
 stopifnot(nrow(ans)==6,all(ans$BH_family_planned_n==6),sum(ok)==4,isTRUE(all.equal(ans$q_BH_sensitivity[ok],p.adjust(ans$pval[ok],'BH',n=6))))
 a<-Matrix(matrix(c(0,1,2,4,5,0),3),sparse=TRUE);den<-exp(Matrix::colSums(log1p(a))/nrow(a));stopifnot(all.equal(as.numeric(den),exp(colMeans(log1p(as.matrix(a))))))
 write.csv(ans,file.path(w,'receipts/SYNTHETIC_RESULTS.csv'),row.names=FALSE)
 put(list(status='PASS',time=as.character(Sys.time()),real_research_reads=0,real_models=0,config_sha256=sha(cfgpath),versions=as.list(versions),package_paths=as.list(setNames(vapply(names(versions),find.package,character(1)),names(versions))),R=R.version.string,
 checks=c('single D rank/df','unchanged TMM offset','paired QL interface','six planned BH including NA','full denominator CLR')),file.path(w,'receipts/ENVIRONMENT_PREFLIGHT.json'))
 writeLines(capture.output(sessionInfo()),file.path(w,'receipts/SESSION_PREFLIGHT.txt'));cat('ENVIRONMENT PASS\n');quit(status=0)
}
pre<-read_json(file.path(w,'receipts/ENVIRONMENT_PREFLIGHT.json'),simplifyVector=TRUE);stopifnot(pre$status=='PASS',pre$config_sha256==sha(cfgpath))
spec<-read_json(file.path(w,'inputs/COHORTS.json'),simplifyVector=TRUE)
if(mode=='prepare') {
 dep<-rd(file.path(w,'inputs/DEPTH_LIBRARY_METADATA.csv'))
 hashes<-read_json(file.path(w,'inputs/PROTECTED_HASHES.json'),simplifyVector=TRUE)
 for(i in seq_len(nrow(spec))) {
  co<-spec$cohort[i];out<-file.path(w,co);dir.create(out,showWarnings=FALSE)
  if(file.exists(file.path(out,'INPUT_READY.json'))||file.exists(file.path(out,'INPUT_BLOCKED.json'))){cat('Existing input receipt: ',co,'; not repeating\n');next}
  tryCatch({
   for(p in c(spec$counts_path[i],spec$rank_path[i],spec$saved_model_path[i]))if(nzchar(p))stopifnot(sha(src(p))==hashes[[p]])
   pb<-as.matrix(read.csv(gzfile(src(spec$counts_path[i])),row.names=1,check.names=FALSE));storage.mode(pb)<-'double'
   stopifnot(!anyDuplicated(rownames(pb)),all(is.finite(pb)),all(pb>=0&pb==round(pb)))
   rankold<-rd(src(spec$rank_path[i]));if(co=='GSE253903')rankold$symbol<-rankold$submitted_symbol
   if(co=='GSE253903') {
    base<-src('results/HUMAN_GSE253903_PATIENT_STATE_FUNCTION_01_v1/run01/remote/analysis/primary')
    qc<-rd(file.path(base,'library_QC.csv'));led<-rd(file.path(base,'all_gene_effects.csv'))
    stopifnot(identical(rownames(pb),led$feature_id),!anyDuplicated(led$feature_id))
    mask<-led$low_expression_pass %in% TRUE
    ds<-data.frame(patient_unit=qc$patient_unit_id,arm=tolower(qc$candidate_status),library=qc$library_id,n_cells=qc$n_cells)
    pb<-pb[,ds$library,drop=FALSE];z<-fit_base(pb,ds,mask)
    stopifnot(sum(mask)==864,identical(as.numeric(colSums(pb)),as.numeric(qc$raw_library_counts)),
      isTRUE(all.equal(z$y$samples$lib.size,qc$lib.size,tolerance=1e-12)),isTRUE(all.equal(z$y$samples$norm.factors,qc$norm.factors,tolerance=1e-12)))
    # After confirming reconstruction, preserve the recorded offset values exactly.
    reconstructed_norm<-z$y$samples$norm.factors
    z$y$samples$lib.size<-qc$lib.size;z$y$samples$norm.factors<-qc$norm.factors
    stopifnot(isTRUE(all.equal(exp(getOffset(z$y)),qc$effective_library,tolerance=1e-12)))
    defs<-led$feature_id[led$selection_or_previously_described%in%TRUE]
    mapping<-led[,c('feature_id','submitted_symbol')];names(mapping)<-c('feature_id','symbol')
    origin='RECONSTRUCTED_COUNTS_MASK_TMM_QC_MATCHED_THEN_RECORDED_OFFSET_REUSED'
    normdiff<-max(abs(reconstructed_norm-qc$norm.factors))
   } else {
    b<-readRDS(src(spec$saved_model_path[i]));ds<-if(!is.null(b$library_design))b$library_design else b$ds
    ds$arm<-as.character(ds$arm);ds$patient_unit<-as.character(ds$patient_unit);ds$library<-as.character(ds$library)
    pb<-pb[,ds$library,drop=FALSE];mask<-as.logical(b$mask)
    stopifnot(length(mask)==nrow(pb),sum(mask)==spec$existing_fit_features[i],identical(colnames(b$y$counts),ds$library),
      identical(rownames(pb)[mask],rownames(b$y$counts)),isTRUE(all.equal(unname(pb[mask,,drop=FALSE]),unname(b$y$counts),tolerance=0,check.attributes=FALSE)))
    if(co %in% c('GSE246315','GSE314596')) {
      led<-rd(src(paste0('results/HUMAN_CD8_FULLBACKGROUND_VALIDATION_01_v1/inputs/',co,'/filter_ledger.csv')))
      stopifnot(identical(led$feature_id,rownames(pb)),identical(as.logical(led$keep),mask));defs<-b$definition_ids
    }else{
      led<-rd(src('results/HUMAN_CD8_GSE196943_MIXED_MEMORY_IFN_01_v1/tables/filter_ledger.csv'))
      stopifnot(identical(led$feature_id,rownames(pb)),identical(as.logical(led$keep),mask));defs<-b$definition25
    }
    z<-list(y=b$y,design=b$design,ds=ds,tp=b$top_proportion);origin='EXACT_SAVED_Y_MASK_TMM_OFFSET';normdiff<-0
    mapping<-rankold[,c('feature_id','symbol')]
   }
   ds<-z$ds;ds$patient_unit<-as.character(ds$patient_unit);ds$arm<-as.character(ds$arm)
   dd<-dep[dep$cohort==co,];key<-paste(ds$patient_unit,ds$arm,sep='||');j<-match(key,paste(dd$patient_unit,dd$arm,sep='||'))
   stopifnot(!anyNA(j),length(j)==nrow(dd),all(ds$n_cells==dd$n_cells[j]),all(colSums(pb)==dd$total_UMI[j]))
   before<-getOffset(z$y);base_design<-z$design
   z<-addD(z,dd$depth_log2_medianUMI[j]);stopifnot(identical(before,getOffset(z$y)))
   fitids<-rownames(z$y$counts);testids<-fitids[!fitids%in%defs]
   stopifnot(length(fitids)==spec$existing_fit_features[i],length(testids)==spec$full_nondefinition_rank_n[i],setequal(testids,rankold$feature_id))
   mp<-mapping[match(testids,mapping$feature_id),];stopifnot(!anyNA(mp$symbol),!anyDuplicated(mp$symbol))
   write.csv(cbind(data.frame(library=ds$library),z$design),file.path(out,'design_matrix.csv'),row.names=FALSE)
   write.csv(cbind(ds,dd[j,c('median_cell_UMI','log2_medianUMI','depth_log2_medianUMI','median_nFeature')]),file.path(out,'library_depth.csv'),row.names=FALSE)
   write.csv(data.frame(library=ds$library,lib.size=z$y$samples$lib.size,norm.factors=z$y$samples$norm.factors,original_log_offset=before,depth_log_offset=getOffset(z$y)),file.path(out,'offset_identity.csv'),row.names=FALSE)
   saveRDS(list(z=z,ds=ds,testids=testids,mapping=mp,baseline_design=base_design,baseline_rank=rankold,definitions=defs),file.path(out,'INPUT_READY.rds'))
   rec<-list(status='PASS',cohort=co,origin=origin,rank=qr(z$design)$rank,df=nrow(z$design)-ncol(z$design),fit_features=nrow(z$y),test_features=length(testids),offset_identical=TRUE,TMM_reconstruction_max_abs_diff=normdiff,
      condition_number=kappa(z$design,exact=TRUE),depth_group_correlation=cor(z$design[,'candidate_statuscandidate'],z$design[,'depth_log2_medianUMI']),top_proportion=z$tp,input_ready_sha256=sha(file.path(out,'INPUT_READY.rds')),formal_model_started=FALSE)
   put(rec,file.path(out,'INPUT_READY.json'));cat('INPUT PASS ',co,' rank=',rec$rank,' df=',rec$df,'\n',sep='')
  },error=function(e){put(list(status='BLOCKED_INPUT',cohort=co,error=conditionMessage(e),time=as.character(Sys.time()),model_started=FALSE),file.path(out,'INPUT_BLOCKED.json'));cat('INPUT BLOCK ',co,': ',conditionMessage(e),'\n',sep='')})
 }
 quit(status=0)
}
sets<-read_json(file.path(w,'inputs/SIX_SETS.json'),simplifyVector=TRUE)
for(i in seq_len(nrow(spec))) {
 co<-spec$cohort[i];out<-file.path(w,co)
 if(!file.exists(file.path(out,'INPUT_READY.json'))||file.exists(file.path(out,'INPUT_BLOCKED.json'))){cat('SKIP blocked ',co,'\n');next}
 if(file.exists(file.path(out,'MODEL_STARTED.json'))){cat('Existing model start: ',co,'; no restart\n');next}
 tryCatch({
  inp<-read_json(file.path(out,'INPUT_READY.json'),simplifyVector=TRUE);stopifnot(sha(file.path(out,'INPUT_READY.rds'))==inp$input_ready_sha256)
  a<-readRDS(file.path(out,'INPUT_READY.rds'));z<-a$z
  put(list(status='STARTED',time=as.character(Sys.time()),cohort=co,pid=Sys.getpid(),design_rank=inp$rank,df=inp$df,config_sha256=sha(cfgpath)),file.path(out,'MODEL_STARTED.json'));cat('MODEL START ',co,'\n');flush.console()
  f<-qlfit(z);test<-glmQLFTest(f,coef='candidate_statuscandidate');tt<-test$table;tt$feature_id<-rownames(tt)
  stopifnot(all(is.finite(as.matrix(tt[,c('logFC','logCPM','F','PValue')]))))
  tt$definition_related<-tt$feature_id%in%a$definitions
  write.csv(tt,file.path(out,'ALL_FIT_GENE_EFFECTS.csv'),row.names=FALSE,na='NA')
  rr<-tt[match(a$testids,tt$feature_id),];rr$symbol<-a$mapping$symbol;stopifnot(nrow(rr)==spec$full_nondefinition_rank_n[i])
  rr<-rr[order(-rr$logFC,rr$symbol,method='radix'),];write.csv(rr,file.path(out,'FULL_NONDEFINITION_RANK.csv'),row.names=FALSE,na='NA')
  saveRDS(list(fit=f,test=test,y=z$y,design=z$design,ds=a$ds,definitions=a$definitions,top_proportion=z$tp,versions=versions),file.path(out,'DEPTH_MODEL.rds'))
  put(list(status='COMPLETE',time=as.character(Sys.time()),cohort=co,rank=inp$rank,df=inp$df,fit_features=nrow(tt),test_features=nrow(rr),new_gene_BH=FALSE),file.path(out,'DE_COMPLETE.json'))
  pg<-family_BH(run_sets(setNames(rr$logFC,rr$symbol),sets,co));stopifnot(nrow(pg)==6,all(pg$BH_family_planned_n==6))
  write.csv(pg,file.path(out,'SIX_SET_RESULTS.csv'),row.names=FALSE,na='NA')
  put(list(status='COMPLETE',time=as.character(Sys.time()),cohort=co,planned=6,tested=sum(pg$eligible),BH_n=6,real_DE=1,real_GSEA=1),file.path(out,'COMPLETE.json'))
  cat('MODEL AND GSEA COMPLETE ',co,'\n');flush.console()
 },error=function(e){put(list(status='BLOCKED_EXECUTION',cohort=co,time=as.character(Sys.time()),error=conditionMessage(e)),file.path(out,'EXECUTION_BLOCKED.json'));cat('EXECUTION BLOCK ',co,': ',conditionMessage(e),'\n',sep='')})
}
writeLines(capture.output(sessionInfo()),file.path(w,'receipts/SESSION_EXECUTION.txt'))
