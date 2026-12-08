# Frozen C1 paired, selection-conditioned exploratory transcriptomic comparison.
options(warn=1,stringsAsFactors=FALSE)
suppressPackageStartupMessages({library(SeuratObject);library(Matrix);library(edgeR);library(jsonlite);library(digest)})
root<-commandArgs(TRUE)[[1]];work<-getwd();stopifnot(basename(work)=='analysis')
cfg<-fromJSON(file.path(root,'inputs.json'))
m0<-fromJSON(file.path(root,'M0','receipt.json'));stopifnot(m0$status=='ACTUAL_ENVIRONMENT_PASS')
for(p in c('edgeR','limma','statmod','SeuratObject','Matrix'))stopifnot(as.character(packageVersion(p))==m0$versions$version[match(p,m0$versions$package)])
dir.create('tables');dir.create('figures');dir.create('workers')
wc<-function(x,n){write.csv(x,file.path('tables',paste0(n,'.csv')),row.names=FALSE,na='NA')}
wj<-function(x,n){write_json(x,n,pretty=TRUE,auto_unbox=TRUE,na='null',digits=16)}
gztable<-function(x,n){con<-gzfile(file.path('tables',paste0(n,'.csv.gz')),'wt');on.exit(close(con));write.csv(x,con,row.names=FALSE,na='NA')}
getinput<-function(suffix){z<-cfg$scientific_inputs;hit<-endsWith(z$path,suffix);stopifnot(sum(hit)==1);file.path(root,'inputs',z$staged_name[hit])}
readside<-function(suffix){read.csv(getinput(suffix),check.names=FALSE)}
integrity<-function(){z<-cfg$scientific_inputs;z$observed_sha256<-vapply(file.path(root,'inputs',z$staged_name),function(p)digest(file=p,algo='sha256'),character(1));z$observed_bytes<-file.info(file.path(root,'inputs',z$staged_name))$size;z$PASS<-z$sha256==z$observed_sha256&z$bytes==z$observed_bytes;stopifnot(all(z$PASS));z}
qc<-data.frame(check=character(),status=character(),detail=character())
ck<-function(n,ok,d=''){qc<<-rbind(qc,data.frame(check=n,status=if(ok)'PASS' else 'FAIL',detail=as.character(d)));wc(qc,'qc_checks');if(!ok)stop(n,': ',d)}
wc(integrity(),'input_pre_integrity')
ck('source_sha256_before',digest(file=cfg$source$path,algo='sha256')==cfg$source$sha256)
ck('source_bytes',file.info(cfg$source$path)$size==cfg$source$bytes)
capture.output(sessionInfo(),file='sessionInfo.txt')
wj(list(time=as.character(Sys.time()),lock=cfg$implementation_lock,versions=m0$versions,seed=20260921,real_RDS_read=FALSE,worker_threads=c(OMP=Sys.getenv('OMP_NUM_THREADS'),OPENBLAS=Sys.getenv('OPENBLAS_NUM_THREADS'),MKL=Sys.getenv('MKL_NUM_THREADS'))),'execution_parameters_before_real_data.json')
set.seed(20260921)
cat('REAL_RDS_READ_START exactly one readRDS\n')
obj<-readRDS(cfg$source$path)
ck('Seurat_validObject',isTRUE(validObject(obj)))
counts<-LayerData(obj,assay='RNA',layer='counts')
m<-readside('FUNCTION-INPUT-REFERENCE-01_analysis_metadata_sidecar_v1.csv')
features<-readside('FUNCTION-INPUT-REFERENCE-01_full_gene_feature_inventory_v1.csv')
definition<-readside('FUNCTION-INPUT-REFERENCE-01_selection_evidence_feature_inventory_v1.csv')
overlap<-readside('FUNCTION-INPUT-REFERENCE-01_candidate_reference_coverage_v1.csv')
ck('full_gene_matrix',identical(dim(counts),c(36601L,2698L)))
ck('exact_order_core_keys',identical(colnames(counts),m$cell_key)&&!anyDuplicated(m$cell_key))
ck('feature_identity_order',identical(rownames(counts),features$feature_id)&&!anyDuplicated(features$feature_id))
ck('counts_integer_finite_nonnegative',all(is.finite(counts@x)&counts@x>=0&counts@x==round(counts@x)))
ck('nCount_nFeature_closure',all(Matrix::colSums(counts)==m$nCount)&&all(Matrix::colSums(counts>0)==m$nFeature))
ck('frozen_partition_field',identical(as.character(obj[[]]$phaseB_cluster_res0.4),as.character(m$cluster)))
ck('frozen_membership',sum(m$is_A)==90&&sum(m$is_B)==222&&sum(m$is_AB)==312&&sum(m$is_C6)==20&&length(unique(m$cluster))==7)
ck('definition_features25',nrow(definition)==25&&all(definition$n_in_full_count_layer==1)&&all(definition$feature_ids%in%features$feature_id))
patients<-cfg$implementation_lock$primary_pairs$patient_unit_id
primary<-m$cluster==1&m$patient_unit_id%in%patients
ck('primary_143_467_7_pairs',sum(primary&m$is_AB)==143&&sum(primary&!m$is_AB)==467&&length(patients)==7)
ov<-overlap$within_both_marginal_ranges[match(m$cell_key,overlap$cell_key)]
S1<-primary&(!m$is_AB|(!is.na(ov)&ov))
ck('S1_131_467',sum(S1&m$is_AB)==131&&sum(S1&!m$is_AB)==467)
cell<-m[,c('cell_key','gsm','patient_unit_id','cluster','exploratory_layer','is_A','is_B','is_AB','is_C6','nCount','nFeature','log_depth')]
cell$primary_C1<-primary;cell$analysis_status<-ifelse(primary,ifelse(m$is_AB,'Candidate','Reference'),'NOT_IN_PRIMARY')
cell$S1_depth_overlap<-S1;cell$S1_original_range_flag<-ov
highpatients<-cfg$implementation_lock$primary_pairs$patient_unit_id[cfg$implementation_lock$primary_pairs$candidate_n>=10]
cell$S2_yield_description<-primary&m$patient_unit_id%in%highpatients
cell$membership_changed<-FALSE;wc(cell,'cell_analysis_eligibility')
make_pb<-function(sel,pts){
 ds<-do.call(rbind,lapply(pts,function(pt)data.frame(patient_unit_id=pt,candidate_status=c('Reference','Candidate'))))
 ds$library_id<-paste(sub('GSE253903::','',ds$patient_unit_id),ds$candidate_status,sep='__')
 groups<-lapply(seq_len(nrow(ds)),function(i)which(sel&m$patient_unit_id==ds$patient_unit_id[i]&m$is_AB==(ds$candidate_status[i]=='Candidate')))
 ds$n_cells<-vapply(groups,length,integer(1));stopifnot(all(ds$n_cells>0))
 ds$gsm<-vapply(groups,function(i)unique(m$gsm[i]),character(1))
 membership<-sparseMatrix(i=unlist(groups),j=rep(seq_along(groups),lengths(groups)),x=1,dims=c(ncol(counts),length(groups)))
 pb<-as.matrix(counts%*%membership);colnames(pb)<-ds$library_id
 loop<-vapply(groups,function(i)Matrix::rowSums(counts[,i,drop=FALSE]),numeric(nrow(counts)))
 stopifnot(all(pb==loop),all(colSums(pb)==vapply(groups,function(i)sum(m$nCount[i]),numeric(1))))
 ds$raw_library_counts<-colSums(pb);ds$detected_genes<-colSums(pb>0)
 list(counts=pb,design=ds)
}
mainpb<-make_pb(primary,patients);s1pb<-make_pb(S1,patients)
ck('raw_aggregation_two_implementations',all(mainpb$counts==round(mainpb$counts)),'Sparse membership multiplication equals direct cell-count row sums for all features and libraries')
ck('expected_patient_pair_yields',all(mainpb$design$n_cells[mainpb$design$candidate_status=='Candidate']==cfg$implementation_lock$primary_pairs$candidate_n)&&all(mainpb$design$n_cells[mainpb$design$candidate_status=='Reference']==cfg$implementation_lock$primary_pairs$reference_n))
ck('S1_expected_patient_yields',all(s1pb$design$n_cells[s1pb$design$candidate_status=='Candidate']==cfg$implementation_lock$primary_pairs$S1_candidate_n))
gztable(data.frame(feature_id=rownames(mainpb$counts),mainpb$counts,check.names=FALSE),'primary_raw_pseudobulk_14_libraries')
gztable(data.frame(feature_id=rownames(s1pb$counts),s1pb$counts,check.names=FALSE),'S1_raw_pseudobulk_14_libraries')
wc(mainpb$design,'primary_library_design');wc(s1pb$design,'S1_library_design')
basey<-DGEList(mainpb$counts)
keep<-filterByExpr(basey,group=mainpb$design$candidate_status,min.count=10,min.total.count=15,large.n=10,min.prop=.7)
def<-features$feature_id%in%definition$feature_ids
ck('expression_filter_nonempty',sum(keep)>0)
filtertable<-features;filtertable$raw_total<-rowSums(mainpb$counts);filtertable$n_positive_libraries<-rowSums(mainpb$counts>0)
cutoff<-10/median(colSums(mainpb$counts))*1e6
filtertable$n_libraries_CPM_ge_cutoff<-rowSums(cpm(mainpb$counts)>=cutoff)
filtertable$filterByExpr_pass<-keep;filtertable$selection_or_previously_described<-def
filtertable$primary_nondefinition_family<-keep&!def
filtertable$filter_CPM_threshold<-cutoff;filtertable$minimum_libraries<-7L
ck('filter_manual_closure',identical(as.logical(keep),as.logical(filtertable$n_libraries_CPM_ge_cutoff>=7&filtertable$raw_total>=15)))
wc(filtertable,'all_feature_filter_ledger')
fit_one<-function(pb,ds,label,outdir){
 dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
 ds$candidate_status<-factor(ds$candidate_status,levels=c('Reference','Candidate'))
 ds$patient_unit_id<-factor(ds$patient_unit_id,levels=unique(ds$patient_unit_id))
 design<-model.matrix(~patient_unit_id+candidate_status,ds)
 stopifnot(qr(design)$rank==ncol(design),nrow(design)-ncol(design)>=5,all(colSums(pb)>0))
 write.csv(data.frame(library_id=ds$library_id,design,check.names=FALSE),file.path(outdir,'design_matrix.csv'),row.names=FALSE)
 # Fixed primary filter universe; all-zero sensitivity features are explicitly not estimable.
 estimable<-keep&rowSums(pb)>0
 y<-calcNormFactors(DGEList(pb[estimable,,drop=FALSE]),method='TMM')
 stopifnot(all(is.finite(y$samples$norm.factors)&y$samples$norm.factors>0))
 dfres<-nrow(design)-qr(design)$rank
 tp<-limma::chooseLowessSpan(nrow(y)*sqrt(dfres),small.n=20,min.span=.02)
 write_json(list(label=label,model='~patient_unit_id+candidate_status',coef='candidate_statusCandidate',rank=qr(design)$rank,n_libraries=nrow(design),patient_pairs=nlevels(ds$patient_unit_id),residual_df=dfres,top_proportion=tp,n_features=nrow(y),fixed_primary_genes=sum(keep),all_zero_omissions=sum(keep&!estimable),legacy=FALSE,robust=TRUE,dispersion_input='NULL; official v4 global NB estimate',abundance_trend=TRUE,winsor_tail_p=c(.05,.10),filter_recomputed=FALSE,time_before_fit=as.character(Sys.time())),file.path(outdir,'parameters_before_fit.json'),pretty=TRUE,auto_unbox=TRUE,digits=16)
 fit<-glmQLFit(y,design=design,dispersion=NULL,robust=TRUE,legacy=FALSE,abundance.trend=TRUE,winsor.tail.p=c(.05,.10),top.proportion=tp)
 tt<-glmQLFTest(fit,coef='candidate_statusCandidate')$table
 stopifnot(identical(rownames(tt),features$feature_id[estimable]),all(is.finite(tt$logFC)),all(is.finite(tt$PValue)&tt$PValue>=0&tt$PValue<=1))
 result<-features
 result$low_expression_pass<-keep;result$selection_or_previously_described<-def
 result$estimable<-estimable;result$primary_family<-estimable&!def
 for(n in c('logFC','logCPM','F','PValue')){result[[n]]<-NA_real_;result[[n]][estimable]<-tt[[n]]}
 result$FDR<-NA_real_;result$FDR[result$primary_family]<-p.adjust(result$PValue[result$primary_family],method='BH')
 # Display definition-feature effects separately, not their nominal tests as new evidence.
 result$PValue[def]<-NA_real_;result$F[def]<-NA_real_
 result$report_flag<-!is.na(result$FDR)&result$FDR<.05&abs(result$logFC)>=.5
 result$test_scope<-ifelse(!keep,'LOW_EXPRESSION_NOT_TESTED',ifelse(!estimable,'ZERO_IN_SENSITIVITY_NOT_ESTIMABLE',ifelse(def,'DEFINITION_OR_PREVIOUS_DESCRIPTION_NO_NEW_TEST','SELECTION_CONDITIONED_EXPLORATORY_NONDEFINITION')))
 result$analysis<-label
 write.csv(result,file.path(outdir,'all_gene_effects.csv'),row.names=FALSE,na='NA')
 libraryqc<-cbind(as.data.frame(ds),y$samples[,c('lib.size','norm.factors')]);libraryqc$effective_library<-libraryqc$lib.size*libraryqc$norm.factors
 write.csv(libraryqc,file.path(outdir,'library_QC.csv'),row.names=FALSE)
 lcpm<-cpm(y,log=TRUE,prior.count=2)
 z<-data.frame(feature_id=rownames(lcpm),lcpm,check.names=FALSE)
 write.csv(z,file.path(outdir,'descriptive_logCPM.csv'),row.names=FALSE)
 delta<-vapply(levels(ds$patient_unit_id),function(pt)lcpm[,ds$patient_unit_id==pt&ds$candidate_status=='Candidate']-lcpm[,ds$patient_unit_id==pt&ds$candidate_status=='Reference'],numeric(nrow(lcpm)))
 rownames(delta)<-rownames(lcpm)
 write.csv(data.frame(feature_id=rownames(delta),delta,check.names=FALSE),file.path(outdir,'patient_paired_logCPM_delta.csv'),row.names=FALSE)
 write_json(list(status='FIT_COMPLETE',common_NB_dispersion=unname(fit$dispersion),ql_df_prior_range=range(fit$df.prior),ql_df_residual_adjusted_range=range(fit$df.residual.adj),result_n=nrow(result),primary_family_n=sum(result$primary_family),report_flag_n=sum(result$report_flag),memory_status=readLines('/proc/self/status')[grepl('^Vm(Peak|HWM|RSS):',readLines('/proc/self/status'))]),file.path(outdir,'fit_receipt.json'),pretty=TRUE,auto_unbox=TRUE,digits=16)
 list(result=result,delta=delta,libraryqc=libraryqc)
}
main<-fit_one(mainpb$counts,mainpb$design,'PRIMARY',file.path(work,'primary'))
ck('primary_fit_finite',all(is.finite(main$result$logFC[main$result$primary_family]))&&all(is.finite(main$result$FDR[main$result$primary_family])))
wc(main$result,'primary_all_gene_effects')
wc(main$result[def,],'definition_related_descriptive_only')
wc(main$libraryqc,'primary_library_QC')
family<-which(main$result$primary_family)
ranked<-family[order(main$result$FDR[family],-abs(main$result$logFC[family]),main$result$feature_id[family])]
top<-head(ranked,10);topids<-main$result$feature_id[top]
wc(main$result[top,],'display_top10_predefined_ranking')
# Fit only the predefined eight sensitivity jobs. Fork workers inherit aggregates, never re-read RDS.
jobs<-c('S1',paste0('LOO_',seq_along(patients)))
res<-parallel::mclapply(jobs,function(job){
 tryCatch({
  if(job=='S1'){pb<-s1pb$counts;ds<-s1pb$design}else{omit<-patients[as.integer(sub('LOO_','',job))];cols<-mainpb$design$patient_unit_id!=omit;pb<-mainpb$counts[,cols,drop=FALSE];ds<-mainpb$design[cols,]}
  x<-fit_one(pb,ds,job,file.path(work,'workers',job))
  list(job=job,status='PASS',pid=Sys.getpid(),result=x$result)
 },error=function(e){write_json(list(status='ERROR',message=conditionMessage(e)),file.path(work,'workers',paste0(job,'_ERROR.json')),auto_unbox=TRUE);list(job=job,status='FAIL',error=conditionMessage(e))})
},mc.cores=2,mc.preschedule=FALSE,mc.set.seed=FALSE)
ck('eight_predefined_sensitivity_fits',all(vapply(res,function(x)x$status=='PASS',logical(1))))
wc(do.call(rbind,lapply(res,function(x)data.frame(job=x$job,status=x$status,pid=x$pid))),'worker_execution')
s1<-res[[1]]$result;wc(s1,'S1_depth_overlap_all_gene_effects')
loo<-lapply(seq_along(patients),function(i){z<-res[[i+1]]$result;data.frame(feature_id=z$feature_id,omitted_patient=patients[i],logFC=z$logFC,PValue=z$PValue,FDR=z$FDR,estimable=z$estimable,report_flag=z$report_flag)})
gztable(do.call(rbind,loo),'S3_leave_one_patient_out_all_gene_effects')
lm<-vapply(res[-1],function(x)x$result$logFC,numeric(nrow(features)))
colnames(lm)<-patients
summary<-main$result[,c('feature_id','submitted_symbol','primary_family','logFC','PValue','FDR','report_flag','test_scope')]
summary$S1_logFC<-s1$logFC;summary$S1_FDR<-s1$FDR;summary$S1_sign_agreement<-ifelse(is.finite(s1$logFC)&is.finite(summary$logFC),sign(s1$logFC)==sign(summary$logFC),NA)
summary$LOO_valid_n<-rowSums(is.finite(lm));summary$LOO_sign_agree_n<-rowSums(sign(lm)==sign(summary$logFC),na.rm=TRUE)
summary$LOO_min_logFC<-apply(lm,1,function(x)if(any(is.finite(x)))min(x,na.rm=TRUE) else NA_real_)
summary$LOO_max_logFC<-apply(lm,1,function(x)if(any(is.finite(x)))max(x,na.rm=TRUE) else NA_real_)
summary$LOO_max_abs_change<-apply(abs(lm-summary$logFC),1,function(x)if(any(is.finite(x)))max(x,na.rm=TRUE) else NA_real_)
summary$LOO_most_influential_patient<-apply(abs(lm-summary$logFC),1,function(x)if(any(is.finite(x)))patients[which.max(replace(x,!is.finite(x),-Inf))] else NA_character_)
dm<-main$delta[match(features$feature_id,rownames(main$delta)),,drop=FALSE]
summary$patient_delta_valid_n<-rowSums(is.finite(dm));summary$patient_delta_same_sign_n<-rowSums(sign(dm)==sign(summary$logFC),na.rm=TRUE)
summary$S2_five_patient_same_sign_n<-rowSums(sign(dm[,highpatients,drop=FALSE])==sign(summary$logFC),na.rm=TRUE)
summary$S2_n_independent_patients<-5L;summary$S2_inferential_test_performed<-FALSE
wc(summary,'gene_patient_consistency_sensitivity_summary')
gztable(data.frame(feature_id=features$feature_id,dm,check.names=FALSE),'all_feature_patient_descriptive_delta')
wc(data.frame(feature_id=features$feature_id,dm[,highpatients,drop=FALSE],check.names=FALSE),'S2_five_patient_descriptive_deltas')
# Reuse frozen same-RNA data for only preselected top-ten descriptions in the 37 existing strata.
existing_data<-LayerData(obj,assay='RNA',layer='data')[topids,,drop=FALSE]
avail<-readside('FUNCTION-INPUT-REFERENCE-01_patient_cluster_reference_availability_v1.csv')
st<-avail[avail$n_AB>0,];ck('descriptive_37_strata',nrow(st)==37)
descr<-list();small<-list();i<-0L;j<-0L
for(r in seq_len(nrow(st))){
 ca<-which(m$patient_unit_id==st$patient_unit_id[r]&m$cluster==st$cluster[r]&m$is_AB)
 re<-which(m$patient_unit_id==st$patient_unit_id[r]&m$cluster==st$cluster[r]&!m$is_AB&!m$is_C6)
 for(g in seq_along(topids)){
  i<-i+1L;enough<-length(ca)>=5&&length(re)>0
  descr[[i]]<-data.frame(patient_unit_id=st$patient_unit_id[r],cluster=st$cluster[r],feature_id=topids[g],submitted_symbol=main$result$submitted_symbol[top[g]],n_candidate=length(ca),n_reference=length(re),candidate_median_existing_logdata=if(enough)median(existing_data[g,ca]) else NA_real_,reference_median_existing_logdata=if(enough)median(existing_data[g,re]) else NA_real_,difference=if(enough)median(existing_data[g,ca])-median(existing_data[g,re]) else NA_real_,stable_group_effect_claim=FALSE,scope=if(enough)'SAME_RNA_DESCRIPTIVE_NOT_DE' else 'SPARSE_CELL_POINTS_ONLY')
  if(!enough){for(ci in c(ca,re)){j<-j+1L;small[[j]]<-data.frame(cell_key=m$cell_key[ci],patient_unit_id=m$patient_unit_id[ci],cluster=m$cluster[ci],status=if(m$is_AB[ci])'Candidate' else 'Reference',feature_id=topids[g],existing_logdata=as.numeric(existing_data[g,ci]),raw_count=as.numeric(counts[topids[g],ci]),not_independent_replicate=TRUE)}}
 }
}
wc(do.call(rbind,descr),'all37_strata_top10_existing_RNA_description')
gztable(do.call(rbind,small),'sparse_strata_top10_cell_points_not_replicates')
# Three static scientific figure groups only; no new scores or pathways.
draw<-function(name,w,h,fun){png(file.path('figures',paste0(name,'.png')),width=w,height=h,units='in',res=180,type='cairo');fun();dev.off();pdf(file.path('figures',paste0(name,'.pdf')),width=w,height=h,useDingbats=FALSE);fun();dev.off()}
blue<-'#26679C';gold<-'#B87522';grey<-'#667078';ptnames<-sub('GSE253903::carotid_','P',patients)
draw('01_patient_paired_library_QC',10,7,function(){
 par(mfrow=c(2,2),mar=c(4,4,3,1),oma=c(1,0,3,0),family='sans')
 for(v in c('n_cells','raw_library_counts','effective_library','norm.factors')){
  z<-matrix(main$libraryqc[[v]],nrow=2);rangez<-range(c(0,z));plot(c(1,7),rangez,type='n',xaxt='n',xlab='Independent patient',ylab=v,main=switch(v,n_cells='Cell yield',raw_library_counts='Whole-gene raw count total',effective_library='Filtered TMM effective library',norm.factors='TMM scaling factor'));axis(1,1:7,ptnames)
  for(i in 1:7)segments(i-.08,z[1,i],i+.08,z[2,i],col='#ADB5BD')
  points((1:7)-.08,z[1,],pch=1,col=grey,cex=1);points((1:7)+.08,z[2,],pch=16,col=blue,cex=1)
  if(v=='n_cells')legend('topleft',c('Same-patient C1 reference','Frozen A+B candidate'),pch=c(1,16),col=c(grey,blue),bty='n',cex=.8)
 }
 mtext('GSE253903 | C1 mixed background | 7 paired patients | 143 A+B / 467 references',outer=TRUE,line=1,cex=1)
 mtext('PATIENT-STATE-FUNCTION-01 v1 | Relative RNA abundance; exploratory, selection-conditioned',outer=TRUE,side=1,cex=.8)
})
draw('02_nondefinition_gene_effects',10,6,function(){
 par(mar=c(5,5,4,2),family='sans');q<-main$result[main$result$primary_family,];cols<-ifelse(q$report_flag,blue,'#BEC4C9')
 plot(q$logCPM,q$logFC,pch=16,cex=.4,col=cols,xlab='Average log2 CPM',ylab='Candidate - reference log2 fold change',main='GSE253903 C1: non-definition gene effects');abline(h=0,col=grey);abline(h=c(-.5,.5),lty=3,col='#D0D0D0')
 text(main$result$logCPM[top],main$result$logFC[top],labels=main$result$submitted_symbol[top],pos=3,cex=.65)
 legend('bottomleft',c('Other primary-family features','FDR < 0.05 and |log2FC| >= 0.5'),pch=16,col=c('#BEC4C9',blue),bty='n',cex=.8)
 mtext(paste0('7 paired patients; 25 prior markers excluded from new test family; n = ',nrow(q),' features'),side=3,line=.25,cex=.8)
 mtext('Same-RNA selection-conditioned evidence; not an independent identity test | v1',side=1,line=3.8,cex=.8)
})
draw('03_patient_direction_and_LOO',12,7,function(){
 par(mfrow=c(1,2),mar=c(6,7,4,2),oma=c(2,0,1,0),family='sans')
 display<-list(dm[top,,drop=FALSE],lm[top,,drop=FALSE]);titles<-c('Patient paired log2 CPM difference','Leave-one-patient-out model log2FC')
 for(k in 1:2){z<-display[[k]];lim<-max(abs(z),na.rm=TRUE);if(!is.finite(lim)||lim==0)lim<-1
  image(1:7,seq_along(top),t(z[nrow(z):1,,drop=FALSE]),zlim=c(-lim,lim),col=colorRampPalette(c(gold,'white',blue))(101),axes=FALSE,xlab=if(k==1)'Patient' else 'Omitted patient',ylab='',main=titles[k]);axis(1,1:7,ptnames);axis(2,seq_along(top),rev(main$result$submitted_symbol[top]),las=2,cex.axis=.85);box()
  for(a in 1:7)for(b in seq_along(top))text(a,b,sprintf('%.2f',z[nrow(z)-b+1,a]),cex=.65)
  mtext('Orange: lower; blue: higher. Panel scales differ; exact values shown.',side=1,line=3.5,cex=.65)
 }
 mtext('GSE253903 C1 | Top 10 by frozen FDR/effect/ID order; not chosen by biological story',outer=TRUE,side=1,line=.5,cex=.8)
})
ck('three_figure_groups',length(list.files('figures',pattern='\\.png$'))==3&&length(list.files('figures',pattern='\\.pdf$'))==3)
wc(integrity(),'input_post_integrity')
ck('source_sha256_after',digest(file=cfg$source$path,algo='sha256')==cfg$source$sha256)
ck('source_membership_still_unchanged',identical(colnames(obj),m$cell_key)&&identical(as.character(obj[[]]$phaseB_cluster_res0.4),as.character(m$cluster)))
ck('no_new_RDS',length(list.files(work,pattern='\\.rds$',recursive=TRUE))==0)
wj(list(status='EXECUTION_COMPLETE_AWAITING_CONTROLLER_REVIEW',scope='C1 seven-patient exploratory conditional transcriptomic comparison only',cells=2698,A=90,B=222,C6=20,primary_candidates=143,primary_references=467,patient_pairs=7,S1_candidates=131,S1_references=467,raw_features=nrow(counts),filter_pass=sum(keep),definition_filtered=sum(keep&def),primary_test_family=sum(main$result$primary_family),report_flag_n=sum(main$result$report_flag),report_up=sum(main$result$report_flag&main$result$logFC>0),report_down=sum(main$result$report_flag&main$result$logFC<0),main_RDS_read_count=1,new_RDS=FALSE,new_candidate=FALSE,symptom_analysis=FALSE,pathway=FALSE,Mouse=FALSE,workers=2,threads_per_worker=1,memory_GiB_budget=4,source_sha256=cfg$source$sha256,finished=as.character(Sys.time()),memory_status=readLines('/proc/self/status')[grepl('^Vm(Peak|HWM|RSS):',readLines('/proc/self/status'))]),'receipt.json')
cat('EXECUTION_COMPLETE_AWAITING_CONTROLLER_REVIEW\n')
