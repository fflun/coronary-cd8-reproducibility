# Frozen six-patient reference-composition sensitivity; no new cell definition.
options(warn=1,stringsAsFactors=FALSE)
suppressPackageStartupMessages({library(SeuratObject);library(Matrix);library(edgeR);library(jsonlite);library(digest);library(ggplot2)})
root<-commandArgs(TRUE)[[1]];stopifnot(basename(getwd())=='analysis')
cfg<-fromJSON(file.path(root,'inputs.json'));m0<-fromJSON(file.path(root,'M0','receipt.json'))
stopifnot(m0$status=='ACTUAL_ENVIRONMENT_PASS')
for(p in c('edgeR','limma','statmod','SeuratObject','Matrix'))stopifnot(as.character(packageVersion(p))==cfg$software_expected[[p]])
dir.create('tables');dir.create('figures');dir.create('models')
wc<-function(x,n)write.csv(x,file.path('tables',paste0(n,'.csv')),row.names=FALSE,na='NA')
wj<-function(x,p)write_json(x,p,pretty=TRUE,auto_unbox=TRUE,na='null',digits=16)
gzout<-function(x,n){con<-gzfile(file.path('tables',paste0(n,'.csv.gz')),'wt');on.exit(close(con));write.csv(x,con,row.names=FALSE,na='NA')}
getinput<-function(suffix){z<-cfg$scientific_inputs;ix<-endsWith(z$path,suffix);stopifnot(sum(ix)==1);file.path(root,'inputs',z$staged_name[ix])}
rs<-function(suffix)read.csv(getinput(suffix),check.names=FALSE)
integrity<-function(){z<-cfg$scientific_inputs;z$observed_sha256<-vapply(file.path(root,'inputs',z$staged_name),function(p)digest(file=p,algo='sha256'),character(1));z$observed_bytes<-file.info(file.path(root,'inputs',z$staged_name))$size;z$pass<-z$observed_sha256==z$sha256&z$observed_bytes==z$bytes;stopifnot(all(z$pass));z}
qc<-data.frame(check=character(),status=character(),detail=character())
ck<-function(n,ok,detail=''){qc<<-rbind(qc,data.frame(check=n,status=if(ok)'PASS' else 'FAIL',detail=as.character(detail)));wc(qc,'qc_checks');if(!ok)stop(n,': ',detail)}
wc(integrity(),'input_pre_integrity');capture.output(sessionInfo(),file='sessionInfo.txt')
set.seed(20260921)
m<-rs('FUNCTION-INPUT-REFERENCE-01_analysis_metadata_sidecar_v1.csv')
pts<-cfg$patients$patient_unit_id
ck('fixed_universe_unique',nrow(m)==2698&&!anyDuplicated(m$cell_key))
ck('frozen_layers',sum(m$is_A)==90&&sum(m$is_B)==222&&sum(m$is_AB)==312&&sum(m$is_C6)==20&&length(unique(m$cluster))==7)
ck('layer_flags_consistent',identical(m$is_AB,m$exploratory_layer%in%c('A_strong_pattern_candidate','B_intermediate_pattern_candidate')))
eligible<-m$cluster==1&m$patient_unit_id%in%pts
primary<-eligible&(m$is_AB|m$exploratory_layer=='U_unresolved_pattern')
ck('exact_primary_counts',sum(primary&m$is_AB)==136&&sum(primary&!m$is_AB)==237)
ck('depth_fields_valid',all(is.finite(m$nCount)&m$nCount>0&is.finite(m$nFeature)&m$nFeature>0))
depth_summary<-list();balance<-list();yields<-list();sdsel<-rep(FALSE,nrow(m));plotdata<-list()
qfun<-function(x)as.numeric(quantile(x,c(0,.1,.25,.5,.75,.9,1),names=FALSE,type=7))
for(i in seq_along(pts)){
 pt<-pts[i];ab<-which(primary&m$patient_unit_id==pt&m$is_AB);u<-which(primary&m$patient_unit_id==pt&!m$is_AB)
 cidx<-which(eligible&m$patient_unit_id==pt&m$exploratory_layer=='C_effector_like_pattern')
 ck(paste0('counts_',sub('GSE253903::','',pt)),length(ab)==cfg$patients$candidate_AB[i]&&length(u)==cfg$patients$U_reference[i]&&length(cidx)==cfg$patients$old_C_layer[i])
 inboth<-rep(TRUE,length(ab))
 for(v in c('nCount','nFeature')){
  a<-log1p(m[[v]][ab]);b<-log1p(m[[v]][u]);in_a<-a>=min(b)&a<=max(b);in_b<-b>=min(a)&b<=max(a);inboth<-inboth&in_a
  denom<-sqrt((var(a)+var(b))/2);smd<-if(is.finite(denom)&&denom>0)(mean(a)-mean(b))/denom else NA_real_
  balance[[length(balance)+1]]<-data.frame(patient_unit_id=pt,variable=paste0('log1p_',v),AB_n=length(a),U_n=length(b),SMD=smd,AB_in_U_marginal_n=sum(in_a),AB_in_U_marginal_fraction=mean(in_a),U_in_AB_marginal_n=sum(in_b),U_in_AB_marginal_fraction=mean(in_b),SMD_reason=if(is.na(smd))'UNDEFINED_VARIANCE' else 'DESCRIPTIVE_NOT_GATE')
  for(g in c('Candidate','Reference_U')){
   x<-if(g=='Candidate')a else b
   z<-data.frame(patient_unit_id=pt,group=g,variable=paste0('log1p_',v),n=length(x),mean=mean(x),sd=sd(x));z[c('min','P10','P25','median','P75','P90','max')]<-as.list(qfun(x));depth_summary[[length(depth_summary)+1]]<-z
   plotdata[[length(plotdata)+1]]<-data.frame(patient=sub('GSE253903::','',pt),group=g,variable=paste0('log1p_',v),value=x)
  }
 }
 sdsel[u]<-TRUE;sdsel[ab]<-inboth
 yields[[i]]<-data.frame(patient_unit_id=pt,gsm=cfg$patients$gsm[i],AB=length(ab),U=length(u),old_C=length(cidx),old_mixed_reference=length(u)+length(cidx),S_depth_AB=sum(inboth),S_depth_U=length(u),S_depth_eligible=sum(inboth)>=5&&length(u)>=10,AB_share=length(ab)/136)
}
yields<-do.call(rbind,yields);sdepth_ok<-all(yields$S_depth_eligible)
wc(do.call(rbind,depth_summary),'depth_distribution');wc(do.call(rbind,balance),'depth_balance');wc(yields,'six_patient_denominators')
cell<-m[,c('cell_key','gsm','patient_unit_id','cluster','exploratory_layer','is_AB','nCount','nFeature')]
cell$primary_AB_U<-primary;cell$analysis_group<-ifelse(primary,ifelse(m$is_AB,'Candidate','Reference_U'),'NOT_IN_COMPARISON');cell$S_depth_eligible<-ifelse(primary,sdsel,NA);cell$membership_changed<-FALSE
wc(cell,'cell_analysis_eligibility')
gate<-list(status=if(sdepth_ok)'SIX_PATIENT_DEPTH_BRANCH_EVALUABLE' else 'INSUFFICIENT_SIX_PATIENT_SUPPORT',time=as.character(Sys.time()),rule='Candidate simultaneously within same-patient U closed min/max of natural log1p(nCount) and natural log1p(nFeature); all U retained',candidate_n=136,reference_n=237,S_depth_candidate_n=sum(sdsel&m$is_AB),eligible_patients=sum(yields$S_depth_eligible),model_not_started=TRUE,real_RDS_read=FALSE,gene_effects_read=FALSE,main_allowed_as_exploratory=TRUE,interpretation=if(sdepth_ok)'MARGINAL_OVERLAP_NOT_MATCHING' else 'DEPTH_LIMITED')
wj(gate,'depth_gate_receipt.json')
depthfiles<-c('depth_gate_receipt.json',file.path('tables',c('depth_distribution.csv','depth_balance.csv','six_patient_denominators.csv','cell_analysis_eligibility.csv')))
depthseal<-data.frame(path=depthfiles,sha256=vapply(depthfiles,function(p)digest(file=p,algo='sha256'),character(1)))
write.csv(depthseal,'depth_gate_seal.csv',row.names=FALSE)
cat('DEPTH_GATE_SEALED before readRDS and gene effect reads\n')

# Gate is now immutable. Read the source once and verify full feature/cell closure.
ck('source_pre_hash',digest(file=cfg$source$path,algo='sha256')==cfg$source$sha256&&file.info(cfg$source$path)$size==cfg$source$bytes)
cat('REAL_RDS_READ_START exactly one readRDS\n')
obj<-readRDS(cfg$source$path);ck('valid_object',isTRUE(validObject(obj)))
counts<-LayerData(obj,assay='RNA',layer='counts')
ledger<-rs('/analysis/tables/all_feature_filter_ledger.csv')
definition<-rs('FUNCTION-INPUT-REFERENCE-01_selection_evidence_feature_inventory_v1.csv')
ck('matrix_dimensions',identical(dim(counts),c(36601L,2698L)))
ck('exact_barcode_order',identical(colnames(counts),m$cell_key))
ck('exact_feature_order',identical(rownames(counts),ledger$feature_id)&&!anyDuplicated(ledger$feature_id))
ck('raw_integer_counts',all(is.finite(counts@x)&counts@x>=0&counts@x==round(counts@x)))
ck('count_depth_closure',all(Matrix::colSums(counts)==m$nCount)&&all(Matrix::colSums(counts>0)==m$nFeature))
ck('frozen_partition',identical(as.character(obj[[]]$phaseB_cluster_res0.4),as.character(m$cluster)))
keep<-ledger$filterByExpr_pass;def<-ledger$selection_or_previously_described;family<-ledger$primary_nondefinition_family
ck('fixed_864_853',sum(keep)==864&&sum(family)==853&&identical(family,keep&!def))
ck('definition_ID_closure',nrow(definition)==25&&identical(def,ledger$feature_id%in%definition$feature_ids))
make_pb<-function(sel){
 ds<-do.call(rbind,lapply(pts,function(pt)data.frame(patient_unit_id=pt,candidate_status=c('Reference','Candidate'))))
 ds$library_id<-paste(sub('GSE253903::','',ds$patient_unit_id),ds$candidate_status,sep='__')
 groups<-lapply(seq_len(nrow(ds)),function(i)which(sel&m$patient_unit_id==ds$patient_unit_id[i]&m$is_AB==(ds$candidate_status[i]=='Candidate')))
 ds$n_cells<-lengths(groups);stopifnot(all(ds$n_cells>0))
 membership<-sparseMatrix(i=unlist(groups),j=rep(seq_along(groups),lengths(groups)),x=1,dims=c(ncol(counts),length(groups)))
 pb<-as.matrix(counts%*%membership);colnames(pb)<-ds$library_id
 loop<-vapply(groups,function(i)Matrix::rowSums(counts[,i,drop=FALSE]),numeric(nrow(counts)))
 stopifnot(all(pb==loop),all(colSums(pb)==vapply(groups,function(i)sum(m$nCount[i]),numeric(1))))
 ds$raw_library_counts<-colSums(pb);ds$detected_genes<-colSums(pb>0)
 list(counts=pb,design=ds)
}
pbmain<-make_pb(primary);pbs<-list(U_primary=pbmain)
if(sdepth_ok)pbs$S_depth<-make_pb(sdsel)
for(n in names(pbs)){wc(pbs[[n]]$design,paste0(n,'_library_design'));gzout(data.frame(feature_id=rownames(pbs[[n]]$counts),pbs[[n]]$counts,check.names=FALSE),paste0(n,'_raw_pseudobulk'))}
rm(counts,obj);gc()
fit_one<-function(dat,label){
 outdir<-file.path('models',label);dir.create(outdir)
 pb<-dat$counts;ds<-dat$design
 ds$candidate_status<-factor(ds$candidate_status,levels=c('Reference','Candidate'));ds$patient_unit_id<-factor(ds$patient_unit_id,levels=pts)
 design<-model.matrix(~patient_unit_id+candidate_status,ds)
 stopifnot(nrow(design)==12,qr(design)$rank==7,all(colSums(pb)>0))
 write.csv(data.frame(library_id=ds$library_id,design,check.names=FALSE),file.path(outdir,'design_matrix.csv'),row.names=FALSE)
 estimable<-keep&rowSums(pb)>0
 y<-calcNormFactors(DGEList(pb[estimable,,drop=FALSE]),method='TMM')
 stopifnot(all(is.finite(y$samples$norm.factors)&y$samples$norm.factors>0))
 tp<-limma::chooseLowessSpan(nrow(y)*sqrt(5),small.n=20,min.span=.02)
 wj(list(label=label,model='~patient_unit_id+candidate_status',contrast='Candidate minus U',patients=pts,rank=7,residual_df=5,libraries=12,fit_features=nrow(y),frozen_fit_features=864,frozen_test_family=853,all_zero_omissions=sum(keep&!estimable),top_proportion=tp,legacy=FALSE,robust=TRUE,dispersion='NULL',abundance_trend=TRUE,winsor_tail_p=c(.05,.10),filter_recomputed=FALSE,time_before_fit=as.character(Sys.time())),file.path(outdir,'parameters_before_fit.json'))
 fit<-glmQLFit(y,design,dispersion=NULL,robust=TRUE,legacy=FALSE,abundance.trend=TRUE,winsor.tail.p=c(.05,.10),top.proportion=tp)
 tt<-glmQLFTest(fit,coef='candidate_statusCandidate')$table
 stopifnot(identical(rownames(tt),ledger$feature_id[estimable]),all(is.finite(tt$logFC)),all(is.finite(tt$PValue)&tt$PValue>=0&tt$PValue<=1))
 result<-ledger[,c('feature_id','submitted_symbol')];result$fixed_fit_feature<-keep;result$definition_related<-def;result$fixed_nondefinition_family<-family;result$estimable<-estimable
 for(n in c('logFC','logCPM','F','PValue')){result[[n]]<-NA_real_;result[[n]][estimable]<-tt[[n]]}
 result$FDR<-NA_real_;test<-family&estimable;result$FDR[test]<-p.adjust(result$PValue[test],method='BH',n=853)
 result$F[def]<-NA_real_;result$PValue[def]<-NA_real_
 result$test_scope<-ifelse(!keep,'ORIGINAL_FILTER_NOT_TESTED',ifelse(!estimable,'ZERO_NOT_ESTIMABLE',ifelse(def,'DEFINITION_OR_PREVIOUS_DESCRIPTION','EXPLORATORY_FIXED_NONDEFINITION')))
 write.csv(result,file.path(outdir,'all_gene_effects.csv'),row.names=FALSE,na='NA')
 lqc<-cbind(ds,y$samples[,c('lib.size','norm.factors')]);lqc$effective_library<-lqc$lib.size*lqc$norm.factors
 write.csv(lqc,file.path(outdir,'library_QC.csv'),row.names=FALSE)
 lcpm<-cpm(y,log=TRUE,prior.count=2)
 delta<-vapply(pts,function(pt){i<-which(ds$patient_unit_id==pt);lcpm[,i[ds$candidate_status[i]=='Candidate']]-lcpm[,i[ds$candidate_status[i]=='Reference']]},numeric(nrow(y)))
 write.csv(data.frame(feature_id=rownames(lcpm),delta,check.names=FALSE),file.path(outdir,'patient_paired_logCPM_delta.csv'),row.names=FALSE)
 wj(list(status='FIT_COMPLETE',label=label,common_NB_dispersion=fit$common.dispersion,estimable_family=sum(test),FDR05=sum(result$FDR<.05,na.rm=TRUE),memory=readLines('/proc/self/status')[grepl('^Vm(Peak|HWM|RSS):',readLines('/proc/self/status'))]),file.path(outdir,'fit_receipt.json'))
 list(result=result,delta=delta)
}
workers<-min(length(pbs),cfg$available_workers)
fits<-parallel::mclapply(names(pbs),function(n)fit_one(pbs[[n]],n),mc.cores=workers,mc.set.seed=FALSE);names(fits)<-names(pbs)
ck('all_requested_models_completed',all(vapply(fits,function(x)is.list(x)&&!inherits(x,'try-error'),logical(1))))
main<-fits$U_primary$result
old<-rs('/workers/LOO_5/all_gene_effects.csv');oldprimary<-rs('/primary/all_gene_effects.csv');olddelta<-rs('/workers/LOO_5/patient_paired_logCPM_delta.csv')
ck('baseline_gene_keys',identical(old$feature_id,ledger$feature_id)&&identical(oldprimary$feature_id,ledger$feature_id))
od<-olddelta[match(ledger$feature_id,olddelta$feature_id),-1,drop=FALSE]
ck('baseline_six_patient_columns',setequal(colnames(od),pts))
ix<-which(family)
cmp<-data.frame(feature_id=ledger$feature_id[ix],symbol=ledger$submitted_symbol[ix],old_six_logFC=old$logFC[ix],old_six_FDR=old$FDR[ix],U_logFC=main$logFC[ix],U_FDR=main$FDR[ix],change_U_minus_old=main$logFC[ix]-old$logFC[ix],old_19_report_flag=oldprimary$report_flag[ix],old_33_FDR_flag=!is.na(oldprimary$FDR[ix])&oldprimary$FDR[ix]<.05)
cmp$same_direction_old<-ifelse(is.finite(cmp$old_six_logFC)&is.finite(cmp$U_logFC),sign(cmp$old_six_logFC)==sign(cmp$U_logFC),NA)
cmp$absolute_effect_reduced<-ifelse(is.finite(cmp$change_U_minus_old),abs(cmp$U_logFC)<abs(cmp$old_six_logFC),NA)
md<-fits$U_primary$delta[match(cmp$feature_id,rownames(fits$U_primary$delta)),,drop=FALSE]
cmp$patient_direction_agree_n<-rowSums(sign(md)==sign(cmp$U_logFC),na.rm=TRUE);cmp$patient_evaluable_n<-rowSums(is.finite(md))
if(sdepth_ok){sd<-fits$S_depth$result;cmp$S_depth_logFC<-sd$logFC[ix];cmp$S_depth_FDR<-sd$FDR[ix];cmp$S_depth_same_direction<-ifelse(is.finite(cmp$S_depth_logFC)&is.finite(cmp$U_logFC),sign(cmp$S_depth_logFC)==sign(cmp$U_logFC),NA)}else{cmp$S_depth_logFC<-NA_real_;cmp$S_depth_FDR<-NA_real_;cmp$S_depth_same_direction<-NA}
cmp$depth_interpretation<-if(!sdepth_ok)'DEPTH_LIMITED_BRANCH_NOT_EVALUABLE' else 'MARGINAL_OVERLAP_ONLY_NOT_CONFOUNDING_REMOVAL'
# Interpretation flags are transparent descriptors, not identity calls or success gates.
cmp$direction_preserved_description<-cmp$same_direction_old
cmp$reference_composition_change_description<-ifelse(is.na(cmp$same_direction_old),'UNRESOLVED',ifelse(!cmp$same_direction_old,'DIRECTION_REVERSED',ifelse(cmp$absolute_effect_reduced,'SAME_DIRECTION_SMALLER_ABSOLUTE_EFFECT','SAME_DIRECTION_NOT_SMALLER')))
wc(cmp,'all853_reference_composition_comparison');wc(cmp[cmp$old_19_report_flag|cmp$old_33_FDR_flag,],'fixed19_and33_evidence')
long<-do.call(rbind,lapply(seq_along(pts),function(j)data.frame(feature_id=cmp$feature_id,symbol=cmp$symbol,patient_unit_id=pts[j],U_delta=md[,j],old_mixed_delta=od[ix,pts[j]],AB_cells=yields$AB[j],U_cells=yields$U[j],old_mixed_cells=yields$old_mixed_reference[j])))
wc(long,'patient_effect_direction_comparison')
common<-is.finite(cmp$old_six_logFC)&is.finite(cmp$U_logFC)
ck('fixed_report_flags',sum(cmp$old_19_report_flag)==19&&sum(cmp$old_33_FDR_flag)==33)
ck('depth_receipt_not_changed',all(vapply(depthseal$path,function(p)digest(file=p,algo='sha256'),character(1))==depthseal$sha256))
ck('source_post_hash',digest(file=cfg$source$path,algo='sha256')==cfg$source$sha256)
wc(integrity(),'input_post_integrity')
pd<-do.call(rbind,plotdata);pd$patient<-factor(pd$patient,levels=sub('GSE253903::','',pts))
p1<-ggplot(pd,aes(group,value,fill=group))+geom_boxplot(width=.6,outlier.size=.4)+facet_grid(variable~patient,scales='free_y')+scale_fill_manual(values=c(Candidate='#446A90',Reference_U='#D4A05A'))+labs(x=NULL,y='Natural log(1 + value)',title='Same-patient C1 depth distributions',subtitle='GSE253903 | 136 A+B candidates; 237 U references | six patients',caption='Boxplots describe cells; patients remain the statistical units. No cell-level significance tests.')+theme_bw(base_size=10)+theme(legend.position='bottom',axis.text.x=element_blank(),axis.ticks.x=element_blank(),strip.text=element_text(size=9))
ggsave('figures/01_depth_overlap.png',p1,width=12,height=6,dpi=200)
p2<-ggplot(cmp,aes(old_six_logFC,U_logFC))+geom_hline(yintercept=0,colour='grey80')+geom_vline(xintercept=0,colour='grey80')+geom_abline(slope=1,intercept=0,linetype=2,colour='grey55')+geom_point(colour='grey65',size=1,alpha=.65)+geom_point(data=cmp[cmp$old_19_report_flag,],shape=21,fill='#446A90',colour='black',size=2)+labs(x='Original six-patient A+B vs C+U log2FC',y='Same six-patient A+B vs U log2FC',title='Sensitivity to reference composition',subtitle='853 frozen nondefinition features; outlined points = fixed 19 reported genes',caption='Dependent comparisons, not external replication. Different reference sizes and TMM factors affect precision and scale.')+theme_bw(base_size=11)
ggsave('figures/02_reference_effect_comparison.png',p2,width=8,height=7,dpi=200)
res<-list(status='EXECUTION_COMPLETE_AWAITING_CONTROLLER_REVIEW',interpretation=if(sdepth_ok)'DEPTH_BRANCH_EVALUABLE_WITH_LIMITATIONS' else 'DEPTH_LIMITED',patients=6,primary_candidate=136,U_reference=237,old_reference=452,core=2698,A=90,B=222,S_depth_evaluable=sdepth_ok,S_depth_candidate=sum(sdsel&m$is_AB),models_run=names(fits),old_models_refit=FALSE,frozen_family=853,estimable_family=sum(common),direction_same=sum(cmp$same_direction_old,na.rm=TRUE),effect_spearman=cor(cmp$old_six_logFC[common],cmp$U_logFC[common],method='spearman'),U_FDR05=sum(cmp$U_FDR<.05,na.rm=TRUE),fixed19_direction_same=sum(cmp$same_direction_old[cmp$old_19_report_flag],na.rm=TRUE),RDS_read_count=1,workers=workers,threads_per_worker=1,source_sha256=cfg$source$sha256,time=as.character(Sys.time()),no_new_identity=TRUE,no_new_candidates=TRUE,no_new_cohorts=TRUE)
wj(res,'receipt.json');cat(toJSON(res,auto_unbox=TRUE,pretty=TRUE),'\n')
