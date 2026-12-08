# One authorized erratum; native dsb FALSE branch, no new identity classifier.
source('scripts/atlas/HUMAN_GSE253902_RNA_ADT_v1.R')
parent <- run
run <- file.path(parent,'resume01')
spec <- jsonlite::fromJSON(paste0('reports/tasks/',task,'_program_specification_v1a.json'))
stopifnot(spec$ADT_sensitivity$default_pseudocount==1,!spec$ADT_sensitivity$define.pseudocount)
old <- 'results/HUMAN_GSE253902_TPEX_ORTHOGONAL_INPUT_FEASIBILITY_01_v1'
samples <- jsonlite::fromJSON(file.path(old,'sample_mapping.json'))
patients <- spec$patient_order
dir.create(file.path(run,'patients'),showWarnings=FALSE)
pd <- function(i)file.path(run,'patients',patients[i])
readgz <- function(p)read.delim(gzfile(p),header=FALSE,quote='',comment.char='',check.names=FALSE)
gztable <- function(d,p) {con<-gzfile(p,'wt',encoding='UTF-8');on.exit(close(con));write.csv(d,con,row.names=FALSE,na='NA')}
writej <- function(x,p)jsonlite::write_json(x,p,auto_unbox=TRUE,pretty=TRUE,na='null')
getpaths <- function(i)file.path(old,'input',basename(samples$urls[[i]]))
safe_cor <- function(x,y,min_n=10) {
  ok<-is.finite(x)&is.finite(y);n<-sum(ok)
  if(n<min_n)return(c(value=NA,n=n,code=1))
  if(sd(x[ok])==0||sd(y[ok])==0)return(c(value=NA,n=n,code=2))
  c(value=cor(x[ok],y[ok],method='spearman'),n=n,code=0)
}
m0 <- function() {
  stopifnot(identical(patients,samples$patient),as.character(packageVersion('dsb'))=='2.0.1')
  checks<-list();keys<-character()
  for(i in seq_along(patients)){
    dir.create(pd(i),showWarnings=FALSE)
    paths<-getpaths(i);f<-readgz(paths[grepl('features',paths)]);b<-readgz(paths[grepl('barcodes',paths)])[[1]]
    stopifnot(ncol(f)==3,!anyDuplicated(f[[1]]),!anyDuplicated(f[[2]]),!anyDuplicated(b),nrow(f)==36884)
    ids<-sub('\\.[0-9]+$','',f[[1]])
    rr<-f[[3]]=='Gene Expression';stopifnot(sum(rr)==36601,sum(!rr)==283,!anyDuplicated(ids[rr]))
    iso<-grepl('^IsoCtrl',f[[1]]);stopifnot(sum(iso)==9,!iso[match('IgG_Fc_ADT',f[[2]])])
    prior<-read.csv(file.path(old,samples$gsm[i],'barcode_pairing_and_coverage_proxies.csv'),check.names=FALSE)
    stopifnot(identical(b,prior$barcode),identical(paste(patients[i],b,sep='|'),prior$cell_key),nrow(prior)==length(b))
    keys<-c(keys,prior$cell_key)
    requested<-unique(c(unlist(spec$lineage),unlist(spec$RNA_programs),spec$RNA_additional_descriptive_only))
    requested<-setdiff(requested,spec$lineage$gamma_delta_variable_feature_prefixes)
    requested<-union(requested,f[[2]][rr&grepl('^(TRDV|TRGV)',f[[2]])])
    ix<-match(requested,f[[2]])
    route<-data.frame(patient=patients[i],requested_symbol=requested,original_symbol=f[[2]][ix],feature_id=f[[1]][ix],normalized_feature_id=ids[ix],feature_type=f[[3]][ix],route=ifelse(is.na(ix),'NOT_MEASURED','EXACT_UNIQUE_SYMBOL_TO_FEATURE_ID'))
    tab(route,file.path(pd(i),'feature_route.csv'))
    a<-unlist(spec$ADT_biological_panel);stopifnot(all(a %in% f[[2]][!rr]))
    iso_names<-f[[2]][iso]
    tab(data.frame(patient=patients[i],feature_id=f[[1]][!rr],symbol=f[[2]][!rr],isotype=iso[!rr]),file.path(pd(i),'ADT_panel.csv'))
    checks[[i]]<-data.frame(patient=patients[i],n_columns=length(b),n_RNA=sum(rr),n_ADT=sum(!rr),isotypes=sum(iso),key_exact=TRUE,RNA_ID_unique=TRUE,missing_requested=sum(is.na(ix)))
  }
  stopifnot(!anyDuplicated(keys),length(keys)==26226)
  tab(do.call(rbind,checks),file.path(run,'M0_patient_key_feature_checks.csv'))
  writej(list(status='M0_PASS',unique_keys=length(keys),old_environment_reused=TRUE,effective_pseudocount=1,real_expression_read=FALSE),file.path(run,'M0_release.json'))
}
extract <- function(i) {
  stopifnot(file.exists(file.path(run,'M0_release.json')))
  paths<-getpaths(i);f<-readgz(paths[grepl('features',paths)]);b<-readgz(paths[grepl('barcodes',paths)])[[1]]
  con<-gzfile(paths[grepl('matrix',paths)],'rt');x<-as(Matrix::readMM(con),'CsparseMatrix');close(con)
  stopifnot(identical(dim(x),c(nrow(f),length(b))))
  dimnames(x)<-list(f[[1]],b);rr<-f[[3]]=='Gene Expression';rna_total<-Matrix::colSums(x[rr,]);rna_detect<-Matrix::colSums(x[rr,]>0)
  r<-read.csv(file.path(pd(i),'feature_route.csv'),check.names=FALSE);valid<-!is.na(r$feature_id)
  z<-matrix(NA_real_,nrow(r),length(b),dimnames=list(r$requested_symbol,b));z[valid,]<-as.matrix(x[match(r$feature_id[valid],f[[1]]),,drop=FALSE])
  adt<-as.matrix(x[!rr,]);rownames(adt)<-f[[2]][!rr];iso<-grepl('^IsoCtrl',f[[1]][!rr]);rm(x);gc()
  hits<-function(g)colSums(z[g,,drop=FALSE]>0) # NA propagates, no missing-zero substitution
  T_hits<-hits(spec$lineage$T);pab<-T_hits>=2&z['CD8A',]>0&z['CD8B',]>0;pb<-T_hits>=2&z['CD8B',]>0
  ab<-hits(c('CD3D','CD3E','CD3G'))>=1&hits(c('TRAC','TRBC1','TRBC2'))>=1
  gd0<-hits(spec$lineage$gamma_delta)>=2;gh<-hits(spec$lineage$gamma_delta)
  vars<-grep('^(TRDV|TRGV)',rownames(z),value=TRUE);vh<-if(length(vars))hits(vars) else rep(NA_integer_,length(b))
  gd<-gd0|(gh>=1&vh>=1);inn<-hits(spec$lineage$innate)>=2
  flags<-sapply(c('B','myeloid','mural','endothelial'),function(n)hits(spec$lineage[[n]])>=2)
  cross<-rowSums(flags)>=1;it<-hits(spec$lineage$innate_T_unresolved)>=2
  clear<-ab&!gd&!inn&!cross&!it
  d<-data.frame(patient=patients[i],barcode=b,cell_key=paste(patients[i],b,sep='|'),T_hits=T_hits,P_AB=pab,P_B=pb,alpha_beta_supported=ab,gd_legacy=gd0,gd_boundary=gd,innate_boundary=inn,cross_lineage_boundary=cross,innate_T_unresolved=it,CD4_overlap=z['CD4',]>0,L_clear_working=pab&clear,P_B_clear=pb&clear,RNA_UMI=rna_total,RNA_nFeature=rna_detect,ADT_UMI=colSums(adt),nonisotype_ADT_UMI=colSums(adt[!iso,,drop=FALSE]),median_log1p_9_isotypes=apply(log1p(adt[iso,,drop=FALSE]),2,median),lineage_evaluable=!is.na(clear))
  for(n in colnames(flags))d[[paste0(n,'_boundary')]]<-flags[,n]
  d$gd_variable_detected_features<-apply(z[vars,,drop=FALSE],2,function(v)paste(names(v)[which(v>0)],collapse=';'))
  prior<-read.csv(file.path(old,samples$gsm[i],'barcode_pairing_and_coverage_proxies.csv'),check.names=FALSE)
  bool<-function(v)toupper(as.character(v))=='TRUE'
  stopifnot(identical(d$cell_key,prior$cell_key),all(d$P_AB==bool(prior$CD8AB_proxy)),all(d$P_B==bool(prior$CD8B_supported_proxy)),all(gd0==bool(prior$gamma_delta_boundary)),all(inn==bool(prior$innate_boundary)),all(rna_total==prior$RNA_UMI),all(d$ADT_UMI==prior$ADT_UMI),sum(pab)==spec$expected_P_AB[i],sum(pb)==spec$expected_P_B[i])
  for(g in setdiff(unique(unlist(spec$lineage)),spec$lineage$gamma_delta_variable_feature_prefixes))d[[paste0('RNA_raw_',g)]]<-z[g,]
  gztable(d,file.path(pd(i),'cell_lineage_overlay.csv.gz'))
  counts<-data.frame(patient=patients[i],n_all=nrow(d),P_AB=sum(pab),P_B=sum(pb),L_clear=sum(d$L_clear_working,na.rm=TRUE),P_B_clear=sum(d$P_B_clear,na.rm=TRUE),gd_legacy=sum(pab&gd0),gd_boundary=sum(pab&gd,na.rm=TRUE),innate=sum(pab&inn,na.rm=TRUE),cross_lineage=sum(pab&cross,na.rm=TRUE),innate_T=sum(pab&it,na.rm=TRUE),alpha_beta_unsupported=sum(pab&!ab,na.rm=TRUE),lineage_NA=sum(pab&!d$lineage_evaluable),ADT_zero=sum(d$ADT_UMI==0))
  tab(counts,file.path(pd(i),'denominators.csv'))
  # New derived extraction only; no existing RDS or official membership is written.
  saveRDS(list(RNA=z,ADT=adt,isotype=iso,cell=d),file.path(pd(i),'bounded_extraction.rds'))
  writej(list(status='M1_COMPLETE',counts=counts,original_memberships_unchanged=TRUE),file.path(pd(i),'M1_receipt.json'))
}
background <- function(i) {
  stopifnot(file.exists(file.path(run,'M1_all_pass.json')))
  a<-readRDS(file.path(pd(i),'bounded_extraction.rds'));adt<-a$ADT;d<-a$cell
  noniso<-!a$isotype;stopifnot(sum(noniso)==274,sum(a$isotype)==9)
  primary<-clr(adt[noniso,,drop=FALSE]);primary[,d$ADT_UMI==0]<-NA_real_
  model<-matrix(NA_real_,nrow(adt),ncol(adt),dimnames=dimnames(adt));warns<-character();fit<-NULL;error<-NULL
  keep<-d$ADT_UMI>0;set.seed(spec$ADT_sensitivity$seeds[i])
  fit<-tryCatch(withCallingHandlers(dsb::ModelNegativeADTnorm(adt[,keep,drop=FALSE],denoise.counts=TRUE,use.isotype.control=TRUE,isotype.control.name.vec=rownames(adt)[a$isotype],define.pseudocount=FALSE,fast.km=FALSE,quantile.clipping=FALSE,return.stats=TRUE),warning=function(w){warns<<-c(warns,conditionMessage(w));invokeRestart('muffleWarning')}),error=function(e){error<<-conditionMessage(e);NULL})
  if(!is.null(fit)){
    stopifnot(identical(dimnames(fit$dsb_normalized_matrix),dimnames(adt[,keep,drop=FALSE])))
    model[,keep]<-fit$dsb_normalized_matrix
    gztable(data.frame(patient=patients[i],barcode=rownames(fit$technical_stats),fit$technical_stats,check.names=FALSE),file.path(pd(i),'background_technical_stats.csv.gz'))
    saveRDS(fit$protein_stats,file.path(pd(i),'background_native_protein_stats.rds'))
  }
  # Native fallback proteins are not falsely reported as successfully background-fit.
  bad<-character()
  for(w in warns)if(grepl('empirical background cound not be fit',w,fixed=TRUE)){
    ss<-sub('.*proteins: ','',w);ss<-sub('\\. Value returned.*','',ss);bad<-union(bad,strsplit(ss,', ',fixed=TRUE)[[1]])
  }
  if(length(bad))model[intersect(bad,rownames(model)),]<-NA_real_
  model[!is.finite(model)]<-NA_real_
  diagnostics<-list();k<-0
  for(marker in names(spec$ADT_biological_panel)){
    nm<-spec$ADT_biological_panel[[marker]];j<-match(nm,rownames(adt));scope<-d$P_AB
    for(scale in c('raw','CLR','model')){
      v<-switch(scale,raw=adt[j,],CLR=primary[nm,],model=model[nm,]);vv<-v[scope];ok<-is.finite(vv)
      k<-k+1;diagnostics[[k]]<-data.frame(patient=patients[i],marker=marker,feature=nm,scale=scale,population='P_AB',n_domain=sum(scope),n_evaluable=sum(ok),raw_zero=sum(adt[j,scope]==0),raw_nonzero=sum(adt[j,scope]>0),median=if(any(ok))median(vv[ok]) else NA,q25=if(any(ok))quantile(vv[ok],.25) else NA,q75=if(any(ok))quantile(vv[ok],.75) else NA,minimum=if(any(ok))min(vv[ok]) else NA,maximum=if(any(ok))max(vv[ok]) else NA,rho_ADT=safe_cor(vv,log1p(d$nonisotype_ADT_UMI[scope]))[1],rho_isotype=safe_cor(vv,d$median_log1p_9_isotypes[scope])[1],background_status=if(scale=='model'&&sum(ok)<sum(scope))'BACKGROUND_UNRESOLVED' else if(scale=='model')'MODEL_ESTIMATE_NOT_CALIBRATED_NEGATIVE' else 'NO_ABSOLUTE_POSITIVITY',absolute_positive=NA)
    }
  }
  tab(do.call(rbind,diagnostics),file.path(pd(i),'background_diagnostics.csv'))
  writej(list(patient=patients[i],model_input_cells=sum(keep),all_published_cells=nrow(d),zero_ADT_not_modeled=sum(!keep),seed=spec$ADT_sensitivity$seeds[i],define.pseudocount=FALSE,effective_pseudocount=1,model_error=error,warnings=warns,failed_proteins=bad,finite_model_entries=sum(is.finite(model)),status=if(is.null(error))'M2_COMPLETE_WITH_RECORDED_LIMITATIONS' else 'M2_COMPLETE_MODEL_NA'),file.path(pd(i),'M2_receipt.json'))
  saveRDS(list(CLR=primary,model=model),file.path(pd(i),'background_scales.rds'))
}
all_gate <- function(stage) {
  receipts<-lapply(seq_along(patients),function(i)jsonlite::fromJSON(file.path(pd(i),paste0(stage,'_receipt.json'))))
  writej(list(stage=stage,status='COMPLETE_FOR_ALL_SIX',patients=patients,receipts=receipts),file.path(run,paste0(stage,'_all_pass.json')))
}
if(args[1]=='m0')m0()
if(args[1]=='extract')extract(as.integer(args[2]))
if(args[1]=='background')background(as.integer(args[2]))
if(args[1]=='gate')all_gate(args[2])
scores <- function(i) {
  stopifnot(file.exists(file.path(pd(i),'M2_receipt.json')))
  a<-readRDS(file.path(pd(i),'bounded_extraction.rds'));bg<-readRDS(file.path(pd(i),'background_scales.rds'));mask<-a$cell$P_B;d<-a$cell[mask,];z<-a$RNA[,mask,drop=FALSE]
  ln<-log1p(sweep(z,2,d$RNA_UMI,'/')*10000);ref<-d$P_AB
  rankmat<-t(apply(ln,1,function(v){
    vr<-v[ref];if(anyNA(vr))return(rep(NA_real_,length(v)))
    if(length(unique(vr))==1)return(rep(.5,length(v)))
    out<-findInterval(v,sort(vr))/length(vr);m<-match(v,vr);yes<-!is.na(m);out[yes]<-((rank(vr,ties.method='average')-.5)/length(vr))[m[yes]];out
  }))
  coverage<-list();geneinfo<-list();qt<-list()
  for(p in names(spec$RNA_programs)){
    g<-spec$RNA_programs[[p]];present<-g[!apply(is.na(z[g,,drop=FALSE]),1,all)]
    variable<-present[apply(ln[present,ref,drop=FALSE],1,function(v)length(unique(v))>1)]
    eligible<-length(present)>=max(3,ceiling(.8*length(g)))&&length(variable)>=3
    sc<-if(eligible)colMeans(rankmat[present,,drop=FALSE]) else rep(NA_real_,nrow(d))
    det<-if(length(present))colSums(z[present,,drop=FALSE]>0) else rep(NA_real_,nrow(d))
    d[[p]]<-sc;d[[paste0(p,'_detected')]]<-det
    d[[paste0(p,'_mean_logRNA')]]<-if(length(present))colMeans(ln[present,,drop=FALSE]) else NA_real_
    reason<-if(eligible)'EVALUABLE' else if(length(present)<max(3,ceiling(.8*length(g))))'INSUFFICIENT_FEATURE_COVERAGE' else 'FEWER_THAN_3_VARIABLE_FEATURES'
    coverage[[p]]<-data.frame(patient=patients[i],program=p,n_defined=length(g),n_unique_measured=length(present),n_variable_in_P_AB=length(variable),status=reason)
    geneinfo[[p]]<-data.frame(patient=patients[i],program=p,gene=g,measured=g %in% present,variable_in_P_AB=g %in% variable,detected_P_AB=sapply(g,function(gn)if(gn %in% present)sum(z[gn,ref]>0) else NA),rank_rule=ifelse(g %in% variable,'P_AB_FIXED_EMPIRICAL_MIDRANK',ifelse(g %in% present,'CONSTANT_0.5','NA_NOT_MEASURED')))
    qt[[p]]<-data.frame(patient=patients[i],program=p,Q50=if(eligible)as.numeric(quantile(sc[ref],.5,type=7)) else NA,Q75=if(eligible)as.numeric(quantile(sc[ref],.75,type=7)) else NA)
  }
  qtab<-do.call(rbind,qt);q<-as.matrix(qtab[,c('Q50','Q75')]);rownames(q)<-substr(qtab$program,1,1)
  d$anchor<-anchors(d$N_naive_homing,d$M_memory_maintenance,d$G_GZMK_memory_effector,d$A_recent_activation,d$X_checkpoint_context,d$E_terminal_cytotoxic,d$N_naive_homing_detected,d$M_memory_maintenance_detected,d$G_GZMK_memory_effector_detected,d$A_recent_activation_detected,q)
  for(g in unique(c(unlist(spec$RNA_programs),'IFNG'))){d[[paste0('RNA_raw_',g)]]<-z[g,];d[[paste0('RNA_log_',g)]]<-ln[g,]}
  for(m in names(spec$ADT_biological_panel)){
    nm<-spec$ADT_biological_panel[[m]];d[[paste0('ADT_raw_',m)]]<-a$ADT[nm,mask];d[[paste0('ADT_CLR_',m)]]<-bg$CLR[nm,mask];d[[paste0('ADT_model_',m)]]<-bg$model[nm,mask]
  }
  gztable(d,file.path(pd(i),'cell_RNA_ADT_evidence.csv.gz'))
  tab(do.call(rbind,coverage),file.path(pd(i),'program_coverage.csv'));tab(do.call(rbind,geneinfo),file.path(pd(i),'program_gene_coverage.csv'));tab(qtab,file.path(pd(i),'fixed_P_AB_quantiles.csv'))
  writej(list(status='M3_COMPLETE',n_P_B=nrow(d),n_P_AB=sum(ref),ranks_frozen_on_P_AB=TRUE,new_target_list=FALSE),file.path(pd(i),'M3_receipt.json'))
}
comparisons <- function(i) {
  stopifnot(file.exists(file.path(pd(i),'M3_receipt.json')))
  d<-read.csv(gzfile(file.path(pd(i),'cell_RNA_ADT_evidence.csv.gz')),check.names=FALSE)
  domains<-list(L_clear_working=d$L_clear_working,ALL_P_AB=d$P_AB,P_B_clear=d$P_B_clear)
  contrasts<-spec$reference_contrasts
  protein<-names(spec$ADT_biological_panel)
  tech<-data.frame(logRNA=log1p(d$RNA_UMI),logADT=log1p(d$nonisotype_ADT_UMI),nFeature=d$RNA_nFeature,isotype=d$median_log1p_9_isotypes)
  refs<-list();effects<-list();balances<-list();rels<-list();nr<-ne<-nb<-nc<-0
  pairlist<-rbind(c('M_memory_maintenance','SLAMF6'),cbind('X_checkpoint_context',c('PD-1','TIGIT','LAG3','CD39')),cbind('A_recent_activation',c('CD69','CD137','PD-1')),cbind('N_naive_homing',c('CCR7','CD45RA','CD62L')))
  covs<-cbind(A=d$A_recent_activation,logRNA=tech$logRNA,logADT=tech$logADT,isotype=tech$isotype)
  status<-function(n1,n2)if(min(n1,n2)==0)'NA_NO_REFERENCE' else if(min(n1,n2)<5)'SMALL_N_DESCRIPTIVE' else 'PATIENT_DIRECTION_ELIGIBLE'
  for(dom in names(domains)){
    inc<-domains[[dom]] %in% TRUE
    for(anc in c('N_anchor','OM_anchor','AM_anchor','UNASSIGNED_MIXED','ANCHOR_NOT_EVALUABLE')){
      nr<-nr+1;refs[[nr]]<-data.frame(patient=patients[i],domain=dom,anchor=anc,n=sum(inc&d$anchor==anc))
    }
    for(k in seq_len(nrow(contrasts))){
      aa<-contrasts[k,1];bb<-contrasts[k,2];base1<-inc&d$anchor==aa;base2<-inc&d$anchor==bb
      overlap<-rep(FALSE,nrow(d));ranges<-data.frame(variable=names(tech),lower=NA_real_,upper=NA_real_)
      if(any(base1)&&any(base2)){
        overlap<-rep(TRUE,nrow(d))
        for(t in seq_along(tech)){
          lower<-max(min(tech[base1,t]),min(tech[base2,t]));upper<-min(max(tech[base1,t]),max(tech[base2,t]));ranges[t,c('lower','upper')]<-c(lower,upper)
          overlap<-overlap&tech[,t]>=lower&tech[,t]<=upper
        }
      }
      for(sens in c('original','technical_overlap')){
        one<-base1&if(sens=='original')TRUE else overlap;two<-base2&if(sens=='original')TRUE else overlap
        for(t in seq_along(tech)){
          x<-tech[one,t];y<-tech[two,t];pooled<-if(length(x)>1&&length(y)>1)sqrt((var(x)+var(y))/2) else NA
          nb<-nb+1;balances[[nb]]<-data.frame(patient=patients[i],domain=dom,contrast=paste(aa,bb,sep='_minus_'),sensitivity=sens,variable=names(tech)[t],n1=sum(one),n2=sum(two),original_n1=sum(base1),original_n2=sum(base2),overlap_min=ranges$lower[t],overlap_max=ranges$upper[t],median_difference=if(length(x)&&length(y))median(x)-median(y) else NA,SMD=if(is.finite(pooled)&&pooled>0)(mean(x)-mean(y))/pooled else NA)
        }
        for(sc in c('CLR','model'))for(m in protein){
          v<-d[[paste0('ADT_',sc,'_',m)]];x<-v[one&is.finite(v)];y<-v[two&is.finite(v)]
          ne<-ne+1;effects[[ne]]<-data.frame(patient=patients[i],domain=dom,contrast=paste(aa,bb,sep='_minus_'),sensitivity=sens,scale=sc,marker=m,n1=length(x),n2=length(y),median1=if(length(x))median(x) else NA,median2=if(length(y))median(y) else NA,IQR1=if(length(x))IQR(x) else NA,IQR2=if(length(y))IQR(y) else NA,effect=if(length(x)&&length(y))median(x)-median(y) else NA,status=if((any(one)&&!length(x))||(any(two)&&!length(y)))'NA_BACKGROUND_UNRESOLVED' else status(length(x),length(y)))
        }
      }
    }
    for(sc in c('CLR','model'))for(j in seq_len(nrow(pairlist))){
      ax<-pairlist[j,1];m<-pairlist[j,2];x<-d[[ax]];y<-d[[paste0('ADT_',sc,'_',m)]]
      co<-safe_cor(x[inc],y[inc]);code<-c('EVALUABLE','NA_N_LT_10','NA_CONSTANT')[co['code']+1]
      nc<-nc+1;rels[[nc]]<-data.frame(patient=patients[i],domain=dom,scale=sc,axis=ax,marker=m,method='Spearman_descriptive',n=co['n'],effect=co['value'],status=code)
      if((ax=='M_memory_maintenance'&&m=='SLAMF6')||(ax=='X_checkpoint_context'&&m=='PD-1')){
        ok<-inc&is.finite(x)&is.finite(y)&apply(covs,1,function(v)all(is.finite(v)));n<-sum(ok);eff<-NA;reason<-'NA_N_LT_30'
        if(n>=30){
          design<-cbind(intercept=1,covs[ok,,drop=FALSE]);q<-qr(design)
          if(q$rank<ncol(design))reason<-'NA_RANK_DEFICIENT' else {
            rx<-qr.resid(q,rank(x[ok]));ry<-qr.resid(q,rank(y[ok]));reason<-'NA_CONSTANT_RESIDUAL'
            if(sd(rx)>1e-10&&sd(ry)>1e-10){eff<-cor(rx,ry);reason<-'EVALUABLE'}
          }
        }
        nc<-nc+1;rels[[nc]]<-data.frame(patient=patients[i],domain=dom,scale=sc,axis=ax,marker=m,method='partial_rank_descriptive',n=n,effect=eff,status=reason)
      }
    }
  }
  for(item in list(c('patient_reference_coverage','refs'),c('patient_comparison_effects','effects'),c('technical_overlap_balance','balances'),c('continuous_relationships','rels')))tab(do.call(rbind,get(item[2])),file.path(pd(i),paste0(item[1],'.csv')))
  writej(list(status='M4_COMPLETE',cell_p_values=FALSE,cell_bootstrap=FALSE),file.path(pd(i),'M4_receipt.json'))
}
if(args[1]=='scores')scores(as.integer(args[2]))
if(args[1]=='comparisons')comparisons(as.integer(args[2]))
background_diagnostic <- function() {
  out<-list()
  for(i in seq_along(patients)){
    a<-readRDS(file.path(pd(i),'bounded_extraction.rds'));x<-a$ADT[,a$cell$ADT_UMI>0,drop=FALSE]
    out[[i]]<-data.frame(patient=patients[i],feature=rownames(x),n_cells=ncol(x),nonzero=rowSums(x>0),unique_values=apply(x,1,function(v)length(unique(v))),minimum=apply(x,1,min),maximum=apply(x,1,max),isotype=a$isotype)
  }
  tab(do.call(rbind,out),file.path(run,'background_input_degeneracy.csv'))
  # Native helper behavior on synthetic constant input only; not a refit on real cells.
  err<-tryCatch({mclust::Mclust(rep(0,30),G=2,verbose=FALSE,warn=FALSE);'NO_ERROR'},error=function(e)conditionMessage(e))
  writej(list(synthetic_input='30 observed zeros',mclust_version=as.character(packageVersion('mclust')),outcome=err,real_model_rerun=FALSE),file.path(run,'background_constant_synthetic_diagnostic.json'))
}
if(args[1]=='background-diagnostic')background_diagnostic()
if(args[1]=='constant-diagnostic'){
  suppressPackageStartupMessages(library(mclust))
  e<-tryCatch({Mclust(rep(0,30),G=2,verbose=FALSE,warn=FALSE);'NO_ERROR'},error=function(e)conditionMessage(e))
  writej(list(synthetic_input='30 observed zeros',mclust_version=as.character(packageVersion('mclust')),outcome=e,namespace_attached=TRUE,real_model_rerun=FALSE),file.path(run,'background_constant_synthetic_attached.json'))
}
