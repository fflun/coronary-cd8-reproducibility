root<-normalizePath(commandArgs(TRUE)[1]);.libPaths(c('/home/data/t130627/R_libs',.libPaths()))
suppressPackageStartupMessages({library(Matrix);library(jsonlite);library(digest)})
options(warn=1);wc<-function(x,p)write.csv(x,file.path(root,p),row.names=FALSE,na='NA');wj<-function(x,p)write_json(x,file.path(root,p),pretty=TRUE,auto_unbox=TRUE,na='null',digits=16)
gz<-function(x,p){co<-gzfile(file.path(root,p),'wt');write.csv(x,co,row.names=FALSE,na='NA');close(co)}
cfg<-fromJSON(file.path(root,'config.json'));frozen<-read.csv(file.path(root,'frozen_cells.csv'),check.names=FALSE)
src<-file.path(dirname(root),'inventory/bounded_nonRNA_layers.rds');x<-readRDS(src);ass<-x$assays[[cfg$ADT_assay]]
a<-ass[['counts']];stopifnot(!is.null(a),all(is.finite(a@x)&a@x>=0&a@x==round(a@x)))
panel<-rownames(a);iso<-panel%in%cfg$isotype_features;bio<-!iso&!panel%in%cfg$nonprotein_features
stopifnot(sum(bio)>0,all(unlist(c(cfg$core_ADT,cfg$reference_ADT))%in%panel))
den<-exp(Matrix::colSums(log1p(a[bio,,drop=FALSE]))/sum(bio))
selected<-unlist(c(cfg$core_ADT,cfg$reference_ADT));computed<-log1p(sweep(as.matrix(a[selected,,drop=FALSE]),2,den,'/'))
native<-ass[['data']];err<-NA_real_;native_all_err<-NA_real_;used<-computed;method<-'ONE_CLR_FROM_RAW_COUNTS'
if(!is.null(native)&&all(selected%in%rownames(native))&&all(colnames(a)%in%colnames(native))){
 n<-as.matrix(native[selected,colnames(a),drop=FALSE]);err<-max(abs(n-computed));all_den<-exp(Matrix::colSums(log1p(a))/nrow(a));native_all_err<-max(abs(n-log1p(sweep(as.matrix(a[selected,,drop=FALSE]),2,all_den,'/'))));if(err<1e-10){used<-n;method<-'REUSED_EXISTING_DATA_EXACT_NONISOTYPE_CLR'}
}
meta<-x$metadata;mi<-match(colnames(a),meta$source_cell_key);stopifnot(!anyNA(mi));sample<-as.character(meta$sampleID[mi]);keys<-sub('^atlas_GSE314596_','',frozen$cell_key);ai<-match(keys,colnames(a));stopifnot(!anyNA(ai),all(sample[ai]==frozen$sampleID))
umi<-Matrix::colSums(a);frozen$patient<-frozen$patient_unit;frozen$ADT_UMI<-umi[ai];frozen$ADT_matched<-TRUE;frozen$ADT_nonzero<-frozen$ADT_UMI>0
for(m in names(cfg$core_ADT)){frozen[[paste0('ADT_raw_',m)]]<-as.numeric(a[cfg$core_ADT[[m]],ai]);frozen[[paste0('ADT_CLR_',m)]]<-used[cfg$core_ADT[[m]],ai]}
for(m in c('memory','terminal','S','effector','cytotoxic'))frozen[[paste0('frozen_',m)]]<-frozen[[m]]
names(den)<-colnames(a)
gz(data.frame(source_cell_key=colnames(a),sampleID=sample,ADT_UMI=umi,CLR_denominator=den),'all_ADT_depth_denominator.csv.gz')
wc(data.frame(feature=panel,isotype=iso,nonprotein=panel%in%cfg$nonprotein_features,in_CLR_denominator=bio,detected_all=Matrix::rowSums(a>0),detected_frozen=Matrix::rowSums(a[,ai,drop=FALSE]>0)),'panel_presence.csv')
rna_path<-'/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/full_input_export_v2/GSE314596_frozen_entry_full_RNA_counts.rds'
stopifnot(digest(file=rna_path,algo='sha256')==cfg$RNA_counts_sha256);rna<-readRDS(rna_path)
ri<-match(frozen$cell_key,colnames(rna));stopifnot(!anyNA(ri),all(Matrix::colSums(rna)[ri]==frozen$full_gene_UMI))
programs<-c(cfg$old_programs,setNames(cfg$discovery_programs,paste0('D_',names(cfg$discovery_programs))))
genes<-unique(c(unlist(programs),unlist(cfg$RNA_pairs)));gi<-match(genes,rownames(rna));z<-matrix(NA_real_,length(genes),nrow(frozen),dimnames=list(genes,frozen$cell_key));z[!is.na(gi),]<-as.matrix(rna[gi[!is.na(gi)],ri,drop=FALSE]);rm(rna);gc()
ln<-log1p(sweep(z,2,frozen$full_gene_UMI,'/')*10000)
gz(data.frame(feature=genes,z,check.names=FALSE),'frozen_RNA_program_raw_counts.csv.gz')
cov<-list();geneinfo<-list();k<-0
for(pt in cfg$patients){
 ii<-which(frozen$patient==pt);d<-frozen[ii,];sam<-unique(d$sampleID);stopifnot(length(sam)==1)
 for(p in names(programs)){
  gs<-programs[[p]];present<-gs[gs%in%genes[!is.na(gi)]];variable<-present[apply(ln[present,ii,drop=FALSE],1,function(v)length(unique(v))>1)]
  eligible<-length(present)>=max(3,ceiling(.8*length(gs)))&&length(variable)>=3
  score<-rep(NA_real_,length(ii))
  if(eligible){
   ranks<-t(sapply(present,function(g){v<-ln[g,ii];vr<-v;if(length(unique(vr))==1)return(rep(.5,length(v)));vout<-findInterval(v,sort(vr))/length(vr);m<-match(v,vr);ok<-!is.na(m);vout[ok]<-((rank(vr,ties.method='average')-.5)/length(vr))[m[ok]];vout}));score<-colMeans(ranks)
  }
  d[[p]]<-score;k<-k+1;cov[[k]]<-data.frame(patient=pt,program=p,defined=length(gs),measured=length(present),variable=length(variable),eligible=eligible)
  geneinfo[[k]]<-data.frame(patient=pt,program=p,gene=gs,measured=gs%in%present,variable_in_frozen_CD8=gs%in%variable)
 }
 for(m in names(cfg$RNA_pairs)){d[[paste0('RNA_raw_',m)]]<-z[cfg$RNA_pairs[[m]],ii];d[[paste0('RNA_log_',m)]]<-ln[cfg$RNA_pairs[[m]],ii]}
 fit<-which(sample==sam&umi>0);fd<-data.frame(patient=pt,barcode=colnames(a)[fit],target=colnames(a)[fit]%in%keys, t(used[,fit,drop=FALSE]),check.names=FALSE);names(fd)[-(1:3)]<-names(c(cfg$core_ADT,cfg$reference_ADT))
 gz(d,paste0(pt,'_cell_values_scores.csv.gz'));gz(fd,paste0(pt,'_fit_population_CLR.csv.gz'))
 if(any(iso)){iso_val<-log1p(sweep(as.matrix(a[iso,fit,drop=FALSE]),2,den[fit],'/'));isotab<-do.call(rbind,lapply(rownames(iso_val),function(n)data.frame(patient=pt,isotype=n,n_all=length(fit),n_target=length(ii),all_median=median(iso_val[n,]),target_median=median(iso_val[n,colnames(iso_val)%in%keys]),target_q95=quantile(iso_val[n,colnames(iso_val)%in%keys],.95))))}
 else isotab<-data.frame(patient=pt,isotype='NO_ISOTYPE_FEATURE_IN_ASSAY',n_all=length(fit),n_target=length(ii),all_median=NA_real_,target_median=NA_real_,target_q95=NA_real_)
 wc(isotab,paste0(pt,'_isotype_diagnostics.csv'))
}
wc(do.call(rbind,cov),'program_coverage.csv');wc(do.call(rbind,geneinfo),'program_gene_coverage.csv')
wc(data.frame(cell_key=frozen$cell_key,source_cell_key=keys,sampleID=frozen$sampleID,patient=frozen$patient,ADT_matched=frozen$ADT_matched,ADT_nonzero=frozen$ADT_nonzero,layer=frozen$layer,cluster6=frozen$frozen_naive_Tcm_like_annotation),'cell_match.csv')
wj(list(status='BOUNDED_PREPARATION_COMPLETE',normalization=method,existing_data_max_difference=err,existing_data_all_panel_CLR_difference=native_all_err,ADT_features=nrow(a),ADT_source_cells=ncol(a),nonisotype_denominator=sum(bio),isotypes=sum(iso),matched=nrow(frozen),zero_ADT_target=sum(!frozen$ADT_nonzero),programs=length(programs),RNA_counts_pre_post=identical(digest(file=rna_path,algo='sha256'),cfg$RNA_counts_sha256)),'receipt.json')
