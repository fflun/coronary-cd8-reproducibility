Sys.setlocale('LC_ALL','.UTF-8')
Sys.setenv(OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,MKL_NUM_THREADS=1)
root<-normalizePath('.',winslash='/',mustWork=TRUE)
out<-file.path(root,'results/HUMAN_FIXED19_INDEPENDENT_ANCHOR_RESOURCE_FIT_01_supplement_v2')
.libPaths(c(file.path(out,'R_library'),.libPaths()))
suppressPackageStartupMessages({library(Matrix);library(Seurat);library(jsonlite);library(ggplot2)})
stopifnot(fromJSON(file.path(out,'environment_receipt.json'))$status=='PASS')
stopifnot(fromJSON(file.path(out,'design_freeze.json'))$expression_read==FALSE)
set.seed(196330)
run<-file.path(out,'run01');dir.create(run,showWarnings=FALSE)
save_table<-function(x,name)write.csv(x,file.path(run,paste0(name,'.csv')),row.names=FALSE,na='NA',fileEncoding='UTF-8')
event<-function(stage){cat(format(Sys.time(),tz='UTC'),stage,'\n');flush.console()}
receipt<-function(name,extra=list())write_json(c(list(stage=name,utc=format(Sys.time(),tz='UTC'),status='COMPLETE'),extra),file.path(run,paste0(name,'_receipt.json')),auto_unbox=TRUE,pretty=TRUE)
fixed<-c('RUNX3','RPS8','CD247','XCL2','XCL1','RGS1','ITM2C','HOPX','GZMA','NSA2','HLA-DRB1','LDHB','CD63','TRAC','CCL4','KLF2','CST7','LGALS1','APOBEC3G')
calgenes<-c('IL7R','PDCD1','CD38','FAS');proteins<-c('CD127_MFI','PD1_MFI','CD38_MFI','CD95_MFI')
labels<-c('ML','Mem','PINT','EFF','Ex')
flip_p<-function(x){
 x<-x[is.finite(x)];n<-length(x);if(n<3)return(NA_real_)
 signs<-as.matrix(expand.grid(rep(list(c(-1,1)),n)))
 mean(abs(as.numeric(signs%*%x)/n)>=abs(mean(x))-1e-12)
}
stopifnot(flip_p(c(1,1,1))==0.25,flip_p(c(-1,-1,-1))==0.25,flip_p(c(-1,0,1))==1)
toy<-data.frame(subject=c('a','a','b'),difference=c(1,3,-2))
stopifnot(mean(aggregate(difference~subject,toy,mean)$difference)==0)
stopifnot(identical(is.finite(log10(c(-1,0,2)-min(c(-1,0,2),0))),c(FALSE,TRUE,TRUE)))
if(!file.exists(file.path(run,'input_receipt.json'))){
 event('READ_FROZEN_PUBLISHED_INPUTS')
 base<-file.path(out,'sources/author_selected/SUPPLEMENTARY_CODE_AND_DATA/Referenced_files/sct_combine')
 md<-read.csv(file.path(out,'final_cell_metadata_bridge.csv'),stringsAsFactors=FALSE,na.strings=c('NA',''))
 bc<-read.delim(file.path(base,'barcodes.tsv'),header=FALSE)$V1
 gn<-read.delim(file.path(base,'genes.tsv'),header=FALSE)$V1
 mat<-as(readMM(file.path(base,'matrix.mtx')),'CsparseMatrix')
 stopifnot(ncol(mat)==1603,nrow(mat)==length(gn),!anyDuplicated(gn),identical(as.character(md$CellID),as.character(bc)))
 dimnames(mat)<-list(gn,bc)
 stopifnot(all(c(fixed,calgenes)%in%gn),all(is.finite(mat@x)),all(mat@x>=0))
 author<-readRDS(file.path(base,'final_SCT_nointegration.rds'))
 orig_version<-as.character(author@version)
 dd<-author@assays$SCT@data
 stopifnot(setequal(colnames(dd),bc),all(c(fixed,calgenes)%in%rownames(dd)))
 xx<-as.matrix(dd[c(fixed,calgenes),bc,drop=FALSE])
 stopifnot(all(is.finite(xx)),all(xx>=0))
 mm<-as.matrix(mat[c(fixed,calgenes),,drop=FALSE]); yy<-log10(1+mm)
 schema<-data.frame(source=c('published_matrix','SCT_data'),genes=c(nrow(mat),nrow(dd)),cells=c(ncol(mat),ncol(dd)),author_RDS_version=orig_version,
    min_value=c(min(mat),min(dd)),max_value=c(max(mat),max(dd)),RNA_transform=c('log10(1+matrix)','unchanged log SCT data for MAST'))
 save_table(schema,'input_schema')
 save_table(data.frame(gene=c(fixed,calgenes),max_matrix_vs_SCTdata=apply(abs(mm-xx),1,max),max_log1p_matrix_vs_SCTdata=apply(abs(log1p(mm)-xx),1,max)),'matrix_layer_relation')
 save_table(data.frame(CellID=bc,t(mm),check.names=FALSE),'selected_published_expression')
 save_table(data.frame(CellID=bc,t(xx),check.names=FALSE),'selected_SCT_data')
 save_table(as.data.frame(table(label=md$label,useNA='ifany')),'RNA_label_coverage')
 saveRDS(list(md=md,mm=mm,yy=yy,xx=xx,totalgenes=nrow(dd),version=orig_version),file.path(run,'selected_work_input.rds'))
 rm(author,dd,mat);gc()
 receipt('input',list(n_cells=1603,n_selected_genes=23,re_normalized=FALSE))
}
inp<-readRDS(file.path(run,'selected_work_input.rds'));md<-inp$md;mm<-inp$mm;yy<-inp$yy;xx<-inp$xx
ok<-!is.na(md$label)&md$label%in%labels&is.finite(md$DPI)&md$DPI>=0
dual<-tolower(as.character(md$dual_MFI))=='true'&ok
stopifnot(sum(dual)==1487)
wtest<-function(a,b){if(length(a)<1||length(b)<1)return(NA_real_);suppressWarnings(wilcox.test(a,b,exact=FALSE,alternative='two.sided',correct=TRUE)$p.value)}
pairrow<-function(v,a,b){
 ia<-which(ok&md$label==a&is.finite(v));ib<-which(ok&md$label==b&is.finite(v))
 data.frame(label1=a,label2=b,n1=length(ia),n2=length(ib),mean1=mean(v[ia]),mean2=mean(v[ib]),median1=median(v[ia]),median2=median(v[ib]),mean_difference=mean(v[ia])-mean(v[ib]),p_cell_rank_sum=wtest(v[ia],v[ib]))
}
if(!file.exists(file.path(run,'benchmark_receipt.json'))){
 event('FIG3D_AND_FIXED19_CELL_REFERENCE')
 calib<-list();plotrows<-list();filters<-list();counter<-1
 for(j in seq_along(calgenes))for(mode in c('RNA','protein')){
  marker<-if(mode=='RNA')calgenes[j] else proteins[j]
  if(mode=='RNA')v<-yy[marker,] else {
   raw<-as.numeric(md[[marker]]);shift<-min(raw,0,na.rm=TRUE);v<-log10(raw-shift);threshold<-sort(v,na.last=NA)[2]
   keep<-is.finite(v)&v>threshold
   filters[[j]]<-data.frame(CellID=md$CellID,marker=marker,raw_MFI=raw,shift=shift,transformed=v,threshold=threshold,retained=keep,reason=ifelse(is.na(raw),'NOT_MEASURED',ifelse(!is.finite(v),'NONFINITE_AFTER_SHIFT',ifelse(!keep,'AUTHOR_BOTTOM_FILTER','KEPT'))))
   v[!keep]<-NA_real_
  }
  for(pair in combn(labels,2,simplify=FALSE)){
   calib[[counter]]<-cbind(marker=marker,modality=mode,pairrow(v,pair[1],pair[2]));counter<-counter+1
  }
  take<-which(ok&is.finite(v));plotrows[[length(plotrows)+1]]<-data.frame(CellID=md$CellID[take],marker=marker,modality=mode,label=md$label[take],value=v[take])
 }
 ct<-do.call(rbind,calib);ct$q_BH_80<-p.adjust(ct$p_cell_rank_sum,'BH',n=80);save_table(ct,'Fig3d_all_comparisons')
 save_table(do.call(rbind,filters),'protein_transform_filter_audit')
 pp<-do.call(rbind,plotrows);save_table(pp,'Fig3d_plot_data')
 cc<-list();k<-1
 for(ref in c('Mem','PINT'))for(g in fixed){
  cc[[k]]<-cbind(gene=g,reference=ref,pairrow(yy[g,],'ML',ref));k<-k+1
 }
 ct<-do.call(rbind,cc);ct$q_BH_38<-p.adjust(ct$p_cell_rank_sum,'BH',n=38);save_table(ct,'fixed19_pooled_cell_benchmark')
 desc<-do.call(rbind,lapply(fixed,function(g)do.call(rbind,lapply(labels,function(l){ii<-which(ok&md$label==l);data.frame(gene=g,label=l,n=length(ii),mean_log10=mean(yy[g,ii]),median_log10=median(yy[g,ii]),fraction_detected=mean(mm[g,ii]>0))}))))
 save_table(desc,'fixed19_all_label_description')
 receipt('benchmark',list(calibration_tests=80,fixed19_pooled_tests=nrow(ct)))
}
if(!file.exists(file.path(run,'patient_receipt.json'))){
 event('SUBJECT_EQUAL_EXACT_STRATUM_ROBUSTNESS')
 strata<-interaction(md$Full_Subject,md$DPI,md$Epitope,drop=TRUE,sep='|')
 strows<-list();depthrows<-list();k<-1;d<-1
 for(ref in c('Mem','PINT'))for(m in c(1,2,5))for(s in unique(as.character(strata[dual]))){
  ia<-which(dual&strata==s&md$label=='ML');ib<-which(dual&strata==s&md$label==ref)
  if(min(length(ia),length(ib))<m)next
  for(g in fixed){strows[[k]]<-data.frame(gene=g,reference=ref,min_each=m,stratum=s,subject=md$Full_Subject[ia[1]],n_ML=length(ia),n_reference=length(ib),mean_ML=mean(yy[g,ia]),mean_reference=mean(yy[g,ib]),difference=mean(yy[g,ia])-mean(yy[g,ib]));k<-k+1}
  for(v in c('raw_gene_count','raw_library_size')){depthrows[[d]]<-data.frame(reference=ref,min_each=m,stratum=s,subject=md$Full_Subject[ia[1]],metric=v,mean_ML=mean(md[[v]][ia]),mean_reference=mean(md[[v]][ib]));d<-d+1}
 }
 st<-do.call(rbind,strows);save_table(st,'fixed19_stratum_effects');save_table(do.call(rbind,depthrows),'technical_background_by_stratum')
 pat<-aggregate(difference~gene+reference+min_each+subject,st,mean);save_table(pat,'fixed19_subject_effects')
 su<-list();lo<-list();k<-1;l<-1
 for(ref in c('Mem','PINT'))for(m in c(1,2,5))for(g in fixed){
  z<-pat[pat$gene==g&pat$reference==ref&pat$min_each==m,];v<-z$difference;n<-length(v);se<-if(n>=3)sd(v)/sqrt(n) else NA_real_;ci<-if(n>=3)qt(.975,n-1)*se else NA_real_
  su[[k]]<-data.frame(gene=g,reference=ref,min_each=m,n_subjects=n,mean_difference=mean(v),ci_low=mean(v)-ci,ci_high=mean(v)+ci,n_positive=sum(v>0),n_negative=sum(v<0),n_zero=sum(v==0),p_signflip=if(m==1)flip_p(v) else NA_real_);k<-k+1
  if(m==1)for(i in seq_len(n)){lo[[l]]<-data.frame(gene=g,reference=ref,left_out=z$subject[i],difference=mean(v[-i]));l<-l+1}
 }
 sm<-do.call(rbind,su);sm$q_BH_38<-NA_real_;jj<-sm$min_each==1;sm$q_BH_38[jj]<-p.adjust(sm$p_signflip[jj],'BH',n=38)
 save_table(sm,'fixed19_subject_summary');save_table(do.call(rbind,lo),'fixed19_leave_one_subject_out')
 receipt('patient',list(n_primary_subjects=8,method='exact stratum means then subject equal weight; no per-cell P for subject claim'))
}
if(!file.exists(file.path(run,'MAST_receipt.json'))){
 event('TARGETED_MAST_AUTHOR_METHOD_APPLICATION')
 suppressPackageStartupMessages(library(MAST))
 obj<-CreateSeuratObject(counts=as(xx[fixed,ok,drop=FALSE],'dgCMatrix'))
 obj<-RenameAssays(obj,RNA='SCT')
 # Explicit v4-compatible data-layer transfer, without re-normalization.
 obj<-SetAssayData(obj,assay='SCT',layer='data',new.data=as(xx[fixed,ok,drop=FALSE],'dgCMatrix'))
 obj$label<-factor(md$label[ok],levels=labels);obj$batch.sequence<-factor(md$batch.sequence[ok]);Idents(obj)<-'label'
 rr<-list();warnings_all<-list()
 for(l in labels){
  event(paste('MAST_ONE_VS_REST',l));warn<-character();error<-NA_character_
  des<-model.matrix(~group+batch,data.frame(group=factor(ifelse(md$label[ok]==l,l,'rest')),batch=obj$batch.sequence))
  ranks<-qr(des)$rank
  result<-withCallingHandlers(tryCatch(FindMarkers(obj,ident.1=l,ident.2=NULL,assay='SCT',features=fixed,slot='data',test.use='MAST',latent.vars='batch.sequence',logfc.threshold=.3,min.pct=.1,min.cells.group=3,min.cells.feature=3,base=2,pseudocount.use=1,verbose=FALSE,random.seed=196330),error=function(e){error<<-conditionMessage(e);NULL}),warning=function(w){warn<<-c(warn,conditionMessage(w));invokeRestart('muffleWarning')})
  ai<-which(ok&md$label==l);bi<-which(ok&md$label!=l)
  rows<-data.frame(gene=fixed,label=l,n_label=length(ai),n_rest=length(bi),pct1=rowMeans(xx[fixed,ai,drop=FALSE]>0),pct2=rowMeans(xx[fixed,bi,drop=FALSE]>0),avg_log2FC=NA_real_,p_val=NA_real_,p_adj_Bonferroni_fullgenes=NA_real_,model_rank=ranks,model_columns=ncol(des),status=if(is.na(error))'NOT_TESTED_PREFILTER' else 'MODEL_ERROR',error=error,warnings=paste(unique(warn),collapse=' | '))
  if(!is.null(result)&&nrow(result)>0){
   jj<-match(rownames(result),rows$gene);stopifnot(!anyNA(jj))
   rows$avg_log2FC[jj]<-result$avg_log2FC;rows$p_val[jj]<-result$p_val
   rows$p_adj_Bonferroni_fullgenes[jj]<-pmin(1,result$p_val*inp$totalgenes)
   rows$status[jj]<-ifelse(is.finite(result$p_val),'TESTED','MODEL_NA')
  }
  rr[[l]]<-rows
 }
 res<-do.call(rbind,rr);rownames(res)<-NULL;res$q_BH_fixed95<-NA_real_;jj<-is.finite(res$p_val);res$q_BH_fixed95[jj]<-p.adjust(res$p_val[jj],'BH',n=95)
 save_table(res,'fixed19_MAST_batch_one_vs_rest');receipt('MAST',list(tested=sum(jj),not_tested=sum(!jj),full_gene_multiplicity=inp$totalgenes))
}
if(!file.exists(file.path(run,'figures_receipt.json'))){
 event('FIGURES')
 pp<-read.csv(file.path(run,'Fig3d_plot_data.csv'));pp$label<-factor(pp$label,levels=c('Ex','PINT','ML','Mem','EFF'))
 pp$panel<-factor(paste(pp$marker,pp$modality),levels=c(paste(proteins,'protein'),paste(calgenes,'RNA')))
 p<-ggplot(pp,aes(label,value,fill=label))+geom_boxplot(outlier.shape=NA,width=.65)+facet_wrap(~panel,scales='free_y',ncol=4)+theme_bw(base_size=12)+theme(legend.position='none')+labs(x='Published experimental phenotype',y='Author-style transformed signal',title='GSE196330: protein and RNA calibration',subtitle='Published cells; not an arterial candidate validation')
 ggsave(file.path(run,'Fig1_author_calibration.png'),p,width=12,height=6.5,dpi=180)
 sm<-read.csv(file.path(run,'fixed19_subject_summary.csv'));sm<-sm[sm$min_each==1,];sm$gene<-factor(sm$gene,levels=rev(fixed))
 p<-ggplot(sm,aes(mean_difference,gene))+geom_vline(xintercept=0,color='grey65',linetype=2)+geom_errorbar(aes(xmin=ci_low,xmax=ci_high),orientation='y',width=.2)+geom_point(size=2)+facet_wrap(~reference,ncol=2)+theme_bw(base_size=12)+labs(x='ML minus reference: mean log10(1 + published SCT matrix)',y=NULL,title='Fixed19: within-subject experimental-phenotype contrast',subtitle='8 subjects each; equal subject weight; approximate 95% t intervals')
 ggsave(file.path(run,'Fig2_subject_effects.png'),p,width=11,height=9,dpi=180)
 receipt('figures',list(n=2))
}
receipt('numeric_complete',list(no_candidate_changes=TRUE,no_disease_analysis=TRUE));event('NUMERIC_STAGES_COMPLETE')
