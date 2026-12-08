args<-commandArgs(TRUE)
Sys.setenv(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
suppressPackageStartupMessages(library(Matrix));suppressPackageStartupMessages(library(jsonlite))
out<-'results/HUMAN_FIXED19_INDEPENDENT_ANCHOR_RESOURCE_FIT_01_v1/bashore_context'
dir.create(out,recursive=TRUE,showWarnings=FALSE)
jwrite<-function(x,p)write_json(x,p,auto_unbox=TRUE,pretty=TRUE,na='null')
tab<-function(x,p)write.csv(x,p,row.names=FALSE,na='NA')
rho<-function(x,y){if(any(!is.finite(x))||any(!is.finite(y))||length(unique(x))<2||length(unique(y))<2)return(NA_real_);cor(x,y,method='spearman')}
partial<-function(x,y,a,b){
 if(any(!is.finite(c(x,y,a,b)))||length(unique(x))<2||length(unique(y))<2)return(NA_real_)
 Z<-cbind(1,rank(a),rank(b));Z<-Z[,c(TRUE,apply(Z[,-1,drop=FALSE],2,sd)>0),drop=FALSE]
 if(qr(Z)$rank<ncol(Z)||nrow(Z)<=ncol(Z)+1)return(NA_real_)
 rx<-lm.fit(Z,rank(x))$residuals;ry<-lm.fit(Z,rank(y))$residuals
 if(sd(rx)<1e-10||sd(ry)<1e-10)return(NA_real_)
 cor(rx,ry)
}
if(args[1]=='preflight'){
 x<-1:30;y<-rev(x);a<-rep(1:3,10);b<-rep(1,30)
 checks<-c(rho_positive=abs(rho(x,x)-1)<1e-12,rho_negative=abs(rho(x,y)+1)<1e-12,constant_NA=is.na(rho(x,rep(0,30))),partial_positive=abs(partial(x,x,a,b)-1)<1e-12,removed_signal_NA=is.na(partial(x,x,x,b)),ties_agree=abs(rho(c(0,0,1,2),c(1,1,3,4))-1)<1e-12,duplicate_keys_detected=anyDuplicated(c('a','a'))>0,nonfinite_NA=is.na(rho(c(NA,1),c(1,2))))
 jwrite(list(checks=as.list(checks),all_pass=all(checks),R=R.version.string,Matrix=as.character(packageVersion('Matrix')),jsonlite=as.character(packageVersion('jsonlite')),expression_read=FALSE,threads_per_worker=1),file.path(out,'preflight.json'))
 stopifnot(all(checks));print(checks);quit(status=0)
}
stopifnot(file.exists(file.path(out,'preflight.json')),file.exists(file.path(out,'freeze_record.json')))
spec<-fromJSON('results/HUMAN_GSE253902_TPEX_ORTHOGONAL_INPUT_FEASIBILITY_01_v1/sample_mapping.json')
genes<-strsplit('RUNX3 RPS8 CD247 XCL2 XCL1 RGS1 ITM2C HOPX GZMA NSA2 HLA-DRB1 LDHB CD63 TRAC CCL4 KLF2 CST7 LGALS1 APOBEC3G',' ')[[1]]
old<-'results/HUMAN_GSE253902_RNA_ADT_COMPETING_PHENOTYPE_01_v1/run01/resume01/patients'
if(args[1]=='patient'){
 i<-as.integer(args[2]);patient<-spec$patient[i];dest<-file.path(out,patient);dir.create(dest,showWarnings=FALSE)
 stopifnot(!file.exists(file.path(dest,'receipt.json')))
 d<-read.csv(gzfile(file.path(old,patient,'cell_RNA_ADT_evidence.csv.gz')),check.names=FALSE)
 d<-d[d$L_clear_working,];stopifnot(nrow(d)>0,!anyDuplicated(d$cell_key),all(d$RNA_UMI>0))
 paths<-file.path('results/HUMAN_GSE253902_TPEX_ORTHOGONAL_INPUT_FEASIBILITY_01_v1/input',basename(unlist(spec$urls[i])))
 f<-read.delim(gzfile(paths[grepl('features',paths)]),header=FALSE,quote='',comment.char='')
 bc<-read.delim(gzfile(paths[grepl('barcodes',paths)]),header=FALSE)[[1]]
 stopifnot(!anyDuplicated(bc));ri<-match(genes,f[[2]]);stopifnot(!anyNA(ri),all(f[[3]][ri]=='Gene Expression'),all(vapply(genes,function(g)sum(f[[2]]==g),1L)==1))
 ci<-match(d$barcode,bc);stopifnot(!anyNA(ci),identical(paste(patient,bc[ci],sep='|'),d$cell_key))
 con<-gzfile(paths[grepl('matrix',paths)],'rt');m<-as(readMM(con),'CsparseMatrix');close(con)
 stopifnot(identical(dim(m),c(nrow(f),length(bc))))
 total<-Matrix::colSums(m[f[[3]]=='Gene Expression',ci,drop=FALSE]);stopifnot(all(total==d$RNA_UMI))
 raw<-as.matrix(m[ri,ci,drop=FALSE]);stopifnot(all(raw>=0),all(raw==floor(raw)))
 stopifnot(all(raw[match('TRAC',genes),]==d$RNA_raw_TRAC));rm(m);gc()
 ln<-log1p(sweep(raw,2,d$RNA_UMI,'/')*10000)
 coords<-list(RO_relative_to_RA=(rank(d$ADT_CLR_CD45RO)-rank(d$ADT_CLR_CD45RA))/nrow(d),CCR7=d$ADT_CLR_CCR7)
 effects<-list();k<-0
 for(axis in names(coords))for(g in seq_along(genes)){
   k<-k+1;effects[[k]]<-data.frame(patient=patient,gene=genes[g],axis=axis,n_cells=nrow(d),n_detected=sum(raw[g,]>0),raw_sum=sum(raw[g,]),rho=rho(coords[[axis]],ln[g,]),rho_depth=partial(coords[[axis]],ln[g,],log1p(d$RNA_UMI),log1p(d$nonisotype_ADT_UMI)),sparse_flag=sum(raw[g,]>0)<5,entry_linked=genes[g]=='TRAC')
 }
 tab(do.call(rbind,effects),file.path(dest,'patient_effects.csv'))
 tab(data.frame(gene=genes,feature_id=f[[1]][ri],symbol=f[[2]][ri]),file.path(dest,'gene_id_map.csv'))
 tab(data.frame(cell_key=d$cell_key,patient=patient,RNA_UMI=d$RNA_UMI,ADT_UMI=d$nonisotype_ADT_UMI,RO_relative_to_RA=coords[[1]],CCR7=coords[[2]],t(raw),check.names=FALSE),file.path(dest,'fixed19_counts_coordinates.csv'))
 jwrite(list(status='COMPLETE',patient=patient,n_cells=nrow(d),n_genes=19,raw_total_closure=TRUE,TRAC_old_cache_closure=TRUE,models_restarted=FALSE),file.path(dest,'receipt.json'))
 print(patient);quit(status=0)
}
if(args[1]=='aggregate'){
 es<-do.call(rbind,lapply(spec$patient,function(p)read.csv(file.path(out,p,'patient_effects.csv'))))
 stopifnot(nrow(es)==6*19*2,sum(es$n_cells[es$gene=='TRAC'&es$axis=='CCR7'])==1326)
 ss<-ll<-list();k<-l<-0
 for(axis in unique(es$axis))for(g in genes)for(scale in c('rho','rho_depth')){
  r<-es[es$gene==g&es$axis==axis,];x<-r[[scale]];ok<-is.finite(x);v<-x[ok];n<-length(v)
  avg<-if(n)mean(v) else NA;half<-if(n>1)qt(.975,n-1)*sd(v)/sqrt(n) else NA
  k<-k+1;ss[[k]]<-data.frame(gene=g,axis=axis,scale=scale,n_patients=n,mean_rho=avg,CI_low=avg-half,CI_high=avg+half,n_positive=sum(v>0),n_negative=sum(v<0),min_rho=if(n)min(v) else NA,max_rho=if(n)max(v) else NA,n_sparse_patients=sum(r$sparse_flag),interpretation='DESCRIPTIVE_RELATIVE_PROTEIN_CONTEXT_ONLY')
  for(p in r$patient){vv<-r[[scale]][r$patient!=p];vv<-vv[is.finite(vv)];l<-l+1;ll[[l]]<-data.frame(gene=g,axis=axis,scale=scale,omitted=p,n_remaining=length(vv),mean_rho=if(length(vv))mean(vv) else NA)}
 }
 tab(es,file.path(out,'all_patient_effects.csv'));tab(do.call(rbind,ss),file.path(out,'all19_summary.csv'));tab(do.call(rbind,ll),file.path(out,'leave_one_patient.csv'))
 jwrite(list(status='EXPLORATION_COMPLETE',n_patients=6,n_cells=1326,n_genes=19,n_axes=2,new_candidate_lists=FALSE,background_refit=FALSE,clinical_analysis=FALSE,P_values_calculated=FALSE),file.path(out,'completion_receipt.json'))
}
