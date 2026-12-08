args<-commandArgs(TRUE);phase<-args[1];setwd(args[2]);.libPaths(c('/home/data/t130627/coronary_Tcell/atlas/results/LUO_UPSTREAM_RECOMPUTE_v1/run01/task_library','/home/data/t130627/R_libs',.libPaths()))
suppressPackageStartupMessages({library(Seurat);library(jsonlite);library(data.table);library(digest)})
data.table::setDTthreads(4)
js<-function(x,p)write_json(x,p,auto_unbox=TRUE,pretty=TRUE,digits=NA)
extract_meta<-function(o){a<-o[['RNA']];md<-a[[]];stopifnot(identical(rownames(md),rownames(a)));data.frame(feature=rownames(a),md,check.names=FALSE)}
if(phase=='preflight'){
 set.seed(20260827);m<-matrix(rpois(100*30,1),100,dimnames=list(paste0('SYN',1:100),paste0('c',1:30)));o<-CreateSeuratObject(m,min.cells=0,min.features=0)
 o[['RNA']]<-AddMetaData(o[['RNA']],metadata=data.frame(gene_id=paste0('ENSGTEST',1:100),row.names=rownames(o)))
 z<-extract_meta(o);stopifnot(identical(z$gene_id,paste0('ENSGTEST',1:100)))
 raw<-c('DUP','DUP','UN_DER');s<-gsub('_','-',make.unique(raw));stopifnot(identical(s,c('DUP','DUP.1','UN-DER')))
 fwrite(z,'synthetic_feature_metadata.csv');stopifnot(nrow(fread('synthetic_feature_metadata.csv'))==100)
 js(list(status='PASS',real_data_read=FALSE,Seurat=as.character(packageVersion('Seurat')),code_sha=digest(file='features.R',algo='sha256')),'preflight.json');capture.output(sessionInfo(),file='sessionInfo.txt');quit(status=0)
}
stopifnot(fromJSON('preflight.json')$status=='PASS',fromJSON('preflight.json')$code_sha==digest(file='features.R',algo='sha256'))
base<-'/home/data/t130627/coronary_Tcell';atlas<-file.path(base,'atlas');dir.create('tables');records<-list()
paths<-c(GSE314596=file.path(atlas,'objects/GSE314596_slim.rds'),GSE131778=file.path(atlas,'objects/GSE131778_slim.rds'),GSE198750=file.path(atlas,'objects/GSE198750_slim.rds'),GSE317680=file.path(atlas,'objects/GSE317680_slim.rds'),GSE184073=file.path(base,'revision_v4/objects/GSE184073_CD45plus_clean_singlets.rds'))
for(ds in names(paths)){
 cat('READ_FEATURE_METADATA',ds,format(Sys.time()),'\n');flush.console();p<-paths[[ds]];h<-digest(file=p,algo='sha256');o<-readRDS(p);z<-extract_meta(o)
 fwrite(z,file.path('tables',paste0(ds,'_feature_metadata.csv.gz')),compress='gzip');records[[ds]]<-list(path=p,sha256=h,features=nrow(z),fields=colnames(z),assay=class(o[['RNA']]),sample_columns=intersect(c('sample_gsm','sampleID','sample_batch','condition_detail','tissue'),colnames(o@meta.data)))
 if('sample_batch'%in%colnames(o@meta.data))records[[ds]]$sample_batches<-unique(o$sample_batch)
 stopifnot(h==digest(file=p,algo='sha256'));rm(o,z);gc()
}
rawrecords<-list();j<-0
dirs<-c(GSE198750=file.path(base,'GSE198750/extracted'),GSE184073='/home/data/t130627/project_TLO/data_raw/ASCVD/GSE184073')
for(ds in names(dirs)){
 ff<-list.files(dirs[[ds]],pattern='features\\.tsv(\\.gz)?$',recursive=TRUE,full.names=TRUE)
 for(f in ff){
  j<-j+1;con<-if(grepl('gz$',f))gzfile(f,'rt') else file(f,'rt');v<-read.delim(con,header=FALSE,sep='\t',stringsAsFactors=FALSE,quote='',comment.char='');close(con)
  stopifnot(ncol(v)>=2);z<-data.frame(raw_row=seq_len(nrow(v)),raw_id=v[[1]],raw_symbol=v[[2]],object_symbol=gsub('_','-',make.unique(v[[2]])),feature_type=if(ncol(v)>=3)v[[3]] else NA_character_)
  name<-paste0(ds,'_raw_features_',j,'.csv.gz');fwrite(z,file.path('tables',name),compress='gzip');rawrecords[[name]]<-list(source_path=f,sha256=digest(file=f,algo='sha256'),rows=nrow(v),dataset=ds)
 }
}
js(list(status='FEATURE_METADATA_COMPLETE',objects=records,raw_features=rawrecords,no_matrix_modification=TRUE,new_counts_analysis=FALSE),'features_done.json')
cat('FEATURE_METADATA_COMPLETE\n')
