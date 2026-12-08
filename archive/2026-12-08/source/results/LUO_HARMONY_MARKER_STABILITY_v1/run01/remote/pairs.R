# Read-only RNA pseudobulk contrasts between existing clusters; no graph or label fitting.
args<-commandArgs(TRUE);phase<-args[1];setwd(args[2]);cfg<-jsonlite::fromJSON('config.json')
.libPaths(c(file.path(cfg$library_parent,'task_library'),.libPaths()))
suppressPackageStartupMessages({library(Seurat);library(Matrix);library(data.table);library(digest);library(jsonlite)})
future::plan('sequential');setDTthreads(4);options(warn=1)
aggregate_counts<-function(counts,md,labs){
 keys<-paste(md$sample_batch,labs,sep='::');lev<-unique(keys);ix<-match(keys,lev)
 design<-sparseMatrix(i=seq_along(ix),j=ix,x=1,dims=c(length(ix),length(lev)))
 agg<-counts%*%design;colnames(agg)<-lev
 info<-md[match(lev,keys),.(sample_batch,dataset)];info[,cluster:=labs[match(lev,keys)]];info[,key:=lev];info[,cells:=tabulate(ix,nbins=length(lev))]
 logcpm<-log2(sweep(as.matrix(agg),2,as.numeric(Matrix::colSums(agg))/1e6,'/')+1)
 list(logcpm=logcpm,info=info,counts=agg)
}
if(phase=='preflight'){
 stopifnot(!file.exists('preflight.json'));set.seed(cfg$seed)
 x<-Matrix(matrix(rpois(100*80,3),100,dimnames=list(paste0('g',1:100),paste0('c',1:80))),sparse=TRUE)
 md<-data.table(sample_batch=rep(c('A','B'),each=40),dataset='synthetic');labs<-rep(rep(c('C0','C1'),each=20),2)
 a<-aggregate_counts(x,md,labs)
 stopifnot(all(a$info$cells==20),all(as.numeric(a$counts[,1])==Matrix::rowSums(x[,1:20])))
 manual<-log2(sum(x[1,1:20])/sum(x[,1:20])*1e6+1)-log2(sum(x[1,21:40])/sum(x[,21:40])*1e6+1)
 stopifnot(abs(manual-(a$logcpm[1,1]-a$logcpm[1,2]))<1e-12)
 o<-CreateSeuratObject(x,min.cells=0,min.features=0);stopifnot(ncol(GetAssayData(o,layer='counts'))==80)
 pk<-c('Seurat','SeuratObject','Matrix','data.table','digest','jsonlite');fwrite(data.frame(package=pk,version=vapply(pk,function(p)as.character(packageVersion(p)),character(1)),path=vapply(pk,find.package,character(1))),'R_environment.csv')
 capture.output(sessionInfo(),file='R_sessionInfo.txt')
 write_json(list(status='PREFLIGHT_PASS',real_study_object_read=FALSE,aggregation_and_pair_formula_checked=TRUE,script_sha256=digest(file='pairs.R',algo='sha256'),config_sha256=digest(file='config.json',algo='sha256')),'preflight.json',pretty=TRUE,auto_unbox=TRUE);quit(status=0)
}
stopifnot(phase=='run',!file.exists('science_started.json'))
pre<-fromJSON('preflight.json');stopifnot(pre$status=='PREFLIGHT_PASS',pre$script_sha256==digest(file='pairs.R',algo='sha256'),pre$config_sha256==digest(file='config.json',algo='sha256'))
parent<-cfg$parent;man<-fromJSON('parent_manifest.json')
for(i in seq_len(nrow(man)))stopifnot(digest(file=file.path(parent,man$name[i]),algo='sha256')==man$sha256[i])
source<-file.path(parent,'harmony_sensitivity.rds');before<-digest(file=source,algo='sha256');stopifnot(before==cfg$source_sha256)
write_json(list(time=as.character(Sys.time()),input=source,sha256=before),'science_started.json',auto_unbox=TRUE,pretty=TRUE)
cat('READ_COUNT_OBJECT_ONCE\n');flush.console();o<-readRDS(source);counts<-GetAssayData(o,assay='RNA',layer='counts');ctx<-fread(file.path(parent,'cell_context.csv'))
stopifnot(identical(ctx$barcode,colnames(o)),ncol(o)==16323,nrow(counts)==13777,all(counts@x>=0),all(counts@x==round(counts@x)))
ch<-digest(counts,algo='sha256');rm(o);gc()
panel<-cfg$marker_panel;pi<-which(rownames(counts)%in%panel);technical<-grepl('^(MT-|RPL|RPS)',rownames(counts))
summ<-list();details<-list();qc<-list();unitlist<-list();counter<-0L
dir.create('pair_genes');dir.create('pseudobulk');dir.create('labels')
for(branch in names(cfg$branches)){
 lab<-fread(file.path(parent,'labels',paste0(cfg$branches[[branch]],'.csv')));stopifnot(identical(lab$barcode,ctx$barcode));labs<-sub('^LUO_V1_','',lab$cluster)
 fwrite(data.table(barcode=ctx$barcode,cluster=labs),file.path('labels',paste0(branch,'.csv')))
 a<-aggregate_counts(counts,ctx,labs);unitlist[[branch]]<-cbind(branch=branch,a$info)
 saveRDS(a,file.path('pseudobulk',paste0(branch,'.rds')))
 clusters<-paste0('C',sort(as.integer(sub('C','',unique(labs)))));pct<-sapply(clusters,function(cl)as.numeric(Matrix::rowMeans(counts[,labs==cl,drop=FALSE]>0)))
 pp<-combn(clusters,2);results<-vector('list',ncol(pp))
 for(j in seq_len(ncol(pp))){
  ca<-pp[1,j];cb<-pp[2,j];id<-paste(branch,ca,cb,sep='__');counter<-counter+1L
  if(j%%10==1){cat('PAIR',counter,id,'\n');flush.console()}
  ua<-a$info[cluster==ca&cells>=10];ub<-a$info[cluster==cb&cells>=10];matched<-intersect(ua$sample_batch,ub$sample_batch)
  aa<-match(ua$key[match(matched,ua$sample_batch)],a$info$key);bb<-match(ub$key[match(matched,ub$sample_batch)],a$info$key)
  contrast<-a$logcpm[,aa,drop=FALSE]-a$logcpm[,bb,drop=FALSE]
  med<-if(length(matched))apply(contrast,1,median)else rep(NA_real_,nrow(counts))
  direction<-if(length(matched))rowMeans(sign(contrast)==sign(med))else rep(NA_real_,nrow(counts))
  selected<-length(matched)>=3&abs(med)>=.5&direction>=.75&pmax(pct[,ca],pct[,cb])>=.1
  src<-a$info$dataset[aa]
  tb<-data.table(branch=branch,pair_id=id,cluster_a=ca,cluster_b=cb,gene=rownames(counts),matched_batches=length(matched),matched_sources=length(unique(src)),median_delta_log2CPM=med,same_direction_fraction=direction,pct_a=pct[,ca],pct_b=pct[,cb],descriptive_filter_pass=selected,ribosomal_mitochondrial=technical,panel_gene=rownames(counts)%in%panel)
  results[[j]]<-tb
  summ[[id]]<-data.table(branch=branch,pair_id=id,cluster_a=ca,cluster_b=cb,cells_a=sum(labs==ca),cells_b=sum(labs==cb),matched_batches=length(matched),matched_sources=length(unique(src)),sources=paste(sort(unique(src)),collapse=';'),genes_passing=sum(selected,na.rm=TRUE),non_ribo_mito_passing=sum(selected&!technical,na.rm=TRUE),panel_passing=sum(selected&rownames(counts)%in%panel,na.rm=TRUE),status=if(length(matched)>=3)'DESCRIPTIVE_EVALUABLE'else'INSUFFICIENT_MATCHED_BATCHES')
  if(length(matched))details[[id]]<-rbindlist(lapply(seq_along(matched),function(k)data.table(branch=branch,pair_id=id,sample_batch=matched[k],dataset=src[k],gene=rownames(counts)[pi],delta_log2CPM=contrast[pi,k])))
  qc[[id]]<-data.table(branch=branch,pair_id=id,median_nCount_a=median(ctx$nCount_RNA[labs==ca]),median_nCount_b=median(ctx$nCount_RNA[labs==cb]),median_nFeature_a=median(ctx$nFeature_RNA[labs==ca]),median_nFeature_b=median(ctx$nFeature_RNA[labs==cb]))
 }
 fwrite(rbindlist(results),file.path('pair_genes',paste0(branch,'.csv.gz')));rm(results,a);gc()
}
fwrite(rbindlist(summ),'pair_summary.csv');fwrite(rbindlist(details),'pair_panel_by_batch.csv');fwrite(rbindlist(qc),'pair_depth.csv');fwrite(rbindlist(unitlist),'sample_cluster_units.csv')
stopifnot(counter==211L,digest(counts,algo='sha256')==ch,digest(file=source,algo='sha256')==before)
for(i in seq_len(nrow(man)))stopifnot(digest(file=file.path(parent,man$name[i]),algo='sha256')==man$sha256[i])
write_json(list(status='PAIRS_COMPLETE',cells=16323,genes=13777,pairs=counter,counts_unchanged=TRUE,source_sha256_before=before,source_sha256_after=digest(file=source,algo='sha256'),labels_refit=FALSE,pvalues=FALSE,statistics_unit='matched sample_batch; not independently verified donor'),'pairs_complete.json',pretty=TRUE,auto_unbox=TRUE)
