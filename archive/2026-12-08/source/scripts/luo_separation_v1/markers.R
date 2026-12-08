args<-commandArgs(TRUE);phase<-args[1];out<-normalizePath(args[2]);setwd(out)
cfg<-jsonlite::fromJSON('config.json');parent<-cfg$parent
.libPaths(c(file.path(parent,'task_library'),.libPaths()))
suppressPackageStartupMessages({library(Seurat);library(Matrix);library(data.table);library(digest)})
future::plan('sequential');setDTthreads(4)
stopifnot(as.character(packageVersion('Seurat'))=='5.6.0',as.character(packageVersion('harmony'))=='2.0.5')
aggregate_counts<-function(counts,ctx){
 keys<-paste(ctx$sample_batch,ctx$new_cluster,sep='::');lev<-unique(keys);ix<-match(keys,lev)
 design<-sparseMatrix(i=seq_along(ix),j=ix,x=1,dims=c(length(ix),length(lev)))
 agg<-counts%*%design;colnames(agg)<-lev
 info<-ctx[match(lev,keys),.(sample_batch,new_cluster,dataset)];info[,group_key:=lev];info[,cells:=tabulate(ix,nbins=length(lev))]
 logcpm<-log2(sweep(as.matrix(agg),2,as.numeric(Matrix::colSums(agg))/1e6,'/')+1)
 list(logcpm=logcpm,info=info,aggregate=agg)
}
if(phase=='preflight'){
 set.seed(20260827);m<-Matrix(matrix(rpois(100*80,3),100,dimnames=list(paste0('g',1:100),paste0('c',1:80))),sparse=TRUE)
 md<-data.table(sample_batch=rep(c('A','B'),each=40),new_cluster=rep(rep(c('C0','C1'),each=20),2),dataset='SYN')
 a<-aggregate_counts(m,md);stopifnot(ncol(a$logcpm)==4,all(a$info$cells==20),all(is.finite(a$logcpm)))
 stopifnot(max(abs(as.numeric(a$aggregate[,1])-Matrix::rowSums(m[,1:20])))==0)
 stopifnot(abs(a$logcpm[1,1]-log2(sum(m[1,1:20])/sum(m[,1:20])*1e6+1))<1e-10)
 test<-CreateSeuratObject(m,min.cells=0,min.features=0);stopifnot(ncol(GetAssayData(test,layer='counts'))==80)
 pk<-c('Seurat','SeuratObject','harmony','Matrix','data.table','digest','jsonlite')
 fwrite(data.frame(package=pk,version=vapply(pk,function(p)as.character(packageVersion(p)),character(1)),path=vapply(pk,find.package,character(1))),'R_environment.csv')
 capture.output(sessionInfo(),file='R_sessionInfo.txt')
 jsonlite::write_json(list(status='R_SYNTHETIC_PASS',real_RDS_read=FALSE,aggregation_independent_check=TRUE),'R_preflight.json',pretty=TRUE,auto_unbox=TRUE)
 quit(status=0)
}
stopifnot(phase=='run',file.exists('preflight.json'),file.exists('structure_complete.json'),!file.exists('markers_complete.json'))
pre<-jsonlite::fromJSON('preflight.json');stopifnot(pre$status=='PREFLIGHT_PASS',digest(file='markers.R',algo='sha256')==pre$code_hashes[['markers.R']])
man<-jsonlite::fromJSON(file.path(parent,'scientific_objects_manifest.json'));source<-file.path(parent,'luo_upstream_v1.rds');expected<-man$sha256[man$path==source]
before<-digest(file=source,algo='sha256');stopifnot(length(expected)==1,before==expected)
cat('READ_PARENT_ONCE\n');o<-readRDS(source)
ctx<-fread(file.path(parent,'cell_comparison.csv'));stopifnot(identical(ctx$barcode,colnames(o)),ncol(o)==16323,identical(ctx$new_cluster,as.character(o$luo_cluster)))
counts<-GetAssayData(o,assay='RNA',layer='counts');stopifnot(inherits(counts,'sparseMatrix'),all(counts@x>=0),all(counts@x==round(counts@x)))
a<-aggregate_counts(counts,ctx);fwrite(a$info,'sample_cluster_pseudobulk_units.csv')
saveRDS(a,'sample_cluster_pseudobulk.rds')
pairs<-fread('adjacent_pairs.csv');marker<-fread(file.path(parent,'marker_coverage.csv'))$gene
results<-list();summ<-list();detail<-list();qc<-list()
for(j in seq_len(nrow(pairs))){
 p<-pairs[j];cat('PAIR',p$pair_id,p$cluster_a,p$cluster_b,'\n');flush.console()
 ia<-which(ctx$new_cluster==p$cluster_a);ib<-which(ctx$new_cluster==p$cluster_b)
 ua<-a$info[new_cluster==p$cluster_a&cells>=cfg$markers$min_cells_each_cluster_each_batch]
 ub<-a$info[new_cluster==p$cluster_b&cells>=cfg$markers$min_cells_each_cluster_each_batch]
 matched<-intersect(ua$sample_batch,ub$sample_batch)
 pct_a<-as.numeric(Matrix::rowMeans(counts[,ia,drop=FALSE]>0));pct_b<-as.numeric(Matrix::rowMeans(counts[,ib,drop=FALSE]>0))
 contrast<-if(length(matched))a$logcpm[,match(ua$group_key[match(matched,ua$sample_batch)],a$info$group_key),drop=FALSE]-a$logcpm[,match(ub$group_key[match(matched,ub$sample_batch)],a$info$group_key),drop=FALSE] else matrix(NA_real_,nrow(counts),0)
 colnames(contrast)<-matched
 med<-if(length(matched))apply(contrast,1,median) else rep(NA_real_,nrow(counts))
 mean_delta<-if(length(matched))rowMeans(contrast) else rep(NA_real_,nrow(counts))
 direction<-if(length(matched))rowMeans(sign(contrast)==sign(med)) else rep(NA_real_,nrow(counts))
 selected<-length(matched)>=cfg$markers$min_matched_batches & abs(med)>=cfg$markers$effect_abs_log2CPM & direction>=cfg$markers$direction_fraction & pmax(pct_a,pct_b)>=cfg$markers$min_detection_either_cluster
 technical<-grepl('^(RPL|RPS|MT-)',rownames(counts))
 d<-data.table(pair_id=p$pair_id,cluster_a=p$cluster_a,cluster_b=p$cluster_b,gene=rownames(counts),matched_batches=length(matched),median_delta_log2CPM=med,mean_delta_log2CPM=mean_delta,same_direction_fraction=direction,pct_a=pct_a,pct_b=pct_b,descriptive_filter_pass=selected,ribosomal_mitochondrial=technical,panel_gene=rownames(counts)%in%marker)
 results[[j]]<-d
 source_matched<-unique(a$info$dataset[match(ua$group_key[match(matched,ua$sample_batch)],a$info$group_key)])
 summ[[j]]<-data.table(pair_id=p$pair_id,cluster_a=p$cluster_a,cluster_b=p$cluster_b,matched_batches=length(matched),matched_sources=length(source_matched),sources=paste(source_matched,collapse=';'),genes_passing=sum(selected,na.rm=TRUE),non_ribo_mito_genes_passing=sum(selected&!technical,na.rm=TRUE),panel_genes_passing=sum(selected&rownames(counts)%in%marker,na.rm=TRUE),status=if(length(matched)>=3)'DESCRIPTIVE_EVALUABLE' else 'INSUFFICIENT_MATCHED_BATCHES',no_independent_donor_inference=TRUE)
 if(length(matched)){
  want<-which(rownames(counts)%in%marker)
  detail[[j]]<-rbindlist(lapply(seq_along(matched),function(k)data.table(pair_id=p$pair_id,sample_batch=matched[k],dataset=a$info$dataset[match(ua$group_key[match(matched[k],ua$sample_batch)],a$info$group_key)],gene=rownames(counts)[want],delta_log2CPM=contrast[want,k])))
 }
 qc[[j]]<-data.table(pair_id=p$pair_id,median_nCount_a=median(ctx$nCount_RNA[ia]),median_nCount_b=median(ctx$nCount_RNA[ib]),median_nFeature_a=median(ctx$nFeature_RNA[ia]),median_nFeature_b=median(ctx$nFeature_RNA[ib]))
}
fwrite(rbindlist(results),'adjacent_marker_all_genes.csv');fwrite(rbindlist(summ),'adjacent_marker_summary.csv');fwrite(rbindlist(detail),'adjacent_panel_by_batch.csv');fwrite(rbindlist(qc),'adjacent_depth_summary.csv')
d<-rbindlist(results);top<-d[descriptive_filter_pass==TRUE&ribosomal_mitochondrial==FALSE][order(-abs(median_delta_log2CPM)),head(.SD,20),by=pair_id];fwrite(top,'adjacent_top20_descriptive_markers.csv')
after<-digest(file=source,algo='sha256');stopifnot(after==before)
jsonlite::write_json(list(status='MARKERS_COMPLETE',cells=ncol(o),genes=nrow(counts),pairs=nrow(pairs),source_sha256_before=before,source_sha256_after=after,counts_never_modified=TRUE,statistical_significance_tested=FALSE,reason='Matched sample_batch descriptive pseudobulk; donor independence unresolved'),'markers_complete.json',pretty=TRUE,auto_unbox=TRUE)
