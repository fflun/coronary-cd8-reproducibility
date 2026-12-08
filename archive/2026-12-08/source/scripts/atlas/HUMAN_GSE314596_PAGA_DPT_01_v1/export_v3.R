args<-commandArgs(TRUE);root<-normalizePath(args[1]);out<-getwd()
.libPaths(c('/home/data/t130627/R_libs',.libPaths()))
suppressPackageStartupMessages({library(SeuratObject);library(Matrix);library(jsonlite);library(digest)})
cfg<-fromJSON(file.path(root,'inputs/config.json'));cells<-read.csv(file.path(root,'inputs/cells.csv'),check.names=FALSE)
for(k in c('is_A','is_B','is_AB','is_excluded'))cells[[k]]<-tolower(as.character(cells[[k]]))%in%c('true','1')
stopifnot(fromJSON(file.path(root,'logic_preflight_v2/receipt.json'))$status=='FULL_SCRIPT_SYNTHETIC_PASS')
wj<-function(x,n)write_json(x,n,pretty=TRUE,auto_unbox=TRUE,digits=16);wc<-function(x,n)write.csv(x,n,row.names=FALSE,na='NA');gz<-function(x,n){f<-gzfile(n,'wt');write.csv(x,f,row.names=FALSE,na='NA');close(f)}
stopifnot(digest(file=cfg$source_object,algo='sha256')==cfg$source_sha256)
cat('READ_FROZEN_ATLAS_ONCE\n');flush.console();o<-readRDS(cfg$source_object);md<-o[[]]
wj(list(reductions=names(o@reductions),assays=names(o@assays),metadata_columns=names(md),source_cells=nrow(md)),'object_inventory.json')
stopifnot(nrow(cells)==13330,!anyDuplicated(cells$cell_key),all(cells$cell_key%in%rownames(md)),cfg$pca_reduction%in%names(o@reductions),cfg$umap_reduction%in%names(o@reductions))
p<-Embeddings(o,cfg$pca_reduction)[cells$cell_key,1:30,drop=FALSE];u<-Embeddings(o,cfg$umap_reduction)[cells$cell_key,,drop=FALSE]
stopifnot(all(is.finite(p)),all(is.finite(u)),ncol(u)==2)
if('sampleID'%in%names(md))stopifnot(all(as.character(md[cells$cell_key,'sampleID'])==cells$sampleID))
# Match available frozen partition column; updated broad annotations remain in immutable sidecar.
cands<-intersect(c('cd8_cluster_res_0_6','cd8_cluster_provisional','cd8_cluster_res0.6','seurat_clusters','cd8_partition_reviewed_v1'),names(md))
closure<-lapply(cands,function(x)data.frame(column=x,matches=sum(as.character(md[cells$cell_key,x])==as.character(cells$cluster))))
if(length(closure))wc(do.call(rbind,closure),'partition_column_closure.csv')
stopifnot(length(closure)>0,any(sapply(closure,function(x)x$matches==13330)))
wc(data.frame(cell_key=rownames(p),p,check.names=FALSE),'pca.csv');wc(data.frame(cell_key=rownames(u),u,check.names=FALSE),'umap.csv');rm(o);gc()
stopifnot(digest(file=cfg$RNA_counts,algo='sha256')==cfg$RNA_counts_sha256);x<-readRDS(cfg$RNA_counts);x<-x[,cells$cell_key,drop=FALSE]
stopifnot(nrow(x)==33538,all(colSums(x)==cells$full_gene_UMI),all(colSums(x>0)==cells$full_nFeature))
genes<-cfg$export_symbols;map<-data.frame(gene=genes,feature_id=ifelse(genes%in%rownames(x),genes,NA),status=ifelse(genes%in%rownames(x),'EXACT_UNIQUE','NOT_MEASURED'))
wc(map,'gene_mapping.csv');ok<-map$gene[map$status=='EXACT_UNIQUE'];raw<-as.matrix(x[ok,,drop=FALSE]);logdata<-log1p(sweep(raw,2,cells$full_gene_UMI,'/')*10000)
gz(data.frame(cell_key=cells$cell_key,t(raw),check.names=FALSE),'selected_counts.csv.gz');gz(data.frame(cell_key=cells$cell_key,t(logdata),check.names=FALSE),'selected_logdata.csv.gz');wc(cells,'cells.csv')
stopifnot(digest(file=cfg$source_object,algo='sha256')==cfg$source_sha256,digest(file=cfg$RNA_counts,algo='sha256')==cfg$RNA_counts_sha256)
capture.output(sessionInfo(),file='sessionInfo.txt');wj(list(status='M0_INPUT_EXPORT_PASS',n_cells=13330,n_features=33538,patients=26,A=sum(cells$is_A),B=sum(cells$is_B),source_sha256=cfg$source_sha256,source_unchanged=TRUE,counts_unchanged=TRUE,source_reads=1,PCA=cfg$pca_reduction,UMAP=cfg$umap_reduction,exported_gene_n=length(ok),missing=sum(map$status!='EXACT_UNIQUE'),excluded=0),'receipt.json');cat('M0_INPUT_EXPORT_PASS\n')
