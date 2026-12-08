# Adapt explicit author calls to frozen human counts; never execute supplied script.
args<-commandArgs(TRUE);phase<-args[1];setwd(args[2]);cfg<-jsonlite::fromJSON('config.json')
.libPaths(c(file.path(cfg$parent,'task_library'),.libPaths()))
suppressPackageStartupMessages({library(Seurat);library(harmony);library(Matrix);library(data.table);library(jsonlite);library(digest)})
options(warn=1,mc.cores=1);future::plan('sequential');setDTthreads(4)
seed<-as.integer(cfg$seed);set.seed(seed)
check<-function(x,label){stopifnot(isTRUE(x));cat('PASS',label,'\n');flush.console()}
step<-function(x){cat('STAGE',x,as.character(Sys.time()),'\n');flush.console()}
env_record<-function(prefix){
 pk<-loadedNamespaces();fwrite(data.frame(package=pk,version=vapply(pk,function(p)as.character(packageVersion(p)),character(1)),path=vapply(pk,find.package,character(1))),paste0(prefix,'_R_versions.csv'))
 capture.output(sessionInfo(),file=paste0(prefix,'_R_sessionInfo.txt'))
 capture.output(getS3method('RunHarmony','Seurat'),getS3method('RunHarmony','default'),harmony::harmony_options,getS3method('NormalizeData','Seurat'),getS3method('ScaleData','Seurat'),getS3method('FindNeighbors','Seurat'),getS3method('FindClusters','Seurat'),getS3method('RunUMAP','Seurat'),file=paste0(prefix,'_installed_interfaces.R'))
}
fit<-function(counts,md){
 o<-CreateSeuratObject(counts,meta.data=md,min.cells=0,min.features=0)
 DefaultAssay(o)<-'RNA';set.seed(seed)
 step('NormalizeData_installed_defaults');o<-NormalizeData(o,verbose=FALSE)
 step('FindVariableFeatures_3000');o<-FindVariableFeatures(o,selection.method='vst',nfeatures=3000,loess.span=.3,clip.max='auto',num.bin=20,binning.method='equal_width',verbose=FALSE)
 step('ScaleData_all_genes');o<-ScaleData(o,features=rownames(o),verbose=FALSE)
 step('PCA50');o<-RunPCA(o,features=VariableFeatures(o),npcs=50,seed.use=seed,verbose=FALSE)
 step('Harmony50_sample_batch_author_defaults')
 # Author orig.ident maps to verified sample_batch. Other Harmony scientific
 # defaults are those of the captured installed 2.0.5 implementation.
 o<-RunHarmony(o,group.by.vars='sample_batch',dims.use=1:50,ncores=4,plot_convergence=TRUE)
 check(ncol(Embeddings(o,'harmony'))==50&&all(is.finite(Embeddings(o,'harmony'))),'Harmony50_finite')
 step('FindNeighbors_Harmony25_k20');o<-FindNeighbors(o,dims=1:25,k.param=20,reduction='harmony',verbose=FALSE)
 for(res in c(1.2,7.5)){
  step(paste('FindClusters',res));o<-FindClusters(o,resolution=res,random.seed=seed,verbose=FALSE)
  o[[if(res==1.2)'author_r12' else 'author_r75']]<-as.character(Idents(o))
 }
 Idents(o)<-'author_r12';o
}
panel_effects<-function(counts,md,labs,branch){
 panel<-intersect(cfg$marker_panel,rownames(counts));keys<-paste(md$sample_batch,labs,sep='::');lev<-unique(keys);ix<-match(keys,lev)
 des<-sparseMatrix(i=seq_along(ix),j=ix,x=1,dims=c(length(ix),length(lev)))
 agg<-as.matrix(counts[panel,,drop=FALSE]%*%des)
 totals<-as.numeric(Matrix::colSums(counts)%*%des)
 info<-data.table(sample_batch=md$sample_batch[match(lev,keys)],dataset=md$dataset[match(lev,keys)],cluster=labs[match(lev,keys)],cells=tabulate(ix,nbins=length(lev)))
 summaries<-list();details<-list()
 for(cl in unique(labs)){
  ef<-list();sources<-character()
  for(s in unique(md$sample_batch)){
   a<-which(info$sample_batch==s & info$cluster==cl);b<-which(info$sample_batch==s & info$cluster!=cl)
   if(length(a)!=1 || info$cells[a]<10 || sum(info$cells[b])<10)next
   delta<-log2(agg[,a]/totals[a]*1e6+1)-log2(rowSums(agg[,b,drop=FALSE])/sum(totals[b])*1e6+1)
   ef[[s]]<-delta;sources<-c(sources,info$dataset[a])
   details[[paste(cl,s)]]<-data.table(branch=branch,cluster=cl,sample_batch=s,dataset=info$dataset[a],gene=panel,delta=delta)
  }
  pct<-as.numeric(Matrix::rowMeans(counts[panel,labs==cl,drop=FALSE]>0))
  if(length(ef)){
   mat<-do.call(cbind,ef);med<-apply(mat,1,median);pos<-rowMeans(mat>0)
   summaries[[cl]]<-data.table(branch=branch,cluster=cl,gene=panel,cells=sum(labs==cl),matched_batches=length(ef),matched_sources=length(unique(sources)),pct_detected=pct,median_delta=med,positive_fraction=pos,descriptive_positive=length(ef)>=3&med>=.5&pos>=.75&pct>=.1)
  }
 }
 list(summary=rbindlist(summaries),detail=rbindlist(details))
}
check(as.character(packageVersion('Seurat'))=='5.6.0','Seurat_version');check(as.character(packageVersion('harmony'))=='2.0.5','Harmony_version')
if(phase=='preflight'){
 check(!file.exists('R_preflight.json'),'no_preflight_duplicate')
 n<-600;g<-3200;m<-matrix(rpois(g*n,1.5),g,dimnames=list(paste0('SYN_G',seq_len(g)),paste0('SYN_C',seq_len(n))))
 truth<-rep(1:3,each=200);for(j in 1:3)m[((j-1)*70+1):(j*70),truth==j]<-m[((j-1)*70+1):(j*70),truth==j]+6
 md<-data.frame(sample_batch=rep(c('SYN_A','SYN_B','SYN_C'),length.out=n),dataset='synthetic',row.names=colnames(m));m<-Matrix(m,sparse=TRUE)
 o<-fit(m,md);check(ncol(o)==n&&length(VariableFeatures(o))==3000,'synthetic_retained_and_HVG')
 check(all(is.finite(GetAssayData(o,layer='scale.data'))),'synthetic_scaled_finite')
 o<-RunUMAP(o,dims=1:25,umap.method='umap-learn',reduction='harmony',n.epochs=200,n.neighbors=15,min.dist=.2,seed.use=seed,verbose=FALSE)
 check(all(is.finite(Embeddings(o,'umap'))),'official_RunUMAP_synthetic_chain')
 fwrite(data.frame(barcode=colnames(o),Embeddings(o,'harmony')[,1:25]),'synthetic_harmony25.csv')
 fwrite(data.frame(barcode=colnames(o),Embeddings(o,'umap')),'synthetic_official_umap.csv')
 # Exact sample aggregate arithmetic on synthetic inputs only.
 test<-matrix(c(1,2,3,4,5,6),2);sums<-colSums(test);manual<-log2(sum(test[1,1:2])/sum(sums[1:2])*1e6+1)
 check(abs(manual-log2(4/10*1e6+1))<1e-12,'synthetic_aggregation_formula')
 env_record('preflight')
 write_json(list(status='R_PREFLIGHT_PASS',real_study_input_read=FALSE,synthetic_cells=n,hvg=3000,PCA=50,Harmony=50,graph_UMAP_dims=25,code_hash=digest(file='pipeline.R',algo='sha256'),config_hash=digest(file='config.json',algo='sha256')),'R_preflight.json',pretty=TRUE,auto_unbox=TRUE)
 quit(status=0)
}
check(phase=='compute','known_compute_phase');pre<-fromJSON('preflight.json')
check(pre$status=='PREFLIGHT_PASS' && pre$code_hashes[['pipeline.R']]==digest(file='pipeline.R',algo='sha256') && pre$code_hashes[['config.json']]==digest(file='config.json',algo='sha256'),'valid_preflight')
check(!file.exists('science_started.json'),'no_duplicate_science')
parent<-cfg$parent;man<-fromJSON('parent_manifest.json')
for(i in seq_len(nrow(man)))check(digest(file=file.path(parent,man$name[i]),algo='sha256')==man$sha256[i],paste('parent_hash',man$name[i]))
source<-file.path(parent,'luo_upstream_v1.rds');before<-digest(file=source,algo='sha256');check(before==cfg$source_sha256,'parent_RDS_identity')
write_json(list(time=as.character(Sys.time()),source_sha256=before),'science_started.json',auto_unbox=TRUE,pretty=TRUE)
step('read_parent_once');old<-readRDS(source);ctx<-fread(file.path(parent,'cell_comparison.csv'))
check(ncol(old)==16323 && identical(colnames(old),ctx$barcode),'frozen_cells_order')
counts<-GetAssayData(old,assay='RNA',layer='counts');counts_before<-digest(counts,algo='sha256');oldlabels<-as.character(old$luo_cluster)
fwrite(data.frame(barcode=ctx$barcode,cluster=oldlabels),'baseline_labels.csv')
fwrite(data.frame(barcode=ctx$barcode,Embeddings(old,'luo_harmony')),'baseline_harmony30.csv')
rm(old);gc();md<-as.data.frame(ctx);rownames(md)<-md$barcode
o<-fit(counts,md);check(identical(colnames(o),ctx$barcode),'final_same_cells_order')
check(identical(dim(counts),dim(GetAssayData(o,layer='counts'))) && digest(GetAssayData(o,layer='counts'),algo='sha256')==counts_before,'counts_unchanged')
check(length(VariableFeatures(o))==3000,'actual_HVG3000');check(all(is.finite(GetAssayData(o,layer='scale.data'))),'all_gene_scale_finite')
fwrite(ctx,'cell_context.csv');fwrite(data.frame(gene=VariableFeatures(o)),'HVG3000.csv')
fwrite(data.frame(barcode=ctx$barcode,Embeddings(o,'pca')),'author_pca50.csv')
fwrite(data.frame(barcode=ctx$barcode,Embeddings(o,'harmony')),'author_harmony50.csv')
fwrite(data.frame(barcode=ctx$barcode,author_r12=o$author_r12,author_r75=o$author_r75),'author_labels.csv')
allsummary<-list();alldetail<-list()
for(branch in c('baseline','author_r12','author_r75')){
 step(paste('paired_batch_marker_summary',branch));labs<-if(branch=='baseline')oldlabels else as.character(o[[branch]][,1])
 a<-panel_effects(counts,md,labs,branch);allsummary[[branch]]<-a$summary;alldetail[[branch]]<-a$detail
}
fwrite(rbindlist(allsummary),'marker_summary.csv');fwrite(rbindlist(alldetail),'marker_batch_effects.csv')
saveRDS(o,'author_code_comparison.rds');env_record('science')
check(digest(file=source,algo='sha256')==before,'source_RDS_unchanged_after')
write_json(list(status='UPSTREAM_COMPLETE',cells=ncol(o),genes=nrow(o),HVG=length(VariableFeatures(o)),PCA=ncol(Embeddings(o,'pca')),Harmony=ncol(Embeddings(o,'harmony')),graph_dims=25,clusters_r12=length(unique(o$author_r12)),clusters_r75=length(unique(o$author_r75)),source_RDS_sha256=before,counts_hash=counts_before,object_sha256=digest(file='author_code_comparison.rds',algo='sha256'),no_cell_filter=TRUE,formal_annotation_changed=FALSE),'upstream_complete.json',auto_unbox=TRUE,pretty=TRUE)
