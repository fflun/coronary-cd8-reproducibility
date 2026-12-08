args<-commandArgs(TRUE);phase<-args[1];root<-normalizePath(args[2]);setwd(root)
cfg<-jsonlite::fromJSON('config.json');.libPaths(c(file.path(cfg$parent,'task_library'),.libPaths()))
suppressPackageStartupMessages({library(Seurat);library(Matrix);library(data.table);library(jsonlite);library(digest)})
future::plan('sequential');setDTthreads(1);options(warn=1,mc.cores=1)
seed<-as.integer(cfg$seed);set.seed(seed)
check<-function(x,label){if(!isTRUE(x))stop(label);cat('PASS',label,'\n');flush.console()}
check(as.character(packageVersion('Seurat'))=='5.6.0','Seurat5.6.0')
fit<-function(cnt,meta,gp=NULL,gh=NULL){
 o<-CreateSeuratObject(cnt,meta.data=meta,min.cells=0,min.features=0)
 o<-NormalizeData(o,normalization.method='LogNormalize',scale.factor=10000,verbose=FALSE)
 o<-FindVariableFeatures(o,selection.method='vst',nfeatures=2000,loess.span=.3,clip.max='auto',verbose=FALSE)
 check(length(VariableFeatures(o))==2000,'HVG2000')
 o<-ScaleData(o,features=VariableFeatures(o),do.center=TRUE,do.scale=TRUE,scale.max=10,vars.to.regress=NULL,verbose=FALSE)
 o<-RunPCA(o,features=VariableFeatures(o),npcs=30,approx=TRUE,weight.by.var=TRUE,seed.use=seed,reduction.name='local_pca',reduction.key='LOCALPC_',verbose=FALSE)
 if(is.null(gp))gp<-Embeddings(o,'local_pca');if(is.null(gh))gh<-gp
 o[['global_pca']]<-CreateDimReducObject(embeddings=gp,key='GLOBALPC_',assay='RNA')
 o[['global_harmony']]<-CreateDimReducObject(embeddings=gh,key='GLOBALH_',assay='RNA')
 for(arm in cfg$arms){
  red<-switch(arm,LOCAL='local_pca',GLOBAL_PCA='global_pca',GLOBAL_HARMONY='global_harmony')
  o<-FindNeighbors(o,reduction=red,dims=1:30,k.param=20,compute.SNN=TRUE,prune.SNN=1/15,nn.method='annoy',n.trees=50,annoy.metric='euclidean',nn.eps=0,l2.norm=FALSE,graph.name=c(paste0(arm,'_nn'),paste0(arm,'_snn')),verbose=FALSE)
  o<-FindClusters(o,graph.name=paste0(arm,'_snn'),resolution=.6,algorithm=1,modularity.fxn=1,n.start=10,n.iter=10,random.seed=seed,group.singletons=TRUE,verbose=FALSE)
  o[[paste0(arm,'_cluster')]]<-as.character(Idents(o))
 }
 check(identical(colnames(o),colnames(cnt))&&digest(GetAssayData(o,layer='counts'),algo='sha256')==digest(cnt,algo='sha256'),'counts_membership_preserved')
 o
}
versions<-function(prefix){
 pk<-loadedNamespaces();fwrite(data.frame(package=pk,version=vapply(pk,function(p)as.character(packageVersion(p)),character(1)),path=vapply(pk,find.package,character(1))),paste0(prefix,'_R_versions.csv'))
 capture.output(sessionInfo(),file=paste0(prefix,'_sessionInfo.txt'))
}
if(phase=='preflight'){
 check(!file.exists('R_preflight.json'),'no_duplicate_preflight')
 one<-function(j){
  set.seed(seed+j);m<-matrix(rpois(2500*240,1.5),2500,dimnames=list(paste0('SYNG',1:2500),paste0('SYN_',j,'_',1:240)))
  for(k in 1:3)m[((k-1)*100+1):(k*100),((k-1)*80+1):(k*80)]<-m[((k-1)*100+1):(k*100),((k-1)*80+1):(k*80)]+6
  m<-Matrix(m,sparse=TRUE);md<-data.frame(sample_batch=rep(paste0('SYN',j),ncol(m)),row.names=colnames(m));o<-fit(m,md)
  d<-GetAssayData(o,layer='data');stopifnot(abs(d[1,1]-log1p(m[1,1]/sum(m[,1])*1e4))<1e-8)
  p<-paste0('synthetic_',j,'.csv');fwrite(data.frame(barcode=colnames(o),Embeddings(o,'local_pca')),p)
  list(status='PASS',n=ncol(o),clusters=length(unique(o$LOCAL_cluster)))
 }
 z<-parallel::mclapply(1:2,one,mc.cores=2,mc.set.seed=FALSE);if(any(vapply(z,inherits,logical(1),'try-error')))print(z);check(all(vapply(z,function(x)is.list(x)&&identical(x$status,'PASS'),logical(1))),'two_worker_synthetic_chain')
 versions('preflight');write_json(list(status='PASS',synthetic_only=TRUE,workers=2,results=z),'R_preflight.json',auto_unbox=TRUE,pretty=TRUE);quit(status=0)
}
check(phase=='compute','known_phase');pre<-fromJSON('preflight.json');check(pre$status=='PREFLIGHT_PASS','valid_preflight')
for(n in names(pre$hashes))check(digest(file=n,algo='sha256')==pre$hashes[[n]],paste('code_hash',n))
check(!file.exists('science_started.json'),'no_duplicate_science')
write_json(list(start=as.character(Sys.time())),'science_started.json',auto_unbox=TRUE)
man<-fromJSON('parent_manifest.json');for(i in 1:nrow(man))check(digest(file=file.path(cfg$parent,man$name[i]),algo='sha256')==man$sha256[i],paste('parent',man$name[i]))
source<-file.path(cfg$parent,'luo_upstream_v1.rds');before<-digest(file=source,algo='sha256');check(before==cfg$source_sha256,'parent_RDS_hash')
cat('READ_PARENT_ONCE\n');flush.console();parent<-readRDS(source)
ctx<-fread(file.path(cfg$parent,'cell_comparison.csv'));sel<-fread('selected_samples.csv');qc<-fread('selected_QC.csv')
check(ncol(parent)==16323&&identical(colnames(parent),ctx$barcode),'parent_cells_order')
counts<-GetAssayData(parent,assay='RNA',layer='counts');count_hash<-digest(counts,algo='sha256')
gp<-Embeddings(parent,'luo_pca')[,1:30];gh<-Embeddings(parent,'luo_harmony')[,1:30];gu<-Embeddings(parent,'luo_umap')
global_hvg<-VariableFeatures(parent);check(identical(rownames(gp),ctx$barcode)&&identical(rownames(gh),ctx$barcode),'parent_embedding_alignment')
norm<-GetAssayData(parent,assay='RNA',layer='data')
dir.create('samples');availability<-data.frame(gene=cfg$marker_panel,available=cfg$marker_panel%in%rownames(counts));fwrite(availability,'marker_availability.csv')
jobs<-lapply(seq_len(nrow(sel)),function(i){ix<-which(ctx$sample_batch==sel$sample_batch[i]);check(length(ix)==sel$n[i],'sample_size');list(id=sel$sample_id_run[i],ix=ix)})
worker<-function(job){
 setDTthreads(1);future::plan('sequential');id<-job$id;ix<-job$ix;out<-file.path('samples',id);dir.create(out)
 md<-as.data.frame(ctx[ix]);rownames(md)<-md$barcode;md$percent_mt_audit<-qc$percent_mt[match(md$barcode,qc$barcode)]
 cnt<-counts[,ix,drop=FALSE];o<-fit(cnt,md,gp[ix,,drop=FALSE],gh[ix,,drop=FALSE]);panel<-cfg$marker_panel[cfg$marker_panel%in%rownames(cnt)]
 dat<-GetAssayData(o,layer='data');err<-max(abs(as.matrix(dat[panel,,drop=FALSE])-as.matrix(norm[panel,ix,drop=FALSE])))
 check(err<1e-10,paste(id,'LogNormalize_matches_parent'))
 labs<-data.frame(barcode=colnames(o),LOCAL=o$LOCAL_cluster,GLOBAL_PCA=o$GLOBAL_PCA_cluster,GLOBAL_HARMONY=o$GLOBAL_HARMONY_cluster)
 fwrite(labs,file.path(out,'labels.csv'));fwrite(md,file.path(out,'context.csv'))
 fwrite(data.frame(barcode=colnames(o),t(as.matrix(dat[panel,,drop=FALSE]))),file.path(out,'marker_expression.csv'))
 fwrite(data.frame(gene=VariableFeatures(o),in_global_HVG=VariableFeatures(o)%in%global_hvg),file.path(out,'HVG2000.csv'))
 for(arm in cfg$arms){red<-switch(arm,LOCAL='local_pca',GLOBAL_PCA='global_pca',GLOBAL_HARMONY='global_harmony');fwrite(data.frame(barcode=colnames(o),Embeddings(o,red)),file.path(out,paste0(arm,'_coordinates.csv')))}
 fwrite(data.frame(barcode=colnames(o),gu[ix,,drop=FALSE]),file.path(out,'original_global_UMAP.csv'))
 load<-Loadings(o,'local_pca');tops<-lapply(1:10,function(k){ii<-order(abs(load[,k]),decreasing=TRUE)[1:20];data.frame(PC=k,gene=rownames(load)[ii],loading=load[ii,k])});fwrite(do.call(rbind,tops),file.path(out,'PC_top_loading_genes.csv'))
 # Descriptive cluster/rest expression only, no cell-level significance tests.
 allrows<-list();panelrows<-list()
 for(arm in cfg$arms){lab<-labs[[arm]]
  for(cl in unique(lab)){
   ii<-lab==cl;jj<-!ii;na<-sum(ii);nb<-sum(jj);if(na<20||nb<20)next
   ac<-Matrix::rowSums(cnt[,ii,drop=FALSE]);bc<-Matrix::rowSums(cnt[,jj,drop=FALSE]);delta<-log2(ac/sum(ac)*1e6+1)-log2(bc/sum(bc)*1e6+1)
   pct<-Matrix::rowMeans(cnt[,ii,drop=FALSE]>0);pctother<-Matrix::rowMeans(cnt[,jj,drop=FALSE]>0)
   dd<-data.frame(sample_id_run=id,arm=arm,cluster=cl,n_cluster=na,n_other=nb,gene=rownames(cnt),log2CPM_delta=delta,pct_detected=pct,pct_other=pctother)
   panelrows[[paste(arm,cl)]]<-dd[match(panel,dd$gene),]
   keep<-which(pct>=.1 & delta>=.5 & !grepl('^(RPL|RPS|MT-)',dd$gene));keep<-head(keep[order(delta[keep],decreasing=TRUE)],20);allrows[[paste(arm,cl)]]<-dd[keep,]
  }
 }
 fwrite(rbindlist(panelrows),file.path(out,'cluster_marker_panel.csv'));fwrite(rbindlist(allrows),file.path(out,'cluster_top20_descriptive_markers.csv'))
 saveRDS(o,file.path(out,'sample_comparison.rds'))
 receipt<-list(status='UPSTREAM_COMPLETE',sample_id_run=id,sample_batch=md$sample_batch[1],n=ncol(o),counts_sha256=digest(cnt,algo='sha256'),RNA_data_max_difference=err,HVG_overlap=sum(VariableFeatures(o)%in%global_hvg),clusters=sapply(labs[-1],function(x)length(unique(x))))
 write_json(receipt,file.path(out,'receipt.json'),auto_unbox=TRUE,pretty=TRUE);cat('SAMPLE_COMPLETE',id,'\n');flush.console();receipt
}
z<-parallel::mclapply(jobs,worker,mc.cores=2,mc.set.seed=FALSE,mc.preschedule=FALSE)
check(all(vapply(z,function(x)is.list(x)&&identical(x$status,'UPSTREAM_COMPLETE'),logical(1))),'all_sample_workers_complete')
check(digest(counts,algo='sha256')==count_hash && digest(file=source,algo='sha256')==before,'parent_RDS_counts_preserved')
versions('compute');write_json(list(status='UPSTREAM_COMPLETE',samples=z,parent_RDS_unchanged=TRUE,parent_counts_sha256=count_hash),'upstream_complete.json',pretty=TRUE,auto_unbox=TRUE)
