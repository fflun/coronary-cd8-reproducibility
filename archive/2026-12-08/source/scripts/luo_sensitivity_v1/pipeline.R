args<-commandArgs(TRUE);phase<-args[1];out<-normalizePath(args[2]);setwd(out)
cfg<-jsonlite::fromJSON('config.json');parent<-cfg$parent
.libPaths(c(file.path(parent,'task_library'),.libPaths()))
suppressPackageStartupMessages({library(Seurat);library(harmony);library(Matrix);library(data.table);library(digest);library(jsonlite)})
options(warn=1,mc.cores=1);future::plan('sequential');setDTthreads(4)
seed<-as.integer(cfg$seed);set.seed(seed)
step<-function(x){cat('STAGE',x,as.character(Sys.time()),'\n');flush.console()}
check<-function(x,n){if(!isTRUE(x))stop(n);cat('PASS',n,'\n');flush.console()}
writecsv<-function(x,p)fwrite(x,p,na='NA')
check(as.character(packageVersion('Seurat'))=='5.6.0','Seurat_version')
check(as.character(packageVersion('harmony'))=='2.0.5','Harmony_version')
check(as.character(packageVersion('sctransform'))=='0.4.3','SCT_version')

harmony_fit<-function(o,d,batch,name){
 set.seed(seed)
 opt<-harmony::harmony_options(alpha=.2,tau=0,block.size=.05,max.iter.cluster=4,epsilon.cluster=.001,epsilon.harmony=.01,batch.prop.cutoff=1e-5)
 o<-harmony::RunHarmony(o,group.by.vars=batch,reduction.use='pca',dims.use=seq_len(d),reduction.save=name,project.dim=FALSE,theta=2,sigma=.1,lambda=1,nclust=min(round(ncol(o)/30),100),max_iter=20,early_stop=TRUE,ncores=4,plot_convergence=FALSE,verbose=TRUE,.options=opt)
 o
}

cluster_fit<-function(o,reduction,d){
 set.seed(seed)
 o<-FindNeighbors(o,reduction=reduction,dims=seq_len(d),k.param=20,compute.SNN=TRUE,prune.SNN=1/15,nn.method='annoy',n.trees=50,annoy.metric='euclidean',nn.eps=0,l2.norm=FALSE,graph.name=c('diag_nn','diag_snn'),verbose=FALSE)
 o<-FindClusters(o,graph.name='diag_snn',resolution=.6,algorithm=1,modularity.fxn=1,n.start=10,n.iter=10,random.seed=seed,group.singletons=TRUE,verbose=FALSE)
 o
}

rpca_fit<-function(counts,md,mode){
 step(paste(mode,'create_source_layers'))
 o<-CreateSeuratObject(counts=counts,meta.data=md,min.cells=0,min.features=0)
 o[['RNA']]<-split(o[['RNA']],f=o$dataset)
 set.seed(seed)
 if(mode=='SCT'){
  o<-SCTransform(o,assay='RNA',new.assay.name='SCT',vst.flavor='v2',ncells=5000,variable.features.n=2000,vars.to.regress=NULL,return.only.var.genes=TRUE,conserve.memory=FALSE,seed.use=seed,verbose=FALSE)
 }else{
  o<-NormalizeData(o,normalization.method='LogNormalize',scale.factor=10000,verbose=FALSE)
  o<-FindVariableFeatures(o,selection.method='vst',nfeatures=2000,verbose=FALSE)
  o<-ScaleData(o,features=VariableFeatures(o),vars.to.regress=NULL,scale.max=10,verbose=FALSE)
 }
 step(paste(mode,'global_PCA50'))
 o<-RunPCA(o,npcs=50,approx=TRUE,seed.use=seed,verbose=FALSE)
 step(paste(mode,'RPCA_anchor30_return50'))
 # Smallest source has 48 cells: 50 independent local PCs cannot be fitted.
 # Official API separates anchor-search dimensions from returned global dimensions.
 o<-IntegrateLayers(o,method=RPCAIntegration,orig.reduction='pca',new.reduction='rpca',normalization.method=if(mode=='SCT')'SCT' else 'LogNormalize',features=VariableFeatures(o),dims=1:30,dims.to.integrate=1:50,k.anchor=5,k.filter=NA,k.score=30,k.weight=20,sd.weight=1,reference=NULL,preserve.order=FALSE,verbose=TRUE)
 check(ncol(Embeddings(o,'rpca'))==50&&all(is.finite(Embeddings(o,'rpca'))),'RPCA50_return_finite')
 check(setequal(colnames(o),colnames(counts)),'RPCA_all_cells_retained')
 o
}

record_env<-function(prefix){
 pk<-loadedNamespaces();writecsv(data.frame(package=pk,version=vapply(pk,function(p)as.character(packageVersion(p)),character(1)),path=vapply(pk,find.package,character(1))),paste0(prefix,'_R_versions.csv'))
 capture.output(sessionInfo(),file=paste0(prefix,'_sessionInfo.txt'))
 capture.output(Seurat::RPCAIntegration,getS3method('SCTransform','Seurat'),sctransform::vst,file=paste0(prefix,'_official_sources.R'))
}

if(phase=='preflight'){
 check(!file.exists('R_preflight.json'),'no_preflight_overwrite')
 sizes<-c(200,180,160,120,48);n<-sum(sizes);g<-2500
 m<-matrix(rpois(g*n,1.5),g,dimnames=list(paste0('SYN_G',seq_len(g)),paste0('SYN_C',seq_len(n))))
 batches<-rep(paste0('B',1:5),sizes);truth<-rep(1:3,length.out=n)
 for(j in 1:3)m[((j-1)*70+1):(j*70),truth==j]<-m[((j-1)*70+1):(j*70),truth==j]+6
 md<-data.frame(dataset=batches,sample_batch=batches,row.names=colnames(m));m<-Matrix(m,sparse=TRUE)
 for(mode in c('LogNormalize','SCT')){
  o<-rpca_fit(m,md,mode)
  for(d in c(30,40,50)){o<-cluster_fit(o,'rpca',d);check(length(Idents(o))==n,paste(mode,d,'clustering'))}
  saveRDS(list(pca=Embeddings(o,'pca'),rpca=Embeddings(o,'rpca')) ,paste0('synthetic_',mode,'.rds'))
  rm(o);gc()
 }
 o<-CreateSeuratObject(m,meta.data=md,min.cells=0,min.features=0)
 o<-NormalizeData(o,verbose=FALSE);o<-FindVariableFeatures(o,nfeatures=2000,verbose=FALSE);o<-ScaleData(o,verbose=FALSE);o<-RunPCA(o,npcs=50,seed.use=seed,verbose=FALSE)
 for(d in c(30,40,50)){o<-harmony_fit(o,d,'sample_batch',paste0('h',d));o<-cluster_fit(o,paste0('h',d),d)}
 # Independent count aggregation arithmetic, no study object.
 agg<-m%*%sparseMatrix(i=seq_len(n),j=as.integer(factor(batches)),x=1)
 check(all(as.numeric(agg[,1])==Matrix::rowSums(m[,batches=='B1'])),'independent_aggregation')
 record_env('preflight')
 write_json(list(status='R_PREFLIGHT_PASS',real_research_input_read=FALSE,synthetic_cells=n,smallest_source=48,rpca_anchor_dims=30,rpca_return_dims=50,code_hash=digest(file='pipeline.R',algo='sha256'),config_hash=digest(file='config.json',algo='sha256'),glmGamPoi_available=requireNamespace('glmGamPoi',quietly=TRUE)),'R_preflight.json',pretty=TRUE,auto_unbox=TRUE)
 quit(status=0)
}

check(phase=='compute','known_phase');check(file.exists('preflight.json'),'full_preflight_present')
pre<-fromJSON('preflight.json');check(pre$status=='PREFLIGHT_PASS'&&pre$code_hashes[['pipeline.R']]==digest(file='pipeline.R',algo='sha256')&&pre$code_hashes[['config.json']]==digest(file='config.json',algo='sha256'),'matching_preflight')
check(!file.exists('science_started.json'),'no_duplicate_compute')
for(x in seq_len(nrow(fromJSON('parent_manifest.json')))){
 man<-fromJSON('parent_manifest.json');check(digest(file=file.path(parent,man$name[x]),algo='sha256')==man$sha256[x],paste('parent',man$name[x]))
}
source<-file.path(parent,'luo_upstream_v1.rds');before<-digest(file=source,algo='sha256');check(before==cfg$source_sha256,'parent_RDS_hash')
write_json(list(time=as.character(Sys.time()),source_sha256=before),'science_started.json',pretty=TRUE,auto_unbox=TRUE)
step('read_parent_once');old<-readRDS(source);ctx<-fread(file.path(parent,'cell_comparison.csv'));check(identical(ctx$barcode,colnames(old))&&ncol(old)==16323,'fixed_cells_and_order')
counts<-GetAssayData(old,assay='RNA',layer='counts');ch<-digest(counts,algo='sha256');md<-as.data.frame(ctx);rownames(md)<-md$barcode
baseline<-list(embedding=Embeddings(old,'luo_harmony'),labels=as.character(old$luo_cluster));hv<-VariableFeatures(old);check(length(hv)==2000,'parent_HVG2000')
dir.create('spaces');dir.create('labels');dir.create('features');branches<-list()
export_branch<-function(o,reduction,d,id,labels=NULL){
 step(paste('export',id))
 x<-Embeddings(o,reduction)[ctx$barcode,seq_len(d),drop=FALSE]
 if(is.null(labels)){o<-cluster_fit(o,reduction,d);labels<-paste0('C',as.character(Idents(o)));names(labels)<-colnames(o);labels<-labels[ctx$barcode]}
 check(nrow(x)==16323&&all(is.finite(x))&&length(labels)==16323,id)
 writecsv(data.frame(barcode=ctx$barcode,x),file.path('spaces',paste0(id,'.csv')))
 writecsv(data.frame(barcode=ctx$barcode,cluster=unname(labels)),file.path('labels',paste0(id,'.csv')))
 branches[[id]]<<-unname(labels)
 invisible(NULL)
}
export_branch(old,'luo_harmony',30,'H_sample30_original',baseline$labels)
writecsv(data.frame(barcode=ctx$barcode,Embeddings(old,'luo_pca')),file.path('spaces','PCA30_original.csv'))
rm(old);gc()
step('fresh_LogNormalize_common_PCA50')
o<-CreateSeuratObject(counts,meta.data=md,min.cells=0,min.features=0);o<-NormalizeData(o,scale.factor=10000,verbose=FALSE)
o<-FindVariableFeatures(o,selection.method='vst',nfeatures=2000,loess.span=.3,clip.max='auto',verbose=FALSE)
check(identical(VariableFeatures(o),hv),'HVG_identical_parent')
o<-ScaleData(o,features=hv,vars.to.regress=NULL,do.center=TRUE,do.scale=TRUE,scale.max=10,verbose=FALSE)
o<-RunPCA(o,features=hv,npcs=50,approx=TRUE,weight.by.var=TRUE,seed.use=seed,verbose=FALSE)
writecsv(data.frame(gene=hv),'features/LN_global_HVG.csv');writecsv(data.frame(barcode=ctx$barcode,Embeddings(o,'pca')),'spaces/LN_PCA50.csv')
writecsv(data.frame(gene=rownames(Loadings(o,'pca')),Loadings(o,'pca')),'LN_PCA_loadings.csv')
for(d in c(30,40,50)){name<-paste0('h',d);o<-harmony_fit(o,d,'sample_batch',name);export_branch(o,name,d,paste0('H_sample',d,'_common50'))}
o<-harmony_fit(o,30,'dataset','hsource');export_branch(o,'hsource',30,'H_source30')
saveRDS(o,'harmony_sensitivity.rds');rm(o);gc()
for(mode in c('LogNormalize','SCT')){
 o<-rpca_fit(counts,md,mode);writecsv(data.frame(gene=VariableFeatures(o)),paste0('features/',mode,'_HVG.csv'))
 writecsv(data.frame(barcode=ctx$barcode,Embeddings(o,'pca')[ctx$barcode,]),paste0('spaces/',mode,'_PCA50.csv'))
 for(d in if(mode=='SCT')c(30,40,50)else 30)export_branch(o,'rpca',d,paste0(mode,'_RPCA',d))
 saveRDS(o,paste0(mode,'_rpca.rds'));rm(o);gc()
}
step('RNA_marker_sample_consistency')
panel<-cfg$marker_panel;present<-intersect(panel,rownames(counts));writecsv(data.frame(gene=panel,present=panel%in%present),'marker_coverage.csv')
all_markers<-list();sample_effects<-list();cluster_summary<-list();compositions<-list()
for(id in names(branches)){
 labs<-branches[[id]];groups<-unique(paste(ctx$sample_batch,labs,sep='::'));gi<-match(paste(ctx$sample_batch,labs,sep='::'),groups)
 des<-sparseMatrix(i=seq_along(gi),j=gi,x=1);agg<-counts%*%des
 info<-ctx[match(groups,paste(ctx$sample_batch,labs,sep='::')),.(sample_batch,dataset)];info[,cluster:=labs[match(groups,paste(ctx$sample_batch,labs,sep='::'))]];info[,cells:=tabulate(gi,nbins=length(groups))]
 compositions[[id]]<-cbind(branch=id,info)
 for(cl in unique(labs)){
  target<-which(labs==cl);pct<-as.numeric(Matrix::rowMeans(counts[,target,drop=FALSE]>0));effs<-list();used<-list()
  for(s in unique(ctx$sample_batch)){
   a<-which(info$sample_batch==s&info$cluster==cl);b<-which(info$sample_batch==s&info$cluster!=cl)
   if(length(a)!=1||info$cells[a]<10||sum(info$cells[b])<10)next
   ca<-as.numeric(agg[,a]);cb<-as.numeric(Matrix::rowSums(agg[,b,drop=FALSE]));delta<-log2(ca/sum(ca)*1e6+1)-log2(cb/sum(cb)*1e6+1)
   effs[[s]]<-delta;used[[s]]<-info$dataset[a]
  }
  if(length(effs)>=1){
   mat<-do.call(cbind,effs);med<-apply(mat,1,median);pos<-rowMeans(mat>0);neg<-rowMeans(mat<0);replicated<-length(effs)>=3 & med>=.5 & pos>=.75 & pct>=.1
   tb<-data.table(branch=id,cluster=cl,gene=rownames(counts),cells=length(target),matched_batches=length(effs),sources=length(unique(unlist(used))),median_log2CPM_difference=med,positive_fraction=pos,negative_fraction=neg,pct_target=pct,positive_consistent=replicated,is_panel=rownames(counts)%in%panel)
   # Full-gene effects retained; no cell-level significance tests or donor claims.
   all_markers[[paste(id,cl)]]<-tb
   ix<-match(present,rownames(counts));sample_effects[[paste(id,cl)]]<-rbindlist(lapply(seq_along(effs),function(j)data.table(branch=id,cluster=cl,sample_batch=names(effs)[j],dataset=unlist(used)[j],gene=present,delta=mat[ix,j])))
   cluster_summary[[paste(id,cl)]]<-data.table(branch=id,cluster=cl,cells=length(target),matched_batches=length(effs),sources=length(unique(unlist(used))),positive_panel=sum(replicated&rownames(counts)%in%panel),positive_nonribomito=sum(replicated&!grepl('^(MT-|RPL|RPS)',rownames(counts))))
  }else cluster_summary[[paste(id,cl)]]<-data.table(branch=id,cluster=cl,cells=length(target),matched_batches=0,sources=0,positive_panel=NA_integer_,positive_nonribomito=NA_integer_)
 }
}
writecsv(rbindlist(all_markers),'all_gene_cluster_sample_effects.csv.gz');writecsv(rbindlist(sample_effects),'marker_sample_effects.csv');writecsv(rbindlist(cluster_summary,fill=TRUE),'marker_cluster_summary.csv');writecsv(rbindlist(compositions),'branch_sample_cluster_counts.csv')
writecsv(ctx,'cell_context.csv');writecsv(data.frame(branch=names(branches),clusters=vapply(branches,function(x)length(unique(x)),integer(1))),'branch_summary.csv')
logdata<-log1p(t(t(counts[present,,drop=FALSE])/Matrix::colSums(counts)*10000));writecsv(data.frame(barcode=ctx$barcode,as.matrix(t(logdata))),'cell_marker_expression.csv')
check(digest(counts,algo='sha256')==ch,'counts_unchanged');check(digest(file=source,algo='sha256')==before,'parent_RDS_unchanged');record_env('scientific')
write_json(list(status='UPSTREAM_COMPLETE',cells=ncol(counts),genes=nrow(counts),branches=names(branches),source_pre=before,source_post=digest(file=source,algo='sha256'),counts_hash=ch,real_input_read_once=TRUE,time=as.character(Sys.time())),'upstream_complete.json',pretty=TRUE,auto_unbox=TRUE)
