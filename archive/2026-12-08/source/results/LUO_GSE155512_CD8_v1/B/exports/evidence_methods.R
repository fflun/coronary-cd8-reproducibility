args<-commandArgs(TRUE);phase<-args[1];setwd(args[2])
.libPaths(c('/home/data/t130627/coronary_Tcell/atlas/results/LUO_UPSTREAM_RECOMPUTE_v1/run01/task_library','/home/data/t130627/R_libs',.libPaths()))
suppressPackageStartupMessages({library(Seurat);library(harmony);library(Matrix);library(data.table);library(jsonlite);library(digest);library(reticulate)})
options(warn=1,mc.cores=1);future::plan('sequential');setDTthreads(4);seed<-20260827L;set.seed(seed)
cfg<-fromJSON('config.json');base<-cfg$base
check<-function(x,n){if(!isTRUE(x))stop(paste('CHECK_FAIL',n));cat('PASS',n,'\n');flush.console()}
step<-function(x){cat('STAGE',x,as.character(Sys.time()),'\n');flush.console()}
gzwrite<-function(x,p)fwrite(x,p,compress='gzip')
counts_of<-function(o){DefaultAssay(o)<-'RNA';if(inherits(o[['RNA']],'Assay5')&&length(grep('^counts',Layers(o[['RNA']])))>1)o<-JoinLayers(o,assay='RNA');GetAssayData(o,assay='RNA',layer='counts')}
panel<-cfg$panel
check(as.character(packageVersion('Seurat'))=='5.6.0'&&as.character(packageVersion('harmony'))=='2.0.5','versions')
use_python(Sys.getenv('RETICULATE_PYTHON'),required=TRUE)
py_run_string("import umap, numba, numpy, importlib.metadata as im\nassert im.version('umap-learn') == '0.5.12'\nassert numba.get_num_threads() == 1")
fit<-function(counts,md,arm,prefix){
 set.seed(seed);o<-CreateSeuratObject(counts,meta.data=md,min.cells=0,min.features=0)
 o<-NormalizeData(o,normalization.method='LogNormalize',scale.factor=10000,verbose=FALSE)
 h<-if(arm=='human')2000L else 3000L;pc<-if(arm=='human')30L else 50L;dims<-if(arm=='human')1:30 else 1:25
 step(paste(prefix,arm,'HVG',h));o<-FindVariableFeatures(o,selection.method='vst',nfeatures=h,loess.span=.3,clip.max='auto',verbose=FALSE)
 check(length(VariableFeatures(o))==h,'HVG_n')
 o<-ScaleData(o,features=if(arm=='human')VariableFeatures(o) else rownames(o),do.center=TRUE,do.scale=TRUE,scale.max=10,verbose=FALSE)
 step(paste(prefix,arm,'PCA'));o<-RunPCA(o,features=VariableFeatures(o),npcs=pc,approx=TRUE,weight.by.var=TRUE,seed.use=seed,verbose=FALSE)
 step(paste(prefix,arm,'Harmony'));set.seed(seed)
 if(arm=='human'){
  opt<-harmony::harmony_options(alpha=.2,tau=0,block.size=.05,max.iter.cluster=4,epsilon.cluster=.001,epsilon.harmony=.01,batch.prop.cutoff=1e-5)
  o<-RunHarmony(o,group.by.vars='sample_batch',dims.use=1:30,project.dim=FALSE,theta=2,sigma=.1,lambda=1,nclust=min(round(ncol(o)/30),100),max_iter=20,early_stop=TRUE,ncores=4,plot_convergence=FALSE,.options=opt)
 }else{o<-RunHarmony(o,group.by.vars='sample_batch',dims.use=1:50,ncores=4,plot_convergence=FALSE)}
 check(all(is.finite(Embeddings(o,'harmony'))),'harmony_finite')
 step(paste(prefix,arm,'neighbors_cluster'));o<-FindNeighbors(o,reduction='harmony',dims=dims,k.param=20,nn.method='annoy',n.trees=50,annoy.metric='euclidean',prune.SNN=1/15,verbose=FALSE)
 o<-FindClusters(o,resolution=if(arm=='human').6 else 1.2,algorithm=1,random.seed=seed,verbose=FALSE);o$new_cluster<-as.character(Idents(o))
 saveRDS(o,paste0(prefix,'_after_graph.rds'))
 step(paste(prefix,arm,'UMAP'));o<-RunUMAP(o,reduction='harmony',dims=dims,umap.method='umap-learn',n.neighbors=if(arm=='human')30L else 15L,min.dist=if(arm=='human').3 else .2,n.epochs=if(arm=='human')500L else 200L,metric='cosine',seed.use=seed,verbose=FALSE)
 check(all(is.finite(Embeddings(o,'umap'))),'umap_finite');check(identical(colnames(o),colnames(counts)),'member_order')
 gzwrite(data.frame(barcode=colnames(o),new_cluster=o$new_cluster,Embeddings(o,'umap')),paste0(prefix,'_embedding.csv.gz'))
 gzwrite(data.frame(barcode=colnames(o),Embeddings(o,'pca')),paste0(prefix,'_pca.csv.gz'))
 gzwrite(data.frame(barcode=colnames(o),Embeddings(o,'harmony')),paste0(prefix,'_harmony.csv.gz'))
 fwrite(data.frame(gene=VariableFeatures(o)),paste0(prefix,'_HVG.csv'))
 o
}
extract_context<-function(whole,review,told,oldmeta){
 check(setequal(colnames(whole),review$barcode),'whole_metadata_set');review<-review[match(colnames(whole),review$barcode),,drop=FALSE]
 chosen<-review$major_type_reviewed%in%c('T','NK');c0<-counts_of(whole);cm<-c0[,chosen,drop=FALSE];md<-review[chosen,,drop=FALSE]
 md$source_barcode<-md$barcode;md$barcode<-paste0('atlas_',md$barcode);colnames(cm)<-md$barcode
 ct<-counts_of(told);extra<-oldmeta$dataset=='GSE184073';extra<-oldmeta$barcode[extra];check(all(extra%in%colnames(ct)),'sorted_extra_present')
 genes<-intersect(rownames(cm),rownames(ct));cm<-cm[genes,,drop=FALSE];ct<-ct[genes,,drop=FALSE]
 tis<-oldmeta$barcode[oldmeta$dataset!='GSE184073'];check(setequal(tis,md$barcode[md$major_type_reviewed=='T']),'old_T_exact_members')
 check(Matrix::nnzero(cm[,tis,drop=FALSE]-ct[,tis,drop=FALSE])==0,'old_T_counts_identical_to_whole_parent')
 emd<-data.frame(barcode=extra,dataset='GSE184073',sample_batch=oldmeta$sample_batch[match(extra,oldmeta$barcode)],cluster=NA,major_type_reviewed='T',source_barcode=extra)
 keep<-c('barcode','dataset','sample_batch','cluster','major_type_reviewed','source_barcode');md<-rbind(md[,keep],emd[,keep]);rownames(md)<-md$barcode
 combined<-cbind(cm,ct[,extra,drop=FALSE]);check(identical(colnames(combined),md$barcode),'combined_metadata')
 list(counts=combined,metadata=md)
}
markers<-function(counts,md,labs,prefix){
 step(paste(prefix,'sample_aggregate_all_genes'));keys<-paste(md$sample_batch,labs,sep='::');lev<-unique(keys);ix<-match(keys,lev)
 des<-sparseMatrix(i=seq_along(ix),j=ix,x=1,dims=c(length(ix),length(lev)));nc<-tabulate(ix,nbins=length(lev))
 agg<-as.matrix(counts%*%des);det<-as.matrix((counts>0)%*%des);lib<-colSums(agg)
 info<-data.frame(sample_batch=md$sample_batch[match(lev,keys)],dataset=md$dataset[match(lev,keys)],cluster=labs[match(lev,keys)],cells=nc)
 fwrite(info,paste0(prefix,'_aggregate_units.csv'));all<-list();samplepanel<-list()
 for(cl in unique(labs)){
  a<-which(info$cluster==cl);eff<-list();samps<-character();sources<-character()
  for(j in a){b<-which(info$sample_batch==info$sample_batch[j]&info$cluster!=cl)
   if(info$cells[j]<10||sum(info$cells[b])<10||lib[j]<=0||sum(lib[b])<=0)next
   delta<-log2(agg[,j]/lib[j]*1e6+1)-log2(rowSums(agg[,b,drop=FALSE])/sum(lib[b])*1e6+1)
   eff[[length(eff)+1]]<-delta;samps<-c(samps,info$sample_batch[j]);sources<-c(sources,info$dataset[j])
   pp<-intersect(panel,rownames(counts));samplepanel[[paste(cl,j)]]<-data.frame(cluster=cl,sample_batch=info$sample_batch[j],dataset=info$dataset[j],gene=pp,delta=delta[match(pp,rownames(counts))],pct=det[pp,j]/nc[j],target_n=nc[j],rest_n=sum(nc[b]))
  }
  pct<-rowSums(det[,a,drop=FALSE])/sum(nc[a]);rest<-which(info$cluster!=cl);pctr<-rowSums(det[,rest,drop=FALSE])/sum(nc[rest])
  if(length(eff)){mat<-do.call(cbind,eff);med<-apply(mat,1,median);pos<-rowMeans(mat>0)}else{med<-pos<-rep(NA_real_,nrow(counts))}
  all[[cl]]<-data.frame(cluster=cl,gene=rownames(counts),cells=sum(nc[a]),matched_batches=length(eff),matched_sources=length(unique(sources)),pct_detected=pct,pct_rest=pctr,median_delta=med,positive_fraction=pos,descriptive_positive=length(eff)>=3&med>=.5&pos>=.75&pct>=.1)
 }
 z<-rbindlist(all);gzwrite(z,paste0(prefix,'_all_gene_markers.csv.gz'));fwrite(z[gene%in%panel],paste0(prefix,'_panel_markers.csv'))
 top<-z[pct_detected>=.1&matched_batches>=3][order(cluster,-median_delta)];top<-top[,head(.SD,40),by=cluster];fwrite(top,paste0(prefix,'_top40.csv'))
 gzwrite(rbindlist(samplepanel),paste0(prefix,'_panel_by_sample.csv.gz'))
}
if(phase=='preflight'){
 check(!file.exists('preflight.json'),'fresh_preflight');n<-700;g<-3200;m<-Matrix(matrix(rpois(g*n,1.2),g,dimnames=list(paste0('SYN_G',1:g),paste0('SYN_C',1:n))),sparse=TRUE)
 for(k in 1:5)m[((k-1)*80+1):(k*80),((k-1)*140+1):(k*140)]<-m[((k-1)*80+1):(k*80),((k-1)*140+1):(k*140)]+5
 who<-CreateSeuratObject(m);rv<-data.frame(barcode=colnames(m),dataset='SYN_W',sample_batch=rep(c('S1','S2','S3'),length.out=n),cluster=rep(0:4,each=140),major_type_reviewed=rep(c('T','T','NK','NK','B'),each=140))
 tc<-m[,1:280];colnames(tc)<-paste0('atlas_',colnames(tc));extra<-m[,1:40];colnames(extra)<-paste0('SORTED',1:40);tc<-cbind(tc,extra)
 tm<-data.frame(barcode=colnames(tc),dataset=c(rep('SYN_W',280),rep('GSE184073',40)),sample_batch=c(rv$sample_batch[1:280],rep('S4',40)))
 to<-CreateSeuratObject(tc);x<-extract_context(who,rv,to,tm);check(ncol(x$counts)==600,'synthetic_600_TNK')
 oldpanel<-panel;panel<-rownames(x$counts)[1:12]
 for(arm in c('human','mouse')){o<-fit(x$counts,x$metadata,arm,paste0('synthetic_',arm));markers(x$counts,x$metadata,o$new_cluster,paste0('synthetic_',arm))}
 # Protein CLR/identity export arithmetic with synthetic counts only.
 ad<-Matrix(matrix(c(0,2,3,0,0,4),nrow=3),sparse=TRUE);den<-exp(Matrix::colSums(log1p(ad))/3);check(all(is.finite(log1p(sweep(as.matrix(ad),2,den,'/')))),'synthetic_ADT_CLR')
 capture.output(sessionInfo(),file='preflight_sessionInfo.txt');capture.output(getS3method('RunHarmony','default'),getS3method('RunUMAP','default'),file='installed_interfaces.txt')
 write_json(list(status='PREFLIGHT_PASS',synthetic_cells=600,real_input_read=FALSE,pipeline_sha=digest(file='pipeline.R',algo='sha256'),config_sha=digest(file='config.json',algo='sha256')),'preflight.json',auto_unbox=TRUE,pretty=TRUE);quit(status=0)
}
pre<-fromJSON('preflight.json');check(pre$status=='PREFLIGHT_PASS'&&pre$pipeline_sha==digest(file='pipeline.R',algo='sha256')&&pre$config_sha==digest(file='config.json',algo='sha256'),'preflight_identity')
if(phase=='extract'){
 check(!file.exists('context.rds'),'no_extraction_duplicate')
 paths<-c(whole=file.path(base,'objects/atlas_integrated.rds'),review=file.path(base,'objects/atlas_major_reviewed_v1_metadata.rds'),T=file.path(base,'objects/atlas_Tcells_annotated.rds'),Tmeta=file.path(base,'objects/atlas_T_reviewed_v1_metadata.rds'))
 before<-vapply(paths,function(p)digest(file=p,algo='sha256'),character(1));write_json(as.list(before),'parent_hash_before.json',auto_unbox=TRUE,pretty=TRUE)
 check(unname(tools::md5sum(paths['T']))=='b67b6fb6eb175330897497dd49b8ee6e','frozen_T_RDS')
 step('read_whole_parent_once');whole<-readRDS(paths['whole']);rv<-readRDS(paths['review']);tm<-readRDS(paths['Tmeta']);to<-readRDS(paths['T']);check(ncol(whole)==262773&&ncol(to)==49783,'parent_counts')
 x<-extract_context(whole,rv,to,tm);check(ncol(x$counts)==55719&&nrow(x$counts)==13777,'context55719_genes13777')
 check(all(is.finite(x$counts@x))&&all(x$counts@x>=0)&&all(x$counts@x==floor(x$counts@x)),'raw_counts_nonnegative_integer')
 x$metadata$original_T_cluster<-tm$cluster[match(x$metadata$barcode,tm$barcode)];x$metadata$original_T_subtype<-tm$t_subtype_reviewed[match(x$metadata$barcode,tm$barcode)]
 x$metadata$total_counts_shared<-Matrix::colSums(x$counts);x$metadata$genes_detected_shared<-Matrix::colSums(x$counts>0)
 mt<-grep('^MT-',rownames(x$counts),value=TRUE);x$metadata$percent_mt_shared<-if(length(mt))100*Matrix::colSums(x$counts[mt,,drop=FALSE])/x$metadata$total_counts_shared else NA_real_
 orig<-rbindlist(list(data.table(barcode=paste0('atlas_',colnames(whole)),as.data.frame(whole@meta.data)[,intersect(c('nCount_RNA','nFeature_RNA','percent.mt','scrublet_score','doublet_call'),colnames(whole@meta.data)),drop=FALSE]),data.table(barcode=colnames(to),as.data.frame(to@meta.data)[,intersect(c('nCount_RNA','nFeature_RNA','percent.mt','scrublet_score','doublet_call'),colnames(to@meta.data)),drop=FALSE])),fill=TRUE)
 orig<-orig[!duplicated(barcode)];orig<-orig[match(x$metadata$barcode,barcode)];gzwrite(orig,'parent_QC_fields.csv.gz')
 gzwrite(data.frame(barcode=rv$barcode,rv[,c('dataset','sample_batch','cluster','major_type_reviewed')],Embeddings(whole,'umap')[rv$barcode,,drop=FALSE]),'whole_existing_umap.csv.gz')
 gzwrite(data.frame(barcode=colnames(to),Embeddings(to,'umap')),'old_T_umap.csv.gz')
 for(red in c('pca','harmony'))gzwrite(data.frame(barcode=colnames(to),Embeddings(to,red)),paste0('old_T_',red,'.csv.gz'))
 wc<-counts_of(whole);mixed<-rv$barcode[grepl('_exclude$',rv$major_type_reviewed)];pg<-intersect(panel,rownames(wc))
 gzwrite(data.frame(barcode=mixed,rv[match(mixed,rv$barcode),c('dataset','sample_batch','cluster','major_type_reviewed')],total_counts=Matrix::colSums(wc[,mixed,drop=FALSE]),t(as.matrix(wc[pg,mixed,drop=FALSE]))),'mixed_boundary_raw_panel.csv.gz')
 majstats<-lapply(split(rv$barcode,rv$major_type_reviewed),function(cells)data.frame(label=rv$major_type_reviewed[match(cells[1],rv$barcode)],gene=pg,n=length(cells),pct=Matrix::rowMeans(wc[pg,cells,drop=FALSE]>0)))
 fwrite(rbindlist(majstats),'major_panel_support.csv');rm(whole,to,wc);gc()
 fwrite(x$metadata,'context_metadata.csv');fwrite(data.frame(gene=rownames(x$counts),in_panel=rownames(x$counts)%in%panel),'gene_universe.csv')
 pg<-intersect(panel,rownames(x$counts));gzwrite(data.frame(barcode=colnames(x$counts),t(as.matrix(x$counts[pg,,drop=FALSE]))),'context_raw_panel.csv.gz')
 saveRDS(x,'context.rds');after<-vapply(paths,function(p)digest(file=p,algo='sha256'),character(1));check(identical(before,after),'parent_hashes_unchanged')
 write_json(list(status='EXTRACT_COMPLETE',cells=55719,features=13777,mt_features=mt,panel_missing=setdiff(panel,pg),counts_hash=digest(x$counts,algo='sha256'),parent_hashes=as.list(after)),'extract_done.json',auto_unbox=TRUE,pretty=TRUE);quit(status=0)
}
if(phase%in%c('human','mouse')){
 check(!file.exists(paste0(phase,'_done.json')),'no_arm_duplicate');x<-readRDS('context.rds');h<-digest(x$counts,algo='sha256');o<-fit(x$counts,x$metadata,phase,phase)
 markers(x$counts,x$metadata,o$new_cluster,phase);check(digest(GetAssayData(o,layer='counts'),algo='sha256')==h,'counts_unmodified')
 saveRDS(o,paste0(phase,'_result.rds'));write_json(list(status='ARM_COMPLETE',arm=phase,cells=ncol(o),clusters=length(unique(o$new_cluster)),counts_hash=h,seed=seed),paste0(phase,'_done.json'),auto_unbox=TRUE,pretty=TRUE);quit(status=0)
}
stop('Unknown phase')
