aa<-commandArgs(TRUE);mode<-aa[1];setwd(aa[2]);root<-getwd()
.libPaths(c(file.path(root,'task_library'),'/home/data/t130627/R_libs',.libPaths()))
suppressPackageStartupMessages({library(Seurat);library(harmony);library(Matrix);library(data.table);library(jsonlite);library(digest);library(reticulate)})
options(warn=1,mc.cores=1);future::plan('sequential');setDTthreads(4)
cfg<-fromJSON('config.json');seed<-as.integer(cfg$seed);panel<-cfg$panel;set.seed(seed)
check<-function(x,n){if(!isTRUE(x))stop(paste('CHECK_FAIL',n));cat('PASS',n,'\n');flush.console()}
step<-function(x){cat('STAGE',x,as.character(Sys.time()),'\n');flush.console()}
for(line in parse('verified_methods.R'))if(is.call(line)&&identical(line[[1]],as.name('<-'))&&as.character(line[[2]])%in%c('fit','markers','gzwrite'))eval(line,.GlobalEnv)
check(as.character(packageVersion('Seurat'))==cfg$versions$Seurat&&as.character(packageVersion('harmony'))==cfg$versions$harmony,'versions')
use_python(Sys.getenv('RETICULATE_PYTHON'),required=TRUE)
py_run_string("import umap, numba, importlib.metadata as im\nassert im.version('umap-learn')=='0.5.12'\nassert numba.get_num_threads()==1")
hashes<-function()as.list(vapply(c('runner.R','verified_methods.R','config.json','membership.csv','fixed_cd8.csv','marker_contract.csv'),function(p)digest(file=p,algo='sha256'),character(1)))
record<-function(prefix){
 capture.output(sessionInfo(),file=paste0(prefix,'_sessionInfo.txt'))
 capture.output(getS3method('RunHarmony','default'),getS3method('RunUMAP','default'),getS3method('FindMarkers','Seurat'),file=paste0(prefix,'_interfaces.txt'))
 write_json(hashes(),paste0(prefix,'_hashes.json'),auto_unbox=TRUE,pretty=TRUE)
}
select<-function(p,ids){
 check(!anyDuplicated(ids)&&all(ids%in%colnames(p$counts)),'members_unique_present')
 md<-p$metadata[match(ids,p$metadata$barcode),,drop=FALSE];rownames(md)<-md$barcode
 list(counts=p$counts[,ids,drop=FALSE],metadata=md)
}
evidence<-function(o,md,prefix,synthetic=FALSE){
 counts<-GetAssayData(o,layer='counts');markers(counts,md,o$new_cluster,prefix)
 dmd<-md;dmd$sample_batch<-md$patient;markers(counts,dmd,o$new_cluster,paste0(prefix,'_patient'))
 Idents(o)<-o$new_cluster
 step(paste(prefix,'author_Wilcoxon'))
 # Preserve author explicit settings; current Seurat5 effect-size defaults recorded.
 z<-FindAllMarkers(o,features=if(synthetic)rownames(o)[1:200] else NULL,logfc.threshold=.25,min.pct=.1,only.pos=TRUE,test.use='wilcox',verbose=FALSE,random.seed=seed)
 check(nrow(z)>0,'nonempty_Wilcoxon');gzwrite(z,paste0(prefix,'_wilcoxon.csv.gz'))
}
if(mode=='preflight'){
 check(!file.exists('preflight.json'),'fresh_preflight');g<-3200;n<-600
 m<-Matrix(matrix(rpois(g*n,1.2),g,dimnames=list(paste0('SYN_G',1:g),paste0('SYN_C',1:n))),sparse=TRUE)
 for(k in 1:3)m[((k-1)*80+1):(k*80),((k-1)*200+1):(k*200)]<-m[((k-1)*80+1):(k*80),((k-1)*200+1):(k*200)]+6
 md<-data.frame(barcode=colnames(m),sample_batch=rep(paste0('S',1:5),length.out=n),dataset='SYN',patient=rep(c('P1','P2','P2','P3','P3'),length.out=n),row.names=colnames(m))
 selected<-select(list(counts=m,metadata=md),colnames(m)[1:580]);check(Matrix::nnzero(selected$counts-m[,1:580])==0,'synthetic_selection_exact')
 panel<-rownames(m)[1:15]
 for(arm in c('human','mouse')){o<-fit(m,md,arm,paste0('SYN_',arm));evidence(o,md,paste0('SYN_',arm),TRUE)}
 record('preflight');write_json(list(status='PREFLIGHT_PASS',real_input_read=FALSE,cells=n,hashes=hashes()),'preflight.json',auto_unbox=TRUE,pretty=TRUE);quit(status=0)
}
pre<-fromJSON('preflight.json');check(pre$status=='PREFLIGHT_PASS'&&identical(pre$hashes,hashes()),'preflight_valid')
if(mode=='extract'){
 check(!file.exists('extract_done.json'),'no_duplicate_extract')
 src<-file.path(cfg$base,'results/LUO_TNK_PARENT_v1/run01/context.rds');before<-digest(file=src,algo='sha256');check(before==cfg$parent_sha,'parent_hash')
 p<-readRDS(src);check(ncol(p$counts)==55719&&nrow(p$counts)==13777,'parent_dimensions')
 mem<-as.data.frame(fread('membership.csv'));ids<-mem$barcode;check(length(ids)==cfg$TNK_cells&&all(mem$dataset==cfg$dataset),'frozen_cohort')
 z<-select(p,ids);check(identical(z$metadata$sample_batch,mem$sample_batch),'sample_alignment');z$metadata<-mem;rownames(z$metadata)<-ids
 saveRDS(z,'TNK_counts.rds');cid<-fread('fixed_cd8.csv')$barcode;c<-select(z,cid);check(ncol(c$counts)==cfg$CD8_cells,'CD8_membership');saveRDS(c,'CD8_counts.rds')
 for(layer in c('TNK','CD8')){
  v<-if(layer=='TNK')z else c;md<-v$metadata;md$total_counts_shared<-Matrix::colSums(v$counts);md$genes_detected_shared<-Matrix::colSums(v$counts>0);mt<-grep('^MT-',rownames(v$counts));md$percent_mt_shared<-100*Matrix::colSums(v$counts[mt,,drop=FALSE])/md$total_counts_shared
  fwrite(md,paste0(layer,'_metadata.csv'));pp<-intersect(panel,rownames(v$counts));gzwrite(data.frame(barcode=md$barcode,library_size=md$total_counts_shared,t(as.matrix(v$counts[pp,,drop=FALSE])),check.names=FALSE),paste0(layer,'_marker_counts.csv.gz'))
 }
 fwrite(data.frame(gene=rownames(z$counts)),'gene_universe.csv');write_json(setdiff(panel,rownames(z$counts)),'missing_panel.json')
 after<-digest(file=src,algo='sha256');check(before==after,'parent_unchanged')
 write_json(list(status='EXTRACT_COMPLETE',TNK=ncol(z$counts),CD8=ncol(c$counts),parent_before=before,parent_after=after,hashes=list(TNK=digest(file='TNK_counts.rds',algo='sha256'),CD8=digest(file='CD8_counts.rds',algo='sha256'))),'extract_done.json',auto_unbox=TRUE,pretty=TRUE);quit(status=0)
}
check(mode=='fit','known_mode');layer<-aa[3];arm<-aa[4];prefix<-paste(layer,arm,sep='_');check(!file.exists(paste0(prefix,'_done.json')),'no_duplicate_fit')
ex<-fromJSON('extract_done.json');f<-paste0(layer,'_counts.rds');check(digest(file=f,algo='sha256')==ex$hashes[[layer]],'counts_checkpoint_hash')
z<-readRDS(f);before<-digest(z$counts,algo='sha256');o<-fit(z$counts,z$metadata,arm,prefix);evidence(o,z$metadata,prefix)
check(digest(GetAssayData(o,layer='counts'),algo='sha256')==before,'counts_unchanged');saveRDS(o,paste0(prefix,'.rds'));record(prefix)
write_json(list(status='COMPLETE',cells=ncol(o),clusters=length(unique(o$new_cluster)),genes=nrow(o),HVG=length(VariableFeatures(o)),counts_hash=before,scope='fixed membership method comparison; no formal annotation',hashes=hashes()),paste0(prefix,'_done.json'),auto_unbox=TRUE,pretty=TRUE)
