args<-commandArgs(TRUE);phase<-args[1];setwd(args[2]);options(warn=1,mc.cores=1)
.libPaths(c('/home/data/t130627/coronary_Tcell/atlas/results/LUO_UPSTREAM_RECOMPUTE_v1/run01/task_library','/home/data/t130627/R_libs',.libPaths()))
suppressPackageStartupMessages({library(Seurat);library(harmony);library(Matrix);library(jsonlite);library(data.table);library(digest);library(reticulate)})
future::plan('sequential');setDTthreads(4);cfg<-fromJSON('config.json');seed<-as.integer(cfg$seed)
for(e in parse('h30_pipeline_source.R'))if(is.call(e)&&identical(e[[1]],as.name('<-'))&&is.symbol(e[[2]])&&as.character(e[[2]])%in%c('check','step','fit_upstream','fit_umap'))eval(e,.GlobalEnv)
check(as.character(packageVersion('Seurat'))=='5.6.0'&&as.character(packageVersion('harmony'))=='2.0.5','fixed_versions')
use_python(Sys.getenv('RETICULATE_PYTHON'),required=TRUE)
py_run_string("import umap, numba, importlib.metadata as md\nassert md.version('umap-learn')=='0.5.12'\nassert numba.get_num_threads()==1")
json<-function(x,p)write_json(x,p,auto_unbox=TRUE,pretty=TRUE,digits=NA,na='null')
gz<-function(x,p){con<-gzfile(p,'wt');on.exit(close(con));write.csv(x,con,row.names=FALSE,na='NA')}
hashes<-function()as.list(vapply(c('pipeline.R','config.json','h30_pipeline_source.R','selected_features.csv','fixed_cells.csv'),function(p)digest(file=p,algo='sha256'),character(1)))
ct<-function(o)GetAssayData(o,assay='RNA',layer='counts');dat<-function(o)GetAssayData(o,assay='RNA',layer='data')
signature<-function(o)list(counts=digest(ct(o),algo='sha256'),data=digest(dat(o),algo='sha256'),pca=digest(Embeddings(o,'luo_pca'),algo='sha256'),hvg=digest(VariableFeatures(o),algo='sha256'),cells=digest(colnames(o),algo='sha256'),genes=digest(rownames(o),algo='sha256'))
# Select exact expression blocks, not reimplementations of Harmony/graph algorithms.
bb<-as.list(body(fit_upstream))[-1];ss<-vapply(bb,function(e)paste(deparse(e),collapse=' '),character(1))
hh<-which(grepl('^step\\("Harmony_sample_batch"',ss));gg<-which(grepl('^step\\("new_NN_SNN"',ss));cc<-which(grepl('^step\\("new_Louvain_res0.6"',ss))
check(length(hh)==1&&length(gg)==1&&length(cc)==1,'exact_source_blocks')
makefun<-function(expr){f<-function(o)NULL;body(f)<-as.call(c(list(as.name('{')),expr,list(quote(o))));environment(f)<-.GlobalEnv;f}
harm_only<-makefun(bb[hh:(gg-1)]);graph_cluster<-makefun(bb[gg:(length(bb)-1)]);cluster_only<-makefun(bb[cc:(length(bb)-1)])
capture.output(harm_only,graph_cluster,cluster_only,file=paste0(phase,'_actual_blocks.txt'))
export<-function(o,prefix){
 md<-o@meta.data;gz(data.frame(barcode=colnames(o),sample_batch=md$sample_batch,old_cluster=md$old_cluster,new_cluster=o$luo_cluster,Embeddings(o,'luo_umap')),paste0(prefix,'_labels_umap.csv.gz'))
 gz(data.frame(barcode=colnames(o),Embeddings(o,'luo_harmony')),paste0(prefix,'_harmony.csv.gz'))
}
if(phase=='preflight'){
 check(!file.exists('preflight.json'),'fresh_preflight');set.seed(seed)
 m<-Matrix(matrix(rpois(2500*240,1.3),2500,dimnames=list(paste0('SYNG',1:2500),paste0('SYN_C',1:240))),sparse=TRUE)
 for(i in 1:3)m[((i-1)*70+1):(i*70),((i-1)*80+1):(i*80)]<-m[((i-1)*70+1):(i*70),((i-1)*80+1):(i*80)]+6
 md<-data.frame(sample_batch=rep(c('SYN_A','SYN_B'),120),old_cluster=rep(c('C1','C3','C7'),each=80),row.names=colnames(m))
 o<-CreateSeuratObject(m,meta.data=md);o<-fit_upstream(o);s<-signature(o);baseharm<-Embeddings(o,'luo_harmony');basegraph<-o[['luo_snn']]
 z<-harm_only(o);check(identical(s,signature(z)),'fixed_input_after_harmony');replay<-max(abs(baseharm-Embeddings(z,'luo_harmony')))
 z<-graph_cluster(z);z<-fit_umap(z);export(z,'synthetic');check(identical(s,signature(z)),'fixed_input_after_graph_umap')
 seed<-as.integer(cfg$seed+1);g<-cluster_only(o);check(identical(basegraph,g[['luo_snn']])&&identical(s,signature(g)),'fixed_graph_seed_only')
 capture.output(sessionInfo(),file='preflight_sessionInfo.txt');json(list(status='PREFLIGHT_PASS',real_data_read=FALSE,hashes=hashes(),synthetic_replay_max_abs=replay,exact_blocks_extracted=TRUE),'preflight.json');quit(status=0)
}
pr<-fromJSON('preflight.json',simplifyVector=FALSE);check(pr$status=='PREFLIGHT_PASS'&&identical(pr$hashes,hashes()),'same_preflight')
check(!file.exists(paste0(phase,'_started.json')),'no_duplicate_phase');check(digest(file=cfg$source,algo='sha256')==cfg$source_sha,'source_object_sha')
json(list(time=as.character(Sys.time())),paste0(phase,'_started.json'));o<-readRDS(cfg$source)
check(identical(colnames(o),fread('fixed_cells.csv')$barcode)&&identical(rownames(o),fread('selected_features.csv')$gene),'frozen_members_gene_order')
s<-signature(o);before<-Embeddings(o,'luo_harmony');basegraph<-o[['luo_snn']];labels<-o$luo_cluster
if(phase=='baseline'){
 export(o,'BASE');gz(data.frame(barcode=colnames(o),Embeddings(o,'luo_pca')),'BASE_pca.csv.gz')
 panel<-intersect(cfg$panel,rownames(o));gz(data.frame(barcode=colnames(o),library_size=Matrix::colSums(ct(o)),t(as.matrix(ct(o)[panel,,drop=FALSE])),check.names=FALSE),'fixed_panel_counts.csv.gz')
 gz(data.frame(barcode=colnames(o),t(as.matrix(dat(o)[panel,,drop=FALSE])),check.names=FALSE),'fixed_panel_log.csv.gz')
 for(i in 1:2){seed<-as.integer(cfg$graph_only_seeds[i]);g<-cluster_only(o);check(identical(basegraph,g[['luo_snn']])&&identical(s,signature(g)),'G_fixed_input_and_SNN');gz(data.frame(barcode=colnames(g),new_cluster=g$luo_cluster),paste0('G',i,'_labels.csv.gz'))}
 json(list(status='BASELINE_COMPLETE',signature=s,cells=ncol(o),features=nrow(o),clusters=length(unique(labels)),graph_sha=digest(basegraph,algo='sha256'),source_unchanged=digest(file=cfg$source,algo='sha256')==cfg$source_sha),'baseline_done.json');quit(status=0)
}
check(phase%in%c('H0','H1','H2'),'known_arm');seed<-as.integer(cfg$arms[[phase]]);o<-harm_only(o)
harmdiff<-max(abs(Embeddings(o,'luo_harmony')-before));seed<-as.integer(cfg$seed);o<-graph_cluster(o);o<-fit_umap(o)
check(identical(s,signature(o)),'all_frozen_inputs_unchanged');export(o,phase)
newgraph<-o[['luo_snn']];inter<-Matrix::nnzero((newgraph>0)*(basegraph>0));union<-Matrix::nnzero((newgraph>0)+(basegraph>0))
saveRDS(list(harmony=o[['luo_harmony']],nn=o[['luo_nn']],snn=newgraph,cluster=o$luo_cluster,umap=o[['luo_umap']],fixed_signature=s),paste0(phase,'_derived.rds'))
capture.output(sessionInfo(),file=paste0(phase,'_sessionInfo.txt'))
json(list(status='FIT_COMPLETE',arm=phase,harmony_seed=cfg$arms[[phase]],graph_umap_seed=cfg$seed,cells=ncol(o),clusters=length(unique(o$luo_cluster)),signature=s,harmony_max_abs_from_BASE=harmdiff,SNN_exact=identical(newgraph,basegraph),SNN_edge_jaccard=inter/union,source_unchanged=digest(file=cfg$source,algo='sha256')==cfg$source_sha),paste0(phase,'_done.json'))
