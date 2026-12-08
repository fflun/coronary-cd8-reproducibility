args<-commandArgs(TRUE);phase<-args[1];setwd(args[2]);options(warn=1,mc.cores=1)
.libPaths(c('/home/data/t130627/coronary_Tcell/atlas/results/LUO_UPSTREAM_RECOMPUTE_v1/run01/task_library','/home/data/t130627/R_libs',.libPaths()))
suppressPackageStartupMessages({library(Seurat);library(harmony);library(Matrix);library(jsonlite);library(data.table);library(digest);library(reticulate)})
future::plan('sequential');data.table::setDTthreads(4)
cfg<-fromJSON('config.json');seed<-as.integer(cfg$seed)
for(e in parse('h30_pipeline_source.R')){
 if(is.call(e)&&identical(e[[1]],as.name('<-'))&&is.symbol(e[[2]])&&as.character(e[[2]])%in%c('check','step','fit_upstream','fit_umap'))eval(e,.GlobalEnv)
}
check(all(vapply(c('check','step','fit_upstream','fit_umap'),exists,logical(1))),'four_unchanged_H30_functions')
check(as.character(packageVersion('Seurat'))=='5.6.0','Seurat_version');check(as.character(packageVersion('harmony'))=='2.0.5','Harmony_version')
use_python(Sys.getenv('RETICULATE_PYTHON'),required=TRUE)
py_run_string("import umap, numpy, scipy, sklearn, numba, importlib.metadata as md\nassert md.version('umap-learn')=='0.5.12'\nassert numba.get_num_threads()==1")
wc<-function(x,p)fwrite(x,p,na='NA')
gz<-function(x,p){con<-gzfile(p,'wt');on.exit(close(con));write.csv(x,con,row.names=FALSE,na='NA')}
ct<-function(o)GetAssayData(o,assay='RNA',layer='counts')
json<-function(x,p)write_json(x,p,auto_unbox=TRUE,pretty=TRUE,na='null',digits=NA)
hashes<-function()as.list(vapply(c('pipeline.R','config.json','h30_pipeline_source.R','context.csv'),function(p)digest(file=p,algo='sha256'),character(1)))
export_fit<-function(o,prefix){
 md<-o@meta.data
 gz(data.frame(barcode=colnames(o),old_cluster=md$old_cluster,sample_batch=md$sample_batch,new_cluster=o$luo_cluster,Embeddings(o,'luo_umap')),paste0(prefix,'_umap.csv.gz'))
 for(space in c('luo_pca','luo_harmony'))gz(data.frame(barcode=colnames(o),Embeddings(o,space)),paste0(prefix,'_',space,'.csv.gz'))
 wc(data.frame(gene=VariableFeatures(o)),paste0(prefix,'_hvg.csv'))
}
aggregate_fixed<-function(counts,md,prefix){
 key<-paste(md$sample_batch,md$old_cluster,sep='::');lev<-unique(key);ix<-match(key,lev)
 design<-sparseMatrix(i=seq_along(ix),j=ix,x=1,dims=c(length(ix),length(lev)))
 ag<-as.matrix(counts%*%design);de<-as.matrix((counts>0)%*%design)
 colnames(ag)<-colnames(de)<-paste0('U',seq_along(lev))
 wc(data.frame(unit=colnames(ag),sample_batch=md$sample_batch[match(lev,key)],old_cluster=md$old_cluster[match(lev,key)],cells=tabulate(ix,nbins=length(lev)),library_size=colSums(ag)),paste0(prefix,'_units.csv'))
 gz(data.frame(gene=rownames(counts),ag,check.names=FALSE),paste0(prefix,'_aggregate.csv.gz'))
 gz(data.frame(gene=rownames(counts),de,check.names=FALSE),paste0(prefix,'_detected.csv.gz'))
}
if(phase=='preflight'){
 check(!file.exists('preflight.json'),'fresh_preflight');set.seed(seed)
 m<-Matrix(matrix(rpois(3200*300,1.2),3200,dimnames=list(paste0('SYNG',1:3200),paste0('SYN_C',1:300))),sparse=TRUE)
 for(i in 1:3)m[((i-1)*70+1):(i*70),((i-1)*100+1):(i*100)]<-m[((i-1)*70+1):(i*70),((i-1)*100+1):(i*100)]+6
 md<-data.frame(sample_batch=rep(c('SYN_A','SYN_B','SYN_C'),100),old_cluster=rep(c('LUO_V1_C1','LUO_V1_C3','LUO_V1_C7'),each=100),row.names=colnames(m))
 for(arm in c('COMMON','FULL')){
  z<-if(arm=='COMMON')m[1:2200,] else m
  o<-CreateSeuratObject(z,meta.data=md,min.cells=0,min.features=0);o<-fit_upstream(o);o<-fit_umap(o)
  export_fit(o,paste0('synthetic_',arm));check(identical(ct(o),z),'counts_unchanged')
  check(abs(GetAssayData(o,layer='data')[1,1]-log1p(z[1,1]/sum(z[,1])*10000))<1e-8,'normalization_arithmetic')
 }
 aggregate_fixed(m,md,'synthetic_FULL');capture.output(sessionInfo(),file='preflight_sessionInfo.txt')
 json(list(status='PREFLIGHT_PASS',real_data_read=FALSE,hashes=hashes(),Seurat=as.character(packageVersion('Seurat')),Harmony=as.character(packageVersion('harmony'))),'preflight.json');quit(status=0)
}
pr<-fromJSON('preflight.json',simplifyVector=FALSE);check(pr$status=='PREFLIGHT_PASS'&&identical(pr$hashes,hashes()),'preflight_bound_to_code_and_inputs')
if(phase=='extract'){
 check(!file.exists('extract_done.json')&&!file.exists('FULL_input.rds'),'no_duplicate_extraction')
 paths<-c(source=cfg$source,baseline=cfg$baseline)
 before<-vapply(paths,function(p)digest(file=p,algo='sha256'),character(1));json(as.list(before),'parent_hash_before.json')
 check(before[['baseline']]==cfg$baseline_sha,'frozen_H30_identity')
 old<-readRDS(cfg$baseline);context<-as.data.frame(fread('context.csv'));md<-context[context$dataset=='GSE314596',,drop=FALSE]
 check(nrow(md)==13330&&!anyDuplicated(md$barcode),'frozen_13330_cells');check(all(md$barcode%in%colnames(old)),'old_cells_present')
 common<-rownames(ct(old));oldcounts<-ct(old)[,md$barcode,drop=FALSE];md$old_cluster<-md$new_cluster;rownames(md)<-md$barcode
 check(length(common)==13777,'common13777');wc(data.frame(gene=common),'common_genes.csv');rm(old);gc()
 step('Read_source_slim_once');src<-readRDS(cfg$source);full<-ct(src)
 source_barcode<-sub('^atlas_GSE314596_','',md$barcode);check(!anyDuplicated(source_barcode)&&all(source_barcode%in%colnames(full)),'exact_source_barcode_bridge')
 check(all(common%in%rownames(full)),'common_subset_of_source')
 m<-full[,source_barcode,drop=FALSE];colnames(m)<-md$barcode
 check(all(is.finite(m@x))&&all(m@x>=0)&&all(m@x==floor(m@x)),'source_nonnegative_integer_counts')
 check(Matrix::nnzero(m[common,,drop=FALSE]-oldcounts)==0,'all_common_counts_exactly_match_old_H30')
 source_genes<-rownames(full);source_cells<-ncol(full)
 q<-src@meta.data[source_barcode,intersect(c('nCount_RNA','nFeature_RNA','percent.mt','sampleID'),colnames(src@meta.data)),drop=FALSE]
 for(n in colnames(q))md[[paste0('source_',n)]]<-q[[n]]
 md$total_UMI_full<-Matrix::colSums(m);md$total_UMI_common<-Matrix::colSums(m[common,]);md$lost_UMI_fraction<-1-md$total_UMI_common/md$total_UMI_full
 md$nFeature_full<-Matrix::colSums(m>0);md$nFeature_common<-Matrix::colSums(m[common,]>0)
 mt<-grep('^MT-',rownames(m),value=TRUE);md$percent_mt_full<-if(length(mt))100*Matrix::colSums(m[mt,,drop=FALSE])/md$total_UMI_full else NA_real_
 rm(src,full,oldcounts);gc()
 saveRDS(list(counts=m,metadata=md),'FULL_input.rds');saveRDS(list(counts=m[common,,drop=FALSE],metadata=md),'COMMON_input.rds')
 gz(md,'fixed_cell_context.csv.gz')
 wc(data.frame(gene=rownames(m),in_common=rownames(m)%in%common,total_UMI=Matrix::rowSums(m),detected_cells=Matrix::rowSums(m>0)),'gene_retention.csv')
 aggregate_fixed(m,md,'FULL');pp<-intersect(cfg$panel,rownames(m));gz(data.frame(barcode=md$barcode,t(as.matrix(m[pp,,drop=FALSE])),check.names=FALSE),'panel_counts.csv.gz')
 wc(data.frame(gene=cfg$panel,in_full=cfg$panel%in%rownames(m),in_common=cfg$panel%in%common),'panel_availability.csv')
 # Inspect saved upstream feature universes sequentially. No alternate cohort analysis.
 sets<-list(GSE314596=source_genes)
 for(ds in names(cfg$other_feature_inputs)){
  step(paste('Feature_names_only',ds));ob<-readRDS(cfg$other_feature_inputs[[ds]])
  sets[[ds]]<-rownames(ob[['RNA']]);rm(ob);gc()
 }
 un<-sort(unique(unlist(sets)));presence<-data.frame(gene=un)
 for(ds in names(sets))presence[[ds]]<-un%in%sets[[ds]]
 wc(presence,'upstream_feature_presence.csv')
 first<-Reduce(intersect,sets[c('GSE314596','GSE131778','GSE198750','GSE317680')]);second<-intersect(first,sets[['GSE184073']])
 check(setequal(common,second),'actual_two_intersections_recover_13777')
 after<-vapply(paths,function(p)digest(file=p,algo='sha256'),character(1));check(identical(before,after),'source_hashes_unchanged')
 json(list(status='EXTRACT_COMPLETE',source_cells=source_cells,fixed_cells=ncol(m),sample_batches=length(unique(md$sample_batch)),source_features=nrow(m),major_intersection=length(first),T_intersection=length(second),lost_features=sum(!rownames(m)%in%common),lost_expressed_features=sum(!rownames(m)%in%common&Matrix::rowSums(m)>0),median_lost_UMI=median(md$lost_UMI_fraction),genes_per_source=lapply(sets,length),source_hashes=as.list(after),counts_exact=TRUE),'extract_done.json')
 quit(status=0)
}
check(phase%in%c('COMMON','FULL'),'known_fit_arm');check(file.exists('extract_done.json'),'extraction_passed')
check(!file.exists(paste0(phase,'_started.json')),'no_duplicate_fit');json(list(time=as.character(Sys.time())),paste0(phase,'_started.json'))
x<-readRDS(paste0(phase,'_input.rds'));countsha<-digest(x$counts,algo='sha256')
o<-CreateSeuratObject(x$counts,meta.data=x$metadata,min.cells=0,min.features=0);rm(x);gc();o<-fit_upstream(o);o<-fit_umap(o)
check(digest(ct(o),algo='sha256')==countsha,'counts_preserved_after_fit');export_fit(o,phase)
saveRDS(o,paste0(phase,'_result.rds'));capture.output(sessionInfo(),file=paste0(phase,'_sessionInfo.txt'))
json(list(status='FIT_COMPLETE',arm=phase,cells=ncol(o),genes=nrow(o),clusters=length(unique(o$luo_cluster)),countsha=countsha,object_sha=digest(file=paste0(phase,'_result.rds'),algo='sha256')) ,paste0(phase,'_done.json'))
