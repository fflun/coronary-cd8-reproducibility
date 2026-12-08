args<-commandArgs(TRUE);setwd(args[1]);options(warn=1,mc.cores=1)
suppressPackageStartupMessages({library(Seurat);library(Matrix);library(jsonlite);library(data.table)})
setDTthreads(2);future::plan('sequential');cfg<-fromJSON('mapping_config.json')
stopifnot(fromJSON('mapping_done.json')$pass,fromJSON('thinning_preflight.json')$pass,!file.exists('depthmatch_done.json'))
# Technical calibration only: same cells/labels/dimensions/anchors, reference counts
# thinned to the same expected shared-panel depth as the already frozen validation.
md<-as.data.frame(fread('inputs/reference_labels.csv'));g<-fread('inputs/reference_genes.csv')$gene;rc<-as(readMM('inputs/reference.mtx'),'CsparseMatrix');dimnames(rc)<-list(g,md$barcode)
set.seed(cfg$seed+1L);pp<-pmin(1,cfg$query_target_UMI/pmax(1,Matrix::colSums(rc)));rc@x<-as.numeric(rbinom(length(rc@x),round(rc@x),rep(pp,diff(rc@p))));rc<-drop0(rc);stopifnot(all(Matrix::colSums(rc)>0))
fwrite(data.frame(barcode=md$barcode,probability=pp,UMI=Matrix::colSums(rc)),'depthmatch_reference_UMI.csv')
bad<-readLines('inputs/excluded_dimension_features.txt');train<-!md$sample_batch%in%cfg$holdout_donors
fit<-function(m){o<-NormalizeData(CreateSeuratObject(m),scale.factor=10000,verbose=FALSE);o<-FindVariableFeatures(o,nfeatures=min(1000,nrow(o)-1),verbose=FALSE);hv<-head(setdiff(VariableFeatures(o),bad),cfg$nfeatures);VariableFeatures(o)<-hv;o<-ScaleData(o,verbose=FALSE);RunPCA(o,npcs=cfg$dims,seed.use=cfg$seed,verbose=FALSE)}
map<-function(ref,query,labs,name){set.seed(cfg$seed);a<-FindTransferAnchors(reference=ref,query=query,normalization.method='LogNormalize',reduction='pcaproject',reference.reduction='pca',features=VariableFeatures(ref),dims=1:cfg$dims,k.anchor=5,k.filter=NA,k.score=30,l2.norm=TRUE,nn.method='annoy',n.trees=50,verbose=TRUE);z<-TransferData(anchorset=a,refdata=labs,dims=1:cfg$dims,k.weight=50,sd.weight=1,verbose=TRUE);fwrite(data.frame(barcode=rownames(z),z),paste0('depthmatch_',name,'_predictions.csv'));saveRDS(a,paste0('depthmatch_',name,'_anchors.rds'));invisible(NULL)}
ref<-fit(rc[,train]);map(ref,readRDS('validation_query.rds'),md$label[train],'validation');rm(ref);gc()
ref<-fit(rc);map(ref,readRDS('spatial_query.rds'),md$label,'spatial');saveRDS(ref,'depthmatch_reference_model.rds')
write_json(list(pass=TRUE,reference_depth_expected=cfg$query_target_UMI,reference_cells=ncol(rc),reference_labels_changed=FALSE,query_changed=FALSE,regional_labels_read=FALSE,seed=cfg$seed+1L),'depthmatch_done.json',auto_unbox=TRUE,pretty=TRUE)
