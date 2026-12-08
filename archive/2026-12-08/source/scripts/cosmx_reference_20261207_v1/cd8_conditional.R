args<-commandArgs(TRUE);setwd(args[1]);options(warn=1,mc.cores=1)
suppressPackageStartupMessages({library(Seurat);library(Matrix);library(jsonlite);library(data.table)})
setDTthreads(2);future::plan('sequential');cfg<-fromJSON('mapping_config.json')
stopifnot(fromJSON('depthmatch_done.json')$pass,!file.exists('conditional_done.json'))
# Conditional CD8-state mapping: eligible queries remain the old strict CD8
# population; full-T/NK predictions are retained as competing lineage evidence.
# This estimates C2 state GIVEN CD8 identity and cannot prove CD8 lineage itself.
md<-as.data.frame(fread('inputs/reference_labels.csv'));g<-fread('inputs/reference_genes.csv')$gene
full<-readRDS('depthmatch_reference_model.rds');m<-GetAssayData(full,layer='counts');stopifnot(identical(colnames(m),md$barcode));keep<-md$pure_cd8==TRUE;md<-md[keep,];m<-m[,keep]
bad<-readLines('inputs/excluded_dimension_features.txt');train<-!md$sample_batch%in%cfg$holdout_donors
fit<-function(m){o<-NormalizeData(CreateSeuratObject(m),verbose=FALSE);o<-FindVariableFeatures(o,nfeatures=min(1000,nrow(o)-1),verbose=FALSE);VariableFeatures(o)<-head(setdiff(VariableFeatures(o),bad),cfg$nfeatures);o<-ScaleData(o,verbose=FALSE);RunPCA(o,npcs=cfg$dims,seed.use=cfg$seed,verbose=FALSE)}
map<-function(ref,query,labs,name){set.seed(cfg$seed);a<-FindTransferAnchors(reference=ref,query=query,normalization.method='LogNormalize',reduction='pcaproject',reference.reduction='pca',features=VariableFeatures(ref),dims=1:cfg$dims,k.anchor=5,k.filter=NA,k.score=30,l2.norm=TRUE,nn.method='annoy',n.trees=50,verbose=TRUE);z<-TransferData(anchorset=a,refdata=labs,dims=1:cfg$dims,k.weight=50,sd.weight=1,verbose=TRUE);fwrite(data.frame(barcode=rownames(z),z),paste0('conditional_',name,'_predictions.csv'));saveRDS(a,paste0('conditional_',name,'_anchors.rds'))}
qv<-readRDS('validation_query.rds');ref<-fit(m[,train]);map(ref,qv,md$label[train],'validation');rm(ref);gc()
ref<-fit(m);map(ref,readRDS('spatial_query.rds'),md$label,'spatial');saveRDS(ref,'conditional_reference_model.rds')
write_json(list(pass=TRUE,reference_cells=ncol(m),reference_C2=sum(md$label=='C2'),purpose='CD8 state conditional on frozen CD8 entry; not standalone T-lineage classifier',reference_depth_expected=cfg$query_target_UMI,regional_labels_read=FALSE),'conditional_done.json',auto_unbox=TRUE,pretty=TRUE)
