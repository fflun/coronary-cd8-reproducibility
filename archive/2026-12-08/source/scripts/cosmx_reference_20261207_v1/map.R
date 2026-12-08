args<-commandArgs(TRUE);setwd(args[1]);options(warn=1,mc.cores=1)
suppressPackageStartupMessages({library(Seurat);library(Matrix);library(jsonlite);library(data.table)})
setDTthreads(2);future::plan('sequential');cfg<-fromJSON('mapping_config.json');set.seed(cfg$seed)
stopifnot(fromJSON('local_preflight.json')$pass,fromJSON('gzip_io_preflight.json')$pass,fromJSON('inputs/preflight.json')$pass,!file.exists('mapping_done.json'))
md<-as.data.frame(fread('inputs/reference_labels.csv'));g<-fread('inputs/reference_genes.csv')$gene
rc<-as(readMM('inputs/reference.mtx'),'dgCMatrix');dimnames(rc)<-list(g,md$barcode)
qdf<-read.csv(gzfile('inputs/query_counts.csv.gz'),check.names=FALSE);qc<-Matrix(t(as.matrix(qdf[,-1])),sparse=TRUE);colnames(qc)<-qdf[,1];rm(qdf);gc()
qm<-as.data.frame(fread('inputs/query_blind_metadata.csv'));stopifnot(identical(colnames(qc),qm$cell_key),identical(rownames(qc),g))
bad<-readLines('inputs/excluded_dimension_features.txt')
fitref<-function(m){
 o<-NormalizeData(CreateSeuratObject(m,min.cells=0,min.features=0),scale.factor=cfg$scale_factor,verbose=FALSE)
 o<-FindVariableFeatures(o,selection.method='vst',nfeatures=min(nrow(o)-1,1000),verbose=FALSE)
 hv<-setdiff(VariableFeatures(o),bad);hv<-head(hv,cfg$nfeatures);VariableFeatures(o)<-hv
 o<-ScaleData(o,features=hv,verbose=FALSE);o<-RunPCA(o,features=hv,npcs=cfg$dims,seed.use=cfg$seed,approx=TRUE,verbose=FALSE);o
}
mapquery<-function(ref,m,labs,prefix){
 set.seed(cfg$seed);q<-NormalizeData(CreateSeuratObject(m,min.cells=0,min.features=0),scale.factor=cfg$scale_factor,verbose=FALSE)
 a<-FindTransferAnchors(reference=ref,query=q,normalization.method='LogNormalize',reduction='pcaproject',reference.reduction='pca',features=VariableFeatures(ref),dims=1:cfg$dims,k.anchor=5,k.filter=NA,k.score=30,l2.norm=TRUE,nn.method='annoy',n.trees=50,verbose=TRUE)
 z<-TransferData(anchorset=a,refdata=labs,dims=1:cfg$dims,k.weight=50,sd.weight=1,verbose=TRUE)
 stopifnot(nrow(z)==ncol(m),identical(rownames(z),colnames(m)),all(is.finite(z$prediction.score.max)))
 fwrite(data.frame(barcode=rownames(z),z),paste0(prefix,'_predictions.csv'))
 saveRDS(a,paste0(prefix,'_anchors.rds'));saveRDS(q,paste0(prefix,'_query.rds'));z
}
cat('START DONOR HELDOUT PANEL-MATCHED VALIDATION\n')
train<-!md$sample_batch%in%cfg$holdout_donors;test<-which(!train)
test<-unlist(lapply(split(test,paste(md$sample_batch[test],md$label[test])),function(ix)ix[sample.int(length(ix),min(length(ix),cfg$holdout_max_cells_per_label_per_donor))]),use.names=FALSE);test<-sort(test);stopifnot(!anyDuplicated(test),all(!train[test]))
vcounts<-rc[,test,drop=FALSE];p<-pmin(1,cfg$query_target_UMI/pmax(1,Matrix::colSums(vcounts)));vcounts@x<-as.numeric(rbinom(length(vcounts@x),round(vcounts@x),rep(p,diff(vcounts@p))));vcounts<-drop0(vcounts)
ok<-Matrix::colSums(vcounts)>0;fwrite(data.frame(barcode=md$barcode[test],sample_batch=md$sample_batch[test],true_label=md$label[test],thinning_probability=p,UMI=Matrix::colSums(vcounts),eligible=ok),'validation_truth.csv')
refv<-fitref(rc[,train,drop=FALSE]);vz<-mapquery(refv,vcounts[,ok,drop=FALSE],md$label[train],'validation');rm(refv,vz,vcounts);gc()
cat('START FULL REFERENCE SPATIAL TRANSFER\n')
ref<-fitref(rc);fwrite(data.frame(gene=VariableFeatures(ref)),'selected_features.csv');z<-mapquery(ref,qc,md$label,'spatial')
saveRDS(ref,'reference_panel_model.rds');write_json(list(pass=TRUE,method='Seurat PCA projection anchors',query_cells=ncol(qc),reference_cells=ncol(rc),features=length(VariableFeatures(ref)),dims=cfg$dims,C2_reference=sum(md$label=='C2'),regional_labels_read=FALSE),'mapping_done.json',auto_unbox=TRUE,pretty=TRUE)
capture.output(sessionInfo(),file='mapping_sessionInfo.txt');cat('MAPPING COMPLETE\n')
