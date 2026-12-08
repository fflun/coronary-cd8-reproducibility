args<-commandArgs(TRUE);setwd(args[1]);options(warn=1,mc.cores=1)
suppressPackageStartupMessages({library(Seurat);library(Matrix);library(data.table);library(jsonlite);library(digest)})
setDTthreads(2);future::plan('sequential');cfg<-fromJSON('plan.json');set.seed(cfg$seed)
root<-normalizePath('../../..',winslash='/');tab<-file.path(root,'results/tables/GSE253902_C2_CD127_20261208_v1')
stopifnot(fromJSON('r_preflight.json')$pass,fromJSON('prepared.json')$pass,fromJSON('inputs/export_done.json')$pass,!file.exists('mapping_done.json'))
er<-fromJSON('inputs/export_done.json');stopifnot(digest(file='inputs/reference_counts.rds',algo='sha256')==er$counts_sha256)
genes<-fread('inputs/shared_genes.csv')$gene;m<-readRDS('inputs/reference_counts.rds')[genes,,drop=FALSE];md<-as.data.frame(fread('inputs/reference_metadata.csv'))
stopifnot(identical(colnames(m),md$barcode),ncol(m)==45820)
f<-read.csv(gzfile(file.path(root,'results/tables/LUO_DISCOVERY_REFINEMENT_v1/M1_pure_cells_6state_DPT_and_FACS.csv.gz')))
stopifnot(nrow(f)==15973,all(f$barcode%in%md$barcode),!anyDuplicated(f$barcode))
md$label<-md$original_T_subtype;md$label[is.na(md$label)|md$label=='']<-'NK'
md$label[grepl('^CD8_',md$label)]<-'CD8_like_outside_pure_reference'
idx<-match(md$barcode,f$barcode);md$pure_cd8<-!is.na(idx)
z<-f$refined_6state[idx];lab<-ifelse(grepl('^C2[ab]',z),'C2',ifelse(grepl('^GZMK',z),'GZMK',ifelse(grepl('^PRF1',z),'Cytotoxic',ifelse(grepl('^ISG',z),'ISG','Proliferating'))))
md$label[md$pure_cd8]<-lab[md$pure_cd8]
stopifnot(sum(md$label=='C2')==2153,sum(md$label=='GZMK')==12956)
fwrite(md,'inputs/reference_labels.csv');fwrite(as.data.frame(table(md$sample_batch,md$label)),file.path(tab,'T04_reference_cells_by_sample_state.csv'))
q<-readRDS('inputs/query_counts.rds');qm<-as.data.frame(fread('inputs/query_blind_metadata.csv'));stopifnot(identical(rownames(m),rownames(q)),identical(colnames(q),qm$cell_key))
fit<-function(x){o<-NormalizeData(CreateSeuratObject(x,min.cells=0,min.features=0),scale.factor=cfg$scale_factor,verbose=FALSE);o<-FindVariableFeatures(o,selection.method='vst',nfeatures=cfg$nfeatures,verbose=FALSE);o<-ScaleData(o,features=VariableFeatures(o),verbose=FALSE);RunPCA(o,npcs=cfg$dims,features=VariableFeatures(o),seed.use=cfg$seed,verbose=FALSE)}
map<-function(ref,x,labs,prefix){
 set.seed(cfg$seed);qry<-NormalizeData(CreateSeuratObject(x,min.cells=0,min.features=0),scale.factor=cfg$scale_factor,verbose=FALSE)
 a<-FindTransferAnchors(reference=ref,query=qry,normalization.method='LogNormalize',reduction='pcaproject',reference.reduction='pca',features=VariableFeatures(ref),dims=1:cfg$dims,k.anchor=cfg$k_anchor,k.filter=NA,k.score=cfg$k_score,l2.norm=TRUE,nn.method='annoy',n.trees=cfg$n_trees,verbose=TRUE)
 z<-TransferData(anchorset=a,refdata=labs,dims=1:cfg$dims,k.weight=cfg$k_weight,sd.weight=1,verbose=TRUE)
 stopifnot(nrow(z)==ncol(x),identical(rownames(z),colnames(x)));fwrite(data.frame(cell_key=rownames(z),z,check.names=FALSE),paste0(prefix,'_predictions.csv'))
 saveRDS(a,paste0(prefix,'_anchors.rds'));z
}
if(!file.exists('validation_done.json')){
 train<-!md$sample_batch%in%cfg$holdout_donors;test<-which(!train)
 test<-sort(unlist(lapply(split(test,paste(md$sample_batch[test],md$label[test])),function(ix)ix[sample.int(length(ix),min(length(ix),cfg$holdout_max_cells_per_label_per_donor))]),use.names=FALSE))
 stopifnot(all(!train[test]));ref<-fit(m[,train]);v<-map(ref,m[,test,drop=FALSE],md$label[train],'validation');fwrite(data.frame(cell_key=md$barcode[test],patient=md$sample_batch[test],true_label=md$label[test],pure_cd8=md$pure_cd8[test]),'validation_truth.csv')
 write_json(list(pass=TRUE,n=length(test),training_donors=length(unique(md$sample_batch[train])),holdout_donors=cfg$holdout_donors),'validation_done.json',auto_unbox=TRUE,pretty=TRUE);rm(ref,v);gc()
}
cat('FULL TNK MAPPING\n');ref<-fit(m);fwrite(data.frame(gene=VariableFeatures(ref)),'selected_features.csv');pred<-map(ref,q,md$label,'query')
saveRDS(ref,'reference_model.rds');rm(ref);gc()
write_json(list(pass=TRUE,reference_cells=ncol(m),reference_C2=sum(md$label=='C2'),query_cells=ncol(q),shared_genes=nrow(m),actual_ADT_read_for_mapping=FALSE,symptoms_read_for_mapping=FALSE,method='published Seurat PCA anchor label transfer; no cluster or UMAP optimization'),'mapping_done.json',auto_unbox=TRUE,pretty=TRUE)
capture.output(sessionInfo(),file='mapping_sessionInfo.txt');cat('MAPPING COMPLETE\n')
