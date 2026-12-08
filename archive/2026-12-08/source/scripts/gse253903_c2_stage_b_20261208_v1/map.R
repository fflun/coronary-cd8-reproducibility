args<-commandArgs(TRUE);setwd(args[1]);options(warn=1,mc.cores=1)
suppressPackageStartupMessages({library(Seurat);library(Matrix);library(data.table);library(jsonlite);library(digest)})
setDTthreads(2);future::plan('sequential');cfg<-fromJSON('plan.json');set.seed(cfg$seed)
root<-'../../..';old<-file.path(root,'results/GSE253902_C2_CD127_20261208_v1/run01')
stopifnot(fromJSON('r_preflight.json')$pass,fromJSON('prepared.json')$pass_)
genes<-fread('inputs/shared_genes.csv')$gene;qm<-as.data.frame(fread('inputs/query_blind_metadata.csv'))
stopifnot(!any(grepl('symptom|disease|group',names(qm),ignore.case=TRUE)))
con<-gzfile('inputs/query_common.mtx.gz','rt');q<-as(readMM(con),'CsparseMatrix');close(con)
rownames(q)<-genes;colnames(q)<-qm$cell_key;saveRDS(q,'inputs/query_counts.rds')
mdall<-as.data.frame(fread('inputs/reference_labels.csv'));stopifnot(nrow(mdall)==45820,sum(mdall$label=='C2')==2153,sum(mdall$pure_cd8)==15973)
er<-fromJSON('inputs/export_done.json');p<-file.path(old,'inputs/reference_counts.rds');stopifnot(digest(file=p,algo='sha256')==er$counts_sha256,er$genes==13777)
fit<-function(x){o<-NormalizeData(CreateSeuratObject(x,min.cells=0,min.features=0),scale.factor=cfg$scale_factor,verbose=FALSE);o<-FindVariableFeatures(o,selection.method='vst',nfeatures=cfg$nfeatures,verbose=FALSE);o<-ScaleData(o,features=VariableFeatures(o),verbose=FALSE);RunPCA(o,npcs=cfg$dims,features=VariableFeatures(o),seed.use=cfg$seed,verbose=FALSE)}
map<-function(ref,x,labs,prefix){
 set.seed(cfg$seed);qry<-NormalizeData(CreateSeuratObject(x,min.cells=0,min.features=0),scale.factor=cfg$scale_factor,verbose=FALSE)
 a<-FindTransferAnchors(reference=ref,query=qry,normalization.method='LogNormalize',reduction='pcaproject',reference.reduction='pca',features=VariableFeatures(ref),dims=1:cfg$dims,k.anchor=cfg$k_anchor,k.filter=NA,k.score=cfg$k_score,l2.norm=TRUE,nn.method='annoy',n.trees=cfg$n_trees,verbose=TRUE)
 z<-TransferData(anchorset=a,refdata=labs,dims=1:cfg$dims,k.weight=cfg$k_weight,sd.weight=1,verbose=TRUE)
 stopifnot(nrow(z)==ncol(x),identical(rownames(z),colnames(x)));fwrite(data.frame(cell_key=rownames(z),z,check.names=FALSE),paste0(prefix,'_predictions.csv'));saveRDS(a,paste0(prefix,'_anchors.rds'));z
}
for(branch in c('full_TNK','conditional_CD8')){
 dir.create(branch,showWarnings=FALSE);done<-file.path(branch,'mapping_done.json');if(file.exists(done))next
 cat('START',branch,format(Sys.time()),'\n');md<-mdall;if(branch=='conditional_CD8')md<-md[md$pure_cd8%in%TRUE,]
 # One large reference in memory; branches run sequentially.
 m<-readRDS(p)[genes,md$barcode,drop=FALSE];stopifnot(identical(colnames(m),md$barcode),identical(rownames(m),rownames(q)))
 vt<-as.data.frame(fread(paste0('inputs/previous_',if(branch=='full_TNK')'full_' else 'conditional_','validation_truth.csv')))
 test<-match(vt$cell_key,md$barcode);train<-!md$sample_batch%in%cfg$holdout_donors;stopifnot(!anyNA(test),all(!train[test]),identical(md$label[test],vt$true_label))
 if(!file.exists(file.path(branch,'validation_done.json'))){
  ref<-fit(m[,train,drop=FALSE]);v<-map(ref,m[,test,drop=FALSE],md$label[train],file.path(branch,'validation'));fwrite(vt,file.path(branch,'validation_truth.csv'))
  write_json(list(pass=TRUE,n=length(test),holdout_donors=cfg$holdout_donors,shared_genes=length(genes),same_previous_queries=TRUE),file.path(branch,'validation_done.json'),auto_unbox=TRUE,pretty=TRUE);rm(ref,v);gc()
 }
 ref<-fit(m);fwrite(data.frame(gene=VariableFeatures(ref)),file.path(branch,'selected_features.csv'));z<-map(ref,q,md$label,file.path(branch,'query'))
 write_json(list(pass=TRUE,time=format(Sys.time()),reference_cells=ncol(m),reference_C2=sum(md$label=='C2'),query_cells=ncol(q),shared_genes=nrow(m),symptom_labels_loaded=FALSE,method='Seurat PCA anchor transfer; same frozen parameters; no target-gene gating'),done,auto_unbox=TRUE,pretty=TRUE)
 rm(ref,z,m,md);gc();cat('DONE',branch,format(Sys.time()),'\n')
}
capture.output(sessionInfo(),file='mapping_sessionInfo.txt');write_json(list(pass=TRUE,stage_C_started=FALSE),'mapping_done.json',auto_unbox=TRUE);cat('BOTH MAPPINGS COMPLETE\n')
