args <- commandArgs(TRUE); phase <- args[1]
root <- '.'; run <- file.path(root,'results/COSMX_C2_LUO_20261205_v1/run01'); tab <- file.path(root,'results/tables/COSMX_C2_LUO_20261205_v1')
options(warn=1,mc.cores=1);Sys.setenv(OMP_NUM_THREADS=2,OPENBLAS_NUM_THREADS=2,MKL_NUM_THREADS=2)
suppressPackageStartupMessages({library(Seurat);library(Matrix);library(jsonlite);library(data.table)})
future::plan('sequential');data.table::setDTthreads(2)
seed <- 20260827L
jout <- function(x,f)write_json(x,file.path(run,f),pretty=TRUE,auto_unbox=TRUE,digits=NA,na='null')
csv <- function(x,f)write.csv(x,file.path(tab,f),row.names=FALSE,na='NA')
fit <- function(counts,pcs=30L,res=.6,omit_core=FALSE,umap=FALSE){
 set.seed(seed);o<-CreateSeuratObject(counts=as(counts,'dgCMatrix'),min.cells=0,min.features=0)
 o<-NormalizeData(o,normalization.method='LogNormalize',scale.factor=10000,verbose=FALSE)
 nvar<-sum(Matrix::rowSums(counts>0)>0)
 o<-FindVariableFeatures(o,selection.method='vst',nfeatures=min(2000L,nvar),loess.span=.3,clip.max='auto',verbose=FALSE)
 hv<-VariableFeatures(o);if(omit_core)hv<-setdiff(hv,c('TCF7','CCR7','SELL','CD44'))
 # All-zero/constant features are removed by Seurat, with recorded actual list.
 o<-ScaleData(o,features=hv,scale.max=10,do.center=TRUE,do.scale=TRUE,vars.to.regress=NULL,verbose=FALSE)
 npcs<-min(pcs,ncol(o)-2L,length(hv)-2L)
 o<-RunPCA(o,features=hv,npcs=npcs,seed.use=seed,weight.by.var=TRUE,approx=TRUE,verbose=FALSE)
 o<-FindNeighbors(o,reduction='pca',dims=seq_len(npcs),k.param=min(20L,ncol(o)-1L),nn.method='annoy',n.trees=50,annoy.metric='euclidean',prune.SNN=1/15,l2.norm=FALSE,graph.name=c('c2_nn','c2_snn'),verbose=FALSE)
 o<-FindClusters(o,graph.name='c2_snn',resolution=res,algorithm=1,modularity.fxn=1,n.start=10,n.iter=10,random.seed=seed,group.singletons=TRUE,verbose=FALSE)
 if(umap)o<-RunUMAP(o,reduction='pca',dims=seq_len(npcs),umap.method='uwot',n.neighbors=min(30L,ncol(o)-1L),metric='cosine',min.dist=.3,spread=1,n.epochs=500,seed.use=seed,verbose=FALSE)
 o
}
if(phase=='preflight'){
 set.seed(seed);m<-matrix(rpois(1000*240,.2),1000,240,dimnames=list(paste0('SYN',1:1000),paste0('CELL',1:240)))
 for(i in 1:3)m[((i-1)*40+1):(i*40),((i-1)*80+1):(i*80)]<-m[((i-1)*40+1):(i*40),((i-1)*80+1):(i*80)]+4
 o<-fit(Matrix(m,sparse=TRUE),umap=TRUE)
 stopifnot(ncol(o)==240,ncol(Embeddings(o,'pca'))==30,all(is.finite(Embeddings(o,'umap'))),length(unique(Idents(o)))>=2)
 stopifnot(abs(GetAssayData(o,layer='data')[1,1]-log1p(m[1,1]/sum(m[,1])*10000))<1e-8)
 p<-fisher.test(matrix(c(1,9,11,3),nrow=2,byrow=TRUE))$p.value;stopifnot(abs(p-.0027594561852200836)<1e-12)
 mk<-FindAllMarkers(o,only.pos=TRUE,min.pct=.1,logfc.threshold=.25,test.use='wilcox',random.seed=seed,verbose=FALSE)
 stopifnot(nrow(mk)>0)
 saveRDS(o,file.path(run,'synthetic_chain.rds'));stopifnot(ncol(readRDS(file.path(run,'synthetic_chain.rds')))==240)
 vers<-sapply(c('Seurat','SeuratObject','Matrix','RANN','uwot','jsonlite','data.table'),function(x)as.character(packageVersion(x)))
 capture.output(sessionInfo(),file=file.path(run,'r_sessionInfo.txt'))
 jout(list(pass=TRUE,real_data_read=FALSE,R=R.version.string,packages=as.list(vers),checks=c('Normalize','HVG','Scale','PCA','SNN','Louvain','UMAP','markers','exact_Fisher','RDS')),'r_preflight.json');cat('PREFLIGHT PASS\n');quit(status=0)
}
stopifnot(isTRUE(fromJSON(file.path(run,'r_preflight.json'))$pass),file.exists(file.path(run,'prepared.json')))
if(phase!='cluster')stop('unknown phase')
stopifnot(!file.exists(file.path(run,'cluster_complete.json')))
read_gz<-function(p)read.csv(gzfile(p),check.names=FALSE,stringsAsFactors=FALSE)
name<-'Severe_S496626';d<-read_gz(file.path(run,'inputs',paste0(name,'_T_context_counts.csv.gz')));md<-read.csv(file.path(run,'inputs',paste0(name,'_blind_metadata.csv')),stringsAsFactors=FALSE)
stopifnot(identical(d$cell_key,md$cell_key));cts<-t(as.matrix(d[,-1]));colnames(cts)<-d$cell_key;storage.mode(cts)<-'double';rm(d)
genes<-c('TCF7','CCR7','SELL','CD44','IL7R','LEF1','CD3D','CD3E','CD3G','CD8A','CD8B','CD4','NKG7','GZMK','CCL5','GZMB','PRF1','GNLY','GZMH','KLRD1','KLRB1','SLC4A10','ZBTB16','TRDC','MS4A1','CD79A','CD19','LYZ','CD68','SPP1','LST1','FCGR3A','ACTA2','COL1A1','PECAM1','CD69','FAS','MKI67','PDCD1','TOX','LAG3','HAVCR2','TIGIT','FOXP3','IL2RA')
csv(data.frame(gene=genes,present=genes%in%rownames(cts)),'T02_marker_panel_coverage.csv')
branches<-list(primary=list(pcs=30L,res=.6,entry='is_Strict_CD8',omit=FALSE),PC15=list(pcs=15L,res=.6,entry='is_Strict_CD8',omit=FALSE),res03=list(pcs=30L,res=.3,entry='is_Strict_CD8',omit=FALSE),res10=list(pcs=30L,res=1.,entry='is_Strict_CD8',omit=FALSE),omit4=list(pcs=30L,res=.6,entry='is_Strict_CD8',omit=TRUE),ultraclean=list(pcs=30L,res=.6,entry='is_UltraClean_CD8',omit=FALSE))
ledger<-list()
for(b in names(branches)){
 v<-branches[[b]];ix<-which(md[[v$entry]]==1);cat('BRANCH',b,'cells',length(ix),'\n');flush.console()
 o<-fit(Matrix(cts[,ix,drop=FALSE],sparse=TRUE),pcs=v$pcs,res=v$res,omit_core=v$omit,umap=b=='primary')
 cl<-as.character(Idents(o));raw<-GetAssayData(o,layer='counts');norm<-GetAssayData(o,layer='data');g<-intersect(genes,rownames(o))
 out<-data.frame(cell_key=colnames(o),cluster=cl,nCount=colSums(raw),nFeature=colSums(raw>0))
 if(b=='primary'){out<-cbind(out,Embeddings(o,'umap'));csv(data.frame(cell_key=colnames(o),Embeddings(o,'pca')),'T03_primary_PCA.csv')}
 csv(out,paste0('T03_',b,'_cell_clusters.csv'))
 sm<-do.call(rbind,lapply(sort(unique(cl)),function(k){z<-which(cl==k);data.frame(branch=b,cluster=k,n=length(z),gene=g,pct_detected=as.numeric(rowMeans(raw[g,z,drop=FALSE]>0)),mean_log1p=as.numeric(rowMeans(norm[g,z,drop=FALSE])),mean_CP10k=as.numeric(rowMeans(expm1(norm[g,z,drop=FALSE]))))}))
 csv(sm,paste0('T04_',b,'_marker_summary.csv'))
 mk<-FindAllMarkers(o,only.pos=TRUE,min.pct=.1,logfc.threshold=.25,test.use='wilcox',random.seed=seed,verbose=FALSE);csv(mk,paste0('T05_',b,'_all_cluster_markers.csv'))
 csv(data.frame(gene=rownames(Loadings(o,'pca'))),paste0('T06_',b,'_used_HVGs.csv'))
 ledger[[b]]<-list(cells=ncol(o),features=nrow(o),variable=length(VariableFeatures(o)),PCA_features=nrow(Loadings(o,'pca')),pcs=ncol(Embeddings(o,'pca')),clusters=as.list(table(cl)),resolution=v$res,omit_core=v$omit)
 saveRDS(o,file.path(run,paste0(b,'_cd8.rds')))
 rm(o);gc()
}
jout(list(pass=TRUE,branches=ledger,region_metadata_read=FALSE,parameters=fromJSON(file.path(run,'plan.json'))),'cluster_complete.json');cat('CLUSTER COMPLETE: identity review before regional testing\n')
