from pathlib import Path
import sys,json,subprocess,resource,time,os
root=Path(sys.argv[1]);out=Path(__file__).resolve().parent;scope=out.name
assert scope in ['context','cd8']
assert json.loads((root.parent/'R2/preflight/COMPLETE.json').read_text())['status']=='ENVIRONMENT_SYNTHETIC_PASS'
assert json.loads((root/'merge_v3/COMPLETE.json').read_text())['status']=='FIVE_PAIR_COUNTS_MERGE_PASS'
rcode=r'''args<-commandArgs(TRUE);root<-args[1];scope<-args[2]
suppressPackageStartupMessages({library(Seurat);library(Matrix);library(jsonlite);library(digest);library(ggplot2)})
future::plan('sequential');set.seed(20261019)
cfg<-fromJSON(file.path(root,'inputs/CONFIG.json'));stopifnot(!cfg$Harmony,cfg$no_DoubletFinder,cfg$no_edgeR,cfg$no_GSEA)
wt<-function(x,n){if(grepl('gz$',n)){con<-gzfile(n,'wt');write.csv(x,con,row.names=FALSE,na='NA');close(con)}else write.csv(x,n,row.names=FALSE,na='NA')}
msg<-function(x){cat(format(Sys.time(),tz='UTC'),scope,x,'\n');flush.console()}
msg('LOAD_EXPORTED_COUNTS');m<-as(readMM(file.path(root,'merge_v3/counts.mtx')),'dgCMatrix');genes<-readLines(file.path(root,'merge_v3/genes.txt'));md<-read.csv(file.path(root,'merge_v3/cells.csv'),stringsAsFactors=FALSE,check.names=FALSE)
rownames(m)<-genes;colnames(m)<-md$original_barcode;rownames(md)<-md$original_barcode;stopifnot(nrow(m)==23853,ncol(m)==21991,genes[1]=='FO538757.2')
if(scope=='cd8'){keep<-md$cell_type_level2=='CD8 T cell';m<-m[,keep,drop=FALSE];md<-md[keep,,drop=FALSE];stopifnot(ncol(m)==9380)}
metaQA<-read.csv(file.path(root,'merge_v3/cell_counts_QA.csv'));stopifnot(all(colSums(m)==metaQA$full_UMI[match(md$original_column_1based,metaQA$original_column_1based)]))
x<-CreateSeuratObject(m,meta.data=md,min.cells=0,min.features=0);rm(m);gc();x<-NormalizeData(x,normalization.method='LogNormalize',scale.factor=10000,verbose=FALSE)
x$percent_mt<-PercentageFeatureSet(x,pattern='^MT-');x$percent_ribo<-PercentageFeatureSet(x,pattern='^RP[SL]')
programs<-list(T=c('CD3D','CD3E','CD3G','TRAC','TRBC1','TRBC2'),CD8_CD4=c('CD8A','CD8B','CD4'),gamma=c('TRDC','TRGC1','TRGC2','TRDV1','TRDV2','TRDV3','TRGV9'),MAIT_context=c('SLC4A10','KLRB1','TRAV1-2','ZBTB16'),NK=c('KLRD1','KLRC1','KLRF1','FCGR3A','XCL1','XCL2','NCAM1','FCER1G','TYROBP'),myeloid=c('LST1','LYZ','S100A8','S100A9','CSF1R'),B=c('MS4A1','CD79A','CD79B'),stromal=c('COL1A1','COL1A2','DCN','LUM'),endothelial=c('VWF','PECAM1','EMCN','KDR'),regulatory=c('FOXP3','IL2RA','CTLA4'),naive_Tcm=c('TCF7','LEF1','CCR7','SELL','IL7R','LTB','MAL','BCL2'),memory_GZMK=c('GZMK','IL7R','LTB','CD27','CD28','CCL5'),cytotoxic=c('CCL5','NKG7','PRF1','GZMB','GZMH','CTSW','GNLY','FGFBP2','CX3CR1','KLRG1'),stress=c('FOS','JUN','JUNB','DUSP1'),cycling=c('MKI67','TOP2A','STMN1','TYMS'),RBC=c('HBA1','HBA2','HBB'))
panel<-unique(unlist(programs));present<-intersect(panel,rownames(x));wt(data.frame(gene=panel,present=panel%in%rownames(x)),'marker_availability.csv');wt(do.call(rbind,lapply(names(programs),function(p)data.frame(panel=p,gene=programs[[p]]))),'marker_panel.csv')
msg('HVG_PCA_SNN');hvg<-if(scope=='context')3000L else 2500L
x<-FindVariableFeatures(x,selection.method='vst',nfeatures=hvg,verbose=FALSE);x<-ScaleData(x,features=VariableFeatures(x),scale.max=10,verbose=FALSE);x<-RunPCA(x,features=VariableFeatures(x),npcs=30,seed.use=20261019,verbose=FALSE)
x<-FindNeighbors(x,reduction='pca',dims=1:30,k.param=20,nn.method='annoy',annoy.metric='euclidean',n.trees=50,l2.norm=FALSE,compute.SNN=TRUE,prune.SNN=1/15,graph.name=c('r2_nn','r2_snn'),verbose=FALSE)
stopifnot(all(Matrix::rowSums(x[['r2_nn']])==20),isSymmetric(x[['r2_snn']]))
resolutions<-if(scope=='cd8')c(.4,.2,.6)else .4
for(r in resolutions){tmp<-FindClusters(x,graph.name='r2_snn',resolution=r,algorithm=1,modularity.fxn=1,n.start=10,n.iter=10,random.seed=20261019,group.singletons=TRUE,verbose=FALSE);x[[paste0('cluster_res',r)]]<-as.character(Idents(tmp));rm(tmp)}
Idents(x)<-x$cluster_res0.4
x<-RunUMAP(x,reduction='pca',dims=1:30,umap.method='uwot',metric='cosine',n.neighbors=30,min.dist=.3,seed.use=20261019,verbose=FALSE)
msg('SUMMARIES');cc<-LayerData(x,assay='RNA',layer='counts');dd<-LayerData(x,assay='RNA',layer='data');cl<-as.character(Idents(x));clusters<-as.character(sort(as.integer(unique(cl))))
pc<-t(as.matrix(cc[present,,drop=FALSE]));pd<-t(as.matrix(dd[present,,drop=FALSE]));meta<-x[[]];meta$cell_key<-rownames(meta);meta$cluster<-cl;meta$UMAP1<-Embeddings(x,'umap')[,1];meta$UMAP2<-Embeddings(x,'umap')[,2]
for(p in c('T','gamma','MAIT_context','NK','myeloid','regulatory'))meta[[paste0('n_detected_',p)]]<-rowSums(pc[,intersect(programs[[p]],present),drop=FALSE]>0)
meta$annotation_status<-'EVIDENCE_ONLY_AWAITING_REVIEW';wt(meta,'cell_metadata.csv.gz');wt(data.frame(cell_key=rownames(pc),pc,check.names=FALSE),'marker_counts.csv.gz');wt(data.frame(cell_key=rownames(pd),pd,check.names=FALSE),'marker_logdata.csv.gz')
summ<-function(ii,k,patient){data.frame(cluster=k,patient=patient,gene=present,n=length(ii),pct_detected=100*colMeans(pc[ii,,drop=FALSE]>0),mean_log1p_CP10K=colMeans(pd[ii,,drop=FALSE]))}
wt(do.call(rbind,lapply(clusters,function(k)summ(which(cl==k),k,'ALL'))),'canonical_by_cluster.csv')
cp<-do.call(rbind,lapply(clusters,function(k)do.call(rbind,lapply(sort(unique(meta$patient)),function(p){ii<-which(cl==k & meta$patient==p);if(length(ii))summ(ii,k,p)else NULL}))));wt(cp,'canonical_by_cluster_patient.csv.gz')
# Two independent workers only for sparse descriptive cluster summaries; no statistical DE.
top<-parallel::mclapply(clusters,function(k){ii<-which(cl==k);oo<-which(cl!=k);pct<-rowMeans(cc[,ii,drop=FALSE]>0);av<-rowMeans(dd[,ii,drop=FALSE]);rv<-rowMeans(dd[,oo,drop=FALSE]);delta<-av-rv;j<-which(pct>=.1 & delta>0);j<-head(j[order(-delta[j],rownames(dd)[j],method='radix')],50);data.frame(cluster=k,gene=rownames(dd)[j],n=length(ii),pct=100*pct[j],mean_logdata=av[j],rest_mean=rv[j],delta_mean=delta[j],rank=seq_along(j))},mc.cores=2L,mc.set.seed=FALSE)
wt(do.call(rbind,top),'top50_descriptive_markers.csv')
wt(as.data.frame(table(cluster=cl,patient=meta$patient)),'cluster_patient_counts.csv');wt(as.data.frame(table(cluster=cl,atlas_level2=meta$cell_type_level2)),'cluster_atlas_labels.csv');wt(as.data.frame(table(cluster=cl,assay=meta$assay)),'cluster_chemistry.csv')
depth<-do.call(rbind,lapply(clusters,function(k){ii<-which(cl==k);tt<-table(meta$patient[ii]);data.frame(cluster=k,n=length(ii),n_patients=length(tt),max_patient=names(tt)[which.max(tt)],max_patient_fraction=max(tt)/sum(tt),median_UMI=median(meta$nCount_RNA[ii]),median_features=median(meta$nFeature_RNA[ii]),median_percent_mt=median(meta$percent_mt[ii]),gamma2_codetection=sum(meta$n_detected_gamma[ii]>=2),MAIT2_codetection=sum(meta$n_detected_MAIT_context[ii]>=2),mixed_T_myeloid2=sum(meta$n_detected_T[ii]>=2 & meta$n_detected_myeloid[ii]>=2),advisory_only='Codetection and depth are review flags, not cell exclusion rules')}));wt(depth,'cluster_depth_lineage_flags.csv')
if(scope=='cd8')for(r in c(.2,.6))wt(as.data.frame(table(main=cl,sensitivity=x[[paste0('cluster_res',r)]][,1])),paste0('resolution_0.4_vs_',r,'.csv'))
wt(data.frame(gene=VariableFeatures(x),rank=seq_along(VariableFeatures(x))),'HVG.csv');wt(data.frame(PC=1:30,sd=Stdev(x,'pca')),'PCA_variance.csv')
for(v in c('cluster','patient','cell_type_level2','assay')){p<-ggplot(meta,aes(x=UMAP1,y=UMAP2,color=.data[[v]]))+geom_point(size=.18,alpha=.65)+theme_classic()+labs(title=paste('GSE196943',scope,v),subtitle='Five-pair corrected counts; PCA30, SNN k20; fixed res0.4; no Harmony',caption='Published exact members; one point=cell; no disease/IFN inference')+guides(color=guide_legend(override.aes=list(size=2,alpha=1)));ggsave(paste0('UMAP_',v,'.png'),p,width=9,height=6,dpi=180);ggsave(paste0('UMAP_',v,'.pdf'),p,width=9,height=6)}
panelplot<-read.csv('canonical_by_cluster.csv');selected<-unique(c(programs$T,programs$CD8_CD4,programs$gamma[1:3],programs$MAIT_context,programs$naive_Tcm,programs$cytotoxic,programs$myeloid[1:2]));pp<-panelplot[panelplot$gene%in%selected,];pp$gene<-factor(pp$gene,levels=selected);pp$cluster<-factor(pp$cluster,levels=clusters)
p<-ggplot(pp,aes(gene,cluster,size=pct_detected,color=mean_log1p_CP10K))+geom_point()+scale_color_viridis_c()+theme_bw()+theme(axis.text.x=element_text(angle=70,hjust=1,size=8))+labs(title=paste('GSE196943',scope,'multi-marker evidence'),x=NULL,y='Cluster',caption='Dot size=count>0 fraction; color=mean log1p(CP10K); descriptive, not identity threshold')
ggsave('marker_dotplot.png',p,width=15,height=max(5,length(clusters)*.27),dpi=180);ggsave('marker_dotplot.pdf',p,width=15,height=max(5,length(clusters)*.27))
saveRDS(x,'working_annotation.rds');writeLines(capture.output(sessionInfo()),'sessionInfo.txt')
write_json(list(status='ANNOTATION_EVIDENCE_COMPLETE',scope=scope,cells=ncol(x),genes=nrow(x),clusters=as.list(table(cl)),RDS_sha256=digest(file='working_annotation.rds',algo='sha256'),normalization='FULL_GENE_LOG1P_CP10K',Harmony=FALSE,annotation_assigned=FALSE,AB_starts=0,edgeR_starts=0,GSEA_starts=0), 'COMPLETE.json',auto_unbox=TRUE,pretty=TRUE)
msg('COMPLETE')
'''
(out/'analysis.R').write_text(rcode)
def cap():resource.setrlimit(resource.RLIMIT_AS,(8*1024**3,8*1024**3))
start=time.time()
with (out/'R.stdout').open('w') as o,(out/'R.stderr').open('w') as e:
 p=subprocess.Popen(['/usr/local/bin/Rscript',str(out/'analysis.R'),str(root),scope],stdout=o,stderr=e,preexec_fn=cap)
 (out/'R_pid.json').write_text(json.dumps(dict(pid=p.pid)))
 rc=p.wait()
(out/'RESOURCE_EXIT.json').write_text(json.dumps(dict(exit=rc,elapsed=time.time()-start,peak_child_RSS_KiB=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,per_process_address_limit_GiB=8,scope=scope),indent=2));sys.exit(rc)
