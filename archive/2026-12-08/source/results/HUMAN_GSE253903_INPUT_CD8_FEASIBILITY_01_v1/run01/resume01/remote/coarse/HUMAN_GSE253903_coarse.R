# Independent feasibility-only Seurat analysis. No coronary or mouse object read.
args <- commandArgs(trailingOnly=TRUE); root <- normalizePath(args[1]); out <- getwd()
Sys.setenv(OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,MKL_NUM_THREADS=1)
suppressPackageStartupMessages({library(Seurat);library(Matrix);library(jsonlite);library(ggplot2)})
set.seed(20260919)
stopifnot(fromJSON(file.path(root,'qc','receipt.json'))$status=='INPUT_QC_COMPLETE')
design <- read.csv(file.path(root,'prepare','sample_design.csv'),check.names=FALSE,stringsAsFactors=FALSE)
objs <- list();metadata <- list();featuremaps <- list()
for (gsm in design$gsm) {
 d <- file.path(root,'qc',gsm)
 m <- as(readMM(gzfile(file.path(d,'qc_counts.mtx.gz'))),'CsparseMatrix')
 f <- read.csv(file.path(d,'feature_mapping.csv'),stringsAsFactors=FALSE)
 cells <- readLines(file.path(d,'qc_cell_keys.txt'))
 stopifnot(nrow(m)==nrow(f),ncol(m)==length(cells),!anyDuplicated(cells))
 rownames(m)<-f$feature_id;colnames(m)<-cells
 md<-read.csv(file.path(d,'barcode_qc.csv'),check.names=FALSE,stringsAsFactors=FALSE,na.strings='NA');rownames(md)<-md$cell_key
 keep<-match(cells,md$cell_key);stopifnot(!anyNA(keep));md<-md[keep,,drop=FALSE]
 # pandas boolean strings may not auto-convert on all R versions.
 md$basic_qc_pass<-toupper(as.character(md$basic_qc_pass))=='TRUE'
 md$doublet_prediction<-ifelse(is.na(md$scrublet_predicted_doublet),NA,toupper(as.character(md$scrublet_predicted_doublet))=='TRUE')
 objs[[gsm]]<-CreateSeuratObject(m,project=gsm,meta.data=md,min.cells=0,min.features=0)
 metadata[[gsm]]<-md;featuremaps[[gsm]]<-f
 cat('Loaded',gsm,ncol(m),'QC cells\n');flush.console()
}
s<-merge(objs[[1]],y=objs[-1],merge.data=FALSE);rm(objs);gc()
s<-JoinLayers(s,assay='RNA');stopifnot(!anyDuplicated(colnames(s)))
s<-NormalizeData(s,normalization.method='LogNormalize',scale.factor=10000,verbose=FALSE)
s<-FindVariableFeatures(s,selection.method='vst',nfeatures=3000,verbose=FALSE)
s<-ScaleData(s,features=VariableFeatures(s),do.scale=TRUE,do.center=TRUE,scale.max=10,verbose=FALSE)
s<-RunPCA(s,features=VariableFeatures(s),npcs=30,seed.use=20260919,verbose=FALSE)
s<-FindNeighbors(s,reduction='pca',dims=1:30,k.param=20,nn.method='annoy',annoy.metric='euclidean',n.trees=50,compute.SNN=TRUE,prune.SNN=1/15,graph.name=c('feas_nn','feas_snn'),l2.norm=FALSE,verbose=FALSE)
stopifnot(all(c('feas_nn','feas_snn') %in% Graphs(s)),any(s@graphs$feas_snn@x>0 & s@graphs$feas_snn@x<1),all(s@graphs$feas_nn@x==1))
s<-FindClusters(s,graph.name='feas_snn',resolution=.5,algorithm=1,n.start=10,n.iter=10,random.seed=20260919,verbose=FALSE)
s$feasibility_cluster<-as.character(Idents(s))
md<-s@meta.data
markers<-sub('^count_','',grep('^count_',names(md),value=TRUE));z<-as.matrix(md[,paste0('count_',markers)]);colnames(z)<-markers
stopifnot(!anyNA(z[,c('CD3D','CD3E','CD3G','TRAC','TRBC1','TRBC2','CD8A','CD8B','CD4')]))
detect<-function(gs) rowSums(z[,gs,drop=FALSE]>0,na.rm=TRUE)
tgenes<-c('CD3D','CD3E','CD3G','TRAC','TRBC1','TRBC2')
md$t_genes_detected<-detect(tgenes)
cl<-sort(unique(md$feasibility_cluster));clsummary<-lapply(cl,function(k){i<-md$feasibility_cluster==k;data.frame(cluster=k,n=sum(i),multi_T_fraction=mean(md$t_genes_detected[i]>=2),CD3D_fraction=mean(z[i,'CD3D']>0),CD3E_fraction=mean(z[i,'CD3E']>0),CD8A_fraction=mean(z[i,'CD8A']>0),CD8B_fraction=mean(z[i,'CD8B']>0),median_genes=median(md$nFeature[i]),median_mt=median(md$percent_mt[i]),predicted_doublet_fraction=mean(md$doublet_prediction[i],na.rm=TRUE))})
cs<-do.call(rbind,clsummary);cs$T_enriched<-cs$multi_T_fraction>=.5 & cs$CD3D_fraction>=.2 & cs$CD3E_fraction>=.2
ix<-match(md$feasibility_cluster,cs$cluster)
md$T_enriched_cluster<-cs$T_enriched[ix]
md$T_evidence<-md$t_genes_detected>=2 | (md$t_genes_detected==1 & md$T_enriched_cluster)
md$myeloid_competing<-detect(c('LST1','LYZ','S100A8','S100A9','CSF1R'))>=2
md$B_competing<-detect(c('MS4A1','CD79A','CD79B'))>=2
md$stromal_competing<-detect(c('COL1A1','COL1A2','DCN','LUM'))>=2
md$endothelial_competing<-detect(c('VWF','PECAM1','EMCN','KDR'))>=2
md$cross_lineage_flag<-md$T_evidence & (md$myeloid_competing | md$B_competing | md$stromal_competing | md$endothelial_competing)
md$gamma_delta_boundary<-z[,'TRDC']>=2 | detect(c('TRDC','TRGC1','TRGC2'))>=2
md$gamma_delta_low_signal<-detect(c('TRDC','TRGC1','TRGC2'))>=1 & !md$gamma_delta_boundary
md$NK_associated_flag<-detect(c('KLRD1','FCER1G','TYROBP'))>=2
md$CD8_evidence<-z[,'CD8B']>0 | (z[,'CD8A']>0 & md$T_enriched_cluster & cs$CD8B_fraction[ix]>=.1)
md$CD4_CD8_dual_flag<-z[,'CD4']>=2 & md$CD8_evidence
md$provisional_T_before_doublet<-md$T_evidence & !md$cross_lineage_flag
md$provisional_CD8_before_doublet<-md$provisional_T_before_doublet & md$CD8_evidence & !md$gamma_delta_boundary & !md$CD4_CD8_dual_flag
md$singlet_eligible<-!is.na(md$doublet_prediction) & !md$doublet_prediction
md$provisional_T<-md$provisional_T_before_doublet & md$singlet_eligible
md$provisional_CD8<-md$provisional_CD8_before_doublet & md$singlet_eligible
md$coarse_identity<-'nonT_or_unresolved'
md$coarse_identity[!md$T_evidence & md$NK_associated_flag]<-'NK_like_no_T_evidence'
md$coarse_identity[md$T_evidence]<-'other_T_CD8_unresolved'
md$coarse_identity[md$gamma_delta_boundary & md$T_evidence]<-'gamma_delta_T_boundary'
md$coarse_identity[md$CD4_CD8_dual_flag & md$T_evidence]<-'CD4_CD8_dual_uncertain'
md$coarse_identity[md$provisional_CD8_before_doublet]<-'provisional_CD8'
md$coarse_identity[md$cross_lineage_flag]<-'T_cross_lineage_uncertain'
md$final_eligibility<-ifelse(is.na(md$doublet_prediction),'DOUBLETS_NOT_EVALUATED',ifelse(md$doublet_prediction,'PREDICTED_DOUBLET_EXCLUDED','EVALUATED_PREDICTED_SINGLET'))
md$symptom<-design$symptom[match(md$gsm,design$gsm)]
md$cell_key<-rownames(md)
write.csv(md,file.path(out,'barcode_coarse_annotation.csv'),row.names=FALSE,na='NA')
write.csv(cs,file.path(out,'cluster_lineage_summary.csv'),row.names=FALSE)
canonical<-do.call(rbind,lapply(cl,function(k){i<-md$feasibility_cluster==k;data.frame(cluster=k,gene=markers,n=sum(i),pct_detected=colMeans(z[i,,drop=FALSE]>0,na.rm=TRUE)*100,mean_log1p_CPTT=colMeans(log1p(sweep(z[i,,drop=FALSE],1,md$nCount[i],'/')*10000),na.rm=TRUE))}))
write.csv(canonical,file.path(out,'cluster_canonical_markers.csv'),row.names=FALSE,na='NA')
write.csv(as.data.frame(table(cluster=md$feasibility_cluster,gsm=md$gsm)),file.path(out,'cluster_sample_composition.csv'),row.names=FALSE)
write.csv(as.data.frame(table(cluster=md$feasibility_cluster,identity=md$coarse_identity,eligible=md$final_eligibility)),file.path(out,'cluster_identity_composition.csv'),row.names=FALSE)
input<-read.csv(file.path(root,'qc','sample_input_qc_summary.csv'),stringsAsFactors=FALSE)
summary<-do.call(rbind,lapply(design$gsm,function(g){x<-md[md$gsm==g,];a<-input[input$gsm==g,];data.frame(gsm=g,author_sample=design$author_sample[match(g,design$gsm)],symptom=design$symptom[match(g,design$gsm)],input_barcodes=a$input_barcodes,basic_qc_keep=nrow(x),basic_qc_loss=a$n_qc_fail,predicted_doublets=sum(x$doublet_prediction,na.rm=TRUE),doublet_unassessed=sum(is.na(x$doublet_prediction)),predicted_singlets=sum(x$singlet_eligible),T_before_doublet=sum(x$provisional_T_before_doublet),CD8_before_doublet=sum(x$provisional_CD8_before_doublet),provisional_T=sum(x$provisional_T),provisional_CD8=sum(x$provisional_CD8),CD8_over_T=if(sum(x$provisional_T)>0)sum(x$provisional_CD8)/sum(x$provisional_T) else NA,other_T_CD8_unresolved=sum(x$provisional_T & !x$provisional_CD8),T_cross_lineage_uncertain=sum(x$cross_lineage_flag & x$singlet_eligible),T_single_marker_outside_T_cluster=sum(x$t_genes_detected==1 & !x$T_enriched_cluster & x$singlet_eligible),gamma_delta_boundary_T=sum(x$gamma_delta_boundary & x$provisional_T),CD8_low_gamma_signal=sum(x$gamma_delta_low_signal & x$provisional_CD8),CD8_NK_associated_flag=sum(x$NK_associated_flag & x$provisional_CD8),CD8_median_genes=if(sum(x$provisional_CD8)>0)median(x$nFeature[x$provisional_CD8]) else NA,CD8_median_mt=if(sum(x$provisional_CD8)>0)median(x$percent_mt[x$provisional_CD8]) else NA,CD8_mt_gt20_flag=sum(x$percent_mt[x$provisional_CD8]>20),scrublet_status=a$scrublet_status,scrublet_threshold=a$scrublet_threshold)}))
write.csv(summary,file.path(out,'sample_CD8_coverage.csv'),row.names=FALSE,na='NA')
gs<-do.call(rbind,lapply(unique(summary$symptom),function(g){x<-summary[summary$symptom==g,];data.frame(symptom=g,source_subject_units=nrow(x),units_with_provisional_CD8=sum(x$provisional_CD8>0),T=sum(x$provisional_T),CD8=sum(x$provisional_CD8),min_sample_CD8=min(x$provisional_CD8),median_sample_CD8=median(x$provisional_CD8),max_sample_CD8=max(x$provisional_CD8),pooled_CD8_over_T=sum(x$provisional_CD8)/sum(x$provisional_T),max_sample_share_CD8=max(x$provisional_CD8)/sum(x$provisional_CD8))}))
write.csv(gs,file.path(out,'symptom_coverage_descriptive_ONLY.csv'),row.names=FALSE)
# Small reproducible coarse object only in this independent feasibility output.
s@meta.data<-md;saveRDS(s,file.path(out,'GSE253903_feasibility_coarse_working_v1.rds'),compress='gzip')
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
saveRDS(s@commands,file.path(out,'actual_seurat_commands.rds'))
writeLines(capture.output(lapply(s@commands,function(x)x@params)),file.path(out,'actual_seurat_command_parameters.txt'))
emb<-as.data.frame(Embeddings(s,'pca')[,1:2]);emb$identity<-md$coarse_identity;emb$doublet<-md$final_eligibility;emb$gsm<-md$gsm
p<-ggplot(summary,aes(x=author_sample,y=provisional_CD8,fill=symptom))+geom_col(width=.75)+geom_text(aes(label=provisional_CD8),vjust=-.3,size=3.2)+theme_classic(base_size=11)+theme(axis.text.x=element_text(angle=45,hjust=1))+labs(title='GSE253903: provisional CD8 coverage after QC',x='Source sample (GEO-reported subject design)',y='Provisional CD8 cells',fill='Plaque symptoms')+scale_y_continuous(expand=expansion(mult=c(0,.12)))
ggsave(file.path(out,'sample_CD8_coverage.png'),p,width=10,height=5,dpi=300)
p<-ggplot(canonical,aes(x=gene,y=factor(cluster,levels=cl)))+geom_point(aes(size=pct_detected,color=mean_log1p_CPTT))+scale_color_viridis_c()+scale_size_area(max_size=5)+theme_bw(base_size=10)+theme(axis.text.x=element_text(angle=90,hjust=1,vjust=.5))+labs(title='Temporary SNN clusters: canonical lineage evidence',x=NULL,y='Temporary cluster',size='Detected (%)',color='Mean log1p\nCPTT')
ggsave(file.path(out,'canonical_lineage_dotplot.png'),p,width=13,height=max(5,length(cl)*.23),dpi=300)
p<-ggplot(emb,aes(PC_1,PC_2,color=identity))+geom_point(size=.15,alpha=.35)+theme_classic(base_size=11)+guides(color=guide_legend(override.aes=list(size=2,alpha=1)))+labs(title='New-cohort PCA: provisional lineage categories',color='Provisional category')
ggsave(file.path(out,'coarse_PCA_lineage.png'),p,width=10,height=6,dpi=250)
qc<-data.frame(check=c('12_samples_closed','cell_keys_unique','RNA_count_nonnegative','NN_binary_SNN_fractional','provisional_CD8_subset_T','no_clinical_tests','no_Tpex_selection','no_coronary_or_mouse_read'),pass=c(nrow(summary)==12,!anyDuplicated(md$cell_key),all(LayerData(s,'RNA','counts')@x>=0),all(s@graphs$feas_nn@x==1)&&any(s@graphs$feas_snn@x<1),all(!md$provisional_CD8|md$provisional_T),TRUE,TRUE,TRUE))
write.csv(qc,file.path(out,'execution_qc.csv'),row.names=FALSE);stopifnot(all(qc$pass))
write_json(list(status='COARSE_FEASIBILITY_EXECUTION_COMPLETE',n_samples=12,n_QC_cells=nrow(md),temporary_clusters=length(cl),provisional_T=sum(md$provisional_T),provisional_CD8=sum(md$provisional_CD8),resolution=.5,graph='feas_snn',type='Jaccard SNN',seed=20260919,clinical_inference=FALSE,Tpex_discovery=FALSE),file.path(out,'receipt.json'),auto_unbox=TRUE,pretty=TRUE)
cat('COARSE FEASIBILITY COMPLETE\n');print(summary);print(gs)
