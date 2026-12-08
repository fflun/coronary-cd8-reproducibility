# Figures from completed Phase B tables only; never read or mutate RDS.
args<-commandArgs(trailingOnly=TRUE);root<-normalizePath(args[1]);out<-getwd();a<-file.path(root,'analysis')
suppressPackageStartupMessages({library(ggplot2);library(jsonlite)})
stopifnot(fromJSON(file.path(a,'receipt.json'))$status=='PHASE_B_NUMERICAL_EXECUTION_COMPLETE_AWAITING_BROAD_REVIEW_AND_FIGURE_QA')
md<-read.csv(gzfile(file.path(a,'core_cell_metadata_three_resolutions.csv.gz')),stringsAsFactors=FALSE,check.names=FALSE)
can<-read.csv(file.path(a,'canonical_by_core_cluster.csv'),stringsAsFactors=FALSE)
cp<-read.csv(file.path(a,'core_cluster_by_source_counts.csv'),stringsAsFactors=FALSE)
clusters<-as.character(sort(unique(as.integer(md$core_cluster))));md$core_cluster<-factor(md$core_cluster,levels=clusters)
pal<-setNames(grDevices::hcl.colors(length(clusters),'Dark 3'),clusters)
style<-theme_classic(base_size=12,base_family='sans')+theme(plot.title=element_text(size=14,face='bold'),plot.subtitle=element_text(size=10),legend.title=element_text(size=10),legend.text=element_text(size=9),plot.caption=element_text(size=8,hjust=0),plot.margin=margin(12,12,12,12))
cap<-'GSE253903 | 2,698 frozen core CD8 | PCA1:30, true SNN k20, Louvain res0.4 | Phase B v1 proposed\nGSM = source sample, not verified patient; UMAP proximity is descriptive, not lineage evidence.'
save_pair<-function(p,n,w,h){ggsave(paste0(n,'.png'),p,width=w,height=h,dpi=220,bg='white',limitsize=FALSE);ggsave(paste0(n,'.pdf'),p,width=w,height=h,bg='white',limitsize=FALSE)}
set.seed(20260920);md<-md[sample(seq_len(nrow(md))),]
cent<-aggregate(cbind(UMAP1,UMAP2)~core_cluster,md,median)
p<-ggplot(md,aes(UMAP1,UMAP2,color=core_cluster))+geom_point(size=.6,alpha=.65)+geom_label(data=cent,aes(label=core_cluster),fill='white',size=3.2,show.legend=FALSE)+scale_color_manual(values=pal,name='Core cluster')+coord_equal()+labs(title='Independent CD8 broad working partition',subtitle='Fixed primary resolution 0.4; cluster identities remain working proposals',caption=cap,x='UMAP 1',y='UMAP 2')+style
save_pair(p,'01a_core_partition_UMAP',8,6)
p<-ggplot(md,aes(UMAP1,UMAP2,color=gsm))+geom_point(size=.7,alpha=.7)+scale_color_manual(values=setNames(grDevices::hcl.colors(12,'Set 3'),sort(unique(md$gsm))),name='GSM source')+coord_equal()+labs(title='Source distribution within the core partition',subtitle='No Harmony; visual overlap does not establish batch-effect removal',caption=cap,x='UMAP 1',y='UMAP 2')+style
save_pair(p,'01b_source_UMAP',8.8,6)
md$entry_flag<-ifelse(as.logical(md$gamma_delta_low_signal)|as.logical(md$NK_associated_flag),'Original gamma / NK flag','No original gamma / NK flag')
p<-ggplot(md,aes(UMAP1,UMAP2,color=entry_flag))+geom_point(size=.65,alpha=.65)+scale_color_manual(values=c('No original gamma / NK flag'='#507C96','Original gamma / NK flag'='#BA5B46'),name='Original entry flag')+coord_equal()+labs(title='Core entry-boundary audit',subtitle='Flag-negative composition follows entry selection, not biological absence',caption=cap,x='UMAP 1',y='UMAP 2')+style
save_pair(p,'01c_entry_flag_UMAP',8.8,6)
pages<-list(
 lineage=c('CD3D','CD3E','CD3G','TRAC','TRBC1','TRBC2','CD8A','CD8B','CD4','TRDC','TRGC1','TRGC2','KLRD1','FCGR3A','TYROBP','LST1','LYZ','MS4A1','SLC4A10','FOXP3'),
 broad_state=c('TCF7','LEF1','CCR7','SELL','IL7R','LTB','MAL','BCL2','GZMK','CD27','CD28','CCL5','NKG7','PRF1','GZMB','GZMH','CTSW','GNLY','FGFBP2','CX3CR1','KLRG1'),
 overlays=c('CD69','FOS','JUN','JUNB','DUSP1','NR4A1','NR4A2','MKI67','TOP2A','STMN1','TYMS','ISG15','IFIT1','IFIT2','IFIT3','MX1','OAS1','STAT1','HLA-DRA','HLA-DRB1','CD74','PDCD1','TIGIT','LAG3','HAVCR2','CTLA4','TOX','ENTPD1'))
for(n in names(pages)){gs<-pages[[n]];d<-can[can$gene%in%gs,];d$gene<-factor(d$gene,levels=gs);d$group<-factor(d$group,levels=rev(clusters));p<-ggplot(d,aes(gene,group))+geom_point(aes(size=pct_detected,color=mean_existing_logdata),na.rm=TRUE)+scale_size_area(max_size=5,limits=c(0,100),breaks=c(10,25,50,75,100),name='Detected (%)')+scale_color_gradient(low='#D3E5EE',high='#16486A',name='Mean log1p CPTT',na.value='grey70')+labs(title=paste('Canonical evidence:',gsub('_',' ',n)),subtitle='Existing RNA log-normalization; zero detection is not a missing feature',caption=paste(cap,'\nSize: fraction with count >0; color: unscaled mean log1p(CPTT). No cell-level P values.'),x=NULL,y='Core cluster')+style+theme(axis.text.x=element_text(angle=55,hjust=1,size=9));save_pair(p,paste0('02_',n,'_DotPlot'),max(10,length(gs)*.37),5.4)}
cp$cluster<-factor(cp$cluster,levels=clusters);p<-ggplot(cp,aes(gsm,fraction_within_source_CD8_core,fill=cluster))+geom_col(width=.8)+scale_fill_manual(values=pal,name='Core cluster')+scale_y_continuous(labels=function(x)paste0(round(x*100),'%'),limits=c(0,1),expand=expansion(mult=c(0,.01)))+labs(title='Observed core-state composition by source',subtitle='Denominator: retained core CD8 per GSM; not whole-tissue proportions or disease effects',caption=cap,x='GSM source sample',y='Fraction of source core CD8')+style+theme(axis.text.x=element_text(angle=55,hjust=1,size=9));save_pair(p,'03a_source_composition',10,6)
p<-ggplot(cp,aes(gsm,n,fill=cluster))+geom_col(width=.8)+scale_fill_manual(values=pal,name='Core cluster')+scale_y_continuous(expand=expansion(mult=c(0,.06)))+labs(title='Core CD8 counts underlying source composition',subtitle='Unequal source yields are retained and explicitly shown',caption=cap,x='GSM source sample',y='Observed core CD8 cells')+style+theme(axis.text.x=element_text(angle=55,hjust=1,size=9));save_pair(p,'03b_source_counts',10,6)
write_json(list(status='FIGURES_RENDERED_AWAITING_VISUAL_QA',RDS_read=FALSE,n_PNG=length(list.files(pattern='png$')),n_PDF=length(list.files(pattern='pdf$')),plots='UMAP partition/source/flag; canonical lineage/broad/overlay; source fractions/counts',data_semantics='GSM source samples, not donor replication; working RNA states not Tpex'), 'receipt.json',auto_unbox=TRUE,pretty=TRUE)
cat('FIGURES_FROM_TABLES_COMPLETE\n')
