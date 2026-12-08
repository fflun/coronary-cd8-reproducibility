# Plot-only repair: scale limits removed finite stacked segments for 3 sources
# owing to floating-point sums just above 1. Keep values; use view clipping only.
args<-commandArgs(trailingOnly=TRUE);root<-normalizePath(args[1]);out<-getwd()
suppressPackageStartupMessages({library(ggplot2);library(jsonlite)})
cp<-read.csv(file.path(root,'analysis','core_cluster_by_source_counts.csv'),stringsAsFactors=FALSE)
stopifnot(all(is.finite(cp$fraction_within_source_CD8_core)),all(cp$n>=0),all(abs(tapply(cp$fraction_within_source_CD8_core,cp$gsm,sum)-1)<1e-12))
clusters<-as.character(sort(unique(as.integer(cp$cluster))));cp$cluster<-factor(cp$cluster,levels=clusters)
pal<-setNames(grDevices::hcl.colors(length(clusters),'Dark 3'),clusters)
p<-ggplot(cp,aes(gsm,fraction_within_source_CD8_core,fill=cluster))+geom_col(width=.8)+scale_fill_manual(values=pal,name='Core cluster')+scale_y_continuous(labels=function(x)paste0(round(x*100),'%'),breaks=seq(0,1,.25),expand=expansion(mult=c(0,.01)))+coord_cartesian(ylim=c(0,1))+labs(title='Observed core-state composition by source',subtitle='Denominator: retained core CD8 per GSM; not whole-tissue proportions or disease effects',caption='GSE253903 | 2,698 frozen core CD8 | PCA1:30, true SNN k20, Louvain res0.4 | Phase B v1 proposed\nGSM = source sample, not verified patient. All 84 source-cluster segments retained.',x='GSM source sample',y='Fraction of source core CD8')+theme_classic(base_size=12)+theme(plot.title=element_text(size=14,face='bold'),plot.subtitle=element_text(size=10),legend.title=element_text(size=10),legend.text=element_text(size=9),plot.caption=element_text(size=8,hjust=0),plot.margin=margin(12,12,12,12),axis.text.x=element_text(angle=55,hjust=1,size=9))
b<-ggplot_build(p)$data[[1]];stopifnot(nrow(b)==84,all(is.finite(b$ymin)),all(is.finite(b$ymax)))
ggsave('03a_source_composition_v2.png',p,width=10,height=6,dpi=220,bg='white');ggsave('03a_source_composition_v2.pdf',p,width=10,height=6,bg='white')
write_json(list(status='FIGURE_ONLY_REPAIR_COMPLETE',reason='ggplot scale censoring of floating point accumulated fractions; replaced scale limits with coordinate view; numbers unchanged',RDS_read=FALSE,new_scientific_computation=FALSE,n_built_segments=nrow(b),all_finite=all(is.finite(b$ymax)),old_figures_preserved=TRUE,supersedes='figures/03a_source_composition.png/.pdf'),'receipt.json',auto_unbox=TRUE,pretty=TRUE)
