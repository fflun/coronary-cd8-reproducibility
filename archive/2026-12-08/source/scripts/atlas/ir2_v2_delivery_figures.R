suppressPackageStartupMessages({library(Seurat);library(Matrix);library(ggplot2)})
B<-'/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1'
O<-file.path(B,'results/A1_TR1_IR2_v2_run03');D<-file.path(O,'delivery_review')
dir.create(D,showWarnings=FALSE)
d<-read.csv(file.path(O,'tables/all_cell_membership.csv'))
cohorts<-c('Wang2023','Lavillegrand2024','Slenders2022','Cochain2018','Winkels2018')
files<-c('wang2023','lavillegrand2024','slenders2022','cochain2018','winkels2018')
markers<-c('Cd3d','Cd3e','Trac','Cd8a','Cd8b1','Cd4','Foxp3','Trdc','Trgc1','Ncr1','Klrb1c','Nkg7','Ccl5','Lyz2','Cd68','Csf1r','Mki67','Isg15','Fos')
rows<-list();sourceMeta<-list();layeraudit<-list()
for(i in seq_along(cohorts)){
 ds<-cohorts[i];p<-file.path(B,'results/objects',paste0('cohort_',files[i],'_qc.rds'));obj<-readRDS(p)
 m<-obj@meta.data;m$cell_key<-paste(ds,rownames(m),sep='::');m$cohort_id<-ds
 keepcols<-intersect(c('cell_key','cohort_id','biological_unit','orig.ident','tissue','tissue_compartment','hto_tag','hash.ID','batch','condition_strata','platform','enrichment'),names(m))
 sourceMeta[[ds]]<-m[,keepcols,drop=FALSE]
 obj<-NormalizeData(obj,assay='RNA',normalization.method='LogNormalize',scale.factor=10000,verbose=FALSE)
 dat<-LayerData(obj,assay='RNA',layer='data');stopifnot(nrow(dat)>0,ncol(dat)==ncol(obj))
 layeraudit[[i]]<-data.frame(cohort=ds,source=p,normalization='LogNormalize; scale.factor=10000; full native features; in-memory only',n_cells=ncol(dat),n_genes=nrow(dat),scope='descriptive lineage DotPlot only; no membership changes')
 z<-d[d$dataset==ds & d$T_status=='KEEP',]
 for(cl in unique(z$working_lineage)){bc<-z$source_barcode[z$working_lineage==cl];for(g in markers){v<-if(g%in%rownames(dat))as.numeric(dat[g,bc]) else numeric();rows[[length(rows)+1]]<-data.frame(cohort=ds,lineage=cl,gene=g,n=length(bc),mean=if(length(v))mean(v) else NA_real_,pct=if(length(v))mean(v>0) else NA_real_,status=if(length(v))'AVAILABLE' else 'NOT_EVALUABLE')}}
}
cols<-Reduce(union,lapply(sourceMeta,names));sourceMeta<-lapply(sourceMeta,function(m){for(c in setdiff(cols,names(m)))m[[c]]<-NA;m[,cols]})
write.csv(do.call(rbind,sourceMeta),file.path(D,'existing_source_metadata.csv'),row.names=FALSE,na='')
dt<-do.call(rbind,rows);write.csv(dt,file.path(D,'native_lineage_marker_summary.csv'),row.names=FALSE,na='');write.csv(do.call(rbind,layeraudit),file.path(D,'figure_expression_provenance.csv'),row.names=FALSE)
stopifnot(sum(is.finite(dt$mean))>0)
p<-ggplot(dt,aes(gene,lineage,size=pct,color=mean))+geom_point(na.rm=TRUE)+facet_wrap(~cohort,ncol=2)+scale_size_continuous(range=c(.2,5))+scale_color_viridis_c()+theme_bw()+theme(axis.text.x=element_text(angle=60,hjust=1))+labs(title='IR2 v2: native RNA lineage evidence',subtitle='Provisional T KEEP; LogNormalize 10,000; unavailable native genes omitted',x=NULL,y=NULL,color='Mean log1p',size='Detected fraction')
ggsave(file.path(D,'lineage_dotplot_corrected.png'),p,width=14,height=11,dpi=180,bg='white')
writeLines('Delivery figure correction only: original empty-data plot superseded. Native counts normalized in memory using inherited rule. No RDS writes; no decisions changed.',file.path(D,'figure_correction.log'))
