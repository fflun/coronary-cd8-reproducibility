## Independent export arithmetic/key checks and frozen-result static figures only.
options(stringsAsFactors=FALSE)
args <- commandArgs(TRUE); out <- args[1]
stopifnot(dir.exists(out))
render_repair <- length(args)>1 && args[2]=='png_repair'
stopifnot(render_repair || !file.exists(file.path(out,'independent_export_qa.json')))
library(jsonlite); library(ggplot2)
rd <- function(n) read.csv(file.path(out,n),check.names=FALSE,fileEncoding='UTF-8-BOM')
raw <- rd('blind_marker_counts.csv'); norm <- rd('blind_marker_logexpression.csv')
meta <- rd('blind_cells.csv'); cmp <- rd('old456_new_review_comparison.csv')
wide <- rd('all7690_evidence_coverage.csv'); old60 <- rd('old60_specific_review.csv')
cov <- rd('patient_coverage.csv'); pc <- rd('pca_coordinates.csv'); nn <- rd('neighbors_index.csv')
cmp$old60 <- tolower(as.character(cmp$old60))=='true'
stopifnot(nrow(raw)==7690,nrow(cmp)==456,nrow(old60)==60,nrow(wide)==7690,
 identical(raw$blind_id,norm$blind_id),identical(raw$blind_id,meta$blind_id),identical(raw$blind_id,pc$blind_id),
 !anyDuplicated(paste(wide$gsm,wide$cell)), !anyDuplicated(cmp$blind_id),
 setequal(old60$blind_id,cmp$blind_id[cmp$old60]),
 !any(grepl('HLA|symptom',names(raw),ignore.case=TRUE)))
genes <- setdiff(names(raw),'blind_id')
expected <- log1p(sweep(as.matrix(raw[,genes])*500000,1,meta$endogenous_reads,'/'))
err <- max(abs(expected-as.matrix(norm[,genes])))
stopifnot(length(genes)==67,err<1e-12,all(is.finite(as.matrix(pc[,-1]))),ncol(pc)==31)
nmat <- as.matrix(nn[,paste0('X',1:20)])
stopifnot(nrow(nmat)==7690,all(nmat>=1&nmat<=7690),
 all(vapply(seq_len(nrow(nmat)),function(i)length(unique(nmat[i,]))==20&&!i%in%nmat[i,],logical(1))))
summ <- fromJSON(file.path(out,'review_summary.json'))
tab <- table(cmp$review_category)
stopifnot(all(tab==unlist(summ$categories)[names(tab)]))
for(i in seq_len(nrow(cov))) {
 ss <- cmp[cmp$patient==cov$patient[i],]
 stopifnot(nrow(ss)==cov$old456[i],sum(ss$old60)==cov$old60[i])
 for(cat in names(tab))stopifnot(sum(ss$review_category==cat)==cov[i,cat])
}
coverage <- do.call(rbind,lapply(c('supported','supported_plus_compatible'),function(s)
 do.call(rbind,lapply(c(3,5),function(k) {
  ok <- cov[[paste0(s,'__MEMORY_ONLY')]]>=k&cov[[paste0(s,'__CYTOTOXIC_ONLY')]]>=k
  data.frame(layer=s,minimum_per_state=k,patients=sum(ok),patient_ids=paste(cov$patient[ok],collapse=';'))
 }))))
if(!render_repair)write.csv(coverage,file.path(out,'comparison_coverage_checks.csv'),row.names=FALSE)
qa <- list(status='PASS',normalization_values_checked=length(expected),max_absolute_error=err,
 cell_keys_unique=7690,focused_cells=456,old60_exact_closure=TRUE,neighbors_checked=length(nmat),
 PCA_finite=TRUE,patient_counts_independently_reconciled=TRUE,
 annotation_truth_validated=FALSE,scope='Independent R arithmetic/key checks; not an independent biological annotation')
if(!render_repair)write_json(qa,file.path(out,'independent_export_qa.json'),pretty=TRUE,auto_unbox=TRUE)
figdir <- file.path(out,'figures');dir.create(figdir,showWarnings=FALSE)
cats <- c('T_CD8_SUPPORTED','T_CD8_COMPATIBLE_UNRESOLVED_SUBTYPE','T_OTHER_OR_UNRESOLVED','MIXED_LINEAGE_BOUNDARY','NON_T_LINEAGE_SUPPORTED')
labs <- c('CD8 supported','CD8 compatible / unresolved','Other T / unresolved','Mixed-lineage boundary','Non-T supported')
colors <- setNames(c('#24658B','#80A6BC','#BA9C44','#C5768C','#777777'),labs)
cmp$label <- factor(labs[match(cmp$review_category,cats)],levels=labs)
theme_set(theme_classic(base_size=11,base_family='sans')+theme(plot.caption=element_text(hjust=0,size=9),legend.position='bottom'))
saveplot <- function(p,name,w,h) {
 stopifnot(!file.exists(file.path(figdir,paste0(name,'.png'))))
 grDevices::png(file.path(figdir,paste0(name,'.png')),width=w,height=h,units='in',res=300,type='cairo',bg='white')
 print(p);grDevices::dev.off()
 if(!render_repair)ggsave(file.path(figdir,paste0(name,'.pdf')),p,width=w,height=h,device=cairo_pdf,bg='white')
}
fpc <- merge(pc,cmp[,c('blind_id','label')],by='blind_id')
p <- ggplot(pc,aes(PC_1,PC_2))+geom_point(color='#DDDDDD',size=.45)+
 geom_point(data=fpc,aes(color=label),size=1.05,alpha=.8)+scale_color_manual(values=colors,drop=FALSE)+
 guides(color=guide_legend(nrow=3,override.aes=list(size=2)))+
 labs(title='GSE260657: fixed PCA context and focused lineage review',subtitle='7,690 background cells; 456 individually reviewed cells',
 x='PC1',y='PC2',color=NULL,caption='Descriptive v1; no clustering or outcome genes. Plate/depth effects remain; proximity is not identity proof.')
saveplot(p,'01_fixed_PCA_lineage_context',8.5,7)
nm <- norm[match(cmp$blind_id,norm$blind_id),]
hm <- do.call(rbind,lapply(seq_along(cats),function(i)data.frame(marker=genes,category=labs[i],
 median_log=vapply(genes,function(g)median(nm[cmp$review_category==cats[i],g]),numeric(1)))))
hm$marker <- factor(hm$marker,levels=rev(genes));hm$category <- factor(hm$category,levels=labs)
p <- ggplot(hm,aes(category,marker,fill=median_log))+geom_tile()+
 scale_fill_gradient(low='#FFFFFF',high='#24658B')+
 scale_x_discrete(labels=c('Supported\nCD8 (50)','Compatible\nCD8 (23)','Other T\n(63)','Mixed\n(10)','Non-T\n(310)'))+
 labs(title='Fixed 67-marker evidence: all reviewed categories',x=NULL,y=NULL,fill='Median log',
 caption='log1p(500000 x reads / endogenous reads); same-gene descriptive comparison, no DE or new program score.')+
 theme(axis.text.y=element_text(size=8),axis.text.x=element_text(size=10),legend.position='right')
saveplot(p,'02_fixed_marker_evidence',9,14)
p <- ggplot(cmp,aes(label,detected_endogenous_features,color=label))+
 geom_boxplot(outlier.shape=1,width=.55)+scale_color_manual(values=colors)+coord_flip()+
 labs(title='Detected genes across reviewed lineages',x=NULL,y='Detected endogenous genes',
 caption='456 focused cells; boxes show median and IQR, whiskers 1.5 IQR. Descriptive, no significance testing.')+
 theme(legend.position='none')
saveplot(p,'03_depth_selection_context',9,4.5)
write_json(list(status='RENDERED_AWAITING_VISUAL_QA',plots=3,formats=c('png','pdf'),new_models=FALSE,
 code='scripts/governance/gse260657_lineage_delivery_qa.R'),file.path(out,if(render_repair)'figure_render_receipt_v3.json' else 'figure_render_receipt.json'),pretty=TRUE,auto_unbox=TRUE)
cat('Independent export QA PASS; 3 fixed-result figures rendered.\n')
