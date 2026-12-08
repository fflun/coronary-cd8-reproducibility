args<-commandArgs(TRUE);root<-args[1]
suppressPackageStartupMessages({library(Seurat);library(Matrix);library(jsonlite)})
future::plan('sequential')
x<-readRDS(file.path(root,'cd8/working_annotation.rds'))
stopifnot(ncol(x)==9380,nrow(x)==23858)
cc<-LayerData(x,assay='RNA',layer='counts');dd<-LayerData(x,assay='RNA',layer='data');md<-x[[]]
# Bounded export of actual counts only; no symbol conversion or new embedding.
genes<-c('ATP5E','ATP5F1E','GNB2L1','RACK1','ATP5L','ATP5MG','FYB','FYB1','GLTSCR2','NOP53','TRAV1-2','TRDC','TRGC1','TRGC2','TRDV1','TRDV2','TRDV3','TRGV9','SLC4A10','KLRB1','ZBTB16','CD3D','CD3E','CD8A','CD8B','TCF7','LEF1','CCR7','SELL','IL7R','MAL')
tab<-do.call(rbind,lapply(sort(unique(md$patient)),function(p){ii<-which(md$patient==p);do.call(rbind,lapply(genes,function(g){present<-g%in%rownames(cc);data.frame(patient=p,n=length(ii),gene=g,present=present,total_UMI=if(present)sum(cc[g,ii])else NA,n_detected=if(present)sum(cc[g,ii]>0)else NA,mean_log1p_CP10K=if(present)mean(dd[g,ii])else NA)}))}))
write.csv(tab,'selected_gene_by_patient.csv',row.names=FALSE)
write_json(list(status='BOUNDED_DIAGNOSTIC_EXPORT_COMPLETE',cells=ncol(x),genes=nrow(x),new_clustering=0,symbol_changes=0,AB_starts=0,edgeR_starts=0,GSEA_starts=0),'COMPLETE.json',pretty=TRUE,auto_unbox=TRUE)
writeLines(capture.output(sessionInfo()),'sessionInfo.txt')
