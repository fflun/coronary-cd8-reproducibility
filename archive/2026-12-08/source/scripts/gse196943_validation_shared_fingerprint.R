args<-commandArgs(TRUE);out<-file.path(args[1],'shared_fingerprint');dir.create(out,showWarnings=FALSE)
suppressPackageStartupMessages(library(Seurat));library(Matrix);library(digest);library(jsonlite)
genes<-readLines(file.path(args[1],'trace/raw_genes.txt'));missing<-readLines(file.path(args[1],'wirka/missing_comparison_genes.txt'));genes<-genes[!genes%in%missing]
stopifnot(length(genes)==16691);writeLines(genes,file.path(out,'common_genes.txt'))
paths<-c(GSE196943='/home/data/t130627/coronary_Tcell/revision_v4/objects/GSE196943_raw_counts.rds',GSE131778='/home/data/t130627/coronary_Tcell/GSE131778_merged_raw.rds');rec<-list()
for(n in names(paths)){
 p<-paths[[n]];h<-digest(file=p,algo='sha256');x<-readRDS(p)
 if(inherits(x[['RNA']],'Assay5') && length(Layers(x,assay='RNA',search='counts'))>1)x<-JoinLayers(x)
 m<-as(LayerData(x,assay='RNA',layer='counts')[genes,,drop=FALSE],'dgCMatrix');stopifnot(all(m@x==as.integer(m@x)))
 hh<-vapply(seq_len(ncol(m)),function(j){a<-m@p[j]+1L;b<-m@p[j+1];ii<-if(a<=b)seq.int(a,b)else integer();digest(paste0(paste0(rownames(m)[m@i[ii]+1L],'=',as.integer(m@x[ii]),'\n'),collapse=''),algo='sha256',serialize=FALSE)},character(1))
 write.csv(data.frame(cell_key=colnames(m),sha256=hh),file.path(out,paste0(n,'_shared_fingerprints.csv')),row.names=FALSE)
 rec[[n]]<-list(cells=ncol(m),shared_genes=nrow(m),sha256_before=h,sha256_after=digest(file=p,algo='sha256'));rm(x,m);gc()
}
write_json(rec,file.path(out,'COMPLETE.json'),auto_unbox=TRUE,pretty=TRUE)
