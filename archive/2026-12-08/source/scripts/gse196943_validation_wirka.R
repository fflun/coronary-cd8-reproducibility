args<-commandArgs(TRUE);out<-file.path(args[1],'wirka');dir.create(out,showWarnings=FALSE)
suppressPackageStartupMessages(library(Seurat));library(Matrix);library(digest);library(jsonlite)
p<-'/home/data/t130627/coronary_Tcell/GSE131778_merged_raw.rds'
if(!file.exists(p)){write_json(list(status='SOURCE_NOT_AVAILABLE',path=p),file.path(out,'COMPLETE.json'),auto_unbox=TRUE);quit(status=0)}
h<-digest(file=p,algo='sha256');x<-readRDS(p)
if(inherits(x[['RNA']],'Assay5') && length(Layers(x,assay='RNA',search='counts'))>1)x<-JoinLayers(x)
m<-LayerData(x,assay='RNA',layer='counts');genes<-readLines(file.path(args[1],'trace/raw_genes.txt'))
missing<-setdiff(genes,rownames(m));writeLines(missing,file.path(out,'missing_comparison_genes.txt'))
md<-x[[]];md$cell_key<-rownames(md);write.csv(md,file.path(out,'wirka_metadata.csv'),row.names=FALSE)
if(length(missing)==0){
 m<-as(m[genes,,drop=FALSE],'dgCMatrix')
 hh<-vapply(seq_len(ncol(m)),function(j){a<-m@p[j]+1L;b<-m@p[j+1];ii<-if(a<=b) seq.int(a,b) else integer();digest(paste0(paste0(rownames(m)[m@i[ii]+1L],'=',as.integer(m@x[ii]),'\n'),collapse=''),algo='sha256',serialize=FALSE)},character(1))
 write.csv(data.frame(cell_key=colnames(m),sha256=hh),file.path(out,'wirka_fingerprints.csv'),row.names=FALSE)
}
write_json(list(status=if(length(missing)==0)'FINGERPRINT_EXPORTED' else 'FEATURE_INTERSECTION_REQUIRED',cells=ncol(m),genes=length(genes),missing=length(missing),source=p,sha256_before=h,sha256_after=digest(file=p,algo='sha256')),file.path(out,'COMPLETE.json'),auto_unbox=TRUE,pretty=TRUE)
