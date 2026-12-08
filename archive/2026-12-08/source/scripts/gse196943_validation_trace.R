args<-commandArgs(TRUE); out<-file.path(args[1],'trace');dir.create(out,showWarnings=FALSE)
suppressPackageStartupMessages(library(Seurat));library(Matrix);library(digest);library(data.table);library(jsonlite)
setDTthreads(1)
toy<- '"cell_A_plaque" "cell_B_blood"\n"gene1" 0 1\n"gene2" 2 3\n"gene3" 4 5\n'
z<-fread(text=toy,sep=' ',header=TRUE,check.names=FALSE,nThread=1)
writeLines(capture.output(print(z)),file.path(out,'fread_fixture.txt'))
base<-'/home/data/t130627/coronary_Tcell/revision_v4/objects'
summary<-list()
for(n in c('raw_counts','Tenriched_doublet_audited','Tenriched_clean_singlets')) {
 p<-file.path(base,paste0('GSE196943_',n,'.rds'));before<-digest(file=p,algo='sha256');x<-readRDS(p)
 md<-x[[]];md$old_cell<-rownames(md);write.csv(md,file.path(out,paste0(n,'_metadata.csv')),row.names=FALSE)
 m<-LayerData(x,assay='RNA',layer='counts');stopifnot(inherits(m,'dgCMatrix'))
 if(n=='raw_counts') {
  writeLines(rownames(m),file.path(out,'raw_genes.txt'))
  hh<-vapply(seq_len(ncol(m)),function(j){a<-m@p[j]+1L;b<-m@p[j+1];ii<-if(a<=b) seq.int(a,b) else integer();digest(paste0(paste0(rownames(m)[m@i[ii]+1L],'=',as.integer(m@x[ii]),'\n'),collapse=''),algo='sha256',serialize=FALSE)},character(1))
  write.csv(data.frame(old_cell=colnames(m),sha256=hh,nCount=Matrix::colSums(m),nFeature=Matrix::colSums(m>0)),file.path(out,'raw_fingerprints.csv'),row.names=FALSE)
 }
 summary[[n]]<-list(dim=dim(m),head_genes=head(rownames(m)),head_cells=head(colnames(m)),metadata_fields=names(md),sample_unique=length(unique(md$sample_label)),compartment=table(md$compartment),sha256_before=before,sha256_after=digest(file=p,algo='sha256'))
 rm(x,m,md);gc()
}
write_json(summary,file.path(out,'TRACE_COMPLETE.json'),pretty=TRUE,auto_unbox=TRUE)
