w<-normalizePath(commandArgs(TRUE)[1]);.libPaths(c('/home/data/t130627/R_libs',.libPaths()))
suppressPackageStartupMessages({library(Matrix);library(jsonlite);library(digest)})
wj<-function(x,n)write_json(x,file.path(w,n),auto_unbox=TRUE,pretty=TRUE,digits=16)
gz<-function(x,n){c<-gzfile(file.path(w,n),'wt');write.csv(x,c,row.names=FALSE);close(c)}
# Synthetic environment preflight before any research-object read.
x<-Matrix(matrix(c(0,1,2,3,4,0),3),sparse=TRUE);d<-exp(Matrix::colSums(log1p(x))/nrow(x));z<-log1p(sweep(as.matrix(x),2,d,'/'));stopifnot(all(is.finite(z)),max(abs(d-exp(colMeans(log1p(as.matrix(x)))))))<1e-12)
wj(list(status='PASS',real_object_read=FALSE,R=R.version.string,packages=lapply(setNames(c('Matrix','jsonlite','digest'),c('Matrix','jsonlite','digest')),function(p)as.character(packageVersion(p))),resources=list(workers=1,threads=1,budget_GiB=4,reason='Single bounded object read; no benefit to duplicate reads')),'preflight.json')
b<-'/home/data/t130627/coronary_Tcell/atlas/results'
src<-file.path(b,'HUMAN_GSE314596_ADT_RNA_01_v1/inventory/bounded_nonRNA_layers.rds')
rna<-file.path(b,'HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/full_input_export_v2/GSE314596_frozen_entry_full_RNA_counts.rds')
h<-digest(file=src,algo='sha256');stopifnot(digest(file=rna,algo='sha256')=='71ada4d6337d1cf3a6a776e3df36c33808754fe282eb33606a7b8da03b07746f')
f<-read.csv(file.path(b,'HUMAN_GSE314596_ADT_RNA_01_v1/inventory/frozen_cells.csv'),check.names=FALSE)
a<-readRDS(src);meta<-a$metadata;a<-a$assays$ADT$counts
stopifnot(nrow(a)==279,all(a@x>=0&a@x==round(a@x)))
iso<-grepl('^(Rat.IgG|Mouse.IgG|Hamster.IgG)',rownames(a));stopifnot(sum(iso)==9)
markers<-c(CD45RA='CD45RA',CD45RO='CD45RO',CCR7='CCR7.1',CD27='CD27.1',CD28='CD28.1',CD3='CD3D.1',CD14='CD14.1',CD19='CD19.1')
stopifnot(all(markers%in%rownames(a)))
den<-exp(Matrix::colSums(log1p(a[!iso,,drop=FALSE]))/sum(!iso));clr<-log1p(sweep(as.matrix(a[markers,,drop=FALSE]),2,den,'/'));rownames(clr)<-names(markers)
mi<-match(colnames(a),meta$source_cell_key);stopifnot(!anyNA(mi));sam<-as.character(meta$sampleID[mi]);ix<-match(sub('^atlas_GSE314596_','',f$cell_key),colnames(a));stopifnot(!anyNA(ix),all(sam[ix]==f$sampleID),!anyDuplicated(f$cell_key))
umi<-Matrix::colSums(a);sel<-umi>0&sam%in%f$sampleID
gz(data.frame(barcode=colnames(a)[sel],sampleID=sam[sel],ADT_UMI=umi[sel],t(clr[,sel,drop=FALSE]),check.names=FALSE),'fit_CLR.csv.gz')
gz(data.frame(cell_key=f$cell_key,source_cell_key=colnames(a)[ix],sampleID=sam[ix],patient_unit=f$patient_unit,ADT_UMI=umi[ix],t(clr[,ix,drop=FALSE]),check.names=FALSE),'target_CLR.csv.gz')
gz(data.frame(cell_key=f$cell_key,t(as.matrix(a[markers,ix,drop=FALSE])),check.names=FALSE),'target_raw_ADT.csv.gz')
file.copy(rna,file.path(w,'raw_RNA_counts.rds'),overwrite=FALSE)
wj(list(status='COMPLETE',matched=nrow(f),patients=length(unique(f$patient_unit)),fit_cells=sum(sel),features=279,isotypes=9,CLR_denominator_features=270,markers=as.list(markers),zero_target=sum(umi[ix]==0),source_sha256=h,source_after_sha256=digest(file=src,algo='sha256'),RNA_sha256=digest(file=rna,algo='sha256')),'export_receipt.json')
