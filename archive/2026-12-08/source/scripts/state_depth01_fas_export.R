# Minimal adaptation of protein_background01_export.R: one gene, exact formal union.
w<-normalizePath(commandArgs(TRUE)[1]);.libPaths(c('/home/data/t130627/R_libs',.libPaths()))
suppressPackageStartupMessages({library(Matrix);library(jsonlite);library(digest)})
put<-function(x,n)write_json(x,file.path(w,n),auto_unbox=TRUE,pretty=TRUE,digits=NA)
# Independent remote synthetic preflight before any research RDS read.
x<-Matrix(matrix(c(0,1,2,3,4,0),3),sparse=TRUE);den0<-exp(Matrix::colSums(log1p(x))/nrow(x))
stopifnot(max(abs(den0-exp(colMeans(log1p(as.matrix(x))))))<1e-12,all(is.finite(log1p(as.numeric(x[1,])/den0))))
put(list(status='PASS',time=as.character(Sys.time()),real_object_reads=0,R=R.version.string,packages=lapply(setNames(c('Matrix','jsonlite','digest'),c('Matrix','jsonlite','digest')),function(p)as.character(packageVersion(p)))),'ENVIRONMENT_PREFLIGHT.json')
cfg<-read_json(file.path(w,'config.json'),simplifyVector=TRUE)
stopifnot(cfg$ADT_field=='FAS.1',cfg$approved)
f<-read.csv(file.path(w,'targets.csv'),check.names=FALSE)
stopifnot(nrow(f)==cfg$ADT_union_cells,!anyDuplicated(f$cell_key),!anyDuplicated(f$source_cell_key))
s<-cfg$ADT_source;before<-digest(file=s,algo='sha256');stopifnot(before==cfg$ADT_source_sha256)
put(list(status='STARTED',time=as.character(Sys.time()),source_sha256=before,target_cells=nrow(f)),'EXPORT_STARTED.json')
obj<-readRDS(s);a<-obj$assays$ADT$counts;meta<-obj$metadata
stopifnot(nrow(a)==279,'FAS.1'%in%rownames(a),all(a@x>=0&a@x==round(a@x)))
iso<-grepl('^(Rat.IgG|Mouse.IgG|Hamster.IgG)',rownames(a));stopifnot(sum(iso)==9)
j<-match(f$source_cell_key,colnames(a));m<-match(f$source_cell_key,meta$source_cell_key)
stopifnot(!anyNA(j),!anyNA(m),all(as.character(meta$sampleID[m])==f$sampleID))
den<-exp(Matrix::colSums(log1p(a[!iso,j,drop=FALSE]))/sum(!iso))
stopifnot(all(is.finite(den)),max(abs(den-f$CLR_denominator))<1e-10)
raw<-as.numeric(a['FAS.1',j]);clr<-log1p(raw/den)
out<-data.frame(f[,c('cell_key','source_cell_key','sampleID','patient_unit','arm')],FAS_raw=raw,FAS_CLR=clr,original_fullprotein_denominator=den,check.names=FALSE)
write.csv(out,file.path(w,'FAS_EXACT_UNION.csv'),row.names=FALSE)
after<-digest(file=s,algo='sha256');stopifnot(after==before)
put(list(status='COMPLETE',time=as.character(Sys.time()),source=s,source_sha256_before=before,source_sha256_after=after,
 cells=nrow(out),field='FAS.1',exported_protein_fields=1,CLR_denominator_features=270,denominator_max_abs_diff=max(abs(den-f$CLR_denominator)),
 new_gate=FALSE,new_threshold=FALSE,new_ADT_model=FALSE,result_sha256=digest(file=file.path(w,'FAS_EXACT_UNION.csv'),algo='sha256')),'COMPLETE.json')
