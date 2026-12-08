args<-commandArgs(TRUE);out<-args[1];stopifnot(dir.exists(out))
barcodes<-c('SYNTHETIC_A','SYNTHETIC_B','SYNTHETIC_C')
predicted_label<-setNames(c('A',NA,'B'),barcodes)
mat<-matrix(c(.8,.2,.1,.15,.3,.7),nrow=3,byrow=TRUE,dimnames=list(barcodes,c('A','B')))
i<-seq_len(nrow(mat));top1<-max.col(mat,ties.method='first');v1<-mat[cbind(i,top1)]
a<-is.na(predicted_label);b<-v1<.2
stopifnot(!identical(a,b),identical(unname(a),unname(b)),identical(names(a),barcodes),is.null(names(b)))
rows<-data.frame(case='base_named_metadata_pattern',strict_identical=identical(a,b),values_identical=identical(unname(a),unname(b)),left_named=!is.null(names(a)),right_named=!is.null(names(b)),actual_study_data=FALSE)
if(requireNamespace('SeuratObject',quietly=TRUE)){
 object<-SeuratObject::CreateSeuratObject(counts=matrix(1,nrow=3,ncol=3,dimnames=list(c('FA','FB','FC'),barcodes)))
 object<-SeuratObject::AddMetaData(object,metadata=c('A',NA,'B'),col.name='functional.cluster')
 aa<-is.na(object$functional.cluster)
 rows<-rbind(rows,data.frame(case='local_SeuratObject_getter',strict_identical=identical(aa,b),values_identical=identical(unname(aa),unname(b)),left_named=!is.null(names(aa)),right_named=!is.null(names(b)),actual_study_data=FALSE))
}
write.csv(rows,file.path(out,'na_attribute_fixture.csv'),row.names=FALSE)
writeLines(c(paste('R',getRversion()),if(requireNamespace('SeuratObject',quietly=TRUE))paste('SeuratObject',packageVersion('SeuratObject')) else 'SeuratObject NOT_AVAILABLE',capture.output(sessionInfo()),'This reproduces a possible attribute-only failure. It does not validate actual classification values.'),file.path(out,'na_attribute_fixture_session.txt'))
print(rows)
