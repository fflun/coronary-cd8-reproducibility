# Controller explicit single extra read; only original embedding export.
suppressPackageStartupMessages({library(SeuratObject);library(jsonlite);library(digest)})
p<-'/home/data/t130627/coronary_Tcell/atlas/objects/atlas_CD8_only_provisional_v1.rds'
expected<-'52cf5371482f82c5d12d9af7dd782252395f3ef00e100611893b40808a134634'
pre<-digest(file=p,algo='sha256');stopifnot(pre==expected)
ob<-readRDS(p);keys<-colnames(ob);old<-read.csv('../partition.csv',stringsAsFactors=FALSE)$barcode
em<-Embeddings(ob,'cd8_umap_harmony');stopifnot(identical(keys,old),identical(rownames(em),keys),identical(dim(em),c(16323L,2L)),all(is.finite(em)))
stopifnot(!file.exists('original_umap.csv'));write.csv(data.frame(barcode=keys,em), 'original_umap.csv',row.names=FALSE)
post<-digest(file=p,algo='sha256');stopifnot(post==pre)
write_json(list(status='AUTHORIZED_EMBEDDING_EXPORT_COMPLETE',pid=Sys.getpid(),original_RDS_reads_this_operation=1,original_RDS_reads_total=2,source_pre=pre,source_post=post,source_unchanged=TRUE,ordered_barcodes_equal=TRUE,dim=dim(em),all_finite=TRUE,sidecar_sha256=digest(file='original_umap.csv',algo='sha256'),reduction_object_sha256=digest(ob[['cd8_umap_harmony']],algo='sha256'),new_embedding=FALSE,new_clustering=FALSE),'embedding_receipt.json',auto_unbox=TRUE,pretty=TRUE)
