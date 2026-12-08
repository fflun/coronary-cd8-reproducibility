args<-commandArgs(TRUE);root<-args[1];setwd(root);.libPaths(c(file.path(root,"private_R_library"),.libPaths()))
library(celldex);library(jsonlite)
stopifnot(fromJSON("receipts/SYNTHETIC_PREFLIGHT.json")$status=="SYNTHETIC_PASS")
stopifnot(!file.exists("receipts/ENVIRONMENT_REFERENCE_PASS.json"))
cache<-file.path(root,"sources/MONACO_GYPSUM_LOCAL_20240226")
manifest<-fromJSON(file.path(cache,"..manifest"),simplifyVector=FALSE)
checks<-do.call(rbind,lapply(names(manifest),function(n){p<-file.path(cache,n);data.frame(file=n,expected_bytes=manifest[[n]]$size,actual_bytes=file.info(p)$size,expected_md5=manifest[[n]]$md5sum,actual_md5=unname(tools::md5sum(p)))}))
checks$pass<-checks$expected_bytes==checks$actual_bytes & checks$expected_md5==checks$actual_md5
write.csv(checks,"sources/MONACO_PUBLISHER_CHECKSUM_CHECK.csv",row.names=FALSE);stopifnot(nrow(checks)==9,all(checks$pass))
writeLines(deparse(celldex::fetchReference),"sources/MONACO_FETCHREFERENCE_INSTALLED_SOURCE.R")
# Minimal I/O adaptation: preserve official fetchReference's complete offline
# loader tail; replace only network saveVersion with the verified local path.
load_offline<-function(path){
 old<-alabaster.base::altReadObjectFunction(get("cdLoadObject",asNamespace("celldex")))
 on.exit(alabaster.base::altReadObjectFunction(old))
 alabaster.base::altReadObject(path,celldex.realize.assays=TRUE)
}
ref<-load_offline(cache)
stopifnot(nrow(ref)==46077,ncol(ref)==114,!anyDuplicated(rownames(ref)),!anyDuplicated(colnames(ref)),
 all(c("label.main","label.fine")%in%names(colData(ref))),length(unique(ref$label.main))==10,
 length(unique(ref$label.fine))==29,!anyNA(ref$label.main),!anyNA(ref$label.fine))
expr<-assay(ref,"logcounts")
stopifnot(all(is.finite(expr)),all(expr>=0))
cd8<-c("Naive CD8 T cells","Central memory CD8 T cells","Effector memory CD8 T cells","Terminal effector CD8 T cells")
stopifnot("CD8+ T cells"%in%ref$label.main,all(cd8%in%ref$label.fine))
saveRDS(ref,"sources/MONACO_IMMUNE_2024_02_26.rds")
writeLines(capture.output(metadata(ref)),"sources/MONACO_METADATA.txt")
write.csv(as.data.frame(colData(ref)),"sources/MONACO_REFERENCE_LABELS.csv")
writeLines(capture.output(sessionInfo()),"preflight/SESSIONINFO_REFERENCE_LOCAL.txt")
write_json(list(status="PASS",time_UTC=format(Sys.time(),tz="UTC",usetz=TRUE),
 rows=nrow(ref),columns=ncol(ref),main=as.list(table(ref$label.main)),fine=as.list(table(ref$label.fine)),
 route="Verified official Gypsum 2024-02-26 component bytes; official celldex offline loader tail",
 reference_path="sources/MONACO_IMMUNE_2024_02_26.rds",reference_name="monaco_immune",reference_version="2024-02-26",
 celldex_version=as.character(packageVersion("celldex")),SingleR_version=as.character(packageVersion("SingleR")),
 expression_range=range(expr),source_scale="log2-normalized TPM (Monaco official reference)",
 reference_md5=unname(tools::md5sum("sources/MONACO_IMMUNE_2024_02_26.rds")),
 reference_sha256=digest::digest(file="sources/MONACO_IMMUNE_2024_02_26.rds",algo="sha256"),
 publisher_components_verified=9,external_network_used=FALSE),
 "receipts/ENVIRONMENT_REFERENCE_PASS.json",auto_unbox=TRUE,pretty=TRUE)
