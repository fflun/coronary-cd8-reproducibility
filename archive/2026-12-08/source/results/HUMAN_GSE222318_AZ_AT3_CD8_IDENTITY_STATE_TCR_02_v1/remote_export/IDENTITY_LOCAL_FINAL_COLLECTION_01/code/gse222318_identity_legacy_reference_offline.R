args<-commandArgs(TRUE);root<-args[1];setwd(root)
.libPaths(c(file.path(root,"private_R_library"),.libPaths()))
suppressPackageStartupMessages(library(celldex))
suppressPackageStartupMessages(library(ExperimentHub))
library(jsonlite)
stopifnot(fromJSON("receipts/SYNTHETIC_PREFLIGHT.json")$status=="SYNTHETIC_PASS")
stopifnot(as.character(packageVersion("celldex"))=="1.20.0")
options(timeout=180)
cache<-file.path(root,"experimenthub_monaco_cache")
dir.create(cache,showWarnings=FALSE)
setExperimentHubOption("CACHE",cache);setExperimentHubOption("ASK",FALSE)
setExperimentHubOption("LOCAL",TRUE)
# Official cache API installs the downloaded label object; no HTTP occurs here.
bfc<-BiocFileCache::BiocFileCache(cache,ask=FALSE)
stopifnot(!any(BiocFileCache::bfcinfo(bfc)$rname=="EH3497 : 3513"))
BiocFileCache::bfcadd(bfc,rname="EH3497 : 3513",fpath=file.path(root,"sources/MONACO_coldata_EH3497.rds"),
                     rtype="local",action="copy")

started<-format(Sys.time(),tz="UTC",usetz=TRUE)
writeLines(deparse(celldex::MonacoImmuneData),"sources/MONACO_OFFICIAL_LEGACY_LOADER.R")
writeLines(c(
 "https://github.com/SingleR-inc/celldex/blob/master/R/MonacoImmuneData.R",
 "https://raw.githubusercontent.com/SingleR-inc/celldex/master/scripts/monaco_immune/2024-02-26.Rmd",
 "Installed celldex 1.20.0: legacy=TRUE selects ExperimentHub version 1.0.0.",
 "Official migration assembles the same 1.0.0 logcounts/coldata plus bundled monaco.tsv ontology; no renormalization.",
 "Source lineage supports equivalence; no bytewise comparison with unavailable gypsum HDF5 is claimed."
),"sources/MONACO_LEGACY_PROVENANCE.txt")
tryCatch({
 # Official supported reader, unchanged. No gypsum request and no outer retry.
 ref<-withCallingHandlers(celldex::MonacoImmuneData(ensembl=FALSE,cell.ont="all",legacy=TRUE),
   warning=function(w){if(grepl("403|401|Forbidden|Unauthorized|Permission denied",conditionMessage(w),ignore.case=TRUE))stop(conditionMessage(w))})
 hub<-ExperimentHub(cache=cache,ask=FALSE,localHub=TRUE)
 paths<-paste0("celldex/monaco_immune/1.0.0/",c("logcounts.rds","coldata.rds"))
 idx<-match(paths,hub$rdatapath);stopifnot(!anyNA(idx))
 hh<-hub[idx];meta<-as.data.frame(S4Vectors::mcols(hh));meta$hub_id<-names(hh)
 for(k in names(meta))if(is.list(meta[[k]]))meta[[k]]<-vapply(meta[[k]],paste,collapse=";",FUN.VALUE=character(1))
 write.csv(meta,"sources/MONACO_EXPERIMENTHUB_RECORDS.csv",row.names=FALSE)
 stopifnot(setequal(names(hh),c("EH3496","EH3497")))
 publisher<-fromJSON("sources/MONACO_PUBLISHER_METADATA.json",simplifyVector=FALSE)
 desc<-strsplit(publisher[["_bioconductor.json"]]$description,"\n",fixed=TRUE)[[1]]
 expected<-sub("^- ","",desc[startsWith(desc,"- ")])
 expected_main<-expected[seq_len(10)];expected_fine<-expected[11:39]
 x<-SummarizedExperiment::assay(ref,"logcounts")
 checks<-data.frame(check=c("genes_46077","samples_114","unique_gene_symbols","unique_sample_names",
  "main_labels_match_official_10","fine_labels_match_official_29","finite_logcounts","nonnegative_logcounts","fractional_logcounts_present",
  "coldata_order_matches_assay","same_ExperimentHub_ids"),
 pass=c(nrow(ref)==46077,ncol(ref)==114,!anyDuplicated(rownames(ref)),!anyDuplicated(colnames(ref)),
  setequal(as.character(ref$label.main),expected_main),setequal(as.character(ref$label.fine),expected_fine),
  all(is.finite(x)),all(x>=0),any(abs(x-round(x))>1e-8),
  identical(rownames(colData(ref)),colnames(x)),setequal(names(hh),c("EH3496","EH3497"))))
 write.csv(checks,"sources/MONACO_LEGACY_CONTENT_CHECKS.csv",row.names=FALSE)
 stopifnot(all(checks$pass))
 # Validate the installed ontology mapping exactly; no filtering or conversion.
 mapping<-read.delim(system.file("mapping","monaco.tsv",package="celldex",mustWork=TRUE),header=FALSE,stringsAsFactors=FALSE)
 ont<-mapping[match(ref$label.fine,mapping[,1]),2];ont[ont==""]<-NA_character_
 stopifnot(identical(as.character(ref$label.ont),ont))
 reference_path<-"sources/MONACO_IMMUNE_EXPERIMENTHUB_1_0_0.rds"
 saveRDS(ref,reference_path)
 write.csv(as.data.frame(colData(ref)),"sources/MONACO_REFERENCE_LABELS.csv")
 write.csv(data.frame(gene=rownames(ref)),"sources/MONACO_REFERENCE_GENE_ORDER.csv",row.names=FALSE)
 write.csv(data.frame(sample=colnames(x),min=apply(x,2,min),max=apply(x,2,max),
  median=apply(x,2,median),inverse_log2p1_sum=colSums(2^x-1)),
  "sources/MONACO_EXPRESSION_SCALE_DIAGNOSTICS.csv",row.names=FALSE)
 writeLines(capture.output(sessionInfo()),"preflight/LEGACY_REFERENCE_SESSIONINFO.txt")
 cachefiles<-list.files(cache,recursive=TRUE,full.names=TRUE)
 cachefiles<-cachefiles[!file.info(cachefiles)$isdir]
 write.csv(data.frame(path=cachefiles,bytes=file.info(cachefiles)$size,
  actual_sha256=vapply(cachefiles,function(p)digest::digest(file=p,algo="sha256"),character(1))),
  "sources/MONACO_EXPERIMENTHUB_CACHE_MANIFEST.csv",row.names=FALSE)
 record<-list(status="PASS",route="official celldex::MonacoImmuneData(legacy=TRUE), completed offline EH cache",
  reference_path=reference_path,reference_source_version="ExperimentHub monaco_immune 1.0.0",
  ExperimentHub_snapshot=as.character(snapshotDate(hub)),ExperimentHub_ids=names(hh),
  corresponding_gypsum_snapshot="2024-02-26",rows=nrow(ref),columns=ncol(ref),
  main=as.list(table(ref$label.main)),fine=as.list(table(ref$label.fine)),
  declared_scale="log2-normalized TPM; unchanged official reader and migration source",
  expression_min=min(x),expression_max=max(x),
  assay_R_serialization_sha256=digest::digest(x,algo="sha256"),
  reference_sha256=digest::digest(file=reference_path,algo="sha256"),
  reference_md5=unname(tools::md5sum(reference_path)),
  data_lineage_basis="official migration from same versioned ExperimentHub records plus observed structural/label/scale checks; not a measured cross-backend value equality claim",
  ontology_mapping_sha256=digest::digest(file=system.file("mapping","monaco.tsv",package="celldex"),algo="sha256"),
  ontology_limitation="ontology matches installed celldex 1.20.0 mapping; not directly compared with unavailable gypsum column_data",
  packages=as.list(vapply(c("celldex","ExperimentHub","AnnotationHub","BiocFileCache"),function(p)as.character(packageVersion(p)),character(1))),
  bytewise_gypsum_comparison="NOT_POSSIBLE_UNAVAILABLE_HDF5; different packaging checksum not compared",
  start_UTC=started,end_UTC=format(Sys.time(),tz="UTC",usetz=TRUE))
 write_json(record,"receipts/LEGACY_REFERENCE_PASS.json",auto_unbox=TRUE,pretty=TRUE)
 write_json(record,"receipts/ENVIRONMENT_REFERENCE_PASS.json",auto_unbox=TRUE,pretty=TRUE)
 cat("LEGACY_REFERENCE_PASS\n")
},error=function(e){
 write_json(list(status="STOP",error=conditionMessage(e),start_UTC=started,
  end_UTC=format(Sys.time(),tz="UTC",usetz=TRUE),automatic_retry=FALSE),
  "receipts/LEGACY_REFERENCE_OFFLINE_STOP.json",auto_unbox=TRUE,pretty=TRUE)
 stop(e)
})
