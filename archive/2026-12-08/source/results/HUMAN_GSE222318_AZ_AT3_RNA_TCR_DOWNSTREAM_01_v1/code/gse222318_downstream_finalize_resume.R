args<-commandArgs(trailingOnly=TRUE);setwd(args[1])
library(jsonlite);library(Seurat);library(ggplot2);library(patchwork);library(methods);library(plyr);library(data.table)
ggsave<-function(...,bg="white")ggplot2::ggsave(...,bg=bg)
prior<-read_json("receipts/FINAL_STAGE.json")
stopifnot(prior$status=="FAILED",grepl("clonotype.data",prior$error,fixed=TRUE))
file.copy("receipts/FINAL_STAGE.json","receipts/FINAL_STAGE.initial_export_failure.json",overwrite=FALSE)
sys.source("sources/STARTRAC/R/functions.R",envir=.GlobalEnv)
sys.source("sources/STARTRAC/R/startrac.R",envir=.GlobalEnv)
source("code/gse222318_startrac_interface.R")
source("code/gse222318_downstream_plot_refresh.R")
tryCatch({
 # Verify actual public return-object interface on synthetic cells first.
 syn<-data.frame(Cell_Name=paste0("s",1:8),clone.id=c("a","a","b","c","a","d","e","f"),
                 patient="synthetic",majorCluster=rep(c("A","B"),each=4),loc="one")
 test<-Startrac.run(syn,proj="synthetic",cores=1,n.perm=NULL,verbose=1)
 stopifnot(inherits(test,"StartracOut"),length(test@objects)==1,
           nrow(test@objects[[1]]@clonotype.data)==6)
 write_json(list(status="PASS",returned_class=class(test),clone_slot="objects[[1]]@clonotype.data",
                 research_objects_read=FALSE),"preflight/STARTRAC_EXPORT_INTERFACE.json",auto_unbox=TRUE,pretty=TRUE)
 old_cluster<-read.csv("tables/STARTRAC_CLUSTER_RAW.csv",check.names=FALSE)
 old_pair<-read.csv("tables/STARTRAC_PAIRWISE_SHARING_RAW.csv",row.names=1,check.names=FALSE)
 stinput<-read.csv("tables/STARTRAC_INPUT.csv")
 st<-Startrac.run(stinput,proj="AZ-AT3",cores=1,n.perm=NULL,verbose=1)
 stopifnot(isTRUE(all.equal(st@cluster.data,old_cluster,check.attributes=FALSE,tolerance=1e-12)),
           isTRUE(all.equal(st@pIndex.tran,old_pair,check.attributes=FALSE,tolerance=1e-12)))
 # Existing cluster/pairwise tables are deliberately not rewritten.
 write.csv(st@objects[[1]]@clonotype.data,"tables/STARTRAC_CLONE_RAW.csv",row.names=FALSE)
 saveRDS(st,"objects/STARTRAC.rds")
 write_json(list(status="PASS",correction="Correct StartracOut nested clone output path",
                 cluster_and_pairwise_values_unchanged=TRUE,RNA_models_rerun=FALSE,
                 minimal_recalculation="Official deterministic STARTRAC on saved 849-row input solely to recover unsaved object"),
            "receipts/STARTRAC_EXPORT_REPAIR.json",auto_unbox=TRUE,pretty=TRUE)
 o<-readRDS("objects/CD8_ANNOTATED_TCR.rds")
 z<-read.csv("tables/CD8_RNA_TCR_METADATA.csv")
 eligible<-tolower(as.character(z$paired_primary))=="true"
 coverage<-read.csv("tables/CD8_STATE_TCR_COVERAGE.csv")
 ct<-read.csv("tables/PAIRED_CD8_CLONES.csv");bt<-read.csv("tables/TRB_SENSITIVITY_CD8_CLONES.csv")
 shared<-read.csv("tables/PAIRED_STATE_SHARING.csv")
 ledger<-read.csv("tables/ALL_RNA_EXCLUSION_LEDGER.csv")
 df<-read.csv("tables/QC_PASS_DOUBLET_LABELS.csv",row.names=1)
 ac<-read.csv("tables/ALLCELL_ANNOTATED_METADATA.csv",row.names=1)
 tc<-read.csv("tables/T_SUBSET_ANNOTATED_METADATA.csv",row.names=1)
 # Reuse only the original prepared rendering/summary block; no RNA model or join is repeated.
 code<-readLines("code/gse222318_downstream_finalize_common_v2.R")
 begin<-grep("^ # Raw package tables retain migration",code)
 stopifnot(length(begin)==1,tail(code,1)=="}")
 eval(parse(text=paste(code[begin:(length(code)-1)],collapse="\n")))
 refresh_plots()
 write_json(list(status="PASS",stage="RNA_TCR_ANALYSIS_AND_PLOTS_COMPLETE",time=format(Sys.time(),tz="UTC",usetz=TRUE),
                 annotation="Operational RNA CD8-enriched clusters; not purified cells or validated Tpex"),
            "receipts/FINAL_STAGE.json",auto_unbox=TRUE,pretty=TRUE)
},error=function(e){write_json(list(status="FAILED",error=conditionMessage(e)),
                             "receipts/FINAL_STAGE.json",auto_unbox=TRUE,pretty=TRUE);stop(e)})
