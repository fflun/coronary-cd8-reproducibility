args<-commandArgs(trailingOnly=TRUE);setwd(args[1])
library(jsonlite)
stopifnot(read_json("receipts/CD8_SUBSET_COMPLETE.json")$status=="PASS")
source("code/gse222318_downstream_finalize_common_v2.R")
source("code/gse222318_downstream_plot_refresh.R")
ggsave<-function(...,bg="white")ggplot2::ggsave(...,bg=bg)
state_labels<-c("0"="C0_GZMB_GNLY","1"="C1_CISH_TNF","2"="C2_TNFRSF9_PDCD1","3"="C3_Cycling")
state_notes<-c(
 "0"="CD3D/E77.5/92.4%, CD8A/B86.9/63.9%, CD4 1.2%; GZMB/GNLY relative markers, IL7R71.7%; cytotoxic/memory features coexist, no terminal-effector claim",
 "1"="CD3D/E76.3/93.5%, CD8A/B62.7/51.8%, CD4 9.4%; CISH/TNF/CD27 regulatory-activation markers; weaker CD8 and residual CD4 ambiguity retained; no naive/Tpex label",
 "2"="CD3D/E74.8/94.4%, CD8A/B84.3/59.9%, CD4 4.2%; TNFRSF9/CRTAM/CTLA4/PDCD1 enrichment; activation/checkpoint phenotype does not prove exhaustion",
 "3"="28 cycling T cells, BIRC5/MKI67/CCNA2; CD3D/E89.3/96.4%, CD8A/B64.3/57.1%; CD4/TRDC14.3% each, lineage-enriched not pure; small denominator")
write_json(list(status="RUNNING",stage="PAIRED_CD8_TCR_AND_STARTRAC",time=format(Sys.time(),tz="UTC",usetz=TRUE)),
           "receipts/FINAL_STAGE.json",auto_unbox=TRUE)
tryCatch({
 finalize_cd8(state_labels,state_notes)
 refresh_plots()
 write_json(list(status="PASS",stage="RNA_TCR_ANALYSIS_AND_PLOTS_COMPLETE",time=format(Sys.time(),tz="UTC",usetz=TRUE),
                 annotation="Operational RNA CD8-enriched clusters; not purified cells or validated Tpex",
                 real_models_rerun_after_path_fix=FALSE),
            "receipts/FINAL_STAGE.json",auto_unbox=TRUE,pretty=TRUE)
},error=function(e){write_json(list(status="FAILED",error=conditionMessage(e)),
                             "receipts/FINAL_STAGE.json",auto_unbox=TRUE,pretty=TRUE);stop(e)})
