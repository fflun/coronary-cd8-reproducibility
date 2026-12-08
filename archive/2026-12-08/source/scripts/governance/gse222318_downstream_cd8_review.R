args<-commandArgs(trailingOnly=TRUE);setwd(args[1])
source("code/gse222318_downstream_subcluster_common.R")
ggsave<-function(...,bg="white")ggplot2::ggsave(...,bg=bg)
stopifnot(read_json("receipts/T_SUBSET_COMPLETE.json")$status=="PASS")
o<-readRDS("objects/T_SUBSET.rds")
labels<-c("0"="CD8_T_dominant","1"="CD8_T_dominant","2"="CD4_T_like",
          "3"="NK_gamma_delta_like_unresolved","4"="NK_cytotoxic_T_unresolved",
          "5"="T_myeloid_mixed_unresolved","6"="Stromal","7"="Cycling_T_CD8_enriched")
notes<-c("0"="CD3D/E76.9/93.5%; CD8A/B85.9/62.0%; CD4 2.5%; low myeloid; TRDC1.8%",
 "1"="CD3D/E75.5/93.0%; CD8A/B66.9/54.0%; CD4 8.1%; low myeloid; TRDC0.8%; refine CD8 states",
 "2"="CD4 CCR6 MAL IL7R CD40LG CTLA4; CD8A/B7.2/5.5%",
 "3"="KLRD1 FCER1G TRDC; CD3D4.1/CD8B0.9%; not confidently conventional CD8",
 "4"="FGFBP2 FCGR3A KIR GNLY; CD8B14.8/CD3D21.3%; ambiguous NK/cytotoxic-T; excluded primary",
 "5"="CSF3R FCGR3B FPR1 S100P with T markers; FCER1G36.7 LST1 33.3%; mixed-contamination flag",
 "6"="COL1A2 C1S CCN1/2 COL15A1; T/CD8 markers nearly absent",
 "7"="MKI67 BIRC5 TOP2A; CD3D/E89.3/96.4%; CD8A/B64.3/57.1%; CD4 14.3%; CD8-enriched cycling candidate")
o$T_cluster<-as.character(o$seurat_clusters)
o$T_annotation<-unname(labels[o$T_cluster])
write.csv(o[[]],"tables/T_SUBSET_ANNOTATED_METADATA.csv")
write.csv(data.frame(cluster=names(labels),label=labels,reason=notes[names(labels)]),
          "tables/T_LINEAGE_ANNOTATION_REVIEW.csv",row.names=FALSE)
saveRDS(o,"objects/T_SUBSET_ANNOTATED.rds")
pool<-subset(o,cells=colnames(o)[o$T_cluster %in% c("0","1","7")])
write_json(list(status="RUNNING",stage="CD8_CANDIDATE_STATE_REVIEW",cells=ncol(pool),T_clusters=c("0","1","7"),
                TCR_used_for_selection=FALSE),"receipts/CD8_SUBSET_STAGE.json",auto_unbox=TRUE,pretty=TRUE)
tryCatch({
 subcluster(pool,"CD8_SUBSET",cd8_panel)
},error=function(e){write_json(list(status="FAILED",error=conditionMessage(e)),"receipts/CD8_SUBSET_FAILED.json",auto_unbox=TRUE);stop(e)})
