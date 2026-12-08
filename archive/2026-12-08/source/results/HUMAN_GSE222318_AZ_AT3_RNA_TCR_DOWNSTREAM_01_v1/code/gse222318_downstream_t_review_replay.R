args<-commandArgs(trailingOnly=TRUE);setwd(args[1])
dir.create("reports",showWarnings=FALSE)
library(jsonlite);library(Seurat);library(DoubletFinder)
# Finish only the missing administrative closeout of completed RNA calculation.
old<-read_json("receipts/RNA_STAGE.json")
stopifnot(old$status %in% c("PASS","FAILED"))
if(old$status=="FAILED"){
 stopifnot(old$error=="cannot open the connection")
 file.copy("receipts/RNA_STAGE.json","receipts/RNA_STAGE.initial_closeout_failure.json",overwrite=FALSE)
}
required<-c("objects/ALLCELL_SINGLET.rds","tables/ALLCELL_MARKERS.csv","tables/ALLCELL_PANEL.csv",
            "figures/02_ALLCELL_clusters.png","figures/03_ALLCELL_markers.pdf")
stopifnot(all(file.exists(required)))
writeLines(c("Technical closeout session; scientific objects and marker results reused unchanged.",
             capture.output(sessionInfo())),"reports/RNA_SESSIONINFO.txt")
o<-readRDS("objects/ALLCELL_SINGLET.rds")
write_json(list(status="PASS",stage="ALLCELL_REVIEW_READY",singlets=ncol(o),
                clusters=as.list(table(Idents(o))),markers=nrow(read.csv("tables/ALLCELL_MARKERS.csv")),
                correction="Created missing reports directory; only sessionInfo and receipt closeout resumed; no model rerun"),
           "receipts/RNA_STAGE.json",auto_unbox=TRUE,pretty=TRUE,digits=NA)
source("code/gse222318_downstream_subcluster_common.R")
labels<-c("0"="CD8_T_like","1"="FABP4_macrophage","2"="S100A8_FCN1_monocyte",
          "3"="CD4_T_like","4"="PPBP_associated_myeloid","5"="CD8_T_like",
          "6"="NK_like","7"="C1QC_macrophage","8"="NK_cytotoxic_T_mixed",
          "9"="Stromal_T_mixed_unresolved","10"="IFN_myeloid","11"="B_cell",
          "12"="CD1C_dendritic","13"="Mast_cell")
reasons<-c("0"="CD3D/E 76.8/93.5%; CD8A/B86.3/63.4%; CD4 2.4%; low FCER1G/LYZ",
 "1"="FABP4 CD36 CD163; FCER1G97.9 LYZ84.9%; T markers absent",
 "2"="S100A8/A9/A12 FCN1 LYZ; T markers absent",
 "3"="CD3D/E70.5/90.1%; CD4 CD40LG MAL CCR6 IL7R; lower CD8A/B",
 "4"="PPBP PF4V1 CXCL5 plus FCER1G96.3 LYZ75%; platelet/myeloid mixture flagged",
 "5"="CD3D/E78.4/93.5%; CD8A/B81.8/70.1%; CD4 3.9%; low myeloid markers",
 "6"="KLRD1 NKG7 FCER1G KIR/TRDC; CD3D4.5 CD8B0.9%; broad review only",
 "7"="C1QA/B/C SELENOP FOLR2; FCER1G97.5%; T markers absent",
 "8"="FGFBP2 GNLY KLRD1 KIR; partial CD3D/CD8B; resolve within broad lymphoid pool",
 "9"="COL1A2 COL3A1 C1S CCN1 with partial CD3/CD8; unresolved mixture; not primary CD8",
 "10"="IFIT1/2/3 ISG15 plus FCER1G98.2 LST1/LYZ; T markers absent",
 "11"="CD79A MS4A1 CD19 PAX5 immunoglobulin genes",
 "12"="CD1B/C/E FCER1A CLEC10A CCL17/22",
 "13"="TPSAB1 TPSB2 CPA3 MS4A2 HDC")
stopifnot(setequal(unique(as.character(o$seurat_clusters)),names(labels)))
o$allcell_cluster<-as.character(o$seurat_clusters)
o$allcell_type<-unname(labels[o$allcell_cluster])
write.csv(o[[]],"tables/ALLCELL_ANNOTATED_METADATA.csv")
write.csv(data.frame(cluster=names(labels),label=labels,reason=reasons[names(labels)]),
          "tables/ALLCELL_ANNOTATION_REVIEW.csv",row.names=FALSE)
saveRDS(o,"objects/ALLCELL_ANNOTATED.rds")
p<-DimPlot(o,group.by="allcell_type",label=TRUE,repel=TRUE)+ggtitle("AZ-AT3 all-cell annotation; mixed labels retained")+
 labs(caption="GSE222318 AZ-AT3; 4484 RNA singlets; one donor. Seurat5.5.1/DoubletFinder2.0.6; multi-marker review.")
for(ext in c("png","pdf"))ggsave(paste0("figures/02b_ALLCELL_annotated.",ext),p,width=13,height=8,dpi=220)
# Includes NK-like and stromal/T-mixed clusters for contamination/lineage resolution.
# This review pool is deliberately not reported as confirmed T-cell count.
pool<-subset(o,cells=colnames(o)[o$allcell_cluster %in% c("0","3","5","6","8","9")])
write_json(list(status="RUNNING",stage="T_NK_MIXED_REVIEW_POOL",cells=ncol(pool),
                initial_clusters=c("0","3","5","6","8","9")),
           "receipts/T_SUBSET_STAGE.json",auto_unbox=TRUE,pretty=TRUE)
tryCatch({
 subcluster(pool,"T_SUBSET",t_panel)
},error=function(e){write_json(list(status="FAILED",error=conditionMessage(e)),"receipts/T_SUBSET_FAILED.json",auto_unbox=TRUE);stop(e)})
