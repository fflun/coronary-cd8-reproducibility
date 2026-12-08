suppressPackageStartupMessages(library(Seurat))
source("paths_server.R")

merged <- readRDS(file.path(paths$objects, "unified_Tcells_integrated.rds"))
DefaultAssay(merged) <- "RNA"
if (inherits(merged[["RNA"]], "Assay5") && length(Layers(merged, assay = "RNA")) > 1) {
  merged <- JoinLayers(merged)
}
data <- GetAssayData(merged, assay = "RNA", layer = "data")

pct <- function(g, cells) round(100 * mean(data[g, cells] > 0), 1)
present <- intersect(c("CD3E","CD8A","CD8B","CD4","TRDC","TRGC1","TRGC2","SLC4A10","KLRB1",
                       "FOXP3","IL2RA","CTLA4","CCR7","TCF7","SELL","IL7R","GZMK","GZMH","GZMB",
                       "NKG7","GNLY","FGFBP2","KLRD1","CX3CR1","MKI67","NCAM1"), rownames(data))

# per-cluster summaries
cl_tab <- do.call(rbind, lapply(levels(Idents(merged)), function(cl) {
  cells <- WhichCells(merged, idents = cl)
  n <- length(cells)
  data.frame(cluster = cl, n = n,
             CD3E = pct("CD3E", cells), CD8A = pct("CD8A", cells), CD4 = pct("CD4", cells),
             TRDC = pct("TRDC", cells), SLC4A10 = pct("SLC4A10", cells), KLRB1 = pct("KLRB1", cells),
             FOXP3 = pct("FOXP3", cells), IL2RA = pct("IL2RA", cells), CTLA4 = pct("CTLA4", cells),
             CCR7 = pct("CCR7", cells), TCF7 = pct("TCF7", cells), SELL = pct("SELL", cells),
             IL7R = pct("IL7R", cells), GZMK = pct("GZMK", cells), GZMH = pct("GZMH", cells),
             GZMB = pct("GZMB", cells), FGFBP2 = pct("FGFBP2", cells), KLRD1 = pct("KLRD1", cells),
             CX3CR1 = pct("CX3CR1", cells), MKI67 = pct("MKI67", cells), NCAM1 = pct("NCAM1", cells),
             stringsAsFactors = FALSE)
}))

assign_label <- function(r) {
  # panel priority: QC -> gdT -> MAIT -> Treg -> Temra -> Cyto CD8 -> GZMK em -> Naive/Tcm -> CD4 mem -> Other
  if (is.na(r$CD3E) || r$CD3E < 50) return("Low_quality_NKT_mixed")
  if (r$TRDC >= 30) return("gamma_delta_T")
  if (r$SLC4A10 >= 20 & r$KLRB1 >= 80) return("MAIT_like")
  if (r$FOXP3 >= 30 & (r$IL2RA >= 20 | r$CTLA4 >= 25)) return("Treg")
  if (r$FGFBP2 >= 40 & r$GZMH >= 60) return("Temra")
  if (r$MKI67 >= 20) return("Proliferating")
  if (r$CD8A >= 40 & (r$GZMK >= 70 | r$GZMH >= 50 | r$GZMB >= 30)) {
    if (r$GZMK >= 70 & r$GZMH < 50 & r$FGFBP2 < 20) return("GZMK_em_CD8")
    return("Cytotoxic_CD8")
  }
  if (r$CCR7 >= 50 & r$TCF7 >= 50) return("Naive_Tcm")
  if (r$CD4 >= 30 & r$IL7R >= 80) return("Conv_CD4_mem")
  if (r$CD8A >= 40) return("Cytotoxic_CD8_mixed")
  "Other_conventional_T"
}

cl_tab$subtype8 <- vapply(seq_len(nrow(cl_tab)), function(i) assign_label(cl_tab[i, ]), character(1))
write.csv(cl_tab, file.path(paths$tables, "unified_Tcell_cluster_labels.csv"), row.names = FALSE)

# apply labels
lab_map <- setNames(cl_tab$subtype8, cl_tab$cluster)
merged$subtype8_unified <- unname(lab_map[as.character(Idents(merged))])

cat("=== unified 8-subtype counts ===\n")
print(table(merged$subtype8_unified))
cat("\n=== subtype x dataset ===\n")
print(table(merged$subtype8_unified, merged$dataset))

saveRDS(merged, file.path(paths$objects, "unified_Tcells_annotated.rds"))
write.csv(as.data.frame.matrix(table(merged$subtype8_unified, merged$dataset)),
          file.path(paths$tables, "unified_subtype8_x_dataset.csv"))
cat("UNIFIED_ANNOTATION_DONE\n")
