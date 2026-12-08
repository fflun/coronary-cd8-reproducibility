# UMAP figures for revision_v6. Read-only RDS. Write PNG only.
.libPaths("/home/data/t130627/R_libs")
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})

base <- "/home/data/t130627/coronary_Tcell"
out <- file.path(base, "revision_v6", "results", "figures")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
tab <- file.path(base, "revision_v6", "results", "tables")

theme_umap <- function() {
  theme_bw(base_size = 11) +
    theme(
      panel.grid = element_blank(),
      legend.title = element_text(size = 9),
      legend.text = element_text(size = 8),
      plot.title = element_text(size = 12, face = "bold"),
      plot.subtitle = element_text(size = 8, color = "grey30")
    )
}

save_umap <- function(p, name, w = 7.2, h = 5.4) {
  ggsave(file.path(out, name), p, width = w, height = h, dpi = 180, bg = "white")
  cat("WROTE", name, "\n")
}

plot_standalone <- function(rds, csv, title, outfile, pt = 0.6) {
  obj <- readRDS(rds)
  ann <- read.csv(csv, stringsAsFactors = FALSE)
  lab <- ann$final_subtype[match(colnames(obj), ann$barcode)]
  lab[is.na(lab)] <- "unmatched"
  obj$plot_lab <- lab
  p <- DimPlot(obj, reduction = "umap", group.by = "plot_lab", pt.size = pt, label = FALSE) +
    ggtitle(title, subtitle = paste0("n = ", ncol(obj), " | revision_v6 labels")) +
    theme_umap() +
    coord_fixed()
  save_umap(p, outfile)
  rm(obj); gc()
}

plot_standalone(
  file.path(base, "revision_v6", "objects", "GSE131778_standalone_Tcells.rds"),
  file.path(tab, "GSE131778_standalone_Tcell_annotation.csv"),
  "GSE131778 T cells", "FigU_GSE131778_T_UMAP.png", pt = 1.1)
plot_standalone(
  file.path(base, "revision_v6", "objects", "GSE184073_standalone_Tcells.rds"),
  file.path(tab, "GSE184073_standalone_Tcell_annotation.csv"),
  "GSE184073 T cells", "FigU_GSE184073_T_UMAP.png")
plot_standalone(
  file.path(base, "revision_v6", "objects", "GSE198750_standalone_Tcells.rds"),
  file.path(tab, "GSE198750_standalone_Tcell_annotation.csv"),
  "GSE198750 T cells", "FigU_GSE198750_T_UMAP.png", pt = 0.35)
plot_standalone(
  file.path(base, "revision_v6", "objects", "GSE317680_standalone_Tcells.rds"),
  file.path(tab, "GSE317680_standalone_Tcell_annotation.csv"),
  "GSE317680 T cells", "FigU_GSE317680_T_UMAP.png", pt = 1.4)

# GSE314596 CD8 from unified object + v6 labels
u <- readRDS(file.path(base, "revision_v4", "objects", "unified_CD8_annotated.rds"))
ann <- read.csv(file.path(tab, "revision_v6_six_dataset_CD8_annotation.csv"), stringsAsFactors = FALSE)
ann <- ann[ann$dataset == "GSE314596", ]
idx <- match(colnames(u), ann$barcode)
u$v6_state <- ann$final_subtype[idx]
u$v6_state[is.na(u$v6_state)] <- "not_GSE314596"
keep <- which(u$dataset == "GSE314596")
sub <- subset(u, cells = colnames(u)[keep])
p1 <- DimPlot(sub, reduction = "umap", group.by = "v6_state", pt.size = 0.25, label = FALSE) +
  ggtitle("GSE314596 locked CD8", subtitle = "unified CD8 UMAP | n = 13,720 | revision_v6") +
  theme_umap() + coord_fixed()
save_umap(p1, "FigU_GSE314596_CD8_state_UMAP.png", w = 8.0, h = 5.6)

stem <- ifelse(sub$v6_state == "CD8_stemlike_candidate", "stem-like 664", "other CD8")
sub$stem_lab <- stem
p2 <- DimPlot(sub, reduction = "umap", group.by = "stem_lab", pt.size = 0.25, cols = c("other CD8" = "grey80", "stem-like 664" = "#1B9E77")) +
  ggtitle("GSE314596 stem-like candidate", subtitle = "664 cells on unified CD8 UMAP") +
  theme_umap() + coord_fixed()
save_umap(p2, "FigU_GSE314596_stem664_UMAP.png", w = 7.4, h = 5.4)
rm(u, sub); gc()

# GSE218166: original T object UMAP colored by v6 cell-level labels
t218 <- readRDS(file.path(base, "GSE218166_TCells_annotated.rds"))
a218 <- read.csv(file.path(tab, "GSE218166_standalone_Tcell_annotation.csv"), stringsAsFactors = FALSE)
idx <- match(colnames(t218), a218$barcode)
t218$v6_subtype <- a218$final_subtype[idx]
t218$v6_subtype[is.na(t218$v6_subtype)] <- "unmatched"
red <- if ("umap" %in% names(t218@reductions)) "umap" else names(t218@reductions)[grepl("umap", names(t218@reductions), ignore.case = TRUE)][1]
if (!is.na(red) && length(red)) {
  p3 <- DimPlot(t218, reduction = red, group.by = "v6_subtype", pt.size = 0.8, label = FALSE) +
    ggtitle("GSE218166 cell-level labels", subtitle = "all Low confidence | plate-seq") +
    theme_umap() + coord_fixed()
  save_umap(p3, "FigU_GSE218166_T_UMAP.png")
} else {
  cat("NO_UMAP_218166 reductions:", paste(names(t218@reductions), collapse = ","), "\n")
}
cat("UMAP_DONE\n")
