# Server-only paths for the revised T-cell workflow.
# Do not overwrite the original objects or the prior results.

paths <- list(
  project = "/home/data/t130627/coronary_Tcell",
  revision = "/home/data/t130627/coronary_Tcell/revision_v4",
  gse196943 = "/home/data/t130627/project_TLO/data_raw/ASCVD/unused/GSE196943_gz/GSE196943",
  gse184073_raw = "/home/data/t130627/project_TLO/data_raw/ASCVD/GSE184073"
)

paths$objects <- file.path(paths$revision, "objects")
paths$tables <- file.path(paths$revision, "results", "tables")
paths$figures <- file.path(paths$revision, "results", "figures")
paths$logs <- file.path(paths$revision, "logs")

paths$gse314596_t <- file.path(paths$project, "GSE314596_TCells_annotated.rds")
paths$gse314596_cd8 <- file.path(paths$project, "GSE314596_CD8_purified.rds")
paths$gse184073 <- file.path(paths$project, "GSE184073_merged_raw.rds")
paths$gse218166_t <- file.path(paths$project, "GSE218166_TCells_annotated.rds")
paths$four_t <- file.path(paths$project, "four_ds_TCells_annotated_v3.rds")
paths$gse196943_counts <- file.path(paths$gse196943, "GSE196943_counts_matrix.txt")
paths$gse196943_norm <- file.path(paths$gse196943, "GSE196943_norm_matrix.txt")

for (d in c(paths$objects, paths$tables, paths$figures, paths$logs)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

cat("revision_v4 paths loaded\n")
cat("project:", paths$project, "\n")
cat("revision:", paths$revision, "\n")
