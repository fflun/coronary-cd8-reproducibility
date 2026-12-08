#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, width = 220)
set.seed(20260903)

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(harmony)
  library(cluster)
  library(RANN)
  library(ggplot2)
  library(patchwork)
})

BASE <- "/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1"
RUN_TAG <- "v6"
OUT_ROOT <- file.path(BASE, "results", paste0("A1_TR1_", RUN_TAG))
TAB_DIR <- file.path(OUT_ROOT, "tables")
FIG_DIR <- file.path(OUT_ROOT, "figures")
OBJ_DIR <- file.path(OUT_ROOT, "objects")
REP_DIR <- file.path(OUT_ROOT, "report")
LOG_DIR <- file.path(OUT_ROOT, "logs")
dir.create(TAB_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(OBJ_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(REP_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(LOG_DIR, recursive = TRUE, showWarnings = FALSE)

ACTIVE_LOG <- file.path(LOG_DIR, paste0("MOUSE-AORTA-META-ATLAS-01-A1-TR1_", RUN_TAG, ".active.log"))
SEALED_LOG <- file.path(LOG_DIR, paste0("MOUSE-AORTA-META-ATLAS-01-A1-TR1_", RUN_TAG, ".sealed.log"))
ERROR_LOG <- file.path(LOG_DIR, paste0("MOUSE-AORTA-META-ATLAS-01-A1-TR1_", RUN_TAG, ".error.log"))

log_msg <- function(...) {
  msg <- paste0("[", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "] ", paste(..., collapse = ""))
  cat(msg, "\n")
  cat(msg, "\n", file = ACTIVE_LOG, append = TRUE)
}

sha256_file <- function(path) {
  if (!file.exists(path)) return(NA_character_)
  z <- tryCatch(system2("sha256sum", path, stdout = TRUE, stderr = TRUE), error = function(e) character())
  if (!length(z)) return(NA_character_)
  sub("[[:space:]].*$", "", z[1])
}

file_record <- function(path, role = NA_character_) {
  fi <- if (file.exists(path)) file.info(path) else NULL
  data.frame(
    role = role,
    path = path,
    exists = file.exists(path),
    bytes = if (is.null(fi)) NA_real_ else as.numeric(fi$size),
    sha256 = sha256_file(path),
    stringsAsFactors = FALSE
  )
}

snapshot_paths <- function(paths, roles = NULL) {
  if (is.null(roles)) roles <- rep(NA_character_, length(paths))
  do.call(rbind, Map(file_record, paths, roles))
}

write_csv <- function(x, filename, row.names = FALSE) {
  path <- file.path(TAB_DIR, filename)
  write.csv(x, path, row.names = row.names, na = "")
  path
}

safe_cor <- function(x, y, method = "pearson") {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3 || sd(x[ok]) == 0 || sd(y[ok]) == 0) return(NA_real_)
  suppressWarnings(cor(x[ok], y[ok], method = method))
}

safe_silhouette <- function(labels, coords) {
  labels <- as.factor(labels)
  if (length(unique(labels)) < 2 || nrow(coords) < 5) return(NA_real_)
  d <- tryCatch(dist(coords), error = function(e) NULL)
  if (is.null(d)) return(NA_real_)
  z <- tryCatch(cluster::silhouette(as.integer(labels), d), error = function(e) NULL)
  if (is.null(z)) return(NA_real_)
  mean(z[, 3], na.rm = TRUE)
}

safe_eta2 <- function(x, group) {
  ok <- is.finite(x) & !is.na(group)
  x <- x[ok]
  group <- as.factor(group[ok])
  if (length(x) < 3 || length(unique(group)) < 2 || var(x) == 0) return(NA_real_)
  mu <- mean(x)
  gm <- tapply(x, group, mean)
  gn <- table(group)
  as.numeric(sum(gn * (gm - mu)^2) / sum((x - mu)^2))
}

matrix_detect <- function(m) {
  if (nrow(m) == 0L) return(rep(NA_integer_, ncol(m)))
  as.numeric(colSums(m > 0))
}

matrix_mean <- function(m) {
  if (nrow(m) == 0L) return(rep(NA_real_, ncol(m)))
  as.numeric(colMeans(m))
}

programs <- list(
  T_lineage = c("Cd3d", "Cd3e", "Cd3g", "Trac"),
  CD8 = c("Cd8a", "Cd8b1"),
  CD4 = c("Cd4"),
  Treg = c("Foxp3", "Il2ra", "Ctla4", "Ikzf2"),
  gdT = c("Trdc", "Trgc1", "Trgc2"),
  NK_like = c("Nkg7", "Klrb1c", "Ncr1", "Klrd1", "Klrk1", "Fcgr3"),
  B = c("Cd19", "Ms4a1", "Cd79a", "Cd79b", "Cd37", "H2-Ab1"),
  myeloid = c("Lyz2", "Cd68", "Adgre1", "Csf1r", "Aif1", "Tyrobp", "Lst1", "Fcer1g", "Ctss", "Lgals3"),
  stromal = c("Pecam1", "Cdh5", "Vwf", "Col1a1", "Dcn", "Lum", "Myh11", "Acta2", "Tagln", "Rgs5"),
  cycling = c("Mki67", "Top2a", "Stmn1", "Tuba1b", "Hmgb2"),
  IFN_stress = c("Isg15", "Ifit1", "Ifit3", "Mx1", "Irf7", "Stat1", "Oas1a", "B2m", "H2-K1", "Fos", "Jun", "Ddit3", "Hspa1a", "Hspa1b", "Atf3"),
  cytotoxic = c("Nkg7", "Ccl5", "Prf1", "Gzmb", "Gzma", "Gzmk", "Gnly")
)

marker_vector <- unique(unlist(programs, use.names = FALSE))
core_program_columns <- c("t_score", "cd8_score", "cd4_score", "treg_score", "gdt_score", "nk_score", "b_score", "myeloid_score", "stromal_score", "cycling_score", "ifn_stress_score", "cytotoxic_score")

status <- "EXECUTOR RETURN / IMPLEMENTATION CONFLICT"
fatal_error <- NULL

log_msg("A1-TR1 ", RUN_TAG, " start; output root = ", OUT_ROOT)
log_msg("Scope firewall: five existing A1 QC checkpoints only; human candidate/supporting files are not read.")

tryCatch({
  authority_dir <- file.path(BASE, "staging", "A1-TR1", "authority")
  taskbook_path <- file.path(authority_dir, "MOUSE-AORTA-META-ATLAS-01-A1-TR1_executor_task.md")
  freeze_path <- file.path(authority_dir, "mouse_aorta_meta_atlas_A1-TR1_task_freeze_v1.csv")
  status_path <- file.path(authority_dir, "STATUS.md")
  adjudication_path <- file.path(authority_dir, "MOUSE-AORTA-META-ATLAS-01-A1_orchestrator_adjudication.md")
  final_decision_path <- file.path(authority_dir, "mouse_aorta_meta_atlas_A1_final_decision_v1.csv")
  authority_paths <- c(taskbook_path, freeze_path, status_path, adjudication_path, final_decision_path)
  authority_roles <- c("frozen_taskbook", "task_freeze", "status_snapshot", "orchestrator_adjudication", "parent_decision")
  authority_integrity <- snapshot_paths(authority_paths, authority_roles)
  if (!isTRUE(authority_integrity$exists[authority_integrity$role == "frozen_taskbook"])) stop("staged taskbook missing")
  if (authority_integrity$bytes[authority_integrity$role == "frozen_taskbook"] != 5267 || authority_integrity$sha256[authority_integrity$role == "frozen_taskbook"] != "82bd7f9c402d58605c144c0e86085fe99fb42429bc26e486d9b1d28b7bb75e9d") {
    stop("taskbook bytes/SHA-256 conflict")
  }
  freeze <- read.csv(freeze_path, stringsAsFactors = FALSE)
  if (!all(c("task_id", "starting_qc_universe") %in% freeze$field)) stop("task freeze schema incomplete")
  if (freeze$value[freeze$field == "task_id"] != "MOUSE-AORTA-META-ATLAS-01-A1-TR1") stop("task id conflict")
  if (as.integer(freeze$value[freeze$field == "starting_qc_universe"]) != 15593) stop("starting universe conflict")
  write.csv(authority_integrity, file.path(TAB_DIR, "authority_integrity.csv"), row.names = FALSE, na = "")
  log_msg("Taskbook integrity PASS; bytes=5267; SHA-256 matched frozen value.")

  parent_manifest_path <- file.path(BASE, "results", "tables", "mouse_aorta_meta_atlas_A1_output_manifest.csv")
  parent_qc_path <- file.path(BASE, "results", "tables", "mouse_aorta_meta_atlas_A1_qc_metrics.csv")
  parent_manifest <- read.csv(parent_manifest_path, stringsAsFactors = FALSE)
  required_parent_rel <- unique(c(
    parent_manifest$relative_path,
    "results/objects/cohort_wang2023_qc.rds",
    "results/objects/cohort_lavillegrand2024_qc.rds",
    "results/objects/cohort_slenders2022_qc.rds",
    "results/objects/cohort_cochain2018_qc.rds",
    "results/objects/cohort_winkels2018_qc.rds",
    "results/objects/mouse_aorta_meta_atlas_A1_core_T_cells.rds",
    "results/objects/mouse_aorta_meta_atlas_A1_core_CD8_cells.rds",
    "results/tables/mouse_aorta_meta_atlas_A1_qc_metrics.csv",
    "results/tables/mouse_aorta_meta_atlas_A1_output_manifest.csv"
  ))
  required_parent_paths <- file.path(BASE, required_parent_rel)
  parent_pre <- snapshot_paths(required_parent_paths, rep("frozen_parent_artifact", length(required_parent_paths)))
  parent_pre$relative_path <- required_parent_rel
  write.csv(parent_pre, file.path(TAB_DIR, "parent_integrity_pre.csv"), row.names = FALSE, na = "")
  if (any(!parent_pre$exists)) stop("one or more frozen parent artifacts are missing")
  log_msg("Parent preflight PASS; frozen A1 manifest and explicit QC/T/CD8 checkpoints are present.")

  cohort_spec <- data.frame(
    dataset = c("Wang2023", "Lavillegrand2024", "Slenders2022", "Cochain2018", "Winkels2018"),
    accession = c("Figshare_21900735", "GSE251907", "GSE182950", "GSE97310", "GSE149069"),
    object_file = c("cohort_wang2023_qc.rds", "cohort_lavillegrand2024_qc.rds", "cohort_slenders2022_qc.rds", "cohort_cochain2018_qc.rds", "cohort_winkels2018_qc.rds"),
    stringsAsFactors = FALSE
  )
  object_paths <- file.path(BASE, "results", "objects", cohort_spec$object_file)
  objects <- lapply(object_paths, readRDS)
  names(objects) <- cohort_spec$dataset
  if (!all(vapply(objects, inherits, logical(1), what = "Seurat"))) stop("one or more starting objects is not a Seurat object")
  qc_parent <- read.csv(parent_qc_path, stringsAsFactors = FALSE)
  input_records <- list()
  cell_meta_list <- list()
  gene_availability_list <- list()
  module_summary_list <- list()
  for (i in seq_len(nrow(cohort_spec))) {
    obj <- objects[[i]]
    ds <- cohort_spec$dataset[i]
    if (!"RNA" %in% Assays(obj)) stop(paste0(ds, ": RNA assay missing"))
    if (!"counts" %in% Layers(obj, assay = "RNA")) stop(paste0(ds, ": RNA counts layer missing"))
    if (!all(c("dataset", "biological_unit") %in% colnames(obj@meta.data))) stop(paste0(ds, ": required metadata missing"))
    if (length(unique(as.character(obj$dataset))) != 1 || as.character(obj$dataset[1]) != ds) stop(paste0(ds, ": dataset metadata conflict"))
    source_barcode <- colnames(obj)
    cell_key <- paste(ds, source_barcode, sep = "::")
    if (anyDuplicated(cell_key)) stop(paste0(ds, ": duplicate cell keys"))
    md <- obj@meta.data
    md$cell_key <- cell_key
    md$source_barcode <- source_barcode
    md$dataset <- ds
    md$accession <- cohort_spec$accession[i]
    if (!"platform" %in% colnames(md)) md$platform <- NA_character_
    if (!"enrichment" %in% colnames(md)) md$enrichment <- NA_character_
    if (!"condition_strata" %in% colnames(md)) md$condition_strata <- NA_character_
    md$biological_unit <- as.character(md$biological_unit)
    md$condition_strata <- as.character(md$condition_strata)
    counts <- LayerData(obj, assay = "RNA", layer = "counts")
    norm_obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
    data <- LayerData(norm_obj, assay = "RNA", layer = "data")
    if (!identical(colnames(counts), colnames(data))) stop(paste0(ds, ": counts/data barcode order conflict"))
    input_records[[i]] <- data.frame(
      dataset = ds,
      accession = cohort_spec$accession[i],
      object_path = object_paths[i],
      cells = ncol(obj),
      genes = nrow(obj),
      assays = paste(Assays(obj), collapse = "|"),
      biological_units = length(unique(md$biological_unit)),
      stringsAsFactors = FALSE
    )
    for (prog in names(programs)) {
      genes <- programs[[prog]]
      avail <- intersect(genes, rownames(counts))
      score_col <- paste0(tolower(prog), "_score")
      detect_col <- paste0(tolower(prog), "_detect_n")
      avail_col <- paste0(tolower(prog), "_available_n")
      md[[score_col]] <- matrix_mean(data[avail, , drop = FALSE])
      md[[detect_col]] <- matrix_detect(counts[avail, , drop = FALSE])
      md[[avail_col]] <- length(avail)
      for (g in genes) {
        gene_availability_list[[length(gene_availability_list) + 1L]] <- data.frame(
          dataset = ds,
          accession = cohort_spec$accession[i],
          layer = "RNA_native_counts_and_data",
          program = prog,
          marker = g,
          available_native = g %in% rownames(counts),
          available_shared_integration = NA,
          n_cells = ncol(obj),
          detected_cells = if (g %in% rownames(counts)) sum(counts[g, ] > 0) else NA_integer_,
          detection_fraction = if (g %in% rownames(counts)) mean(counts[g, ] > 0) else NA_real_,
          notes = if (g %in% rownames(counts)) "native RNA feature available" else "missing from native RNA feature set; not interpreted as zero",
          stringsAsFactors = FALSE
        )
      }
      module_summary_list[[length(module_summary_list) + 1L]] <- data.frame(
        dataset = ds,
        program = prog,
        requested_markers = length(genes),
        available_native_markers = length(avail),
        native_coverage = length(avail) / length(genes),
        stringsAsFactors = FALSE
      )
    }
    cell_meta_list[[i]] <- md
    log_msg(ds, ": input checkpoint cells=", ncol(obj), "; native features=", nrow(obj), "; units=", length(unique(md$biological_unit)))
  }
  input_df <- do.call(rbind, input_records)
  write_csv(input_df, "input_object_summary.csv")
  all_meta_cols <- Reduce(union, lapply(cell_meta_list, colnames))
  cell_meta_list <- lapply(cell_meta_list, function(z) {
    missing_cols <- setdiff(all_meta_cols, colnames(z))
    for (mc in missing_cols) z[[mc]] <- NA
    z[, all_meta_cols, drop = FALSE]
  })
  cell_meta <- do.call(rbind, cell_meta_list)
  rownames(cell_meta) <- cell_meta$cell_key
  gene_availability <- do.call(rbind, gene_availability_list)
  shared_genes <- Reduce(intersect, lapply(objects, rownames))
  gene_availability$available_shared_integration <- gene_availability$marker %in% shared_genes
  gene_availability$shared_intersection_n <- length(shared_genes)
  module_summary <- do.call(rbind, module_summary_list)
  module_summary$shared_available_markers <- vapply(seq_len(nrow(module_summary)), function(i) {
    prog <- module_summary$program[i]
    sum(programs[[prog]] %in% shared_genes)
  }, integer(1))
  module_summary$shared_confirmatory_coverage <- module_summary$shared_available_markers / module_summary$requested_markers
  write_csv(gene_availability, "gene_availability_by_cohort_and_layer.csv")
  write_csv(module_summary, "gene_availability_program_summary.csv")
  write_csv(data.frame(dataset = cohort_spec$dataset, shared_intersection_genes = length(shared_genes), stringsAsFactors = FALSE), "shared_integration_feature_summary.csv")
  log_msg("Native gene availability audited; shared RNA intersection = ", length(shared_genes), " genes.")

  threshold_df <- data.frame(
    rule = c("T_MIN_DETECTED_GENES", "T_MIN_NORMALIZED_SCORE", "B_STRONG_DETECTED_GENES", "B_STRONG_SCORE", "MYELOID_STRONG_DETECTED_GENES", "MYELOID_STRONG_SCORE", "STROMAL_STRONG_DETECTED_GENES", "STROMAL_STRONG_SCORE", "TREG_STRONG_DETECTED_GENES", "TREG_STRONG_SCORE", "NK_STRONG_DETECTED_GENES", "NK_STRONG_SCORE", "CD8_KEEP_MIN_DETECTED_GENES", "CD8_KEEP_REQUIRES_T_MIN_DETECTED_GENES"),
    value = c(2, 0.10, 2, 0.15, 3, 0.15, 2, 0.15, 2, 0.10, 2, 0.15, 1, 2),
    interpretation = c("multi-marker T evidence", "native log-normalized average", "competing B evidence", "competing B evidence", "competing myeloid evidence", "competing myeloid evidence", "competing stromal evidence", "competing stromal evidence", "Treg overlay", "Treg overlay", "NK-like overlay", "NK-like overlay", "CD8 dropout-tolerant positive evidence", "combined non-single-marker rationale"),
    stringsAsFactors = FALSE
  )
  write_csv(threshold_df, "predeclared_lineage_rules.csv")

  cell_meta$strong_t_evidence <- cell_meta$t_lineage_detect_n >= 2 & cell_meta$t_lineage_score >= 0.10
  cell_meta$borderline_t_evidence <- cell_meta$t_lineage_detect_n >= 1 & is.finite(cell_meta$t_lineage_score) & cell_meta$t_lineage_score > 0
  cell_meta$b_strong <- cell_meta$b_detect_n >= 2 & cell_meta$b_score >= 0.15
  cell_meta$myeloid_strong <- cell_meta$myeloid_detect_n >= 3 & cell_meta$myeloid_score >= 0.15
  cell_meta$stromal_strong <- cell_meta$stromal_detect_n >= 2 & cell_meta$stromal_score >= 0.15
  cell_meta$treg_strong <- cell_meta$treg_detect_n >= 2 & cell_meta$treg_score >= 0.10
  cell_meta$nk_strong <- cell_meta$nk_like_detect_n >= 2 & cell_meta$nk_like_score >= 0.15
  cell_meta$gdt_evaluable <- cell_meta$gdt_available_n > 0
  cell_meta$gdt_flag <- cell_meta$gdt_evaluable & cell_meta$gdt_detect_n >= 1
  cell_meta$cd4_flag <- cell_meta$cd4_detect_n >= 1
  cell_meta$cross_lineage_flag <- cell_meta$strong_t_evidence & (cell_meta$b_strong | cell_meta$myeloid_strong | cell_meta$stromal_strong)
  cell_meta$ambient_myeloid_flag <- cell_meta$myeloid_detect_n >= 1 & !cell_meta$myeloid_strong
  cell_meta$mixed_lineage_flag <- cell_meta$cross_lineage_flag
  cell_meta$cycling_overlay <- cell_meta$cycling_detect_n >= 2 & cell_meta$cycling_score >= 0.10
  cell_meta$ifn_stress_overlay <- cell_meta$ifn_stress_detect_n >= 2 & cell_meta$ifn_stress_score >= 0.10
  cell_meta$T_entry_reviewed_v1 <- "DROP"
  cell_meta$T_entry_reviewed_v1[cell_meta$strong_t_evidence & !(cell_meta$b_strong | cell_meta$myeloid_strong | cell_meta$stromal_strong)] <- "KEEP"
  cell_meta$T_entry_reviewed_v1[cell_meta$borderline_t_evidence & (cell_meta$b_strong | cell_meta$myeloid_strong | cell_meta$stromal_strong)] <- "HOLD"
  cell_meta$T_entry_reviewed_v1[cell_meta$borderline_t_evidence & cell_meta$cross_lineage_flag] <- "HOLD"
  cell_meta$T_entry_reason_v1 <- vapply(seq_len(nrow(cell_meta)), function(i) {
    if (cell_meta$T_entry_reviewed_v1[i] == "KEEP") return("T-lineage multi-marker evidence >=2 detected genes; no strong competing B/myeloid/stromal program")
    if (cell_meta$T_entry_reviewed_v1[i] == "HOLD") return("T evidence present but cross-lineage/contamination boundary requires hold")
    if (cell_meta$t_lineage_detect_n[i] == 0) return("no native T-lineage marker detected")
    if (cell_meta$t_lineage_detect_n[i] < 2) return("insufficient multi-marker T-lineage evidence")
    "T-lineage score below predeclared threshold or non-T evidence dominates"
  }, character(1))
  cd8_positive <- cell_meta$cd8_detect_n >= 1
  cd8_ambiguous <- cell_meta$T_entry_reviewed_v1 == "KEEP" & (
    cell_meta$cd4_flag | cell_meta$treg_strong | cell_meta$gdt_flag | cell_meta$nk_strong |
      cell_meta$cross_lineage_flag | cell_meta$myeloid_strong | cell_meta$b_strong | cell_meta$stromal_strong
  )
  cd8_keep <- cell_meta$T_entry_reviewed_v1 == "KEEP" & cd8_positive & cell_meta$t_lineage_detect_n >= 2 & !cd8_ambiguous
  cd8_dropout_boundary <- cell_meta$T_entry_reviewed_v1 == "KEEP" & !cd8_positive & cell_meta$t_lineage_detect_n >= 3 & !cd8_ambiguous
  cell_meta$CD8_entry_reviewed_v1 <- "DROP"
  cell_meta$CD8_entry_reviewed_v1[cell_meta$T_entry_reviewed_v1 == "HOLD"] <- "HOLD"
  cell_meta$CD8_entry_reviewed_v1[cd8_keep] <- "KEEP"
  cell_meta$CD8_entry_reviewed_v1[cd8_ambiguous | cd8_dropout_boundary] <- "HOLD"
  cell_meta$CD8_entry_reason_v1 <- vapply(seq_len(nrow(cell_meta)), function(i) {
    if (cell_meta$CD8_entry_reviewed_v1[i] == "KEEP") return("T multi-marker evidence plus >=1 native CD8 marker; CD4/Treg/gdT/NK/non-T competing evidence not strong")
    if (cell_meta$T_entry_reviewed_v1[i] == "HOLD") return("T-entry boundary held; CD8 entry not adjudicated")
    if (cell_meta$cd4_flag[i]) return("CD4 detected; conventional CD8 boundary held")
    if (cell_meta$treg_strong[i]) return("Treg multi-marker evidence; conventional CD8 boundary held")
    if (cell_meta$gdt_flag[i]) return("gdT marker evidence; conventional CD8 boundary held")
    if (cell_meta$nk_strong[i]) return("NK-like multi-marker evidence; conventional CD8 boundary held")
    if (cell_meta$cross_lineage_flag[i]) return("mixed-lineage/non-T evidence; conventional CD8 boundary held")
    if (cd8_dropout_boundary[i]) return("CD8A/B dropout boundary: strong T evidence but no native CD8 marker; held, not excluded as single-gene negative")
    if (!cd8_positive[i]) return("no positive CD8 evidence in available native markers; not admitted")
    "CD8 evidence insufficient or competing lineage evidence present"
  }, character(1))
  cell_meta$broad_lineage_class <- "Other_T"
  cell_meta$broad_lineage_class[cell_meta$T_entry_reviewed_v1 != "KEEP"] <- "T_boundary"
  cell_meta$broad_lineage_class[cell_meta$T_entry_reviewed_v1 == "KEEP" & cell_meta$cd4_flag & !cd8_keep] <- "CD4_boundary"
  cell_meta$broad_lineage_class[cell_meta$T_entry_reviewed_v1 == "KEEP" & cell_meta$treg_strong] <- "Treg"
  cell_meta$broad_lineage_class[cell_meta$T_entry_reviewed_v1 == "KEEP" & cell_meta$gdt_flag] <- "gdT_boundary"
  cell_meta$broad_lineage_class[cell_meta$T_entry_reviewed_v1 == "KEEP" & cell_meta$nk_strong & !cd8_keep] <- "NK_like_T_boundary"
  cell_meta$broad_lineage_class[cd8_keep] <- "Conventional_CD8"
  cell_meta$decision_evidence_level <- ifelse(cell_meta$T_entry_reviewed_v1 == "KEEP" & cell_meta$CD8_entry_reviewed_v1 == "KEEP", "multi-marker_T_plus_CD8", ifelse(cell_meta$T_entry_reviewed_v1 == "KEEP", "multi-marker_T_non-CD8_or_boundary", "T_boundary_or_non-T"))

  decision_cols <- c("cell_key", "source_barcode", "dataset", "accession", "biological_unit", "condition_strata", "platform", "enrichment", core_program_columns, "t_lineage_detect_n", "t_lineage_available_n", "cd8_detect_n", "cd8_available_n", "cd4_detect_n", "treg_detect_n", "gdt_detect_n", "gdt_available_n", "nk_like_detect_n", "b_detect_n", "myeloid_detect_n", "stromal_detect_n", "cycling_detect_n", "ifn_stress_detect_n", "cytotoxic_detect_n", "strong_t_evidence", "borderline_t_evidence", "b_strong", "myeloid_strong", "stromal_strong", "treg_strong", "nk_strong", "gdt_evaluable", "gdt_flag", "cd4_flag", "cross_lineage_flag", "ambient_myeloid_flag", "mixed_lineage_flag", "cycling_overlay", "ifn_stress_overlay", "broad_lineage_class", "T_entry_reviewed_v1", "T_entry_reason_v1", "CD8_entry_reviewed_v1", "CD8_entry_reason_v1", "decision_evidence_level")
  decision_table <- cell_meta[, intersect(decision_cols, colnames(cell_meta)), drop = FALSE]
  write_csv(decision_table, "cell_lineage_evidence_and_reviewed_decisions.csv")

  reason_table <- as.data.frame(table(dataset = cell_meta$dataset, T_status = cell_meta$T_entry_reviewed_v1, CD8_status = cell_meta$CD8_entry_reviewed_v1, broad_lineage = cell_meta$broad_lineage_class), stringsAsFactors = FALSE)
  reason_table <- reason_table[reason_table$Freq > 0, , drop = FALSE]
  write_csv(reason_table, "lineage_decision_reason_counts.csv")

  exact_counts <- do.call(rbind, lapply(c(cohort_spec$dataset, "TOTAL_CORE_QC"), function(ds) {
    z <- if (ds == "TOTAL_CORE_QC") cell_meta else cell_meta[cell_meta$dataset == ds, , drop = FALSE]
    parent_row <- if (ds == "TOTAL_CORE_QC") NULL else qc_parent[qc_parent$dataset == ds, , drop = FALSE]
    data.frame(
      dataset = ds,
      loaded_cells = if (is.null(parent_row)) sum(qc_parent$raw_cells) else parent_row$raw_cells[1],
      aortic_source_eligible_cells = if (is.null(parent_row)) sum(qc_parent$aortic_wall_cells) else parent_row$aortic_wall_cells[1],
      qc_passed_cells = nrow(z),
      T_KEEP = sum(z$T_entry_reviewed_v1 == "KEEP"),
      T_HOLD = sum(z$T_entry_reviewed_v1 == "HOLD"),
      T_DROP = sum(z$T_entry_reviewed_v1 == "DROP"),
      T_partition_sum = sum(table(z$T_entry_reviewed_v1)),
      CD8_KEEP = sum(z$CD8_entry_reviewed_v1 == "KEEP"),
      CD8_HOLD = sum(z$CD8_entry_reviewed_v1 == "HOLD"),
      CD8_DROP = sum(z$CD8_entry_reviewed_v1 == "DROP"),
      CD8_partition_within_T_KEEP = sum(z$T_entry_reviewed_v1 == "KEEP" & z$CD8_entry_reviewed_v1 %in% c("KEEP", "HOLD", "DROP")) == sum(z$T_entry_reviewed_v1 == "KEEP"),
      stringsAsFactors = FALSE
    )
  }))
  write_csv(exact_counts, "cell_universe_reconciliation.csv")
  log_msg("Lineage adjudication complete; T KEEP=", sum(cell_meta$T_entry_reviewed_v1 == "KEEP"), "; CD8 KEEP=", sum(cell_meta$CD8_entry_reviewed_v1 == "KEEP"), "; T HOLD=", sum(cell_meta$T_entry_reviewed_v1 == "HOLD"), "; CD8 HOLD=", sum(cell_meta$CD8_entry_reviewed_v1 == "HOLD"))

  adt_rows <- lapply(seq_len(nrow(cohort_spec)), function(i) {
    obj <- objects[[i]]
    assays <- Assays(obj)
    adt_names <- assays[grepl("^ADT$|protein|CITE", assays, ignore.case = TRUE)]
    hto_names <- assays[grepl("HTO|hashtag", assays, ignore.case = TRUE)]
    data.frame(
      dataset = cohort_spec$dataset[i],
      assays = paste(assays, collapse = "|"),
      adt_assay = if (length(adt_names)) paste(adt_names, collapse = "|") else NA_character_,
      adt_features = if (length(adt_names)) sum(vapply(adt_names, function(a) nrow(obj[[a]]), numeric(1))) else NA_integer_,
      hto_assay = if (length(hto_names)) paste(hto_names, collapse = "|") else NA_character_,
      hto_features = if (length(hto_names)) sum(vapply(hto_names, function(a) nrow(obj[[a]]), numeric(1))) else NA_integer_,
      adt_mapping_status = if (length(adt_names)) "NOT_EVALUATED_UNLESS_VALID_MAPPING" else "NOT_EVALUABLE_ADT_NOT_AVAILABLE",
      hto_not_used_as_adt = TRUE,
      stringsAsFactors = FALSE
    )
  })
  adt_audit <- do.call(rbind, adt_rows)
  write_csv(adt_audit, "adt_orthogonal_evidence_audit.csv")

  cell_audit <- aggregate(cbind(ambient_myeloid_flag, mixed_lineage_flag, cycling_overlay, ifn_stress_overlay, cross_lineage_flag) ~ dataset + T_entry_reviewed_v1 + CD8_entry_reviewed_v1, data = cell_meta, FUN = sum)
  cell_audit$n_cells <- as.numeric(aggregate(cell_key ~ dataset + T_entry_reviewed_v1 + CD8_entry_reviewed_v1, data = cell_meta, FUN = length)$cell_key)
  for (nm in c("ambient_myeloid_flag", "mixed_lineage_flag", "cycling_overlay", "ifn_stress_overlay", "cross_lineage_flag")) cell_audit[[paste0(nm, "_fraction")]] <- cell_audit[[nm]] / cell_audit$n_cells
  write_csv(cell_audit, "cross_lineage_doublet_ambient_overlay_audit.csv")

  # Build corrected T and CD8 objects from native counts and reviewed sidecar decisions.
  make_reviewed_object <- function(keep_status, object_label) {
    pieces <- list()
    md_pieces <- list()
    for (i in seq_len(nrow(cohort_spec))) {
      obj <- objects[[i]]
      ds <- cohort_spec$dataset[i]
      md <- cell_meta[cell_meta$dataset == ds & cell_meta[[keep_status]] == "KEEP", , drop = FALSE]
      if (!nrow(md)) next
      md <- md[match(paste(ds, colnames(obj), sep = "::"), md$cell_key, nomatch = 0), , drop = FALSE]
      md <- md[!is.na(md$cell_key) & md$cell_key != "", , drop = FALSE]
      if (!nrow(md)) next
      source <- md$source_barcode
      raw <- LayerData(obj, assay = "RNA", layer = "counts")[shared_genes, source, drop = FALSE]
      colnames(raw) <- md$cell_key
      rownames(md) <- md$cell_key
      pieces[[length(pieces) + 1L]] <- raw
      md_pieces[[length(md_pieces) + 1L]] <- md
    }
    if (!length(pieces)) stop(paste0(object_label, ": no cells after reviewed decision"))
    counts <- do.call(cbind, pieces)
    md_all <- do.call(rbind, md_pieces)
    md_all <- md_all[colnames(counts), , drop = FALSE]
    CreateSeuratObject(counts = counts, meta.data = md_all, project = object_label, min.cells = 0, min.features = 0)
  }

  run_integrated <- function(so, prefix, hvg_n, npcs, dims_use, resolution = 0.5) {
    so <- NormalizeData(so, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
    hvg_n <- min(hvg_n, nrow(so))
    so <- FindVariableFeatures(so, selection.method = "vst", nfeatures = hvg_n, verbose = FALSE)
    so <- ScaleData(so, features = VariableFeatures(so), verbose = FALSE)
    so <- RunPCA(so, features = VariableFeatures(so), npcs = npcs, verbose = FALSE)
    dims_use <- seq_len(min(max(dims_use), ncol(Embeddings(so, "pca"))))
    pre_graph <- paste0(prefix, "_pre_snn")
    post_graph <- paste0(prefix, "_post_snn")
    pre_col <- paste0(prefix, "_pre_cluster")
    post_col <- paste0(prefix, "_post_cluster")
    so <- FindNeighbors(so, reduction = "pca", dims = dims_use, graph.name = pre_graph, verbose = FALSE)
    so <- FindClusters(so, graph.name = pre_graph, resolution = resolution, verbose = FALSE)
    so[[pre_col]] <- as.character(Idents(so))
    so <- RunUMAP(so, reduction = "pca", dims = dims_use, reduction.name = paste0(prefix, "_umap_pre"), verbose = FALSE)
    harmony_name <- paste0(prefix, "_harmony")
    so <- RunHarmony(so, group.by.vars = "dataset", reduction.use = "pca", dims.use = dims_use, reduction.save = harmony_name, max_iter = 20, verbose = FALSE)
    so <- FindNeighbors(so, reduction = harmony_name, dims = dims_use, graph.name = post_graph, verbose = FALSE)
    so <- FindClusters(so, graph.name = post_graph, resolution = resolution, verbose = FALSE)
    so[[post_col]] <- as.character(Idents(so))
    so <- RunUMAP(so, reduction = harmony_name, dims = dims_use, reduction.name = paste0(prefix, "_umap_post"), verbose = FALSE)
    list(object = so, pre_col = pre_col, post_col = post_col, pre_reduction = "pca", post_reduction = harmony_name, dims = dims_use)
  }

  t_so <- make_reviewed_object("T_entry_reviewed_v1", "A1_TR1_reviewed_T")
  t_so@meta.data <- t_so@meta.data[colnames(t_so), , drop = FALSE]
  t_run <- run_integrated(t_so, "T", hvg_n = 2000, npcs = 30, dims_use = 1:20, resolution = 0.5)
  t_obj <- t_run$object
  Idents(t_obj) <- t_obj[[t_run$post_col]][, 1]
  t_obj_path <- file.path(OBJ_DIR, "mouse_aorta_meta_atlas_A1_TR1_reviewed_T_cells_v1.rds")
  saveRDS(t_obj, t_obj_path)

  cd8_so <- make_reviewed_object("CD8_entry_reviewed_v1", "A1_TR1_reviewed_CD8")
  cd8_run <- run_integrated(cd8_so, "CD8", hvg_n = 1500, npcs = 20, dims_use = 1:15, resolution = 0.5)
  cd8_obj <- cd8_run$object
  Idents(cd8_obj) <- cd8_obj[[cd8_run$post_col]][, 1]
  cd8_obj_path <- file.path(OBJ_DIR, "mouse_aorta_meta_atlas_A1_TR1_reviewed_CD8_cells_v1.rds")
  saveRDS(cd8_obj, cd8_obj_path)
  log_msg("Corrected T integration complete; cells=", ncol(t_obj), "; post clusters=", length(unique(t_obj[[t_run$post_col]][, 1])))
  log_msg("Corrected CD8 integration complete; cells=", ncol(cd8_obj), "; post clusters=", length(unique(cd8_obj[[cd8_run$post_col]][, 1])))

  marker_extract <- function(obj, cluster_col, scope_name) {
    if (length(unique(obj[[cluster_col]][, 1])) < 2) return(data.frame(scope = scope_name, cluster = unique(obj[[cluster_col]][, 1]), gene = NA_character_, p_val = NA_real_, avg_log2FC = NA_real_, pct.1 = NA_real_, pct.2 = NA_real_, p_val_adj = NA_real_, stringsAsFactors = FALSE))
    Idents(obj) <- obj[[cluster_col]][, 1]
    z <- tryCatch(FindAllMarkers(obj, only.pos = TRUE, min.pct = 0.10, logfc.threshold = 0.25, test.use = "wilcox", verbose = FALSE), error = function(e) NULL)
    if (is.null(z) || !nrow(z)) return(data.frame(scope = scope_name, cluster = NA_character_, gene = NA_character_, p_val = NA_real_, avg_log2FC = NA_real_, pct.1 = NA_real_, pct.2 = NA_real_, p_val_adj = NA_real_, stringsAsFactors = FALSE))
    names(z)[names(z) == "avg_log2FC"] <- "avg_log2FC"
    z$scope <- scope_name
    z$cluster <- as.character(z$cluster)
    z[, intersect(c("scope", "cluster", "gene", "p_val", "avg_log2FC", "pct.1", "pct.2", "p_val_adj"), colnames(z)), drop = FALSE]
  }
  markers <- rbind(marker_extract(t_obj, t_run$post_col, "reviewed_T_post_Harmony_cluster"), marker_extract(cd8_obj, cd8_run$post_col, "reviewed_CD8_post_Harmony_cluster"))
  write_csv(markers, "descriptive_cluster_markers.csv")

  table_cluster_dataset <- function(obj, cluster_col, scope_name) {
    z <- as.data.frame(table(cluster = as.character(obj[[cluster_col]][, 1]), dataset = as.character(obj$dataset)), stringsAsFactors = FALSE)
    z <- z[z$Freq > 0, , drop = FALSE]
    z$scope <- scope_name
    z$cluster_fraction <- ave(z$Freq, z$cluster, FUN = function(x) x / sum(x))
    z[, c("scope", "cluster", "dataset", "Freq", "cluster_fraction")]
  }
  table_cluster_unit <- function(obj, cluster_col, scope_name) {
    z <- as.data.frame(table(cluster = as.character(obj[[cluster_col]][, 1]), biological_unit = as.character(obj$biological_unit)), stringsAsFactors = FALSE)
    z <- z[z$Freq > 0, , drop = FALSE]
    z$scope <- scope_name
    z$cluster_fraction <- ave(z$Freq, z$cluster, FUN = function(x) x / sum(x))
    z[, c("scope", "cluster", "biological_unit", "Freq", "cluster_fraction")]
  }
  cluster_dataset <- rbind(table_cluster_dataset(t_obj, t_run$post_col, "reviewed_T_post_Harmony"), table_cluster_dataset(cd8_obj, cd8_run$post_col, "reviewed_CD8_post_Harmony"))
  cluster_unit <- rbind(table_cluster_unit(t_obj, t_run$post_col, "reviewed_T_post_Harmony"), table_cluster_unit(cd8_obj, cd8_run$post_col, "reviewed_CD8_post_Harmony"))
  table_cluster_broad <- function(obj, cluster_col, scope_name) {
    z <- as.data.frame(table(cluster = as.character(obj[[cluster_col]][, 1]), broad_lineage = as.character(obj$broad_lineage_class)), stringsAsFactors = FALSE)
    z <- z[z$Freq > 0, , drop = FALSE]
    z$scope <- scope_name
    z$cluster_fraction <- ave(z$Freq, z$cluster, FUN = function(x) x / sum(x))
    z[, c("scope", "cluster", "broad_lineage", "Freq", "cluster_fraction")]
  }
  cluster_broad <- rbind(table_cluster_broad(t_obj, t_run$post_col, "reviewed_T_post_Harmony"), table_cluster_broad(cd8_obj, cd8_run$post_col, "reviewed_CD8_post_Harmony"))
  write_csv(cluster_dataset, "cluster_by_dataset.csv")
  write_csv(cluster_unit, "cluster_by_biological_unit.csv")
  write_csv(cluster_broad, "cluster_by_broad_lineage.csv")
  concentration <- do.call(rbind, lapply(unique(cluster_dataset$scope), function(sc) {
    z <- cluster_dataset[cluster_dataset$scope == sc, , drop = FALSE]
    u <- cluster_unit[cluster_unit$scope == sc, , drop = FALSE]
    clusters <- unique(z$cluster)
    do.call(rbind, lapply(clusters, function(cl) {
      zd <- z[z$cluster == cl, , drop = FALSE]
      zu <- u[u$cluster == cl, , drop = FALSE]
      data.frame(scope = sc, cluster = cl, n_cells = sum(zd$Freq), n_datasets = nrow(zd), n_units = nrow(zu), max_dataset_fraction = max(zd$cluster_fraction), max_unit_fraction = max(zu$cluster_fraction), dataset_island_flag = sum(zd$cluster_fraction >= 0.80) > 0 & sum(zd$Freq) >= 20, unit_concentration_flag = sum(zu$cluster_fraction >= 0.80) > 0 & sum(zu$Freq) >= 20, stringsAsFactors = FALSE)
    }))
  }))
  write_csv(concentration, "cluster_concentration_summary.csv")

  # Integration diagnostics on a fixed sample and on the same cells before/after Harmony.
  integration_metrics <- function(obj, prefix, pre_red, post_red, dims, seed = 20260903) {
    set.seed(seed)
    n <- ncol(obj)
    idx <- sample(seq_len(n), min(2000, n))
    metric_one <- function(red_name, phase) {
      coords <- Embeddings(obj, red_name)[idx, seq_len(min(length(dims), ncol(Embeddings(obj, red_name)))), drop = FALSE]
      ds <- as.character(obj$dataset[idx])
      unit <- as.character(obj$biological_unit[idx])
      broad <- as.character(obj$broad_lineage_class[idx])
      kn <- tryCatch(RANN::nn2(coords, k = min(11, nrow(coords)))$nn.idx, error = function(e) NULL)
      if (!is.null(kn) && ncol(kn) > 1) {
        kn <- kn[, -1, drop = FALSE]
        ds_knn <- mean(vapply(seq_len(nrow(kn)), function(j) mean(ds[kn[j, ]] == ds[j]), numeric(1)))
        unit_knn <- mean(vapply(seq_len(nrow(kn)), function(j) mean(unit[kn[j, ]] == unit[j]), numeric(1)))
      } else {
        ds_knn <- NA_real_
        unit_knn <- NA_real_
      }
      data.frame(
        scope = prefix,
        phase = phase,
        n_sampled_cells = length(idx),
        dataset_silhouette = safe_silhouette(ds, coords),
        biological_unit_silhouette = safe_silhouette(unit, coords),
        broad_lineage_silhouette = safe_silhouette(broad, coords),
        same_dataset_kNN_fraction = ds_knn,
        same_unit_kNN_fraction = unit_knn,
        stringsAsFactors = FALSE
      )
    }
    rbind(metric_one(pre_red, "pre_Harmony_PCA"), metric_one(post_red, "post_Harmony"))
  }
  integration_diag <- rbind(integration_metrics(t_obj, "reviewed_T", t_run$pre_reduction, t_run$post_reduction, t_run$dims), integration_metrics(cd8_obj, "reviewed_CD8", cd8_run$pre_reduction, cd8_run$post_reduction, cd8_run$dims))
  write_csv(integration_diag, "integration_diagnostics_pre_post.csv")

  program_eta <- function(obj, pre_col, post_col, scope_name) {
    rows <- list()
    for (sc in core_program_columns) {
      if (!sc %in% colnames(obj@meta.data)) next
      x <- obj@meta.data[[sc]]
      rows[[length(rows) + 1L]] <- data.frame(scope = scope_name, program = sc, phase = "pre_Harmony_cluster", eta2 = safe_eta2(x, obj@meta.data[[pre_col]]), cluster_count = length(unique(obj@meta.data[[pre_col]])), stringsAsFactors = FALSE)
      rows[[length(rows) + 1L]] <- data.frame(scope = scope_name, program = sc, phase = "post_Harmony_cluster", eta2 = safe_eta2(x, obj@meta.data[[post_col]]), cluster_count = length(unique(obj@meta.data[[post_col]])), stringsAsFactors = FALSE)
    }
    do.call(rbind, rows)
  }
  preservation <- rbind(program_eta(t_obj, t_run$pre_col, t_run$post_col, "reviewed_T"), program_eta(cd8_obj, cd8_run$pre_col, cd8_run$post_col, "reviewed_CD8"))
  preservation$status <- "EXPRESSION_LAYER_UNCHANGED_BY_HARMONY; CLUSTER_ASSOCIATION_DIAGNOSTIC_ONLY"
  write_csv(preservation, "integration_program_preservation.csv")

  # Cohort-held-out transfer: program-vector centroid transfer, not pooled-cell replicate inference.
  lodo_class_rows <- list()
  lodo_summary_rows <- list()
  t_meta <- t_obj@meta.data
  for (held in cohort_spec$dataset) {
    train <- t_meta[t_meta$dataset != held, , drop = FALSE]
    test <- t_meta[t_meta$dataset == held, , drop = FALSE]
    available_prog <- core_program_columns[vapply(core_program_columns, function(sc) {
      sc %in% colnames(train) && sc %in% colnames(test) && sum(is.finite(train[[sc]])) >= 20 && sum(is.finite(test[[sc]])) >= 20
    }, logical(1))]
    if (length(available_prog) < 5 || nrow(test) < 20) {
      lodo_summary_rows[[length(lodo_summary_rows) + 1L]] <- data.frame(held_out_dataset = held, held_out_cells = nrow(test), training_cells = nrow(train), programs_used = length(available_prog), overall_program_correlation = NA_real_, macro_label_agreement = NA_real_, classes_evaluated = 0, lodo_status = "NOT_EVALUABLE", stringsAsFactors = FALSE)
      next
    }
    train_label <- as.character(train$broad_lineage_class)
    test_label <- as.character(test$broad_lineage_class)
    train_mean <- vapply(available_prog, function(sc) mean(train[[sc]], na.rm = TRUE), numeric(1))
    train_sd <- vapply(available_prog, function(sc) { z <- train[[sc]]; z <- z[is.finite(z)]; if (length(z) < 3 || sd(z) == 0) 1 else sd(z) }, numeric(1))
    ztrain <- sapply(seq_along(available_prog), function(j) { z <- train[[available_prog[j]]]; z[!is.finite(z)] <- train_mean[j]; (z - train_mean[j]) / train_sd[j] })
    ztest <- sapply(seq_along(available_prog), function(j) { z <- test[[available_prog[j]]]; z[!is.finite(z)] <- train_mean[j]; (z - train_mean[j]) / train_sd[j] })
    classes <- names(which(table(train_label) >= 10))
    centroids <- do.call(rbind, lapply(classes, function(cl) colMeans(ztrain[train_label == cl, , drop = FALSE])))
    rownames(centroids) <- classes
    pred <- apply(ztest, 1, function(v) classes[which.min(rowSums((centroids - matrix(v, nrow = nrow(centroids), ncol = length(v), byrow = TRUE))^2))])
    eval_classes <- names(which(table(test_label) >= 20 & names(table(test_label)) %in% classes))
    class_agreement <- vapply(eval_classes, function(cl) mean(pred[test_label == cl] == cl), numeric(1))
    for (cl in eval_classes) lodo_class_rows[[length(lodo_class_rows) + 1L]] <- data.frame(held_out_dataset = held, broad_lineage_class = cl, held_out_cells = sum(test_label == cl), transferred_correct = sum(pred[test_label == cl] == cl), class_agreement = class_agreement[cl], stringsAsFactors = FALSE)
    test_mean <- vapply(available_prog, function(sc) mean(test[[sc]], na.rm = TRUE), numeric(1))
    overall_cor <- safe_cor(test_mean, train_mean)
    macro_agreement <- if (length(class_agreement)) mean(class_agreement) else NA_real_
    lodo_summary_rows[[length(lodo_summary_rows) + 1L]] <- data.frame(held_out_dataset = held, held_out_cells = nrow(test), training_cells = nrow(train), programs_used = length(available_prog), overall_program_correlation = overall_cor, macro_label_agreement = macro_agreement, classes_evaluated = length(eval_classes), lodo_status = ifelse(length(eval_classes) >= 1 && is.finite(overall_cor) && overall_cor >= 0.70 && is.finite(macro_agreement) && macro_agreement >= 0.60, "LODO_MEETS_PREDECLARED_CRITERIA", "LODO_HOLD"), stringsAsFactors = FALSE)
  }
  lodo_class <- if (length(lodo_class_rows)) do.call(rbind, lodo_class_rows) else data.frame()
  lodo_summary <- do.call(rbind, lodo_summary_rows)
  write_csv(lodo_class, "cohort_held_out_class_transfer.csv")
  write_csv(lodo_summary, "cohort_held_out_program_transfer_summary.csv")
  write_csv(data.frame(rule = c("minimum_programs", "minimum_class_agreement", "minimum_overall_program_correlation", "minimum_test_class_cells"), value = c(5, 0.60, 0.70, 20), notes = c("program-vector transfer, not five-gene LODO", "macro agreement among evaluable classes", "training versus held-out mean program vector", "class-level descriptive stability threshold"), stringsAsFactors = FALSE), "cohort_held_out_predeclared_rules.csv")

  # Figures: diagnostic only, with explicit cohort/unit and evidence labels.
  png_width <- 2200
  png_height <- 1600
  png_dpi <- 220
  fig_paths <- character()
  save_plot <- function(plot_obj, filename, width = 11, height = 8) {
    path <- file.path(FIG_DIR, filename)
    ggsave(path, plot_obj, width = width, height = height, dpi = png_dpi, bg = "white")
    fig_paths <<- c(fig_paths, path)
    path
  }
  p_t_pre <- DimPlot(t_obj, reduction = "T_umap_pre", group.by = "dataset") + ggtitle("A1-TR1 reviewed T: pre-Harmony PCA UMAP by dataset")
  p_t_post <- DimPlot(t_obj, reduction = "T_umap_post", group.by = "dataset") + ggtitle("A1-TR1 reviewed T: post-Harmony UMAP by dataset")
  save_plot(p_t_pre + p_t_post, "A1_TR1_T_pre_post_Harmony_by_dataset.png", 14, 6)
  save_plot(DimPlot(t_obj, reduction = "T_umap_post", group.by = "broad_lineage_class", label = TRUE, repel = TRUE) + ggtitle("A1-TR1 reviewed T broad lineage / boundary classes"), "A1_TR1_T_post_Harmony_broad_lineage.png", 10, 8)
  save_plot(DimPlot(cd8_obj, reduction = "CD8_umap_post", group.by = "CD8_post_cluster", label = TRUE, repel = TRUE) + ggtitle("A1-TR1 reviewed conventional-CD8 post-Harmony clusters"), "A1_TR1_CD8_post_Harmony_clusters.png", 10, 8)
  save_plot(DimPlot(cd8_obj, reduction = "CD8_umap_post", group.by = "dataset") + ggtitle("A1-TR1 reviewed conventional-CD8 post-Harmony by dataset"), "A1_TR1_CD8_post_Harmony_by_dataset.png", 10, 8)
  dot_genes <- unique(unlist(programs[c("T_lineage", "CD8", "CD4", "Treg", "gdT", "NK_like", "B", "myeloid", "cycling", "IFN_stress")], use.names = FALSE))
  dot_genes <- intersect(dot_genes, rownames(t_obj))
  if (length(dot_genes) > 0) save_plot(DotPlot(t_obj, features = dot_genes, group.by = "broad_lineage_class") + RotatedAxis() + ggtitle("A1-TR1 canonical lineage markers; native availability audited separately"), "A1_TR1_T_canonical_marker_dotplot.png", 15, 8)
  audit_plot <- ggplot(cell_meta, aes(x = t_lineage_score, y = myeloid_score, colour = T_entry_reviewed_v1)) + geom_point(alpha = 0.35, size = 0.35) + facet_wrap(~dataset, scales = "free") + theme_bw() + labs(title = "A1-TR1 T versus myeloid evidence audit", x = "T-lineage native log-normalized score", y = "Myeloid native log-normalized score", colour = "T entry")
  save_plot(audit_plot, "A1_TR1_T_myeloid_mixed_lineage_audit.png", 13, 8)
  diag_long <- do.call(rbind, lapply(c("dataset_silhouette", "same_dataset_kNN_fraction", "biological_unit_silhouette", "broad_lineage_silhouette"), function(m) {
    z <- integration_diag[, c("scope", "phase", m), drop = FALSE]
    names(z)[3] <- "value"
    z$metric <- m
    z
  }))
  save_plot(ggplot(diag_long, aes(x = phase, y = value, fill = phase)) + geom_col(position = "dodge") + facet_grid(metric ~ scope, scales = "free_y") + theme_bw() + theme(axis.text.x = element_text(angle = 35, hjust = 1)) + labs(title = "A1-TR1 integration diagnostics", x = NULL, y = "Metric value"), "A1_TR1_integration_diagnostics.png", 14, 10)
  if (nrow(lodo_summary)) save_plot(ggplot(lodo_summary, aes(x = held_out_dataset, y = overall_program_correlation, fill = lodo_status)) + geom_col() + geom_hline(yintercept = 0.70, linetype = 2) + theme_bw() + theme(axis.text.x = element_text(angle = 35, hjust = 1)) + labs(title = "A1-TR1 cohort-held-out program transfer", x = "Held-out cohort", y = "Overall program-vector correlation", fill = "Status"), "A1_TR1_cohort_held_out_robustness.png", 11, 7)

  # QC and proposed executor status.
  total_start <- nrow(cell_meta)
  t_partition_ok <- sum(table(cell_meta$T_entry_reviewed_v1)) == total_start && sum(cell_meta$T_entry_reviewed_v1 == "KEEP") + sum(cell_meta$T_entry_reviewed_v1 == "HOLD") + sum(cell_meta$T_entry_reviewed_v1 == "DROP") == total_start
  cd8_partition_ok <- sum(cell_meta$CD8_entry_reviewed_v1 %in% c("KEEP", "HOLD", "DROP")) == total_start
  cd8_within_t_ok <- all(cell_meta$T_entry_reviewed_v1 != "KEEP" | cell_meta$CD8_entry_reviewed_v1 %in% c("KEEP", "HOLD", "DROP"))
  retained_t_non_single <- all(cell_meta$t_lineage_detect_n[cell_meta$T_entry_reviewed_v1 == "KEEP"] >= 2)
  retained_cd8_non_single <- all(cell_meta$t_lineage_detect_n[cell_meta$CD8_entry_reviewed_v1 == "KEEP"] >= 2 & cell_meta$cd8_detect_n[cell_meta$CD8_entry_reviewed_v1 == "KEEP"] >= 1)
  retained_cd8_clean <- !any(cell_meta$CD8_entry_reviewed_v1 == "KEEP" & (cell_meta$b_strong | cell_meta$myeloid_strong | cell_meta$stromal_strong | cell_meta$cross_lineage_flag | cell_meta$cd4_flag | cell_meta$treg_strong | cell_meta$gdt_flag | cell_meta$nk_strong))
  cd8_keep_ambient_n <- sum(cell_meta$CD8_entry_reviewed_v1 == "KEEP" & cell_meta$ambient_myeloid_flag)
  cd8_keep_n <- sum(cell_meta$CD8_entry_reviewed_v1 == "KEEP")
  cd8_keep_ambient_fraction <- ifelse(cd8_keep_n > 0, cd8_keep_ambient_n / cd8_keep_n, NA_real_)
  parent_input_match <- all(parent_pre$exists)
  integration_post <- integration_diag[integration_diag$phase == "post_Harmony", , drop = FALSE]
  integration_pre <- integration_diag[integration_diag$phase == "pre_Harmony_PCA", , drop = FALSE]
  integration_mixing_improved <- vapply(unique(integration_diag$scope), function(sc) {
    a <- integration_pre[integration_pre$scope == sc, , drop = FALSE]
    b <- integration_post[integration_post$scope == sc, , drop = FALSE]
    (is.finite(a$dataset_silhouette) && is.finite(b$dataset_silhouette) && abs(b$dataset_silhouette) <= abs(a$dataset_silhouette)) ||
      (is.finite(a$same_dataset_kNN_fraction) && is.finite(b$same_dataset_kNN_fraction) && b$same_dataset_kNN_fraction <= a$same_dataset_kNN_fraction)
  }, logical(1))
  integration_mixing_ok <- all(integration_mixing_improved)
  eta_pre <- preservation[preservation$phase == "pre_Harmony_cluster", , drop = FALSE]
  eta_post <- preservation[preservation$phase == "post_Harmony_cluster", , drop = FALSE]
  eta_join <- merge(eta_pre[, c("scope", "program", "eta2")], eta_post[, c("scope", "program", "eta2")], by = c("scope", "program"), suffixes = c("_pre", "_post"))
  eta_join$material_loss <- is.finite(eta_join$eta2_pre) & is.finite(eta_join$eta2_post) & eta_join$eta2_pre > 0.05 & eta_join$eta2_post < 0.5 * eta_join$eta2_pre
  program_preservation_ok <- !any(eta_join$material_loss, na.rm = TRUE)
  lodo_evaluable <- sum(lodo_summary$lodo_status != "NOT_EVALUABLE")
  lodo_meets <- sum(lodo_summary$lodo_status == "LODO_MEETS_PREDECLARED_CRITERIA")
  qc_rows <- data.frame(
    check = c("taskbook_hash", "parent_inputs_present", "starting_QC_universe", "cell_key_uniqueness", "T_partition_zero_loss_zero_gain", "CD8_partition_zero_loss_zero_gain", "CD8_partition_within_T_KEEP", "retained_T_non_single_marker", "retained_CD8_non_single_marker", "retained_CD8_no_strong_competing_lineage", "retained_CD8_low_level_ambient_audit", "canonical_missingness_audited", "ADT_mapping_status_audited", "integration_mixing_diagnostic", "broad_program_preservation_diagnostic", "cohort_held_out_assessment"),
    status = c("PASS", ifelse(parent_input_match, "PASS", "FAIL"), ifelse(total_start == 15593, "PASS", "FAIL"), ifelse(!anyDuplicated(cell_meta$cell_key), "PASS", "FAIL"), ifelse(t_partition_ok, "PASS", "FAIL"), ifelse(cd8_partition_ok, "PASS", "FAIL"), ifelse(cd8_within_t_ok, "PASS", "FAIL"), ifelse(retained_t_non_single, "PASS", "FAIL"), ifelse(retained_cd8_non_single, "PASS", "FAIL"), ifelse(retained_cd8_clean, "PASS", "FAIL"), ifelse(is.finite(cd8_keep_ambient_fraction), "HOLD", "NOT_EVALUABLE"), "PASS", "PASS", ifelse(integration_mixing_ok, "PASS", "HOLD"), ifelse(program_preservation_ok, "PASS", "HOLD"), ifelse(lodo_evaluable >= 3 && lodo_meets >= 3, "PASS", "HOLD")),
    value = c(authority_integrity$sha256[authority_integrity$role == "frozen_taskbook"], sum(parent_pre$exists), total_start, nrow(unique(cell_meta[, "cell_key", drop = FALSE])), paste(table(cell_meta$T_entry_reviewed_v1), collapse = ";"), paste(table(cell_meta$CD8_entry_reviewed_v1), collapse = ";"), cd8_within_t_ok, sum(cell_meta$T_entry_reviewed_v1 == "KEEP"), sum(cell_meta$CD8_entry_reviewed_v1 == "KEEP"), sum(cell_meta$CD8_entry_reviewed_v1 == "KEEP" & (cell_meta$b_strong | cell_meta$myeloid_strong | cell_meta$stromal_strong | cell_meta$cross_lineage_flag | cell_meta$cd4_flag | cell_meta$treg_strong | cell_meta$gdt_flag | cell_meta$nk_strong)), paste0(cd8_keep_ambient_n, "/", cd8_keep_n, " (", round(cd8_keep_ambient_fraction, 4), ")"), sum(gene_availability$available_native), sum(adt_audit$adt_mapping_status == "NOT_EVALUABLE_ADT_NOT_AVAILABLE"), paste(integration_mixing_improved, collapse = ";"), sum(eta_join$material_loss), paste0(lodo_meets, "/", lodo_evaluable)),
    notes = c("frozen A1-TR1 taskbook", "all parent manifest rows plus explicit inputs", "starting QC checkpoint is fixed at 15,593", "dataset-prefixed keys; raw barcode duplicates assessed within cohort", "all QC cells assigned KEEP/HOLD/DROP", "all cells have explicit CD8 entry status", "T KEEP cells have CD8 status", "T KEEP requires >=2 T genes", "CD8 KEEP requires T multi-marker plus CD8 positive evidence", "strong competing lineage is held out", "low-level ambient flag is audited but not used for single-gene deletion", "missing shared/native features are not treated as zero", "HTO is not used as ADT", "dataset silhouette and same-dataset kNN", "Harmony changes embedding, not native expression layer", "program-vector transfer; no pooled-cell replicate inference"),
    stringsAsFactors = FALSE
  )
  write_csv(qc_rows, "qc_execution_summary.csv")

  scope_firewall <- data.frame(
    scope_item = c("human_127_or_473_read", "human_signature_read", "new_cohort_added", "historical_closed_cohort_reopened", "full_source_reingest", "A2_started", "stage_or_disease_comparison", "DE_inference", "pseudobulk_inference", "pseudotime_velocity", "cell_communication_SCENIC", "target_Tpex_or_stem_calling", "frozen_parent_overwrite"),
    value = FALSE,
    evidence = c("No human paths used by script", "No human files used by script", "cohort_spec contains five frozen cohorts only", "No closed dataset paths used", "Starting from five QC RDS checkpoints", "No A2 code path", "No condition/stage model", "FindAllMarkers is descriptive cluster marker audit only", "No pseudobulk calculation", "No trajectory calculation", "No communication/SCENIC", "No target signature or target-state calling", paste0("A1_TR1_", RUN_TAG, " output root isolated")),
    stringsAsFactors = FALSE
  )
  write_csv(scope_firewall, "scope_firewall.csv")

  # Post-integrity is collected after all outputs are written; parent files must remain byte-identical.
  parent_post <- snapshot_paths(required_parent_paths, rep("frozen_parent_artifact", length(required_parent_paths)))
  parent_post$relative_path <- required_parent_rel
  parent_compare <- merge(parent_pre[, c("relative_path", "bytes", "sha256", "exists")], parent_post[, c("relative_path", "bytes", "sha256", "exists")], by = "relative_path", suffixes = c("_pre", "_post"))
  parent_compare$integrity_status <- ifelse(parent_compare$exists_pre & parent_compare$exists_post & parent_compare$bytes_pre == parent_compare$bytes_post & parent_compare$sha256_pre == parent_compare$sha256_post, "PASS", "FAIL")
  write.csv(parent_compare, file.path(TAB_DIR, "parent_integrity_pre_post.csv"), row.names = FALSE, na = "")
  parent_integrity_ok <- all(parent_compare$integrity_status == "PASS")

  # Report is deliberately executor-level and does not freeze scientific labels.
  proposed_status <- if (all(qc_rows$status %in% c("PASS", "HOLD")) && parent_integrity_ok && t_partition_ok && cd8_partition_ok && cd8_within_t_ok && retained_t_non_single && retained_cd8_non_single && retained_cd8_clean && integration_mixing_ok && program_preservation_ok && lodo_evaluable >= 3 && lodo_meets >= 3) {
    "EXECUTOR PASS PROPOSED / AWAITING ORCHESTRATOR REVIEW"
  } else if (parent_integrity_ok && t_partition_ok && cd8_partition_ok && cd8_within_t_ok) {
    "EXECUTOR HOLD / INPUT OR LINEAGE BOUNDARY UNRESOLVED"
  } else {
    "EXECUTOR RETURN / IMPLEMENTATION CONFLICT"
  }
  status <- proposed_status
  report_path <- file.path(REP_DIR, "MOUSE-AORTA-META-ATLAS-01-A1-TR1_executor_evidence_v1.md")
  report_lines <- c(
    "# MOUSE-AORTA-META-ATLAS-01-A1-TR1 Executor Evidence Package",
    "",
    paste0("Execution status: `", status, "`"),
    "",
    "## Technical execution",
    "",
    "- Starting point: five frozen A1 QC checkpoint RDS objects; no raw re-ingest and no human files.",
    paste0("- Starting QC universe: ", total_start, " cells; dataset-prefixed cell keys are unique: ", !anyDuplicated(cell_meta$cell_key), "."),
    paste0("- Reviewed T entry: KEEP=", sum(cell_meta$T_entry_reviewed_v1 == "KEEP"), ", HOLD=", sum(cell_meta$T_entry_reviewed_v1 == "HOLD"), ", DROP=", sum(cell_meta$T_entry_reviewed_v1 == "DROP"), "."),
    paste0("- Reviewed conventional-CD8 entry: KEEP=", sum(cell_meta$CD8_entry_reviewed_v1 == "KEEP"), ", HOLD=", sum(cell_meta$CD8_entry_reviewed_v1 == "HOLD"), ", DROP=", sum(cell_meta$CD8_entry_reviewed_v1 == "DROP"), "."),
    paste0("- Frozen parent integrity pre/post: ", parent_integrity_ok, "; parent artifacts were not overwritten."),
    "",
    "## Scientific evidence delivered for orchestrator review",
    "",
    "- Entry decisions use native multi-marker support. `Trac`/`Trdc` absence from the shared intersection is recorded in the gene-availability tables; it is not treated as biological absence.",
    "- CD8 entry tolerates single-gene dropout only when combined with multi-marker T evidence; CD4, Treg, gdT, NK-like and mixed-lineage boundaries are held rather than silently restored.",
    paste0("- Proposed conventional-CD8 KEEP has strong competing-lineage flags in ", sum(cell_meta$CD8_entry_reviewed_v1 == "KEEP" & (cell_meta$b_strong | cell_meta$myeloid_strong | cell_meta$stromal_strong | cell_meta$cross_lineage_flag | cell_meta$cd4_flag | cell_meta$treg_strong | cell_meta$gdt_flag | cell_meta$nk_strong)), " cells."),
    paste0("- Low-level ambient_myeloid_flag occurs in ", cd8_keep_ambient_n, "/", cd8_keep_n, " proposed CD8 KEEP cells (", round(cd8_keep_ambient_fraction * 100, 1), "%); no cells were removed solely for this flag, and the signal remains an orchestrator-review limitation."),
    paste0("- T post-Harmony clusters: ", length(unique(t_obj[[t_run$post_col]][, 1])), "; CD8 post-Harmony clusters: ", length(unique(cd8_obj[[cd8_run$post_col]][, 1])), "."),
    paste0("- Cohort-held-out program-vector transfer: ", lodo_meets, "/", lodo_evaluable, " evaluable held-out cohorts meet predeclared criteria; this is stability evidence, not replicate-level inference."),
    "",
    "## Limitations and unresolved boundaries",
    "",
    "- ADT was not available in these checkpoint objects; HTO assays, where present, were not used as ADT evidence.",
    "- Biological units retain the frozen heterogeneous pool/source/mouse semantics; they are not reinterpreted as independent mice.",
    "- Cluster markers and Harmony diagnostics are descriptive/QC evidence. They do not authorize target-state naming, disease comparison or downstream A2.",
    "- Any HOLD in the QC and robustness tables requires orchestrator adjudication; no threshold was tuned after seeing a desired cell count.",
    "",
    "## Key artifact paths",
    paste0("- Tables: `", TAB_DIR, "`"),
    paste0("- Figures: `", FIG_DIR, "`"),
    paste0("- Reviewed objects: `", OBJ_DIR, "`"),
    paste0("- Sealed log: `", SEALED_LOG, "`"),
    paste0("- Scope firewall: `", file.path(TAB_DIR, "scope_firewall.csv"), "`"),
    "",
    "## Executor boundary",
    "",
    "No A2, target identity, human signature, stage/disease comparison, pseudobulk inference, pseudotime, communication, SCENIC or C1 was started. Final acceptance and any freeze decision remain with the orchestrator."
  )
  writeLines(report_lines, report_path, useBytes = TRUE)

  log_msg("Proposed executor status: ", status)
  log_msg("Report written: ", report_path)
  log_msg("A1-TR1 analysis phase complete; no downstream stage authorized.")
}, error = function(e) {
  fatal_error <<- conditionMessage(e)
  status <<- "EXECUTOR RETURN / IMPLEMENTATION CONFLICT"
  log_msg("FATAL ERROR: ", conditionMessage(e))
  writeLines(c("A1-TR1 fatal execution error", conditionMessage(e), capture.output(traceback())), ERROR_LOG, useBytes = TRUE)
})

if (!is.null(fatal_error)) {
  log_msg("Terminal status: ", status)
} else {
  log_msg("Terminal status: ", status)
}
writeLines(c(paste0("terminal_status=", status), paste0("fatal_error=", ifelse(is.null(fatal_error), "", fatal_error))), file.path(OUT_ROOT, "TERMINAL_STATUS.txt"), useBytes = TRUE)
file.copy(ACTIVE_LOG, SEALED_LOG, overwrite = TRUE)

# Finalize logs before hashing the output manifest; the manifest excludes itself to avoid a self-reference.
log_msg("Output manifest preparation complete; self-reference excluded by design.")
file.copy(ACTIVE_LOG, SEALED_LOG, overwrite = TRUE)
output_files <- list.files(OUT_ROOT, recursive = TRUE, full.names = TRUE, all.files = TRUE, include.dirs = FALSE)
output_files <- output_files[normalizePath(output_files, mustWork = FALSE) != normalizePath(file.path(OUT_ROOT, "output_manifest.csv"), mustWork = FALSE)]
script_path <- file.path(BASE, "scripts", "atlas", "mouse_aorta_meta_atlas_A1_TR1_execute_v1.R")
manifest_paths <- unique(c(output_files, script_path))
manifest <- do.call(rbind, lapply(manifest_paths, function(p) {
  fi <- file.info(p)
  rel <- if (startsWith(normalizePath(p, mustWork = FALSE), normalizePath(BASE, mustWork = FALSE))) sub(paste0("^", normalizePath(BASE, mustWork = FALSE), "/?"), "", normalizePath(p, mustWork = FALSE)) else p
  data.frame(category = if (grepl("/figures/", p, fixed = TRUE)) "FIGURE" else if (grepl("/tables/", p, fixed = TRUE)) "TABLE" else if (grepl("/objects/", p, fixed = TRUE)) "OBJECT" else if (grepl("/logs/", p, fixed = TRUE)) "LOG" else if (grepl("/report/", p, fixed = TRUE)) "REPORT" else if (grepl("execute_v1.R$", p)) "SCRIPT" else "CONTROL", filename = basename(p), relative_path = rel, bytes = as.numeric(fi$size), sha256 = sha256_file(p), stringsAsFactors = FALSE)
}))
manifest <- manifest[order(manifest$category, manifest$relative_path), , drop = FALSE]
write.csv(manifest, file.path(OUT_ROOT, "output_manifest.csv"), row.names = FALSE, na = "")

if (!is.null(fatal_error)) quit(save = "no", status = 1)
quit(save = "no", status = 0)
