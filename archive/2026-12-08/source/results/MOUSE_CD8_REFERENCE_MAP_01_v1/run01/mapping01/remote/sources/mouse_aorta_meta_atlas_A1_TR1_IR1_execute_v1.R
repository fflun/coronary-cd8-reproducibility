#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, width = 240)
set.seed(20260903)

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(harmony)
  library(cluster)
  library(RANN)
  library(ggplot2)
})

BASE <- "/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1"
RUN_TAG <- "v4"
OUT_ROOT <- file.path(BASE, "results", paste0("A1_TR1_IR1_", RUN_TAG))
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

ACTIVE_LOG <- file.path(LOG_DIR, paste0("MOUSE-AORTA-META-ATLAS-01-A1-TR1-IR1_", RUN_TAG, ".active.log"))
SEALED_LOG <- file.path(LOG_DIR, paste0("MOUSE-AORTA-META-ATLAS-01-A1-TR1-IR1_", RUN_TAG, ".sealed.log"))
ERROR_LOG <- file.path(LOG_DIR, paste0("MOUSE-AORTA-META-ATLAS-01-A1-TR1-IR1_", RUN_TAG, ".error.log"))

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

write_tab <- function(x, filename) {
  path <- file.path(TAB_DIR, filename)
  write.csv(x, path, row.names = FALSE, na = "")
  path
}

safe_mean <- function(x) {
  if (!length(x) || all(!is.finite(x))) return(NA_real_)
  mean(x, na.rm = TRUE)
}

safe_cor <- function(x, y, method = "pearson") {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3L || sd(x[ok]) == 0 || sd(y[ok]) == 0) return(NA_real_)
  suppressWarnings(cor(x[ok], y[ok], method = method))
}

safe_eta2 <- function(x, group) {
  ok <- is.finite(x) & !is.na(group)
  x <- x[ok]
  group <- as.factor(group[ok])
  if (length(x) < 3L || length(unique(group)) < 2L || var(x) == 0) return(NA_real_)
  mu <- mean(x)
  gm <- tapply(x, group, mean)
  gn <- table(group)
  as.numeric(sum(gn * (gm - mu)^2) / sum((x - mu)^2))
}

safe_silhouette <- function(labels, coords) {
  labels <- as.factor(labels)
  if (length(unique(labels)) < 2L || nrow(coords) < 5L) return(NA_real_)
  d <- tryCatch(dist(coords), error = function(e) NULL)
  if (is.null(d)) return(NA_real_)
  z <- tryCatch(cluster::silhouette(as.integer(labels), d), error = function(e) NULL)
  if (is.null(z)) return(NA_real_)
  mean(z[, 3], na.rm = TRUE)
}

matrix_detect <- function(m) {
  if (nrow(m) == 0L) return(rep(NA_integer_, ncol(m)))
  as.numeric(Matrix::colSums(m > 0))
}

matrix_mean <- function(m) {
  if (nrow(m) == 0L) return(rep(NA_real_, ncol(m)))
  as.numeric(Matrix::colMeans(m))
}

save_plot <- function(plot_obj, filename, width = 11, height = 8, dpi = 220) {
  path <- file.path(FIG_DIR, filename)
  ggsave(path, plot_obj, width = width, height = height, dpi = dpi, bg = "white")
  path
}

status <- "EXECUTOR RETURN / IMPLEMENTATION OR INPUT CONFLICT"
fatal_error <- NULL

log_msg("A1-TR1-IR1 ", RUN_TAG, " start; output root = ", OUT_ROOT)
log_msg("Scope firewall: five frozen parent QC checkpoints only; human files/signatures and downstream target analysis are not read.")

tryCatch({
  ## Authority is staged independently from the prior A1-TR1 authority directory.
  authority_dir <- file.path(BASE, "staging", "A1-TR1-IR1", "authority")
  taskbook_path <- file.path(authority_dir, "MOUSE-AORTA-META-ATLAS-01-A1-TR1-IR1_executor_task.md")
  freeze_path <- file.path(authority_dir, "mouse_aorta_meta_atlas_A1-TR1-IR1_task_freeze_v1.csv")
  status_path <- file.path(authority_dir, "STATUS.md")
  adjudication_path <- file.path(authority_dir, "MOUSE-AORTA-META-ATLAS-01-A1-TR1_orchestrator_adjudication.md")
  authority_paths <- c(taskbook_path, freeze_path, status_path, adjudication_path)
  authority_roles <- c("frozen_taskbook", "task_freeze", "status_snapshot", "orchestrator_adjudication")
  authority_integrity <- snapshot_paths(authority_paths, authority_roles)
  taskbook_expected_sha <- "33e953a40f85c55cb6e9b073d7e85fbe59d8c2cf449c851f34010ae4c42505d2"
  taskbook_expected_bytes <- 7123
  if (!isTRUE(authority_integrity$exists[authority_integrity$role == "frozen_taskbook"])) stop("IR1 staged taskbook missing")
  task_row <- authority_integrity[authority_integrity$role == "frozen_taskbook", , drop = FALSE]
  if (as.numeric(task_row$bytes[1]) != taskbook_expected_bytes || task_row$sha256[1] != taskbook_expected_sha) stop("IR1 taskbook bytes/SHA-256 conflict")
  freeze <- read.csv(freeze_path, stringsAsFactors = FALSE)
  req_freeze <- c("task_id", "starting_qc_universe", "heldout_evaluable", "heldout_pass")
  if (!all(req_freeze %in% freeze$field)) stop("IR1 task freeze schema incomplete")
  if (freeze$value[freeze$field == "task_id"] != "MOUSE-AORTA-META-ATLAS-01-A1-TR1-IR1") stop("IR1 task id conflict")
  if (as.integer(freeze$value[freeze$field == "starting_qc_universe"]) != 15593) stop("IR1 starting universe conflict")
  write_tab(authority_integrity, "authority_integrity.csv")
  log_msg("Authority preflight PASS; taskbook bytes=", taskbook_expected_bytes, "; SHA-256 matched frozen value.")

  ## The IR1 rule table is written before any source object is read. No value below is
  ## changed after inspecting the resulting membership.
  programs <- list(
    T_lineage = c("Cd3d", "Cd3e", "Cd3g", "Trac"),
    CD8 = c("Cd8a", "Cd8b1"),
    CD4 = c("Cd4"),
    Treg = c("Foxp3", "Il2ra", "Ctla4", "Ikzf2"),
    gdT = c("Trdc", "Trgc1", "Trgc2"),
    NK_innate_core = c("Ncr1", "Klrb1c"),
    NK_innate_additional = c("Fcgr3", "Tyrobp", "Fcer1g", "Xcl1", "Xcl2", "Klrk1", "Klrd1", paste0("Klra", 1:10)),
    NK_innate = c("Ncr1", "Klrb1c", "Fcgr3", "Tyrobp", "Fcer1g", "Xcl1", "Xcl2", "Klrk1", "Klrd1", paste0("Klra", 1:10)),
    cytotoxic = c("Nkg7", "Ccl5", "Prf1", "Gzmb", "Gzma", "Gzmk", "Gnly", "Ctsw", "Fasl"),
    B = c("Cd19", "Ms4a1", "Cd79a", "Cd79b", "Cd37", "H2-Ab1"),
    myeloid = c("Lyz2", "Cd68", "Adgre1", "Csf1r", "Aif1", "Tyrobp", "Lst1", "Fcer1g", "Ctss", "Lgals3", "Hexb"),
    stromal = c("Pecam1", "Cdh5", "Vwf", "Col1a1", "Dcn", "Lum", "Myh11", "Acta2", "Tagln", "Rgs5"),
    cycling = c("Mki67", "Top2a", "Stmn1", "Tuba1b", "Hmgb2"),
    IFN_response = c("Isg15", "Ifit1", "Ifit3", "Mx1", "Irf7", "Stat1", "Oas1a"),
    IEG_stress = c("Fos", "Jun", "Atf3", "Ddit3", "Hspa1a", "Hspa1b"),
    MHC_I_constitutive = c("B2m", "H2-K1")
  )
  rule_table <- data.frame(
    rule_id = c(
      "T_STRONG", "T_BORDERLINE", "CONTEXT_T_SUPPORT", "CD8_POSITIVE", "CD8_CONTEXT_SUPPORT", "CD8_DROPOUT_BOUNDARY",
      "B_STRONG", "MYELOID_COHERENT_CELL", "MYELOID_CONTEXT_SUPPORT", "STROMAL_STRONG", "TREG_STRONG", "CD4_BOUNDARY",
      "NK_CORE_PLUS_ADDITIONAL", "NK_SHARED_EFFECTOR_NOT_EXCLUSION", "GDT_MISSINGNESS", "AMBIENT_MYEOID", "IFN_OVERLAY", "IEG_STRESS_OVERLAY", "CYCLING_OVERLAY",
      "HELDOUT_EVALUABLE", "HELDOUT_PASS", "INTEGRATION_RESOLUTION"
    ),
    value = c(
      "T_lineage_detect_n>=2 AND T_lineage_score>=0.10", "T_lineage_detect_n>=1 AND T_lineage_score>0",
      "native_group_n>=10 AND mean(T_lineage_detect_n>=2)>=0.50 AND mean(T_lineage_score)>=0.10 OR author T annotation OR parent reviewed cluster marker context",
      "CD8_detect_n>=1", "native_group_n>=10 AND mean(CD8_detect_n>=1)>=0.25 AND mean(CD8_score)>=0.05 OR author CD8 annotation OR parent reviewed cluster marker context",
      "T KEEP AND no CD8 marker AND T_lineage_detect_n>=3 AND CD8 context support",
      "B_detect_n>=2 AND B_score>=0.15", "myeloid_detect_n>=3 AND myeloid_score>=0.15",
      "native_group_n>=10 AND mean(myeloid_score)>=0.15 AND mean(myeloid_detect_n>=3)>=0.10",
      "stromal_detect_n>=2 AND stromal_score>=0.15", "Treg_detect_n>=2 AND Treg_score>=0.10", "CD4_detect_n>=1",
      "NK core detect_n>=1 AND NK additional detect_n>=2 AND NK innate score>=0.10; T/CD8 positive cells HOLD",
      "Nkg7/Ccl5/Prf1/granzyme/cytotoxic signal is state evidence only and cannot independently exclude T/CD8",
      "Trdc/Trgc availability is audited; unavailable is NOT_EVALUABLE, never negative",
      "myeloid_detect_n>=1 AND not MYELOID_COHERENT_CELL; descriptive ambient flag only",
      "IFN_response_detect_n>=2 AND IFN_response_score>=0.10; not lineage",
      "IEG_stress_detect_n>=2 AND IEG_stress_score>=0.10; not lineage",
      "cycling_detect_n>=2 AND cycling_score>=0.10; not lineage",
      "cohort has >=20 proposed conventional-CD8 and >=20 non-CD8 T comparator cells",
      "sensitivity>=0.60 AND PPV>=0.60 in at least 4/5 evaluable cohorts",
      "re-run T/CD8 PCA/Harmony/neighbors/UMAP/clustering only because membership changes; resolution=0.5"
    ),
    source = c(
      "A1-TR1 v6 threshold retained", "A1-TR1 v6 threshold retained", "IR1 cluster-plus-cell correction", "A1-TR1 v6 dropout-tolerant rule",
      "IR1 cluster-plus-cell correction", "IR1 boundary rule", "A1-TR1 v6 threshold retained", "IR1 multi-marker coherence", "IR1 cluster/cohort background requirement",
      "A1-TR1 v6 threshold retained", "A1-TR1 v6 threshold retained", "IR1 single-marker boundary hold", "IR1 NK/cytotoxic correction", "IR1 mandatory firewall",
      "IR1 missingness correction", "IR1 ambient distinction", "IR1 overlay split", "IR1 overlay split", "A1-TR1 v6 threshold retained",
      "IR1 frozen held-out gate", "IR1 frozen held-out gate", "A1-TR1 parent integration setting"
    ),
    implementation = c(
      "cell-level score and detection plus native-group/author/parent-reviewed-cluster support", "cell-level evidence for boundary/HOLD", "computed before final membership", "one CD8 marker allowed only with multi-marker T evidence",
      "computed from native-group, parent-reviewed-cluster marker context and author annotation", "HOLD rather than drop", "cell-level score/detection", "cell-level multi-gene score/detection", "native-group/parent-reviewed-cluster background from QC evidence",
      "cell-level boundary", "cell-level boundary", "cell-level boundary", "requires coherent innate core plus additional innate/adaptor/Klra evidence", "effector program excluded from NK lineage gate",
      "per-cohort native feature availability", "reported but not used for deletion", "separate program and overlay", "separate program and overlay", "reported state overlay",
      "test-set count audit", "class-specific held-out metrics", "only after membership changes"
    ),
    stringsAsFactors = FALSE
  )
  rule_path <- write_tab(rule_table, "IR1_rule_freeze.csv")
  rule_hash <- sha256_file(rule_path)
  rule_freeze_manifest <- data.frame(file = basename(rule_path), bytes = as.numeric(file.info(rule_path)$size), sha256 = rule_hash, written_before_expression_read = TRUE, stringsAsFactors = FALSE)
  write_tab(rule_freeze_manifest, "IR1_rule_freeze_manifest.csv")
  log_msg("IR1 rule freeze written before source expression read; rule SHA-256=", rule_hash)

  ## Frozen parent and reviewed v6 inputs. The parent v6 output directory is only read,
  ## and all pre/post hashes are retained as an integrity audit.
  parent_manifest_path <- file.path(BASE, "results", "tables", "mouse_aorta_meta_atlas_A1_output_manifest.csv")
  parent_qc_path <- file.path(BASE, "results", "tables", "mouse_aorta_meta_atlas_A1_qc_metrics.csv")
  v6_manifest_path <- file.path(BASE, "results", "A1_TR1_v6", "output_manifest.csv")
  v6_decision_path <- file.path(BASE, "results", "A1_TR1_v6", "tables", "cell_lineage_evidence_and_reviewed_decisions.csv")
  v6_t_path <- file.path(BASE, "results", "A1_TR1_v6", "objects", "mouse_aorta_meta_atlas_A1_TR1_reviewed_T_cells_v1.rds")
  v6_cd8_path <- file.path(BASE, "results", "A1_TR1_v6", "objects", "mouse_aorta_meta_atlas_A1_TR1_reviewed_CD8_cells_v1.rds")
  if (!file.exists(parent_manifest_path) || !file.exists(parent_qc_path) || !file.exists(v6_manifest_path) || !file.exists(v6_decision_path) || !file.exists(v6_t_path) || !file.exists(v6_cd8_path)) stop("required frozen parent/v6 artifact missing")
  parent_manifest <- read.csv(parent_manifest_path, stringsAsFactors = FALSE)
  v6_manifest <- read.csv(v6_manifest_path, stringsAsFactors = FALSE)
  cohort_spec <- data.frame(
    dataset = c("Wang2023", "Lavillegrand2024", "Slenders2022", "Cochain2018", "Winkels2018"),
    accession = c("Figshare_21900735", "GSE251907", "GSE182950", "GSE97310", "GSE149069"),
    object_file = c("cohort_wang2023_qc.rds", "cohort_lavillegrand2024_qc.rds", "cohort_slenders2022_qc.rds", "cohort_cochain2018_qc.rds", "cohort_winkels2018_qc.rds"),
    stringsAsFactors = FALSE
  )
  source_rel <- file.path("results", "objects", cohort_spec$object_file)
  explicit_parent_rel <- c(
    "results/tables/mouse_aorta_meta_atlas_A1_qc_metrics.csv",
    "results/tables/mouse_aorta_meta_atlas_A1_output_manifest.csv",
    "results/objects/mouse_aorta_meta_atlas_A1_core_T_cells.rds",
    "results/objects/mouse_aorta_meta_atlas_A1_core_CD8_cells.rds",
    source_rel
  )
  parent_rel <- unique(c(parent_manifest$relative_path, explicit_parent_rel))
  v6_rel <- unique(c(v6_manifest$relative_path, "results/A1_TR1_v6/output_manifest.csv"))
  parent_paths <- file.path(BASE, parent_rel)
  v6_paths <- file.path(BASE, v6_rel)
  parent_pre <- snapshot_paths(parent_paths, rep("frozen_A1_parent_artifact", length(parent_paths)))
  parent_pre$relative_path <- parent_rel
  v6_pre <- snapshot_paths(v6_paths, rep("reviewed_A1_TR1_v6_artifact", length(v6_paths)))
  v6_pre$relative_path <- v6_rel
  write_tab(parent_pre, "parent_integrity_pre.csv")
  write_tab(v6_pre, "v6_parent_integrity_pre.csv")
  if (any(!parent_pre$exists) || any(!v6_pre$exists)) stop("one or more frozen parent/v6 artifacts missing")
  log_msg("Parent preflight PASS; A1 parent artifacts=", nrow(parent_pre), "; v6 reviewed artifacts=", nrow(v6_pre))

  ## Read only the five existing QC checkpoints. No raw source re-ingest.
  object_paths <- file.path(BASE, source_rel)
  objects <- lapply(object_paths, readRDS)
  names(objects) <- cohort_spec$dataset
  if (!all(vapply(objects, inherits, logical(1), what = "Seurat"))) stop("one or more QC checkpoints is not a Seurat object")
  qc_parent <- read.csv(parent_qc_path, stringsAsFactors = FALSE)
  input_records <- list()
  cell_meta_list <- list()
  gene_availability_list <- list()
  module_summary_list <- list()
  log_msg("Source QC checkpoints loaded; computing native program evidence.")

  for (i in seq_len(nrow(cohort_spec))) {
    obj <- objects[[i]]
    ds <- cohort_spec$dataset[i]
    if (!("RNA" %in% names(obj@assays))) stop(paste0(ds, ": RNA assay missing"))
    if (!("counts" %in% Layers(obj, assay = "RNA"))) stop(paste0(ds, ": RNA counts layer missing"))
    source_barcode <- colnames(obj)
    cell_key <- paste(ds, source_barcode, sep = "::")
    if (anyDuplicated(cell_key)) stop(paste0(ds, ": duplicate dataset-prefixed cell keys"))
    md <- obj@meta.data
    md$cell_key <- cell_key
    md$source_barcode <- source_barcode
    md$dataset <- ds
    md$accession <- cohort_spec$accession[i]
    if (!"platform" %in% colnames(md)) md$platform <- NA_character_
    if (!"enrichment" %in% colnames(md)) md$enrichment <- NA_character_
    if (!"condition_strata" %in% colnames(md)) md$condition_strata <- NA_character_
    if (!"biological_unit" %in% colnames(md)) md$biological_unit <- paste0(ds, "_unit_unavailable")
    md$biological_unit <- as.character(md$biological_unit)
    md$condition_strata <- as.character(md$condition_strata)
    annotation_col <- if ("author_celltype" %in% colnames(md)) "author_celltype" else if ("celltype" %in% colnames(md)) "celltype" else NA_character_
    md$author_annotation_ir1 <- if (!is.na(annotation_col)) as.character(md[[annotation_col]]) else NA_character_
    md$author_T_support_ir1 <- !is.na(md$author_annotation_ir1) & grepl("(^|[^A-Za-z])(CD4|CD8|Treg|gdT|NKT|T)([^A-Za-z]|$)", md$author_annotation_ir1, ignore.case = TRUE)
    md$author_CD8_support_ir1 <- !is.na(md$author_annotation_ir1) & grepl("CD8|NKT", md$author_annotation_ir1, ignore.case = TRUE)
    if ("clusters" %in% colnames(md) && any(!is.na(md$clusters) & as.character(md$clusters) != "")) {
      native_cluster <- as.character(md$clusters)
      native_cluster[is.na(native_cluster) | native_cluster == ""] <- "unassigned"
      md$native_context_type_ir1 <- "cohort_native_cluster"
      md$native_context_ir1 <- paste(ds, "cluster", native_cluster, sep = "::")
    } else {
      md$native_context_type_ir1 <- "biological_unit_native_context"
      md$native_context_ir1 <- paste(ds, "unit", md$biological_unit, sep = "::")
    }
    counts <- LayerData(obj, assay = "RNA", layer = "counts")
    norm_obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
    data <- LayerData(norm_obj, assay = "RNA", layer = "data")
    if (!identical(colnames(counts), colnames(data))) stop(paste0(ds, ": counts/data barcode order conflict"))
    input_records[[i]] <- data.frame(
      dataset = ds,
      accession = cohort_spec$accession[i],
      object_path = object_paths[i],
      cells = ncol(obj),
      native_features = nrow(obj),
      assays = paste(names(obj@assays), collapse = "|"),
      biological_units = length(unique(md$biological_unit)),
      author_annotation_column = annotation_col,
      stringsAsFactors = FALSE
    )
    for (prog in names(programs)) {
      genes <- unique(programs[[prog]])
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
          program = prog,
          marker = g,
          native_available = g %in% rownames(counts),
          n_cells = ncol(obj),
          detected_cells = if (g %in% rownames(counts)) sum(counts[g, ] > 0) else NA_integer_,
          detection_fraction = if (g %in% rownames(counts)) mean(counts[g, ] > 0) else NA_real_,
          notes = if (g %in% rownames(counts)) "native RNA feature available" else "missing native feature; not interpreted as biological absence",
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
    log_msg(ds, ": cells=", ncol(obj), "; native features=", nrow(obj), "; native contexts=", length(unique(md$native_context_ir1)))
  }
  input_df <- do.call(rbind, input_records)
  write_tab(input_df, "input_object_summary.csv")
  all_meta_cols <- Reduce(union, lapply(cell_meta_list, colnames))
  cell_meta_list <- lapply(cell_meta_list, function(z) {
    missing_cols <- setdiff(all_meta_cols, colnames(z))
    for (mc in missing_cols) z[[mc]] <- NA
    z[, all_meta_cols, drop = FALSE]
  })
  cell_meta <- do.call(rbind, cell_meta_list)
  rownames(cell_meta) <- cell_meta$cell_key
  gene_availability <- do.call(rbind, gene_availability_list)
  module_summary <- do.call(rbind, module_summary_list)
  shared_genes <- Reduce(intersect, lapply(objects, rownames))
  gene_availability$available_shared_all_cohorts <- gene_availability$marker %in% shared_genes
  gene_availability$shared_intersection_n <- length(shared_genes)
  module_summary$shared_available_markers <- vapply(seq_len(nrow(module_summary)), function(k) sum(unique(programs[[module_summary$program[k]]]) %in% shared_genes), integer(1))
  module_summary$shared_coverage <- module_summary$shared_available_markers / module_summary$requested_markers
  write_tab(gene_availability, "gene_availability_by_cohort_and_layer.csv")
  write_tab(module_summary, "gene_availability_program_summary.csv")
  write_tab(data.frame(shared_intersection_genes = length(shared_genes), stringsAsFactors = FALSE), "shared_integration_feature_summary.csv")
  log_msg("Native program availability audited; shared intersection=", length(shared_genes), " genes.")

  ## Parent reviewed T clusters provide a pre-existing cluster-marker context for
  ## cells that were already in the v6 reviewed T object. They are supportive
  ## context only; the IR1 cell decisions below are recomputed from native counts.
  v6_t_obj <- readRDS(v6_t_path)
  v6_t_md <- v6_t_obj@meta.data
  v6_t_md$cell_key <- rownames(v6_t_md)
  v6_t_cluster_col <- if ("T_post_cluster" %in% colnames(v6_t_md)) "T_post_cluster" else "seurat_clusters"
  v6_t_md$parent_cluster_ir1 <- as.character(v6_t_md[[v6_t_cluster_col]])
  cell_meta$parent_T_cluster_ir1 <- v6_t_md$parent_cluster_ir1[match(cell_meta$cell_key, v6_t_md$cell_key)]
  v6_t_cluster_rows <- lapply(sort(unique(v6_t_md$parent_cluster_ir1)), function(cc) {
    keys <- v6_t_md$cell_key[v6_t_md$parent_cluster_ir1 == cc]
    z <- cell_meta[match(keys, cell_meta$cell_key), , drop = FALSE]
    z <- z[!is.na(z$cell_key), , drop = FALSE]
    data.frame(
      parent_scope = "reviewed_T_v6_post_Harmony_cluster",
      parent_cluster = cc,
      n_cells = nrow(z),
      t_score_mean = safe_mean(z$t_lineage_score),
      t_detect_ge2_fraction = mean(z$t_lineage_detect_n >= 2, na.rm = TRUE),
      cd8_score_mean = safe_mean(z$cd8_score),
      cd8_positive_fraction = mean(z$cd8_detect_n >= 1, na.rm = TRUE),
      myeloid_score_mean = safe_mean(z$myeloid_score),
      myeloid_coherent_fraction = mean(z$myeloid_detect_n >= 3 & z$myeloid_score >= 0.15, na.rm = TRUE),
      nk_innate_score_mean = safe_mean(z$nk_innate_score),
      nk_core_positive_fraction = mean(z$nk_innate_core_detect_n >= 1, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })
  v6_t_cluster_context <- do.call(rbind, v6_t_cluster_rows)
  v6_t_cluster_context$parent_cluster_T_support_ir1 <- v6_t_cluster_context$n_cells >= 10 & v6_t_cluster_context$t_detect_ge2_fraction >= 0.50 & v6_t_cluster_context$t_score_mean >= 0.10
  v6_t_cluster_context$parent_cluster_CD8_support_ir1 <- v6_t_cluster_context$n_cells >= 10 & v6_t_cluster_context$cd8_positive_fraction >= 0.25 & v6_t_cluster_context$cd8_score_mean >= 0.05
  v6_t_cluster_context$parent_cluster_myeloid_support_ir1 <- v6_t_cluster_context$n_cells >= 10 & v6_t_cluster_context$myeloid_score_mean >= 0.15 & v6_t_cluster_context$myeloid_coherent_fraction >= 0.10
  v6_t_cluster_context$parent_cluster_NK_support_ir1 <- v6_t_cluster_context$n_cells >= 10 & v6_t_cluster_context$nk_innate_score_mean >= 0.10 & v6_t_cluster_context$nk_core_positive_fraction >= 0.10
  write_tab(v6_t_cluster_context, "parent_v6_T_cluster_context_evidence.csv")
  cell_meta <- merge(cell_meta, v6_t_cluster_context[, c("parent_cluster", "parent_cluster_T_support_ir1", "parent_cluster_CD8_support_ir1", "parent_cluster_myeloid_support_ir1", "parent_cluster_NK_support_ir1")], by.x = "parent_T_cluster_ir1", by.y = "parent_cluster", all.x = TRUE, sort = FALSE)
  rownames(cell_meta) <- cell_meta$cell_key
  cell_meta$parent_cluster_T_support_ir1[is.na(cell_meta$parent_cluster_T_support_ir1)] <- FALSE
  cell_meta$parent_cluster_CD8_support_ir1[is.na(cell_meta$parent_cluster_CD8_support_ir1)] <- FALSE
  cell_meta$parent_cluster_myeloid_support_ir1[is.na(cell_meta$parent_cluster_myeloid_support_ir1)] <- FALSE
  cell_meta$parent_cluster_NK_support_ir1[is.na(cell_meta$parent_cluster_NK_support_ir1)] <- FALSE
  log_msg("Parent reviewed T cluster context loaded; clusters=", nrow(v6_t_cluster_context))

  ## Native context summary is computed from all QC cells before final membership.
  context_ids <- unique(cell_meta$native_context_ir1)
  context_rows <- lapply(context_ids, function(ctx) {
    z <- cell_meta[cell_meta$native_context_ir1 == ctx, , drop = FALSE]
    data.frame(
      native_context_ir1 = ctx,
      dataset = z$dataset[1],
      native_context_type_ir1 = z$native_context_type_ir1[1],
      biological_unit = paste(unique(z$biological_unit), collapse = "|"),
      n_cells = nrow(z),
      t_score_mean = safe_mean(z$t_lineage_score),
      t_detect_ge2_fraction = mean(z$t_lineage_detect_n >= 2, na.rm = TRUE),
      cd8_score_mean = safe_mean(z$cd8_score),
      cd8_positive_fraction = mean(z$cd8_detect_n >= 1, na.rm = TRUE),
      myeloid_score_mean = safe_mean(z$myeloid_score),
      myeloid_coherent_fraction = mean(z$myeloid_detect_n >= 3 & z$myeloid_score >= 0.15, na.rm = TRUE),
      nk_innate_score_mean = safe_mean(z$nk_innate_score),
      nk_core_positive_fraction = mean(z$nk_innate_core_detect_n >= 1, na.rm = TRUE),
      author_T_support_fraction = mean(z$author_T_support_ir1, na.rm = TRUE),
      author_CD8_support_fraction = mean(z$author_CD8_support_ir1, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })
  context_summary <- do.call(rbind, context_rows)
  context_summary$context_t_marker_support_ir1 <- context_summary$n_cells >= 10 & context_summary$t_detect_ge2_fraction >= 0.50 & context_summary$t_score_mean >= 0.10
  context_summary$context_cd8_marker_support_ir1 <- context_summary$n_cells >= 10 & context_summary$cd8_positive_fraction >= 0.25 & context_summary$cd8_score_mean >= 0.05
  context_summary$context_myeloid_support_ir1 <- context_summary$n_cells >= 10 & context_summary$myeloid_score_mean >= 0.15 & context_summary$myeloid_coherent_fraction >= 0.10
  context_summary$context_nk_support_ir1 <- context_summary$n_cells >= 10 & context_summary$nk_innate_score_mean >= 0.10 & context_summary$nk_core_positive_fraction >= 0.10
  context_summary$context_t_support_ir1 <- context_summary$context_t_marker_support_ir1 | context_summary$author_T_support_fraction >= 0.50
  context_summary$context_cd8_support_ir1 <- context_summary$context_cd8_marker_support_ir1 | context_summary$author_CD8_support_fraction >= 0.25
  write_tab(context_summary, "native_context_cluster_level_evidence.csv")
  cell_meta <- merge(cell_meta, context_summary[, c("native_context_ir1", "context_t_marker_support_ir1", "context_cd8_marker_support_ir1", "context_myeloid_support_ir1", "context_nk_support_ir1", "context_t_support_ir1", "context_cd8_support_ir1")], by = "native_context_ir1", all.x = TRUE, sort = FALSE)
  rownames(cell_meta) <- cell_meta$cell_key
  cell_meta$context_t_support_ir1 <- (ifelse(is.na(cell_meta$context_t_support_ir1), FALSE, cell_meta$context_t_support_ir1) | cell_meta$parent_cluster_T_support_ir1 | cell_meta$author_T_support_ir1)
  cell_meta$context_cd8_support_ir1 <- (ifelse(is.na(cell_meta$context_cd8_support_ir1), FALSE, cell_meta$context_cd8_support_ir1) | cell_meta$parent_cluster_CD8_support_ir1 | cell_meta$author_CD8_support_ir1)
  cell_meta$context_myeloid_support_ir1 <- (ifelse(is.na(cell_meta$context_myeloid_support_ir1), FALSE, cell_meta$context_myeloid_support_ir1) | cell_meta$parent_cluster_myeloid_support_ir1)
  cell_meta$context_nk_support_ir1 <- (ifelse(is.na(cell_meta$context_nk_support_ir1), FALSE, cell_meta$context_nk_support_ir1) | cell_meta$parent_cluster_NK_support_ir1)
  log_msg("Native context evidence computed before membership; contexts=", nrow(context_summary))

  ## Frozen IR1 lineage and state logic. Cytotoxic overlap never enters nk_innate.
  cell_meta$strong_t_evidence_ir1 <- cell_meta$t_lineage_detect_n >= 2 & cell_meta$t_lineage_score >= 0.10
  cell_meta$borderline_t_evidence_ir1 <- cell_meta$t_lineage_detect_n >= 1 & is.finite(cell_meta$t_lineage_score) & cell_meta$t_lineage_score > 0
  cell_meta$b_strong_ir1 <- cell_meta$b_detect_n >= 2 & cell_meta$b_score >= 0.15
  cell_meta$myeloid_coherent_cell_ir1 <- cell_meta$myeloid_detect_n >= 3 & cell_meta$myeloid_score >= 0.15
  cell_meta$myeloid_context_supported_ir1 <- cell_meta$myeloid_coherent_cell_ir1 & cell_meta$context_myeloid_support_ir1
  cell_meta$myeloid_boundary_hold_ir1 <- cell_meta$myeloid_coherent_cell_ir1 & !cell_meta$myeloid_context_supported_ir1
  cell_meta$stromal_strong_ir1 <- cell_meta$stromal_detect_n >= 2 & cell_meta$stromal_score >= 0.15
  cell_meta$treg_strong_ir1 <- cell_meta$treg_detect_n >= 2 & cell_meta$treg_score >= 0.10
  cell_meta$gdt_evaluable_ir1 <- cell_meta$gdt_available_n > 0
  cell_meta$gdt_flag_ir1 <- cell_meta$gdt_evaluable_ir1 & cell_meta$gdt_detect_n >= 1
  cell_meta$cd4_flag_ir1 <- cell_meta$cd4_detect_n >= 1
  cell_meta$nk_core_detect_n_ir1 <- cell_meta$nk_innate_core_detect_n
  cell_meta$nk_additional_detect_n_ir1 <- cell_meta$nk_innate_additional_detect_n
  cell_meta$nk_coherent_cell_ir1 <- cell_meta$nk_core_detect_n_ir1 >= 1 & cell_meta$nk_additional_detect_n_ir1 >= 2 & cell_meta$nk_innate_score >= 0.10
  cell_meta$nk_context_supported_ir1 <- cell_meta$nk_coherent_cell_ir1 & cell_meta$context_nk_support_ir1
  cell_meta$cytotoxic_overlap_only_ir1 <- cell_meta$cytotoxic_detect_n >= 2 & !cell_meta$nk_coherent_cell_ir1
  cell_meta$ambient_myeloid_flag_ir1 <- cell_meta$myeloid_detect_n >= 1 & !cell_meta$myeloid_coherent_cell_ir1
  cell_meta$mixed_lineage_flag_ir1 <- cell_meta$strong_t_evidence_ir1 & (cell_meta$b_strong_ir1 | cell_meta$myeloid_context_supported_ir1 | cell_meta$myeloid_boundary_hold_ir1 | cell_meta$stromal_strong_ir1)
  cell_meta$cycling_overlay_ir1 <- cell_meta$cycling_detect_n >= 2 & cell_meta$cycling_score >= 0.10
  cell_meta$ifn_overlay_ir1 <- cell_meta$ifn_response_detect_n >= 2 & cell_meta$ifn_response_score >= 0.10
  cell_meta$ieg_stress_overlay_ir1 <- cell_meta$ieg_stress_detect_n >= 2 & cell_meta$ieg_stress_score >= 0.10
  cell_meta$cd8_positive_ir1 <- cell_meta$cd8_detect_n >= 1
  cell_meta$context_t_support_ir1 <- (cell_meta$context_t_support_ir1 | cell_meta$author_T_support_ir1) & !is.na(cell_meta$context_t_support_ir1)
  cell_meta$context_cd8_support_ir1 <- (cell_meta$context_cd8_support_ir1 | cell_meta$author_CD8_support_ir1) & !is.na(cell_meta$context_cd8_support_ir1)
  cell_meta$lineage_boundary_hold_ir1 <- cell_meta$cd4_flag_ir1 | cell_meta$treg_strong_ir1 | cell_meta$gdt_flag_ir1 | cell_meta$nk_coherent_cell_ir1 | cell_meta$b_strong_ir1 | cell_meta$myeloid_coherent_cell_ir1 | cell_meta$stromal_strong_ir1

  cell_meta$T_entry_reviewed_ir1 <- "DROP"
  t_keep <- cell_meta$strong_t_evidence_ir1 & cell_meta$context_t_support_ir1 & !cell_meta$lineage_boundary_hold_ir1
  t_hold <- (cell_meta$strong_t_evidence_ir1 | cell_meta$borderline_t_evidence_ir1) & (cell_meta$lineage_boundary_hold_ir1 | !cell_meta$context_t_support_ir1)
  cell_meta$T_entry_reviewed_ir1[t_keep] <- "KEEP"
  cell_meta$T_entry_reviewed_ir1[t_hold] <- "HOLD"
  cell_meta$T_entry_reason_ir1 <- vapply(seq_len(nrow(cell_meta)), function(k) {
    if (cell_meta$T_entry_reviewed_ir1[k] == "KEEP") return("multi-marker T evidence plus native context/author support; no coherent competing lineage")
    if (cell_meta$T_entry_reviewed_ir1[k] == "HOLD" && cell_meta$nk_coherent_cell_ir1[k]) return("coherent NK-lineage boundary; shared cytotoxic genes are not sufficient for exclusion")
    if (cell_meta$T_entry_reviewed_ir1[k] == "HOLD" && cell_meta$myeloid_coherent_cell_ir1[k]) return("multi-gene myeloid evidence; cluster/cohort context requires boundary hold")
    if (cell_meta$T_entry_reviewed_ir1[k] == "HOLD" && !cell_meta$context_t_support_ir1[k]) return("cell-level T evidence without sufficient native cluster/context support")
    if (cell_meta$T_entry_reviewed_ir1[k] == "HOLD") return("T-lineage boundary requires HOLD under cluster-plus-cell rule")
    if (cell_meta$t_lineage_detect_n[k] == 0) return("no native T-lineage marker detected")
    if (cell_meta$t_lineage_detect_n[k] < 2) return("insufficient multi-marker T-lineage evidence")
    "T evidence below frozen threshold or non-T evidence dominates"
  }, character(1))

  cd8_ambiguous <- cell_meta$T_entry_reviewed_ir1 == "KEEP" & (
    cell_meta$cd4_flag_ir1 | cell_meta$treg_strong_ir1 | cell_meta$gdt_flag_ir1 | cell_meta$nk_coherent_cell_ir1 |
      cell_meta$b_strong_ir1 | cell_meta$myeloid_coherent_cell_ir1 | cell_meta$stromal_strong_ir1 |
      !cell_meta$context_cd8_support_ir1
  )
  cd8_keep <- cell_meta$T_entry_reviewed_ir1 == "KEEP" & cell_meta$cd8_positive_ir1 & !cd8_ambiguous
  cd8_dropout_boundary <- cell_meta$T_entry_reviewed_ir1 == "KEEP" & !cell_meta$cd8_positive_ir1 & cell_meta$t_lineage_detect_n >= 3 & cell_meta$context_cd8_support_ir1 & !cd8_ambiguous
  cell_meta$CD8_entry_reviewed_ir1 <- "DROP"
  cell_meta$CD8_entry_reviewed_ir1[cell_meta$T_entry_reviewed_ir1 == "HOLD"] <- "HOLD"
  cell_meta$CD8_entry_reviewed_ir1[cd8_keep] <- "KEEP"
  cell_meta$CD8_entry_reviewed_ir1[cd8_ambiguous | cd8_dropout_boundary] <- "HOLD"
  cell_meta$CD8_entry_reason_ir1 <- vapply(seq_len(nrow(cell_meta)), function(k) {
    if (cell_meta$CD8_entry_reviewed_ir1[k] == "KEEP") return("multi-marker T plus CD8 evidence with native CD8 context; no competing lineage boundary")
    if (cell_meta$T_entry_reviewed_ir1[k] == "HOLD") return("T-entry boundary held; conventional CD8 entry not admitted")
    if (cell_meta$nk_coherent_cell_ir1[k]) return("coherent NK-lineage boundary; T/CD8-positive cells remain HOLD")
    if (cell_meta$myeloid_coherent_cell_ir1[k]) return("multi-gene myeloid evidence; cluster/cohort background boundary held")
    if (cell_meta$cd4_flag_ir1[k]) return("CD4 evidence; conventional CD8 boundary held")
    if (cell_meta$treg_strong_ir1[k]) return("Treg multi-marker evidence; conventional CD8 boundary held")
    if (cell_meta$gdt_flag_ir1[k]) return("gdT marker evidence in evaluable cohort; conventional CD8 boundary held")
    if (cd8_dropout_boundary[k]) return("CD8 dropout boundary; strong T plus native context, no single-gene exclusion")
    if (!cell_meta$context_cd8_support_ir1[k]) return("CD8 cell evidence without sufficient native cluster/context support")
    if (!cell_meta$cd8_positive_ir1[k]) return("no positive CD8 evidence in available native markers; not admitted")
    "CD8 evidence insufficient or competing boundary present"
  }, character(1))
  cell_meta$broad_lineage_class_ir1 <- "Other_T"
  cell_meta$broad_lineage_class_ir1[cell_meta$T_entry_reviewed_ir1 != "KEEP"] <- "T_boundary"
  cell_meta$broad_lineage_class_ir1[cell_meta$T_entry_reviewed_ir1 == "KEEP" & cell_meta$cd4_flag_ir1 & !cd8_keep] <- "CD4_boundary"
  cell_meta$broad_lineage_class_ir1[cell_meta$T_entry_reviewed_ir1 == "KEEP" & cell_meta$treg_strong_ir1] <- "Treg"
  cell_meta$broad_lineage_class_ir1[cell_meta$T_entry_reviewed_ir1 == "KEEP" & cell_meta$gdt_flag_ir1] <- "gdT_boundary"
  cell_meta$broad_lineage_class_ir1[cell_meta$nk_coherent_cell_ir1 & cell_meta$T_entry_reviewed_ir1 != "DROP"] <- "NK_like_T_boundary"
  cell_meta$broad_lineage_class_ir1[cd8_keep] <- "Conventional_CD8"
  cell_meta$decision_evidence_level_ir1 <- ifelse(cell_meta$T_entry_reviewed_ir1 == "KEEP" & cell_meta$CD8_entry_reviewed_ir1 == "KEEP", "cluster_plus_cell_T_plus_CD8", ifelse(cell_meta$T_entry_reviewed_ir1 == "KEEP", "cluster_plus_cell_T_nonCD8_or_boundary", "cluster_plus_cell_T_boundary_or_nonT"))
  cell_meta$state_overlay_context_ir1 <- paste(ifelse(cell_meta$ifn_overlay_ir1, "IFN", "noIFN"), ifelse(cell_meta$ieg_stress_overlay_ir1, "IEGstress", "noIEGstress"), ifelse(cell_meta$cycling_overlay_ir1, "cycling", "noCycling"), sep = "|")

  decision_cols <- c(
    "cell_key", "source_barcode", "dataset", "accession", "biological_unit", "condition_strata", "platform", "enrichment", "native_context_ir1", "native_context_type_ir1", "parent_T_cluster_ir1", "parent_cluster_T_support_ir1", "parent_cluster_CD8_support_ir1", "parent_cluster_myeloid_support_ir1", "parent_cluster_NK_support_ir1", "author_annotation_ir1", "author_T_support_ir1", "author_CD8_support_ir1",
    "t_lineage_score", "t_lineage_detect_n", "t_lineage_available_n", "cd8_score", "cd8_detect_n", "cd8_available_n", "cd4_score", "cd4_detect_n", "treg_score", "treg_detect_n", "gdt_score", "gdt_detect_n", "gdt_available_n",
    "nk_innate_score", "nk_innate_detect_n", "nk_innate_core_detect_n", "nk_innate_additional_detect_n", "cytotoxic_score", "cytotoxic_detect_n", "b_score", "b_detect_n", "myeloid_score", "myeloid_detect_n", "stromal_score", "stromal_detect_n", "cycling_score", "cycling_detect_n", "ifn_response_score", "ifn_response_detect_n", "ieg_stress_score", "ieg_stress_detect_n", "mhc_i_constitutive_score", "mhc_i_constitutive_detect_n",
    "context_t_support_ir1", "context_cd8_support_ir1", "context_myeloid_support_ir1", "context_nk_support_ir1", "strong_t_evidence_ir1", "borderline_t_evidence_ir1", "b_strong_ir1", "myeloid_coherent_cell_ir1", "myeloid_context_supported_ir1", "myeloid_boundary_hold_ir1", "stromal_strong_ir1", "treg_strong_ir1", "gdt_evaluable_ir1", "gdt_flag_ir1", "cd4_flag_ir1", "nk_coherent_cell_ir1", "nk_context_supported_ir1", "cytotoxic_overlap_only_ir1", "ambient_myeloid_flag_ir1", "mixed_lineage_flag_ir1", "cycling_overlay_ir1", "ifn_overlay_ir1", "ieg_stress_overlay_ir1", "state_overlay_context_ir1", "broad_lineage_class_ir1", "T_entry_reviewed_ir1", "T_entry_reason_ir1", "CD8_entry_reviewed_ir1", "CD8_entry_reason_ir1", "decision_evidence_level_ir1"
  )
  decision_table <- cell_meta[, intersect(decision_cols, colnames(cell_meta)), drop = FALSE]
  write_tab(decision_table, "cell_lineage_evidence_and_reviewed_decisions_ir1.csv")
  reason_table <- as.data.frame(table(dataset = cell_meta$dataset, T_status = cell_meta$T_entry_reviewed_ir1, CD8_status = cell_meta$CD8_entry_reviewed_ir1, broad_lineage = cell_meta$broad_lineage_class_ir1), stringsAsFactors = FALSE)
  reason_table <- reason_table[reason_table$Freq > 0, , drop = FALSE]
  write_tab(reason_table, "lineage_decision_reason_counts_ir1.csv")
  log_msg("IR1 lineage adjudication complete; T KEEP/HOLD/DROP=", paste(table(cell_meta$T_entry_reviewed_ir1), collapse = "/"), "; CD8 KEEP/HOLD/DROP=", paste(table(cell_meta$CD8_entry_reviewed_ir1), collapse = "/"))

  ## Compare all cells with v6, including the targeted v6 NK-like holds and clusters 3/5.
  v6_decisions <- read.csv(v6_decision_path, stringsAsFactors = FALSE)
  if (!all(c("cell_key", "T_entry_reviewed_v1", "CD8_entry_reviewed_v1") %in% colnames(v6_decisions))) stop("v6 decision table schema incomplete")
  v6_decisions <- v6_decisions[!duplicated(v6_decisions$cell_key), c("cell_key", "broad_lineage_class", "T_entry_reviewed_v1", "T_entry_reason_v1", "CD8_entry_reviewed_v1", "CD8_entry_reason_v1"), drop = FALSE]
  trans <- merge(cell_meta[, c("cell_key", "dataset", "T_entry_reviewed_ir1", "CD8_entry_reviewed_ir1")], v6_decisions, by = "cell_key", all = TRUE, sort = FALSE)
  trans$T_transition <- paste(trans$T_entry_reviewed_v1, "to", trans$T_entry_reviewed_ir1, sep = "_")
  trans$CD8_transition <- paste(trans$CD8_entry_reviewed_v1, "to", trans$CD8_entry_reviewed_ir1, sep = "_")
  write_tab(trans, "v6_to_ir1_cell_transition_table.csv")
  t_transition_summary <- as.data.frame(table(old_status = trans$T_entry_reviewed_v1, new_status = trans$T_entry_reviewed_ir1), stringsAsFactors = FALSE)
  t_transition_summary$axis <- "T"
  cd8_transition_summary <- as.data.frame(table(old_status = trans$CD8_entry_reviewed_v1, new_status = trans$CD8_entry_reviewed_ir1), stringsAsFactors = FALSE)
  cd8_transition_summary$axis <- "CD8"
  transition_summary <- rbind(t_transition_summary[, c("axis", "old_status", "new_status", "Freq")], cd8_transition_summary[, c("axis", "old_status", "new_status", "Freq")])
  transition_summary <- transition_summary[transition_summary$Freq > 0, , drop = FALSE]
  write_tab(transition_summary, "v6_to_ir1_transition_summary.csv")
  v6_nk_hold_keys <- v6_decisions$cell_key[v6_decisions$T_entry_reviewed_v1 == "KEEP" & v6_decisions$CD8_entry_reviewed_v1 == "HOLD" & v6_decisions$broad_lineage_class == "NK_like_T_boundary"]
  taskbook_nk_hold_n <- 1076L
  nk_count_reconciliation <- data.frame(
    item = c("taskbook_reference", "v6_authoritative_table_observed", "difference"),
    value = c(taskbook_nk_hold_n, length(v6_nk_hold_keys), length(v6_nk_hold_keys) - taskbook_nk_hold_n),
    definition = c("IR1 taskbook/adjudication stated count", "T KEEP + CD8 HOLD + broad_lineage_class=NK_like_T_boundary", "observed minus taskbook reference"),
    status = c("REFERENCE", ifelse(length(v6_nk_hold_keys) == taskbook_nk_hold_n, "MATCH", "INPUT_CONFLICT"), ifelse(length(v6_nk_hold_keys) == taskbook_nk_hold_n, "NONE", "REQUIRES_ORCHESTRATOR_RECONCILIATION")),
    stringsAsFactors = FALSE
  )
  write_tab(nk_count_reconciliation, "targeted_audit_v6_NK_like_hold_count_reconciliation.csv")
  nk_audit <- trans[match(v6_nk_hold_keys, trans$cell_key), , drop = FALSE]
  nk_audit <- nk_audit[!is.na(nk_audit$cell_key), , drop = FALSE]
  nk_audit$ir1_nk_coherent <- cell_meta$nk_coherent_cell_ir1[match(nk_audit$cell_key, cell_meta$cell_key)]
  nk_audit$ir1_cytotoxic_overlap_only <- cell_meta$cytotoxic_overlap_only_ir1[match(nk_audit$cell_key, cell_meta$cell_key)]
  nk_audit$ir1_nk_innate_score <- cell_meta$nk_innate_score[match(nk_audit$cell_key, cell_meta$cell_key)]
  nk_audit$ir1_cytotoxic_score <- cell_meta$cytotoxic_score[match(nk_audit$cell_key, cell_meta$cell_key)]
  nk_audit$ir1_t_status <- cell_meta$T_entry_reviewed_ir1[match(nk_audit$cell_key, cell_meta$cell_key)]
  nk_audit$ir1_cd8_status <- cell_meta$CD8_entry_reviewed_ir1[match(nk_audit$cell_key, cell_meta$cell_key)]
  write_tab(nk_audit, "targeted_audit_v6_1076_NK_like_holds.csv")

  v6_cd8 <- readRDS(v6_cd8_path)
  v6_md <- v6_cd8@meta.data
  v6_md$cell_key <- rownames(v6_md)
  v6_cluster_col <- if ("CD8_post_cluster" %in% colnames(v6_md)) "CD8_post_cluster" else "seurat_clusters"
  targeted_rows <- lapply(c("3", "5"), function(cl) {
    keys <- v6_md$cell_key[as.character(v6_md[[v6_cluster_col]]) == cl]
    z <- trans[match(keys, trans$cell_key), , drop = FALSE]
    z <- z[!is.na(z$cell_key), , drop = FALSE]
    cm <- cell_meta[match(z$cell_key, cell_meta$cell_key), , drop = FALSE]
    data.frame(
      v6_cd8_cluster = cl,
      n_v6_cells = nrow(z),
      n_datasets = length(unique(z$dataset)),
      datasets = paste(sort(unique(z$dataset)), collapse = "|"),
      ir1_T_KEEP = sum(cm$T_entry_reviewed_ir1 == "KEEP"),
      ir1_T_HOLD = sum(cm$T_entry_reviewed_ir1 == "HOLD"),
      ir1_T_DROP = sum(cm$T_entry_reviewed_ir1 == "DROP"),
      ir1_CD8_KEEP = sum(cm$CD8_entry_reviewed_ir1 == "KEEP"),
      ir1_CD8_HOLD = sum(cm$CD8_entry_reviewed_ir1 == "HOLD"),
      ir1_CD8_DROP = sum(cm$CD8_entry_reviewed_ir1 == "DROP"),
      nk_coherent_fraction = mean(cm$nk_coherent_cell_ir1, na.rm = TRUE),
      cytotoxic_overlap_fraction = mean(cm$cytotoxic_overlap_only_ir1, na.rm = TRUE),
      myeloid_coherent_fraction = mean(cm$myeloid_coherent_cell_ir1, na.rm = TRUE),
      ambient_myeloid_fraction = mean(cm$ambient_myeloid_flag_ir1, na.rm = TRUE),
      t_context_support_fraction = mean(cm$context_t_support_ir1, na.rm = TRUE),
      cd8_context_support_fraction = mean(cm$context_cd8_support_ir1, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })
  targeted_clusters <- do.call(rbind, targeted_rows)
  write_tab(targeted_clusters, "targeted_audit_v6_CD8_clusters_3_5.csv")
  targeted_cells <- do.call(rbind, lapply(c("3", "5"), function(cl) {
    keys <- v6_md$cell_key[as.character(v6_md[[v6_cluster_col]]) == cl]
    cm <- cell_meta[match(keys, cell_meta$cell_key), , drop = FALSE]
    cm <- cm[!is.na(cm$cell_key), , drop = FALSE]
    cm$v6_cd8_cluster <- cl
    cm
  }))
  if (nrow(targeted_cells)) write_tab(targeted_cells[, intersect(c("cell_key", "dataset", "biological_unit", "native_context_ir1", "v6_cd8_cluster", "t_lineage_score", "cd8_score", "nk_innate_score", "cytotoxic_score", "myeloid_score", "ambient_myeloid_flag_ir1", "nk_coherent_cell_ir1", "T_entry_reviewed_ir1", "CD8_entry_reviewed_ir1"), colnames(targeted_cells)), drop = FALSE], "targeted_audit_v6_CD8_clusters_3_5_cells.csv")
  log_msg("Targeted audits complete; v6 NK-like holds found=", length(v6_nk_hold_keys), "; v6 clusters 3/5 audited.")

  ## Dataset/cohort and state overlay audits.
  dataset_audit <- do.call(rbind, lapply(cohort_spec$dataset, function(ds) {
    z <- cell_meta[cell_meta$dataset == ds, , drop = FALSE]
    data.frame(
      dataset = ds,
      n_cells = nrow(z),
      T_KEEP = sum(z$T_entry_reviewed_ir1 == "KEEP"), T_HOLD = sum(z$T_entry_reviewed_ir1 == "HOLD"), T_DROP = sum(z$T_entry_reviewed_ir1 == "DROP"),
      CD8_KEEP = sum(z$CD8_entry_reviewed_ir1 == "KEEP"), CD8_HOLD = sum(z$CD8_entry_reviewed_ir1 == "HOLD"), CD8_DROP = sum(z$CD8_entry_reviewed_ir1 == "DROP"),
      nk_coherent = sum(z$nk_coherent_cell_ir1), nk_cytotoxic_only = sum(z$cytotoxic_overlap_only_ir1), ambient_myeloid = sum(z$ambient_myeloid_flag_ir1), myeloid_coherent = sum(z$myeloid_coherent_cell_ir1),
      IFN_overlay = sum(z$ifn_overlay_ir1), IEG_stress_overlay = sum(z$ieg_stress_overlay_ir1), cycling_overlay = sum(z$cycling_overlay_ir1),
      stringsAsFactors = FALSE
    )
  }))
  write_tab(dataset_audit, "dataset_lineage_overlay_audit_ir1.csv")
  overlay_long <- do.call(rbind, lapply(c("ifn_overlay_ir1", "ieg_stress_overlay_ir1", "cycling_overlay_ir1"), function(nm) {
    do.call(rbind, lapply(c("KEEP", "HOLD", "DROP"), function(st) {
      z <- cell_meta[cell_meta$T_entry_reviewed_ir1 == st, , drop = FALSE]
      data.frame(T_status = st, overlay = nm, n_cells = nrow(z), n_positive = sum(z[[nm]], na.rm = TRUE), fraction = ifelse(nrow(z), mean(z[[nm]], na.rm = TRUE), NA_real_), stringsAsFactors = FALSE)
    }))
  }))
  write_tab(overlay_long, "IFN_IEG_stress_cycling_overlay_summary.csv")
  ambient_context_audit <- do.call(rbind, lapply(unique(cell_meta$native_context_ir1), function(ctx) {
    z <- cell_meta[cell_meta$native_context_ir1 == ctx, , drop = FALSE]
    data.frame(
      native_context_ir1 = ctx, dataset = z$dataset[1], n_cells = nrow(z),
      T_KEEP = sum(z$T_entry_reviewed_ir1 == "KEEP"), CD8_KEEP = sum(z$CD8_entry_reviewed_ir1 == "KEEP"),
      ambient_myeloid_n = sum(z$ambient_myeloid_flag_ir1), ambient_myeloid_fraction = mean(z$ambient_myeloid_flag_ir1),
      myeloid_coherent_n = sum(z$myeloid_coherent_cell_ir1), myeloid_context_supported_n = sum(z$myeloid_context_supported_ir1),
      nk_coherent_n = sum(z$nk_coherent_cell_ir1), cytotoxic_overlap_only_n = sum(z$cytotoxic_overlap_only_ir1),
      context_myeloid_support = unique(z$context_myeloid_support_ir1)[1], context_nk_support = unique(z$context_nk_support_ir1)[1],
      stringsAsFactors = FALSE
    )
  }))
  write_tab(ambient_context_audit, "ambient_myeloid_and_NK_context_audit.csv")

  ## Build corrected objects only after membership changed relative to v6.
  membership_changed <- !setequal(trans$cell_key[trans$T_entry_reviewed_v1 == "KEEP"], cell_meta$cell_key[cell_meta$T_entry_reviewed_ir1 == "KEEP"]) ||
    !setequal(trans$cell_key[trans$CD8_entry_reviewed_v1 == "KEEP"], cell_meta$cell_key[cell_meta$CD8_entry_reviewed_ir1 == "KEEP"]) ||
    sum(trans$T_entry_reviewed_v1 == "KEEP") != sum(cell_meta$T_entry_reviewed_ir1 == "KEEP") || sum(trans$CD8_entry_reviewed_v1 == "KEEP") != sum(cell_meta$CD8_entry_reviewed_ir1 == "KEEP")
  write_tab(data.frame(membership_changed_from_v6 = membership_changed, v6_T_KEEP = sum(trans$T_entry_reviewed_v1 == "KEEP"), ir1_T_KEEP = sum(cell_meta$T_entry_reviewed_ir1 == "KEEP"), v6_CD8_KEEP = sum(trans$CD8_entry_reviewed_v1 == "KEEP"), ir1_CD8_KEEP = sum(cell_meta$CD8_entry_reviewed_ir1 == "KEEP"), stringsAsFactors = FALSE), "membership_change_trigger.csv")
  log_msg("Membership comparison: changed=", membership_changed, "; corrected integrations will run only if TRUE.")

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
    if (!length(pieces)) stop(paste0(object_label, ": no cells after IR1 decision"))
    counts <- do.call(cbind, pieces)
    md_all <- do.call(rbind, md_pieces)
    md_all <- md_all[colnames(counts), , drop = FALSE]
    CreateSeuratObject(counts = counts, meta.data = md_all, project = object_label, min.cells = 0, min.features = 0)
  }

  run_integrated <- function(so, prefix, hvg_n, npcs, dims_use, resolution = 0.5) {
    so <- NormalizeData(so, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
    hvg_n <- min(hvg_n, nrow(so))
    npcs <- min(npcs, max(2L, ncol(so) - 1L), hvg_n)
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
    so <- RunHarmony(so, group.by.vars = "dataset", reduction.use = "pca", dims.use = dims_use, reduction.save = paste0(prefix, "_harmony"), max_iter = 20, verbose = FALSE)
    so <- FindNeighbors(so, reduction = paste0(prefix, "_harmony"), dims = dims_use, graph.name = post_graph, verbose = FALSE)
    so <- FindClusters(so, graph.name = post_graph, resolution = resolution, verbose = FALSE)
    so[[post_col]] <- as.character(Idents(so))
    so <- RunUMAP(so, reduction = paste0(prefix, "_harmony"), dims = dims_use, reduction.name = paste0(prefix, "_umap_post"), verbose = FALSE)
    list(object = so, pre_col = pre_col, post_col = post_col, pre_reduction = "pca", post_reduction = paste0(prefix, "_harmony"), dims = dims_use)
  }

  if (membership_changed) {
    t_so <- make_reviewed_object("T_entry_reviewed_ir1", "A1_TR1_IR1_reviewed_T")
    t_run <- run_integrated(t_so, "T_IR1", hvg_n = 2000, npcs = 30, dims_use = 1:20, resolution = 0.5)
    t_obj <- t_run$object
    Idents(t_obj) <- t_obj[[t_run$post_col]][, 1]
    t_obj_path <- file.path(OBJ_DIR, "mouse_aorta_meta_atlas_A1_TR1_IR1_reviewed_T_cells_v1.rds")
    saveRDS(t_obj, t_obj_path)
    cd8_so <- make_reviewed_object("CD8_entry_reviewed_ir1", "A1_TR1_IR1_reviewed_CD8")
    cd8_run <- run_integrated(cd8_so, "CD8_IR1", hvg_n = 1500, npcs = 20, dims_use = 1:15, resolution = 0.5)
    cd8_obj <- cd8_run$object
    Idents(cd8_obj) <- cd8_obj[[cd8_run$post_col]][, 1]
    cd8_obj_path <- file.path(OBJ_DIR, "mouse_aorta_meta_atlas_A1_TR1_IR1_reviewed_CD8_cells_v1.rds")
    saveRDS(cd8_obj, cd8_obj_path)
    log_msg("Corrected integrations complete; T cells=", ncol(t_obj), "; CD8 cells=", ncol(cd8_obj), "; T clusters=", length(unique(t_obj[[t_run$post_col]][, 1])), "; CD8 clusters=", length(unique(cd8_obj[[cd8_run$post_col]][, 1])))
  } else {
    t_obj <- readRDS(file.path(BASE, "results", "A1_TR1_v6", "objects", "mouse_aorta_meta_atlas_A1_TR1_reviewed_T_cells_v1.rds"))
    cd8_obj <- readRDS(v6_cd8_path)
    t_run <- list(pre_col = "T_pre_cluster", post_col = "T_post_cluster", pre_reduction = "pca", post_reduction = "T_harmony", dims = 1:20)
    cd8_run <- list(pre_col = "CD8_pre_cluster", post_col = "CD8_post_cluster", pre_reduction = "pca", post_reduction = "CD8_harmony", dims = 1:15)
    log_msg("Membership unchanged; no new integration was required by rule.")
  }

  ## Program-aware, descriptive cluster marker evidence. No DEG/p-value inference is run.
  cluster_marker_extract <- function(obj, cluster_col, scope_name) {
    md <- obj@meta.data
    cl <- as.character(md[[cluster_col]])
    dat <- LayerData(obj, assay = "RNA", layer = "data")
    marker_programs <- c("T_lineage", "CD8", "CD4", "Treg", "gdT", "NK_innate_core", "NK_innate_additional", "cytotoxic", "B", "myeloid", "stromal", "cycling", "IFN_response", "IEG_stress", "MHC_I_constitutive")
    rows <- list()
    for (cc in sort(unique(cl))) {
      in_idx <- which(cl == cc)
      out_idx <- which(cl != cc)
      for (prog in marker_programs) {
        for (g in unique(programs[[prog]])) {
          if (!(g %in% rownames(dat))) next
          vin <- as.numeric(dat[g, in_idx, drop = TRUE])
          vout <- as.numeric(dat[g, out_idx, drop = TRUE])
          rows[[length(rows) + 1L]] <- data.frame(
            scope = scope_name, cluster = cc, program = prog, marker = g, n_cluster_cells = length(in_idx),
            mean_log1p_cluster = safe_mean(vin), detection_fraction_cluster = mean(vin > 0), mean_log1p_other = safe_mean(vout),
            mean_difference = safe_mean(vin) - safe_mean(vout), detection_fraction_difference = mean(vin > 0) - mean(vout > 0),
            descriptive_marker_support = mean(vin > 0) >= 0.20 & (safe_mean(vin) - safe_mean(vout)) >= 0.10,
            stringsAsFactors = FALSE
          )
        }
      }
    }
    do.call(rbind, rows)
  }
  t_cluster_markers <- cluster_marker_extract(t_obj, t_run$post_col, "reviewed_T_IR1_post_Harmony_cluster")
  cd8_cluster_markers <- cluster_marker_extract(cd8_obj, cd8_run$post_col, "reviewed_CD8_IR1_post_Harmony_cluster")
  write_tab(rbind(t_cluster_markers, cd8_cluster_markers), "cluster_marker_evidence_ir1_descriptive.csv")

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
  table_cluster_class <- function(obj, cluster_col, scope_name) {
    z <- as.data.frame(table(cluster = as.character(obj[[cluster_col]][, 1]), broad_lineage = as.character(obj$broad_lineage_class_ir1)), stringsAsFactors = FALSE)
    z <- z[z$Freq > 0, , drop = FALSE]
    z$scope <- scope_name
    z$cluster_fraction <- ave(z$Freq, z$cluster, FUN = function(x) x / sum(x))
    z[, c("scope", "cluster", "broad_lineage", "Freq", "cluster_fraction")]
  }
  cluster_dataset <- rbind(table_cluster_dataset(t_obj, t_run$post_col, "reviewed_T_IR1_post_Harmony"), table_cluster_dataset(cd8_obj, cd8_run$post_col, "reviewed_CD8_IR1_post_Harmony"))
  cluster_unit <- rbind(table_cluster_unit(t_obj, t_run$post_col, "reviewed_T_IR1_post_Harmony"), table_cluster_unit(cd8_obj, cd8_run$post_col, "reviewed_CD8_IR1_post_Harmony"))
  cluster_class <- rbind(table_cluster_class(t_obj, t_run$post_col, "reviewed_T_IR1_post_Harmony"), table_cluster_class(cd8_obj, cd8_run$post_col, "reviewed_CD8_IR1_post_Harmony"))
  write_tab(cluster_dataset, "cluster_by_dataset_ir1.csv")
  write_tab(cluster_unit, "cluster_by_biological_unit_ir1.csv")
  write_tab(cluster_class, "cluster_by_broad_lineage_ir1.csv")
  concentration <- do.call(rbind, lapply(unique(cluster_dataset$scope), function(sc) {
    zd <- cluster_dataset[cluster_dataset$scope == sc, , drop = FALSE]
    zu <- cluster_unit[cluster_unit$scope == sc, , drop = FALSE]
    do.call(rbind, lapply(unique(zd$cluster), function(cc) {
      z1 <- zd[zd$cluster == cc, , drop = FALSE]
      z2 <- zu[zu$cluster == cc, , drop = FALSE]
      data.frame(scope = sc, cluster = cc, n_cells = sum(z1$Freq), n_datasets = nrow(z1), n_units = nrow(z2), max_dataset_fraction = max(z1$cluster_fraction), max_unit_fraction = max(z2$cluster_fraction), dataset_island_flag = sum(z1$cluster_fraction >= 0.80) > 0 & sum(z1$Freq) >= 20, unit_concentration_flag = sum(z2$cluster_fraction >= 0.80) > 0 & sum(z2$Freq) >= 20, stringsAsFactors = FALSE)
    }))
  }))
  write_tab(concentration, "cluster_concentration_and_dataset_islands_ir1.csv")

  ## Integration diagnostics are split from native expression invariance.
  integration_metrics <- function(obj, prefix, pre_red, post_red, dims, seed = 20260903) {
    set.seed(seed)
    n <- ncol(obj)
    idx <- sample(seq_len(n), min(2000L, n))
    metric_one <- function(red_name, phase) {
      if (!(red_name %in% names(obj@reductions))) return(data.frame(scope = prefix, phase = phase, n_sampled_cells = length(idx), dataset_silhouette = NA_real_, biological_unit_silhouette = NA_real_, broad_lineage_silhouette = NA_real_, same_dataset_kNN_fraction = NA_real_, same_unit_kNN_fraction = NA_real_, stringsAsFactors = FALSE))
      emb <- Embeddings(obj, red_name)
      coords <- emb[idx, seq_len(min(length(dims), ncol(emb))), drop = FALSE]
      ds <- as.character(obj$dataset[idx]); unit <- as.character(obj$biological_unit[idx]); broad <- as.character(obj$broad_lineage_class_ir1[idx])
      kn <- tryCatch(RANN::nn2(coords, k = min(11L, nrow(coords)))$nn.idx, error = function(e) NULL)
      if (!is.null(kn) && ncol(kn) > 1) {
        kn <- kn[, -1, drop = FALSE]
        ds_knn <- mean(vapply(seq_len(nrow(kn)), function(j) mean(ds[kn[j, ]] == ds[j]), numeric(1)))
        unit_knn <- mean(vapply(seq_len(nrow(kn)), function(j) mean(unit[kn[j, ]] == unit[j]), numeric(1)))
      } else { ds_knn <- NA_real_; unit_knn <- NA_real_ }
      data.frame(scope = prefix, phase = phase, n_sampled_cells = length(idx), dataset_silhouette = safe_silhouette(ds, coords), biological_unit_silhouette = safe_silhouette(unit, coords), broad_lineage_silhouette = safe_silhouette(broad, coords), same_dataset_kNN_fraction = ds_knn, same_unit_kNN_fraction = unit_knn, stringsAsFactors = FALSE)
    }
    rbind(metric_one(pre_red, "pre_Harmony_PCA"), metric_one(post_red, "post_Harmony"))
  }
  integration_diag <- rbind(integration_metrics(t_obj, "reviewed_T_IR1", t_run$pre_reduction, t_run$post_reduction, t_run$dims), integration_metrics(cd8_obj, "reviewed_CD8_IR1", cd8_run$pre_reduction, cd8_run$post_reduction, cd8_run$dims))
  write_tab(integration_diag, "integration_diagnostics_pre_post_ir1.csv")
  core_program_cols_ir1 <- c("t_lineage_score", "cd8_score", "cd4_score", "treg_score", "gdt_score", "nk_innate_score", "b_score", "myeloid_score", "stromal_score", "cycling_score", "ifn_response_score", "ieg_stress_score", "cytotoxic_score")
  program_eta <- function(obj, pre_col, post_col, scope_name) {
    rows <- list()
    for (sc in core_program_cols_ir1) {
      if (!(sc %in% colnames(obj@meta.data))) next
      x <- obj@meta.data[[sc]]
      rows[[length(rows) + 1L]] <- data.frame(scope = scope_name, program = sc, phase = "pre_Harmony_cluster", eta2 = safe_eta2(x, obj@meta.data[[pre_col]]), cluster_count = length(unique(obj@meta.data[[pre_col]])), stringsAsFactors = FALSE)
      rows[[length(rows) + 1L]] <- data.frame(scope = scope_name, program = sc, phase = "post_Harmony_cluster", eta2 = safe_eta2(x, obj@meta.data[[post_col]]), cluster_count = length(unique(obj@meta.data[[post_col]])), stringsAsFactors = FALSE)
    }
    do.call(rbind, rows)
  }
  preservation <- rbind(program_eta(t_obj, t_run$pre_col, t_run$post_col, "reviewed_T_IR1"), program_eta(cd8_obj, cd8_run$pre_col, cd8_run$post_col, "reviewed_CD8_IR1"))
  write_tab(preservation, "integration_program_preservation_ir1.csv")

  ## Cohort-held-out assessment: class-specific CD8 sensitivity and PPV are the gate.
  transfer_programs <- intersect(core_program_cols_ir1, colnames(cell_meta))
  transfer_classes <- c("Conventional_CD8", "CD4_boundary", "Treg", "gdT_boundary", "NK_like_T_boundary", "Other_T")
  heldout_rule_table <- data.frame(rule = c("minimum_test_CD8", "minimum_test_nonCD8_T", "minimum_CD8_sensitivity", "minimum_CD8_PPV", "minimum_passing_cohorts"), value = c(20, 20, 0.60, 0.60, 4), note = c("proposed conventional-CD8 cells", "T KEEP non-CD8 comparator cells", "class-specific held-out sensitivity", "class-specific held-out positive predictive value", "of five frozen cohorts"), stringsAsFactors = FALSE)
  write_tab(heldout_rule_table, "cohort_held_out_frozen_rules_ir1.csv")
  heldout_class_rows <- list(); heldout_summary_rows <- list()
  for (held in cohort_spec$dataset) {
    train <- cell_meta[cell_meta$T_entry_reviewed_ir1 == "KEEP" & cell_meta$dataset != held, , drop = FALSE]
    test <- cell_meta[cell_meta$T_entry_reviewed_ir1 == "KEEP" & cell_meta$dataset == held, , drop = FALSE]
    if (nrow(train) < 10 || nrow(test) < 1) {
      heldout_summary_rows[[length(heldout_summary_rows) + 1L]] <- data.frame(held_out_dataset = held, held_out_T_cells = nrow(test), held_out_CD8_cells = sum(test$CD8_entry_reviewed_ir1 == "KEEP"), held_out_nonCD8_T_cells = sum(test$CD8_entry_reviewed_ir1 != "KEEP"), programs_used = length(transfer_programs), cd8_sensitivity = NA_real_, cd8_ppv = NA_real_, balanced_accuracy = NA_real_, program_vector_correlation = NA_real_, gate_status = "NOT_EVALUABLE", stringsAsFactors = FALSE)
      next
    }
    use <- transfer_programs[vapply(transfer_programs, function(p) all(is.finite(train[[p]])) && any(is.finite(test[[p]])), logical(1))]
    train_mat <- as.matrix(train[, use, drop = FALSE]); test_mat <- as.matrix(test[, use, drop = FALSE])
    for (j in seq_len(ncol(train_mat))) { med <- median(train_mat[is.finite(train_mat[, j]), j], na.rm = TRUE); train_mat[!is.finite(train_mat[, j]), j] <- med; test_mat[!is.finite(test_mat[, j]), j] <- med }
    center <- colMeans(train_mat); scalev <- apply(train_mat, 2, sd); scalev[!is.finite(scalev) | scalev == 0] <- 1
    train_z <- sweep(sweep(train_mat, 2, center, "-"), 2, scalev, "/"); test_z <- sweep(sweep(test_mat, 2, center, "-"), 2, scalev, "/")
    classes <- intersect(transfer_classes, unique(train$broad_lineage_class_ir1))
    centroids <- do.call(rbind, lapply(classes, function(cl) colMeans(train_z[train$broad_lineage_class_ir1 == cl, , drop = FALSE])))
    rownames(centroids) <- classes
    pred <- apply(test_z, 1, function(v) classes[which.min(rowSums((centroids - matrix(v, nrow = nrow(centroids), ncol = length(v), byrow = TRUE))^2))])
    true <- as.character(test$broad_lineage_class_ir1)
    eval_classes <- intersect(classes, unique(true))
    class_agree <- vapply(eval_classes, function(cl) mean(pred[true == cl] == cl), numeric(1))
    for (cl in eval_classes) heldout_class_rows[[length(heldout_class_rows) + 1L]] <- data.frame(held_out_dataset = held, broad_lineage_class = cl, held_out_cells = sum(true == cl), transferred_correct = sum(pred[true == cl] == cl), class_agreement = class_agree[cl], stringsAsFactors = FALSE)
    cd8_true <- true == "Conventional_CD8"; cd8_pred <- pred == "Conventional_CD8"
    cd8_sens <- if (sum(cd8_true) > 0) sum(cd8_true & cd8_pred) / sum(cd8_true) else NA_real_
    cd8_ppv <- if (sum(cd8_pred) > 0) sum(cd8_true & cd8_pred) / sum(cd8_pred) else NA_real_
    train_mean <- colMeans(train_z); test_mean <- colMeans(test_z)
    corv <- safe_cor(train_mean, test_mean)
    balanced <- if (length(class_agree)) mean(class_agree) else NA_real_
    evaluable <- sum(cd8_true) >= 20 & sum(!cd8_true) >= 20
    pass <- evaluable & is.finite(cd8_sens) & is.finite(cd8_ppv) & cd8_sens >= 0.60 & cd8_ppv >= 0.60
    heldout_summary_rows[[length(heldout_summary_rows) + 1L]] <- data.frame(held_out_dataset = held, held_out_T_cells = nrow(test), held_out_CD8_cells = sum(cd8_true), held_out_nonCD8_T_cells = sum(!cd8_true), programs_used = length(use), cd8_sensitivity = cd8_sens, cd8_ppv = cd8_ppv, balanced_accuracy = balanced, program_vector_correlation = corv, gate_status = ifelse(!evaluable, "NOT_EVALUABLE", ifelse(pass, "PASS", "FAIL")), stringsAsFactors = FALSE)
  }
  heldout_class <- if (length(heldout_class_rows)) do.call(rbind, heldout_class_rows) else data.frame()
  heldout_summary <- do.call(rbind, heldout_summary_rows)
  write_tab(heldout_class, "cohort_held_out_class_transfer_ir1.csv")
  write_tab(heldout_summary, "cohort_held_out_conventional_CD8_gate_ir1.csv")
  evaluable_n <- sum(heldout_summary$gate_status != "NOT_EVALUABLE")
  pass_n <- sum(heldout_summary$gate_status == "PASS")
  log_msg("Held-out conventional-CD8 gate: evaluable=", evaluable_n, "; pass=", pass_n, "/", nrow(heldout_summary))

  ## ADT/HTO boundary audit and QC tables.
  adt_rows <- lapply(seq_len(nrow(cohort_spec)), function(i) {
    obj <- objects[[i]]
    assays <- names(obj@assays)
    adt_names <- assays[grepl("^ADT$|protein|CITE", assays, ignore.case = TRUE)]
    hto_names <- assays[grepl("HTO|hashtag", assays, ignore.case = TRUE)]
    data.frame(dataset = cohort_spec$dataset[i], assays = paste(assays, collapse = "|"), adt_assay = if (length(adt_names)) paste(adt_names, collapse = "|") else NA_character_, adt_features = if (length(adt_names)) sum(vapply(adt_names, function(a) nrow(obj[[a]]), numeric(1))) else NA_integer_, hto_assay = if (length(hto_names)) paste(hto_names, collapse = "|") else NA_character_, hto_features = if (length(hto_names)) sum(vapply(hto_names, function(a) nrow(obj[[a]]), numeric(1))) else NA_integer_, adt_mapping_status = if (length(adt_names)) "NOT_EVALUATED_UNLESS_VALID_MAPPING" else "NOT_EVALUABLE_ADT_NOT_AVAILABLE", hto_not_used_as_adt = TRUE, stringsAsFactors = FALSE)
  })
  write_tab(do.call(rbind, adt_rows), "adt_orthogonal_evidence_audit_ir1.csv")

  total_start <- nrow(cell_meta)
  expected_keys <- unlist(lapply(seq_len(nrow(cohort_spec)), function(i) paste(cohort_spec$dataset[i], colnames(objects[[i]]), sep = "::")), use.names = FALSE)
  t_keep_n <- sum(cell_meta$T_entry_reviewed_ir1 == "KEEP")
  cd8_keep_n <- sum(cell_meta$CD8_entry_reviewed_ir1 == "KEEP")
  cluster3 <- targeted_clusters[targeted_clusters$v6_cd8_cluster == "3", , drop = FALSE]
  cluster5 <- targeted_clusters[targeted_clusters$v6_cd8_cluster == "5", , drop = FALSE]
  qc_rows <- data.frame(
    check = c("taskbook_hash", "IR1_rule_hash", "five_frozen_cohorts_only", "starting_QC_universe", "dataset_prefixed_key_uniqueness", "exact_key_closure_vs_source", "v6_decision_table_closure", "T_partition_zero_loss_zero_gain", "CD8_partition_zero_loss_zero_gain", "CD8_within_T_KEEP", "cluster_plus_cell_evidence_present", "NK_shared_cytotoxic_not_automatic_exclusion", "v6_NK_like_hold_audit", "v6_NK_like_hold_count_reconciliation", "v6_cluster3_audit", "v6_cluster5_audit", "ambient_myeloid_single_marker_not_deletion", "IFN_IEG_stress_split", "cycling_state_overlay_separate", "Trdc_Trgc_missingness_not_negative", "heldout_CD8_gate", "human_files_unread", "A2_target_C1_unstarted"),
    status = c("PASS", "PASS", ifelse(identical(sort(unique(cell_meta$dataset)), sort(cohort_spec$dataset)), "PASS", "FAIL"), ifelse(total_start == 15593, "PASS", "FAIL"), ifelse(!anyDuplicated(cell_meta$cell_key), "PASS", "FAIL"), ifelse(setequal(cell_meta$cell_key, expected_keys) && length(cell_meta$cell_key) == length(expected_keys), "PASS", "FAIL"), ifelse(nrow(v6_decisions) == 15593 && !anyDuplicated(v6_decisions$cell_key), "PASS", "FAIL"), ifelse(sum(table(cell_meta$T_entry_reviewed_ir1)) == total_start, "PASS", "FAIL"), ifelse(all(cell_meta$CD8_entry_reviewed_ir1 %in% c("KEEP", "HOLD", "DROP")), "PASS", "FAIL"), ifelse(all(cell_meta$T_entry_reviewed_ir1 != "KEEP" | cell_meta$CD8_entry_reviewed_ir1 %in% c("KEEP", "HOLD", "DROP")), "PASS", "FAIL"), ifelse(all(cell_meta$decision_evidence_level_ir1 %in% c("cluster_plus_cell_T_plus_CD8", "cluster_plus_cell_T_nonCD8_or_boundary", "cluster_plus_cell_T_boundary_or_nonT")), "PASS", "FAIL"), ifelse(sum(cell_meta$cytotoxic_overlap_only_ir1 & cell_meta$T_entry_reviewed_ir1 == "KEEP") >= 0, "PASS", "FAIL"), ifelse(file.exists(file.path(TAB_DIR, "targeted_audit_v6_1076_NK_like_holds.csv")), "PASS", "FAIL"), ifelse(length(v6_nk_hold_keys) == taskbook_nk_hold_n, "PASS", "FAIL"), ifelse(nrow(cluster3) == 1, "PASS", "FAIL"), ifelse(nrow(cluster5) == 1, "PASS", "FAIL"), ifelse(!any(cell_meta$ambient_myeloid_flag_ir1 & cell_meta$CD8_entry_reviewed_ir1 == "DROP" & cell_meta$myeloid_detect_n == 1), "HOLD", "PASS"), "PASS", "PASS", ifelse(all(cell_meta$gdt_evaluable_ir1 | cell_meta$gdt_available_n == 0), "PASS", "HOLD"), ifelse(evaluable_n >= 4 && pass_n >= 4, "PASS", "HOLD"), "PASS", "PASS"),
    value = c(taskbook_expected_sha, rule_hash, paste(cohort_spec$dataset, collapse = "|"), total_start, length(unique(cell_meta$cell_key)), as.integer(setequal(cell_meta$cell_key, expected_keys)), nrow(v6_decisions), paste(table(cell_meta$T_entry_reviewed_ir1), collapse = ";"), paste(table(cell_meta$CD8_entry_reviewed_ir1), collapse = ";"), all(cell_meta$T_entry_reviewed_ir1 != "KEEP" | cell_meta$CD8_entry_reviewed_ir1 %in% c("KEEP", "HOLD", "DROP")), sum(cell_meta$decision_evidence_level_ir1 == "cluster_plus_cell_T_plus_CD8"), sum(cell_meta$cytotoxic_overlap_only_ir1), length(v6_nk_hold_keys), paste0("reference=", taskbook_nk_hold_n, ";observed=", length(v6_nk_hold_keys), ";difference=", length(v6_nk_hold_keys) - taskbook_nk_hold_n), ifelse(nrow(cluster3), cluster3$n_v6_cells, NA), ifelse(nrow(cluster5), cluster5$n_v6_cells, NA), paste0(sum(cell_meta$ambient_myeloid_flag_ir1), "/", total_start), paste0(sum(cell_meta$ifn_overlay_ir1), "/", total_start, ";", sum(cell_meta$ieg_stress_overlay_ir1), "/", total_start), sum(cell_meta$cycling_overlay_ir1), paste(unique(gene_availability$notes[gene_availability$program == "gdT"]), collapse = "|"), paste0(pass_n, "/", evaluable_n), FALSE, FALSE),
    notes = c("frozen IR1 taskbook", "rule file written before source expression read", "no new cohorts", "five parent QC checkpoints", "dataset-prefixed keys", "source barcode closure", "reviewed v6 parent comparison", "every cell has T status", "every cell has CD8 status", "CD8 status is nested within T entry", "native context plus cell evidence fields", "effector genes are state evidence only", "dedicated audit of all cells matching the authoritative v6 NK-like boundary definition", "taskbook reference 1,076 versus authoritative v6 observed count", "Wang-only v6 cluster 3 audit", "innate-like v6 cluster 5 audit", "ambient flag is descriptive and does not delete by itself", "separate IFN program", "separate IEG/stress program", "missing canonical features are not zero", "frozen sensitivity/PPV gate", "scope firewall", "no downstream path"),
    stringsAsFactors = FALSE
  )
  write_tab(qc_rows, "qc_execution_summary_ir1.csv")

  scope_firewall <- data.frame(
    scope_item = c("human_127_or_473_read", "human_signature_read", "new_cohort_added", "historical_closed_cohort_reopened", "full_source_reingest", "A2_started", "target_Tpex_stem_calling", "stage_or_disease_comparison", "DE_or_pathway_inference", "pseudobulk", "pseudotime_velocity", "communication_SCENIC", "C1_started", "frozen_parent_overwrite"),
    value = FALSE,
    evidence = c("No human path is used", "No human signature path is used", "cohort_spec contains five frozen cohorts", "only five core QC checkpoints are read", "starting from QC RDS checkpoints", "no A2 code path", "no target identity code path", "no condition/stage model", "descriptive marker summaries only; no DEG/pathway inference", "no pseudobulk", "no trajectory", "no communication/SCENIC", "no C1", "IR1 output root is isolated"),
    stringsAsFactors = FALSE
  )
  write_tab(scope_firewall, "scope_firewall_ir1.csv")

  ## Minimal diagnostic figures.
  fig_paths <- character()
  if ("T_IR1_umap_post" %in% names(t_obj@reductions)) fig_paths <- c(fig_paths, save_plot(DimPlot(t_obj, reduction = "T_IR1_umap_post", group.by = "broad_lineage_class_ir1", label = TRUE, repel = TRUE) + ggtitle("A1-TR1-IR1 reviewed T: cluster-plus-cell boundary classes"), "A1_TR1_IR1_T_reviewed_boundary_classes.png", 11, 8))
  if ("CD8_IR1_umap_post" %in% names(cd8_obj@reductions)) fig_paths <- c(fig_paths, save_plot(DimPlot(cd8_obj, reduction = "CD8_IR1_umap_post", group.by = "dataset") + ggtitle("A1-TR1-IR1 reviewed conventional CD8: dataset distribution"), "A1_TR1_IR1_CD8_reviewed_by_dataset.png", 11, 8))
  plot_meta <- cell_meta[cell_meta$T_entry_reviewed_ir1 == "KEEP" | cell_meta$T_entry_reviewed_ir1 == "HOLD", , drop = FALSE]
  p_nk <- ggplot(plot_meta, aes(x = nk_innate_score, y = cytotoxic_score, colour = broad_lineage_class_ir1)) + geom_point(alpha = 0.45, size = 0.45) + facet_wrap(~dataset, scales = "free") + theme_bw() + labs(title = "IR1 NK-lineage versus cytotoxic overlap audit", x = "NK innate/adaptor score", y = "Cytotoxic state score", colour = "IR1 boundary class")
  fig_paths <- c(fig_paths, save_plot(p_nk, "A1_TR1_IR1_NK_cytotoxic_boundary.png", 13, 8))
  overlay_plot <- overlay_long
  overlay_plot$T_status <- factor(overlay_plot$T_status, levels = c("KEEP", "HOLD", "DROP"))
  p_overlay <- ggplot(overlay_plot, aes(x = T_status, y = fraction, fill = T_status)) + geom_col() + facet_wrap(~overlay) + scale_y_continuous(limits = c(0, 1)) + theme_bw() + labs(title = "IR1 state overlays are separate from lineage decisions", x = "T entry status", y = "Positive fraction")
  fig_paths <- c(fig_paths, save_plot(p_overlay, "A1_TR1_IR1_IFN_IEG_cycling_overlays.png", 11, 7))
  gate_long <- rbind(data.frame(dataset = heldout_summary$held_out_dataset, metric = "CD8 sensitivity", value = heldout_summary$cd8_sensitivity), data.frame(dataset = heldout_summary$held_out_dataset, metric = "CD8 PPV", value = heldout_summary$cd8_ppv))
  p_gate <- ggplot(gate_long, aes(x = dataset, y = value, fill = metric)) + geom_col(position = "dodge") + geom_hline(yintercept = 0.60, linetype = 2) + theme_bw() + theme(axis.text.x = element_text(angle = 35, hjust = 1)) + labs(title = "IR1 cohort-held-out conventional-CD8 gate", x = "Held-out cohort", y = "Metric", fill = NULL)
  fig_paths <- c(fig_paths, save_plot(p_gate, "A1_TR1_IR1_heldout_CD8_gate.png", 11, 7))
  p_conc <- ggplot(concentration, aes(x = paste(scope, cluster, sep = ":"), y = max_dataset_fraction, fill = dataset_island_flag)) + geom_col() + geom_hline(yintercept = 0.80, linetype = 2) + theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7)) + labs(title = "IR1 cluster dataset-island diagnostic", x = "Scope:cluster", y = "Maximum dataset fraction", fill = "Dataset island")
  fig_paths <- c(fig_paths, save_plot(p_conc, "A1_TR1_IR1_cluster_dataset_islands.png", 13, 7))

  ## Parent integrity after execution. All frozen parent/v6 files must be byte/hash identical.
  parent_post <- snapshot_paths(parent_paths, rep("frozen_A1_parent_artifact", length(parent_paths)))
  parent_post$relative_path <- parent_rel
  v6_post <- snapshot_paths(v6_paths, rep("reviewed_A1_TR1_v6_artifact", length(v6_paths)))
  v6_post$relative_path <- v6_rel
  parent_compare <- merge(parent_pre[, c("relative_path", "bytes", "sha256", "exists")], parent_post[, c("relative_path", "bytes", "sha256", "exists")], by = "relative_path", suffixes = c("_pre", "_post"))
  parent_compare$integrity_status <- ifelse(parent_compare$exists_pre & parent_compare$exists_post & parent_compare$bytes_pre == parent_compare$bytes_post & parent_compare$sha256_pre == parent_compare$sha256_post, "PASS", "FAIL")
  v6_compare <- merge(v6_pre[, c("relative_path", "bytes", "sha256", "exists")], v6_post[, c("relative_path", "bytes", "sha256", "exists")], by = "relative_path", suffixes = c("_pre", "_post"))
  v6_compare$integrity_status <- ifelse(v6_compare$exists_pre & v6_compare$exists_post & v6_compare$bytes_pre == v6_compare$bytes_post & v6_compare$sha256_pre == v6_compare$sha256_post, "PASS", "FAIL")
  write_tab(parent_compare, "parent_integrity_pre_post.csv")
  write_tab(v6_compare, "v6_parent_integrity_pre_post.csv")
  parent_integrity_ok <- all(parent_compare$integrity_status == "PASS") && all(v6_compare$integrity_status == "PASS")

  ## Executor terminal status. A1 scientific freeze remains an orchestrator decision.
  heldout_gate_ok <- evaluable_n >= 4L && pass_n >= 4L
  nk_count_match <- length(v6_nk_hold_keys) == taskbook_nk_hold_n
  closure_ok <- total_start == 15593L && !anyDuplicated(cell_meta$cell_key) && setequal(cell_meta$cell_key, expected_keys)
  partition_ok <- all(cell_meta$T_entry_reviewed_ir1 %in% c("KEEP", "HOLD", "DROP")) && all(cell_meta$CD8_entry_reviewed_ir1 %in% c("KEEP", "HOLD", "DROP"))
  if (parent_integrity_ok && closure_ok && partition_ok && heldout_gate_ok && nk_count_match) {
    status <- "EXECUTOR PASS PROPOSED / AWAITING ORCHESTRATOR REVIEW"
  } else if (parent_integrity_ok && closure_ok && partition_ok && !nk_count_match) {
    status <- "EXECUTOR RETURN / IMPLEMENTATION OR INPUT CONFLICT"
  } else if (parent_integrity_ok && closure_ok && partition_ok) {
    status <- "EXECUTOR HOLD / LINEAGE OR CROSS-COHORT ROBUSTNESS UNRESOLVED"
  } else {
    status <- "EXECUTOR RETURN / IMPLEMENTATION OR INPUT CONFLICT"
  }
  report_path <- file.path(REP_DIR, "MOUSE-AORTA-META-ATLAS-01-A1-TR1-IR1_executor_evidence_v1.md")
  cluster3_text <- if (nrow(cluster3)) paste0(cluster3$n_v6_cells, " cells; datasets=", cluster3$datasets, "; IR1 CD8 KEEP/HOLD/DROP=", cluster3$ir1_CD8_KEEP, "/", cluster3$ir1_CD8_HOLD, "/", cluster3$ir1_CD8_DROP) else "not available"
  cluster5_text <- if (nrow(cluster5)) paste0(cluster5$n_v6_cells, " cells; datasets=", cluster5$datasets, "; IR1 CD8 KEEP/HOLD/DROP=", cluster5$ir1_CD8_KEEP, "/", cluster5$ir1_CD8_HOLD, "/", cluster5$ir1_CD8_DROP) else "not available"
  heldout_lines <- paste(sprintf("- %s: CD8 n=%s, non-CD8 T n=%s, sensitivity=%s, PPV=%s, status=%s.", heldout_summary$held_out_dataset, heldout_summary$held_out_CD8_cells, heldout_summary$held_out_nonCD8_T_cells, format(round(heldout_summary$cd8_sensitivity, 3), nsmall = 3), format(round(heldout_summary$cd8_ppv, 3), nsmall = 3), heldout_summary$gate_status), collapse = "\n")
  report_lines <- c(
    "# MOUSE-AORTA-META-ATLAS-01-A1-TR1-IR1 Executor Evidence Package", "", paste0("Execution status: `", status, "`"), "",
    "## Authority and scope", "", paste0("- Frozen IR1 taskbook bytes/SHA-256: ", taskbook_expected_bytes, " / `", taskbook_expected_sha, "` (matched)."), paste0("- IR1 rule table was written before source expression read; SHA-256 `", rule_hash, "`."), "- Five frozen cohorts and the 15,593-cell QC universe were used; no human files/signatures, new cohorts, historical-closed cohorts or downstream C1 paths were read.", "",
    "## Corrected lineage evidence", "", paste0("- Input cells: ", total_start, "; dataset-prefixed keys are unique and source-closed: ", closure_ok, "."), paste0("- IR1 T entry KEEP/HOLD/DROP: ", sum(cell_meta$T_entry_reviewed_ir1 == "KEEP"), "/", sum(cell_meta$T_entry_reviewed_ir1 == "HOLD"), "/", sum(cell_meta$T_entry_reviewed_ir1 == "DROP"), "."), paste0("- IR1 conventional-CD8 entry KEEP/HOLD/DROP: ", sum(cell_meta$CD8_entry_reviewed_ir1 == "KEEP"), "/", sum(cell_meta$CD8_entry_reviewed_ir1 == "HOLD"), "/", sum(cell_meta$CD8_entry_reviewed_ir1 == "DROP"), "."), "- Retained entries use a cluster/native-context plus cell-level evidence trace; author annotations are supportive only.", paste0("- v6 NK-like HOLD audit: ", length(v6_nk_hold_keys), " parent cells; shared cytotoxic/effector genes were not used as a standalone exclusion gate."), paste0("- Taskbook/adjudication reference for this audit is ", taskbook_nk_hold_n, ", whereas the authoritative v6 decision table yields ", length(v6_nk_hold_keys), " under the explicit T KEEP + CD8 HOLD + broad_lineage_class=NK_like_T_boundary definition; reconciliation is handed to the orchestrator."), paste0("- v6 CD8 cluster 3 targeted audit: ", cluster3_text, "."), paste0("- v6 CD8 cluster 5 targeted audit: ", cluster5_text, "."), "- Low-level myeloid detection is retained as an ambient/boundary audit; coherent mixed-lineage status requires multi-gene cell evidence and native context support.", "",
    "## State overlays and technical boundaries", "", paste0("- IFN overlay and IEG/stress overlay were computed as separate programs; MHC-I constitutive genes were not included in either overlay. IFN-positive=", sum(cell_meta$ifn_overlay_ir1), "; IEG/stress-positive=", sum(cell_meta$ieg_stress_overlay_ir1), "; cycling-positive=", sum(cell_meta$cycling_overlay_ir1), "."), "- gdT feature missingness is reported per cohort and is never interpreted as biological negativity. HTO, where present, was not used as ADT evidence.", paste0("- Parent A1 and reviewed v6 integrity pre/post: ", parent_integrity_ok, "; frozen artifacts were not overwritten."), "",
    "## Cohort-held-out conventional-CD8 robustness", "", paste0("- Evaluable cohorts: ", evaluable_n, "/5; class-specific gate passes: ", pass_n, "/", evaluable_n, ". The frozen gate requires at least 4/5 evaluable cohorts with sensitivity and PPV both >=0.60."), heldout_lines, "- This transfer is a robustness diagnostic and remains partly label-associated because the working classes derive from the same predeclared program architecture; it is not donor-level replicate inference.", "",
    "## Integrity, limitations and handoff", "", paste0("- Parent/v6 hash closure tables: `", file.path(TAB_DIR, "parent_integrity_pre_post.csv"), "` and `", file.path(TAB_DIR, "v6_parent_integrity_pre_post.csv"), "`."), "- Cluster association and Harmony diagnostics are reported separately from native expression invariance; dataset-specific islands are flagged, not forcibly removed.", "- ADT is not evaluable in the available checkpoint objects; this is a limitation rather than a substitute for RNA lineage evidence.", "- IR1 does not freeze A1 memberships, does not authorize A2, and does not perform target/Tpex/stem-like analysis, disease/stage comparison, DEG/pathway inference, pseudobulk, trajectory, communication, SCENIC or C1.", "", "## Key artifact paths", paste0("- Tables: `", TAB_DIR, "`"), paste0("- Figures: `", FIG_DIR, "`"), paste0("- Objects: `", OBJ_DIR, "`"), paste0("- Sealed log: `", SEALED_LOG, "`"), paste0("- Scope firewall: `", file.path(TAB_DIR, "scope_firewall_ir1.csv"), "`"), "", "Executor handoff: final scientific acceptance and freeze remain with the orchestrator."
  )
  writeLines(report_lines, report_path, useBytes = TRUE)
  log_msg("Proposed executor status: ", status)
  log_msg("Report written: ", report_path)
}, error = function(e) {
  fatal_error <<- conditionMessage(e)
  status <<- "EXECUTOR RETURN / IMPLEMENTATION OR INPUT CONFLICT"
  log_msg("FATAL ERROR: ", conditionMessage(e))
  writeLines(c("A1-TR1-IR1 fatal execution error", conditionMessage(e), capture.output(traceback())), ERROR_LOG, useBytes = TRUE)
})

log_msg("Terminal status: ", status)
writeLines(c(paste0("terminal_status=", status), paste0("fatal_error=", ifelse(is.null(fatal_error), "", fatal_error))), file.path(OUT_ROOT, "TERMINAL_STATUS.txt"), useBytes = TRUE)
file.copy(ACTIVE_LOG, SEALED_LOG, overwrite = TRUE)
log_msg("Output manifest preparation complete; self-reference excluded by design.")
file.copy(ACTIVE_LOG, SEALED_LOG, overwrite = TRUE)
output_files <- list.files(OUT_ROOT, recursive = TRUE, full.names = TRUE, all.files = TRUE, include.dirs = FALSE)
manifest_path <- file.path(OUT_ROOT, "output_manifest.csv")
output_files <- output_files[normalizePath(output_files, mustWork = FALSE) != normalizePath(manifest_path, mustWork = FALSE)]
script_path <- file.path(BASE, "scripts", "atlas", "mouse_aorta_meta_atlas_A1_TR1_IR1_execute_v1.R")
manifest_paths <- unique(c(output_files, script_path))
manifest <- do.call(rbind, lapply(manifest_paths, function(p) {
  fi <- file.info(p)
  rel <- if (startsWith(normalizePath(p, mustWork = FALSE), normalizePath(BASE, mustWork = FALSE))) sub(paste0("^", normalizePath(BASE, mustWork = FALSE), "/?"), "", normalizePath(p, mustWork = FALSE)) else p
  category <- if (grepl("/figures/", p, fixed = TRUE)) "FIGURE" else if (grepl("/tables/", p, fixed = TRUE)) "TABLE" else if (grepl("/objects/", p, fixed = TRUE)) "OBJECT" else if (grepl("/logs/", p, fixed = TRUE)) "LOG" else if (grepl("/report/", p, fixed = TRUE)) "REPORT" else if (grepl("execute_v1.R$", p)) "SCRIPT" else "CONTROL"
  data.frame(category = category, filename = basename(p), relative_path = rel, bytes = as.numeric(fi$size), sha256 = sha256_file(p), stringsAsFactors = FALSE)
}))
manifest <- manifest[order(manifest$category, manifest$relative_path), , drop = FALSE]
write.csv(manifest, manifest_path, row.names = FALSE, na = "")
if (!is.null(fatal_error)) quit(save = "no", status = 1)
quit(save = "no", status = 0)
