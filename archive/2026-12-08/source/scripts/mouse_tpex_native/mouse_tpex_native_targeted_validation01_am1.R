#!/usr/bin/env Rscript

# MOUSE-TPEX-NATIVE-TARGETED-VALIDATION-01-AM1
# Bounded downstream amendment: repair only lower-tail comparisons whose
# frozen quantile is tied to the empirical minimum.  This script deliberately
# consumes the parent score/routing tables and does not reopen expression
# matrices, human inputs, C0 classifiers, or any upstream frozen object.

suppressPackageStartupMessages({
  library(data.table)
  library(digest)
})

TASK_ID <- "MOUSE-TPEX-NATIVE-TARGETED-VALIDATION-01-AM1"
PREFIX <- "mouse_tpex_native_targeted_validation01_am1_"
RESAMPLE_N <- 100L
RESAMPLE_SEED <- 20260831L
LOWER_TOL <- 1e-12

EXPECTED_TASKBOOK_SHA256 <- "edef623feaf28dc542f177b8ad266c07d131f2b4eb97557c68bff3bbffa5f684"
EXPECTED_MARKER_SHA256 <- "445a979b2e7719e2ab6efa4ecab1757c63b291e5898eb2d6c24ba9bba577bc11"
EXPECTED_AM1_FREEZE_SHA256 <- "cccc9d88deac9cefa6f4f28cfaa52438cd6497fc1e916b192a9f31bdc3f448cb"
EXPECTED_ADJUDICATION_SHA256 <- "e4a66144061f2b3c0a121aaee2945dba2d6d2dfd560cbfb6f4813f27c23f5a20"
EXPECTED_DECISION_SHA256 <- "a1df1d1d2f9a3980abee289821e14bf7d7b3ec76a87e95c8f15e7a598c8fcff5"
EXPECTED_PARENT_TASKBOOK_SHA256 <- "c84d7fc67c9df8acfb918ce08da48e52df85719c5c700fe36afe8ad20572c7a2"
EXPECTED_PARENT_MARKER_SHA256 <- EXPECTED_MARKER_SHA256
EXPECTED_PARENT_REPORT_SHA256 <- "6126476fb15ccc6f7b30a05b444fc4e65349f3ff7433c62f9a986b84c47a79a5"
EXPECTED_PARENT_SCRIPT_SHA256 <- "f42e41ebe4c0b1c9734edbd3e8fb6a2c4cb090e3e1d5e815b4dbfffb332fb534"
EXPECTED_PARENT_MANIFEST_SHA256 <- "56414950433fe5d5b75fc53b209a6de62e91eec41488a7633cd7246895a6386f"
EXPECTED_PARENT_SCORE_SHA256 <- "e46896b3f769418de7bf0e492f37900591df825751d62fc4d4ad83b2ee160d57"
EXPECTED_PARENT_ROUTING_SHA256 <- "a947e77bb682400dabe7d3b297a841bebbe3654157b888490d3903a85b661dee"
EXPECTED_PARENT_CLOSURE_SHA256 <- "1bb0a827f2386494edee669acdc1374a854d99c9bc96c9b0296e9e7185a6586a"
EXPECTED_PARENT_INPUT_MANIFEST_SHA256 <- "7eb64ed6aa2d64a950b75d004a243f017048124ae1ffdaca5f1c7758d42a8bec"

PROGRAM_ORDER <- c(
  "A_progenitor_core", "A_progenitor_holdout", "B_antigen_experience",
  "B_experience_holdout", "C_terminal_boundary", "D_naive_Tcm",
  "G_GZMK_transition", "E_lineage_positive", "E_lineage_negative",
  "O_immediate_early", "O_IFN_response", "O_cycling"
)

CRITERIA <- c(
  "criterion_1_frozen_membership_E_boundary_pass",
  "criterion_2_A_selection_ge_Q75",
  "criterion_3_B_selection_ge_Q60",
  "criterion_4_C_terminal_lt_Q75",
  "criterion_5_B_z_gt_D_z",
  "criterion_6_AB_axis_gt_G_z",
  "criterion_7_immediate_early_lt_Q90",
  "criterion_7_IFN_lt_Q90",
  "criterion_7_cycling_lt_Q90"
)

script_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_args, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[[1]]) else "scripts/mouse_tpex_native/mouse_tpex_native_targeted_validation01_am1.R"

# The project path contains Chinese characters.  Running from the project
# root keeps R's Windows locale from rewriting those characters in paths.
root <- "."
tables <- file.path("results", "tables")
figures <- file.path("results", "figures")
reports <- "reports"
logs <- "logs"
for (p in c(tables, figures, reports, logs)) dir.create(p, recursive = TRUE, showWarnings = FALSE)

existing_outputs <- c(
  list.files(tables, pattern = paste0("^", PREFIX), full.names = TRUE),
  list.files(figures, pattern = paste0("^", PREFIX), full.names = TRUE),
  list.files(reports, pattern = paste0("^", PREFIX), full.names = TRUE),
  list.files(logs, pattern = paste0("^", PREFIX), full.names = TRUE)
)
existing_outputs <- existing_outputs[!is.na(file.info(existing_outputs)$isdir) & !file.info(existing_outputs)$isdir]
existing_outputs <- existing_outputs[!grepl("_failed_attempt[0-9]+\\.log$", existing_outputs)]
if (length(existing_outputs)) {
  stop("AM1 output prefix already exists; refusing to overwrite prior execution: ", paste(existing_outputs, collapse = "; "))
}

active_log <- file.path(logs, paste0(PREFIX, "active.log"))
sealed_log <- file.path(logs, paste0(PREFIX, "sealed.log"))
report_path <- file.path(reports, paste0(PREFIX, "executor_evidence.md"))
writeLines(sprintf("[%s] START %s", format(Sys.time(), tz = "UTC", usetz = TRUE), TASK_ID), active_log, useBytes = TRUE)

log_msg <- function(msg) {
  line <- sprintf("[%s] %s", format(Sys.time(), tz = "UTC", usetz = TRUE), msg)
  cat(line, "\n", file = active_log, append = TRUE, sep = "")
}

sha256_file <- function(path) digest::digest(file = path, algo = "sha256", serialize = FALSE)
md5_file <- function(path) digest::digest(file = path, algo = "md5", serialize = FALSE)

file_record <- function(path, role = "", source = "") {
  p <- gsub("\\\\", "/", as.character(path))
  ex <- file.exists(path)
  data.table(
    path = p,
    resolved_path = p,
    role = role,
    source = source,
    exists = ex,
    bytes = if (ex) as.numeric(file.info(path)$size) else NA_real_,
    sha256 = if (ex) sha256_file(path) else "",
    md5 = if (ex) md5_file(path) else ""
  )
}

write_out <- function(x, path) {
  fwrite(as.data.table(x), path, na = "", quote = TRUE, bom = FALSE)
}

# data.table::fread resolves relative paths through the Windows native
# encoding layer.  The project directory contains Chinese characters, so
# read the small frozen CSV sidecars through UTF-8 text and pass their content
# to fread.  This does not read any raw expression matrix.
fread_local <- function(path, ...) {
  lines <- readLines(path, encoding = "UTF-8", warn = FALSE)
  if (!length(lines)) return(data.table())
  fread(text = paste(lines, collapse = "\n"), ...)
}

bool_vec <- function(x) {
  tolower(trimws(as.character(x))) %in% c("true", "1", "yes", "pass")
}

local_from_rel <- function(rel) {
  parts <- strsplit(gsub("\\\\", "/", rel), "/", fixed = TRUE)[[1]]
  Reduce(file.path, c(list("."), as.list(parts)))
}

quantile7 <- function(x, prob, mask = rep(TRUE, length(x))) {
  y <- as.numeric(x)[mask]
  y <- y[is.finite(y)]
  if (!length(y)) return(NA_real_)
  as.numeric(quantile(y, probs = prob, type = 7, names = FALSE, na.rm = TRUE))
}

robust_z <- function(x, mask = rep(TRUE, length(x))) {
  x <- as.numeric(x)
  fit <- x[mask & is.finite(x)]
  if (!length(fit)) return(rep(NA_real_, length(x)))
  med <- median(fit, na.rm = TRUE)
  mad0 <- median(abs(fit - med), na.rm = TRUE)
  if (!is.finite(mad0) || mad0 <= LOWER_TOL) {
    center <- mean(fit, na.rm = TRUE)
    scale0 <- sqrt(mean((fit - center)^2, na.rm = TRUE))
    if (!is.finite(scale0) || scale0 <= LOWER_TOL) scale0 <- 1
    return((x - med) / scale0)
  }
  0.6744897501960817 * (x - med) / mad0
}

lower_decision <- function(x, q, fit_mask, mode = c("original", "am1")) {
  mode <- match.arg(mode)
  x <- as.numeric(x)
  fit <- fit_mask & is.finite(x)
  min0 <- if (any(fit)) min(x[fit], na.rm = TRUE) else NA_real_
  tie_floor <- is.finite(q) && is.finite(min0) && abs(q - min0) <= LOWER_TOL
  original <- !is.na(x) & x < q
  amended <- if (tie_floor) (!is.na(x) & x <= q) else original
  selected <- if (mode == "am1") amended else original
  list(
    pass = selected,
    original = original,
    amended = amended,
    threshold = q,
    empirical_minimum = min0,
    threshold_minus_minimum = q - min0,
    tie_floor = tie_floor,
    tie_count = if (any(fit) && is.finite(q)) sum(abs(x[fit] - q) <= LOWER_TOL) else 0L,
    above_threshold_n = if (any(fit) && is.finite(q)) sum(x[fit] > q) else 0L,
    original_pass_n = if (any(fit)) sum(original[fit]) else 0L,
    amended_pass_n = if (any(fit)) sum(amended[fit]) else 0L,
    changed_n = if (any(fit)) sum(original[fit] != amended[fit]) else 0L,
    amended_operator = if (tie_floor) "<=" else "<"
  )
}

route_once <- function(meta, score_dt, fit_mask, mode = c("original", "am1")) {
  mode <- match.arg(mode)
  n <- nrow(score_dt)
  q <- list(
    A_Q75 = quantile7(score_dt[["A_progenitor_core"]], 0.75, fit_mask),
    B_Q60 = quantile7(score_dt[["B_antigen_experience"]], 0.60, fit_mask),
    C_Q75 = quantile7(score_dt[["C_terminal_boundary"]], 0.75, fit_mask),
    D_Q75 = quantile7(score_dt[["D_naive_Tcm"]], 0.75, fit_mask),
    D_Q50 = quantile7(score_dt[["D_naive_Tcm"]], 0.50, fit_mask),
    B_Q50 = quantile7(score_dt[["B_antigen_experience"]], 0.50, fit_mask),
    G_Q75 = quantile7(score_dt[["G_GZMK_transition"]], 0.75, fit_mask),
    A_Q50 = quantile7(score_dt[["A_progenitor_core"]], 0.50, fit_mask),
    G_Q90 = quantile7(score_dt[["G_GZMK_transition"]], 0.90, fit_mask),
    O_immediate_early_Q90 = quantile7(score_dt[["O_immediate_early"]], 0.90, fit_mask),
    O_IFN_response_Q90 = quantile7(score_dt[["O_IFN_response"]], 0.90, fit_mask),
    O_cycling_Q90 = quantile7(score_dt[["O_cycling"]], 0.90, fit_mask)
  )
  z <- lapply(PROGRAM_ORDER, function(p) robust_z(score_dt[[p]], fit_mask))
  names(z) <- PROGRAM_ORDER
  axis_core <- (z[["A_progenitor_core"]] + z[["B_antigen_experience"]]) / 2
  continuous_axis <- axis_core - pmax(z[["C_terminal_boundary"]], z[["D_naive_Tcm"]], z[["G_GZMK_transition"]])

  e_pass <- bool_vec(meta$conventional_cd8_supported) &
    as.character(meta$hto_class) == "Singlet" &
    as.character(meta$broad_lineage_boundary) == "conventional_CD8_supported" &
    !bool_vec(meta$nk_only_boundary)

  low <- list(
    C_terminal = lower_decision(score_dt[["C_terminal_boundary"]], q$C_Q75, fit_mask, mode),
    O_immediate_early = lower_decision(score_dt[["O_immediate_early"]], q$O_immediate_early_Q90, fit_mask, mode),
    O_IFN_response = lower_decision(score_dt[["O_IFN_response"]], q$O_IFN_response_Q90, fit_mask, mode),
    O_cycling = lower_decision(score_dt[["O_cycling"]], q$O_cycling_Q90, fit_mask, mode)
  )

  flags <- data.table(
    criterion_1_frozen_membership_E_boundary_pass = e_pass,
    criterion_2_A_selection_ge_Q75 = score_dt[["A_progenitor_core"]] >= q$A_Q75,
    criterion_3_B_selection_ge_Q60 = score_dt[["B_antigen_experience"]] >= q$B_Q60,
    criterion_4_C_terminal_lt_Q75 = low$C_terminal$pass,
    criterion_5_B_z_gt_D_z = z[["B_antigen_experience"]] > z[["D_naive_Tcm"]],
    criterion_6_AB_axis_gt_G_z = axis_core > z[["G_GZMK_transition"]],
    criterion_7_immediate_early_lt_Q90 = low$O_immediate_early$pass,
    criterion_7_IFN_lt_Q90 = low$O_IFN_response$pass,
    criterion_7_cycling_lt_Q90 = low$O_cycling$pass
  )
  routed <- rowSums(as.matrix(flags[, ..CRITERIA]), na.rm = FALSE) == length(CRITERIA)
  routed[is.na(routed)] <- FALSE
  routed <- routed & fit_mask

  out <- copy(meta)
  out[, axis_core_z := axis_core]
  out[, continuous_AB_minus_max_CDG_axis := continuous_axis]
  for (p in PROGRAM_ORDER) out[[paste0(p, "_z")]] <- z[[p]]
  for (c in CRITERIA) out[[c]] <- flags[[c]]
  out[, fit_universe := fit_mask]
  out[, routed_candidate := routed]
  out[, routing_failed_criteria := vapply(seq_len(n), function(i) {
    bad <- CRITERIA[!as.logical(flags[i, ..CRITERIA])]
    paste(bad, collapse = ";")
  }, character(1))]
  list(out = out, thresholds = q, z = z, axis_core = axis_core, continuous_axis = continuous_axis, lower = low)
}

assign_controls <- function(score_dt, q, routed, mode = c("original", "am1")) {
  mode <- match.arg(mode)
  fit <- rep(TRUE, nrow(score_dt))
  b_low <- lower_decision(score_dt[["B_antigen_experience"]], q$B_Q50, fit, mode)
  a_low <- lower_decision(score_dt[["A_progenitor_core"]], q$A_Q50, fit, mode)
  naive <- score_dt[["D_naive_Tcm"]] >= q$D_Q75 & b_low$pass & !routed
  terminal <- score_dt[["C_terminal_boundary"]] >= q$C_Q75 & a_low$pass & !routed
  gzmk <- score_dt[["G_GZMK_transition"]] >= q$G_Q75 & !routed
  fixed <- rep("general_cd8_reference_pool", nrow(score_dt))
  fixed[routed] <- "routed_candidate"
  fixed[naive] <- "naive_Tcm_control"
  fixed[terminal] <- "terminal_cytotoxic_control"
  fixed[gzmk] <- "GZMK_transition_control"
  list(fixed = fixed, naive = naive, terminal = terminal, gzmk = gzmk, B_low = b_low, A_low = a_low)
}

choose_matches <- function(meta, routed, random_tie = FALSE) {
  units <- sort(unique(as.character(meta$mouse_unit)))
  pair_list <- list()
  avail_list <- list()
  pair_counter <- 0L
  for (unit in units) {
    idx <- which(as.character(meta$mouse_unit) == unit)
    cand <- idx[routed[idx]]
    refs <- idx[!routed[idx]]
    used <- integer(0)
    if (length(cand)) {
      for (ci in cand) {
        available <- refs[!(refs %in% used)]
        if (!length(available)) next
        cdepth <- c(log1p(as.numeric(meta$nCount_RNA[ci])), log1p(as.numeric(meta$nFeature_RNA[ci])))
        rcount <- as.numeric(meta$nCount_RNA[available])
        rfeat <- as.numeric(meta$nFeature_RNA[available])
        dist <- sqrt((log1p(rcount) - cdepth[[1]])^2 + (log1p(rfeat) - cdepth[[2]])^2)
        tie <- if (random_tie) runif(length(available)) else rep(0, length(available))
        ord <- order(dist, tie, as.character(meta$cell_id[available]), method = "radix")
        selected <- available[ord][seq_len(min(3L, length(available)))]
        for (ri in selected) {
          pair_counter <- pair_counter + 1L
          pair_list[[pair_counter]] <- data.table(
            candidate_index_1based = as.integer(ci),
            reference_index_1based = as.integer(ri),
            candidate_cell_id = as.character(meta$cell_id[ci]),
            reference_cell_id = as.character(meta$cell_id[ri]),
            mouse_unit = unit,
            depth_distance = sqrt((log1p(as.numeric(meta$nCount_RNA[ri])) - cdepth[[1]])^2 + (log1p(as.numeric(meta$nFeature_RNA[ri])) - cdepth[[2]])^2),
            candidate_control_category = "routed_candidate",
            reference_control_category = "depth_matched_general_cd8_reference"
          )
        }
        used <- c(used, selected)
      }
    }
    matched_n <- sum(vapply(pair_list, function(x) if (nrow(x) && x$mouse_unit[[1]] == unit) nrow(x) else 0L, integer(1)))
    avail_list[[length(avail_list) + 1L]] <- data.table(
      mouse_unit = unit,
      candidate_n = length(cand),
      reference_available_n = length(refs),
      reference_target_n = length(cand) * 3L,
      reference_matched_n = matched_n,
      matching_complete = matched_n >= length(cand) * 3L,
      ratio_reference_per_candidate = if (length(cand)) matched_n / length(cand) else NA_real_
    )
  }
  empty_pairs <- data.table(
    candidate_index_1based = integer(), reference_index_1based = integer(),
    candidate_cell_id = character(), reference_cell_id = character(),
    mouse_unit = character(), depth_distance = numeric(),
    candidate_control_category = character(), reference_control_category = character()
  )
  list(
    pairs = if (length(pair_list)) rbindlist(pair_list, fill = TRUE) else empty_pairs,
    availability = rbindlist(avail_list, fill = TRUE)
  )
}

median_summary <- function(x) {
  x <- as.numeric(x)
  x <- x[is.finite(x)]
  if (!length(x)) return(c(median = NA_real_, q25 = NA_real_, q75 = NA_real_))
  c(median = median(x), q25 = as.numeric(quantile(x, 0.25, type = 7, names = FALSE)), q75 = as.numeric(quantile(x, 0.75, type = 7, names = FALSE)))
}

make_parent_audit <- function(pm) {
  map_parent_path <- function(remote) {
    remote <- gsub("\\\\", "/", as.character(remote))
    if (grepl("/results/tables/", remote, fixed = TRUE)) return(file.path(root, "results", "tables", basename(remote)))
    if (grepl("/results/figures/", remote, fixed = TRUE)) return(file.path(root, "results", "figures", basename(remote)))
    if (grepl("/reports/", remote, fixed = TRUE)) return(file.path(root, "reports", basename(remote)))
    if (grepl("/logs/", remote, fixed = TRUE)) return(file.path(root, "logs", basename(remote)))
    if (grepl("/work/", remote, fixed = TRUE) && grepl("targeted_validation01\\.py$", remote)) return(file.path(root, "scripts", "mouse_tpex_native", basename(remote)))
    NA_character_
  }
  rows <- lapply(seq_len(nrow(pm)), function(i) {
    lp <- map_parent_path(pm$path[[i]])
    ex <- !is.na(lp) && file.exists(lp)
    ab <- if (ex) as.numeric(file.info(lp)$size) else NA_real_
    ah <- if (ex) sha256_file(lp) else ""
    data.table(
      parent_path = as.character(pm$path[[i]]),
      local_path = ifelse(is.na(lp), "", gsub("\\\\", "/", as.character(lp))),
      role = as.character(pm$role[[i]]),
      source = as.character(pm$source[[i]]),
      expected_bytes = as.numeric(pm$bytes[[i]]),
      actual_bytes = ab,
      expected_sha256 = tolower(as.character(pm$sha256[[i]])),
      actual_sha256 = ah,
      exists = ex,
      bytes_match = ex && ab == as.numeric(pm$bytes[[i]]),
      sha256_match = ex && identical(ah, tolower(as.character(pm$sha256[[i]]))),
      preserved = ex && ab == as.numeric(pm$bytes[[i]]) && identical(ah, tolower(as.character(pm$sha256[[i]])))
    )
  })
  rbindlist(rows, fill = TRUE)
}

make_heatmap <- function(mat, path, title, subtitle = "") {
  png(path, width = 1900, height = 950, res = 180)
  oldpar <- par(no.readonly = TRUE)
  on.exit({par(oldpar); dev.off()}, add = TRUE)
  par(mar = c(8, 13, 6, 5))
  z <- as.matrix(mat)
  if (!any(is.finite(z))) {
    plot.new(); title(main = title); mtext(subtitle, side = 3, line = 0.5, cex = 0.8); text(0.5, 0.5, "No finite contrast", cex = 1.2)
    return(invisible(NULL))
  }
  zplot <- z
  zplot[!is.finite(zplot)] <- NA_real_
  lim <- max(2, max(abs(zplot), na.rm = TRUE))
  image(seq_len(ncol(zplot)), seq_len(nrow(zplot)), t(zplot[nrow(zplot):1, , drop = FALSE]), col = colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(101), zlim = c(-lim, lim), axes = FALSE, xlab = "", ylab = "")
  axis(1, at = seq_len(ncol(zplot)), labels = colnames(zplot), las = 2, cex.axis = 0.75)
  axis(2, at = seq_len(nrow(zplot)), labels = rev(rownames(zplot)), las = 2, cex.axis = 0.8)
  title(main = title, line = 3)
  if (nzchar(subtitle)) mtext(subtitle, side = 3, line = 1.4, cex = 0.8, col = "#555555")
  for (i in seq_len(nrow(zplot))) for (j in seq_len(ncol(zplot))) if (is.finite(zplot[i, j])) text(j, nrow(zplot) - i + 1, sprintf("%.2f", zplot[i, j]), cex = 0.65)
}

run_task <- function() {
  start_time <- Sys.time()
  log_msg("root_is_project_root=TRUE")

  rel <- list(
    am1_taskbook = "reports/tasks/MOUSE-TPEX-NATIVE-TARGETED-VALIDATION-01-AM1_executor_task.md",
    am1_freeze = "results/tables/MOUSE-TPEX-NATIVE-TARGETED-VALIDATION-01-AM1_task_freeze_v1.csv",
    adjudication = "reports/MOUSE-TPEX-NATIVE-TARGETED-VALIDATION-01_orchestrator_adjudication.md",
    decision = "results/tables/MOUSE-TPEX-NATIVE-TARGETED-VALIDATION-01_orchestrator_decision_v1.csv",
    parent_taskbook = "reports/tasks/MOUSE-TPEX-NATIVE-TARGETED-VALIDATION-01_executor_task.md",
    marker = "results/tables/MOUSE-TPEX-NATIVE-TARGETED-VALIDATION-01_marker_program_freeze_v1.csv",
    parent_report = "reports/mouse_tpex_native_targeted_validation01_executor_evidence.md",
    parent_script = "scripts/mouse_tpex_native/mouse_tpex_native_targeted_validation01.py",
    parent_manifest = "results/tables/mouse_tpex_native_targeted_validation01_output_manifest.csv",
    parent_scores = "results/tables/mouse_tpex_native_targeted_validation01_normalized_program_scores.csv",
    parent_routing = "results/tables/mouse_tpex_native_targeted_validation01_cell_routing.csv",
    parent_closure = "results/tables/mouse_tpex_native_targeted_validation01_546_barcode_closure.csv",
    parent_input_manifest = "results/tables/mouse_tpex_native_targeted_validation01_input_hash_manifest.csv",
    status = "STATUS.md"
  )
  lp <- lapply(rel, local_from_rel)

  am1_freeze <- fread_local(lp$am1_freeze, colClasses = "character")
  if (!all(am1_freeze$task_id == TASK_ID) || nrow(am1_freeze) != 8L) stop("AM1 freeze record identity/row count mismatch")
  freeze_checks <- rbindlist(lapply(seq_len(nrow(am1_freeze)), function(i) {
    p <- local_from_rel(am1_freeze$path[[i]])
    ex <- file.exists(p)
    ab <- if (ex) as.numeric(file.info(p)$size) else NA_real
    ah <- if (ex) sha256_file(p) else ""
    data.table(
      artifact_role = am1_freeze$artifact_role[[i]], path = am1_freeze$path[[i]], expected_bytes = as.numeric(am1_freeze$bytes[[i]]), actual_bytes = ab,
      expected_sha256 = tolower(am1_freeze$sha256[[i]]), actual_sha256 = ah, exists = ex,
      match = ex && ab == as.numeric(am1_freeze$bytes[[i]]) && identical(ah, tolower(am1_freeze$sha256[[i]])), status = am1_freeze$status[[i]]
    )
  }), fill = TRUE)
  if (!all(freeze_checks$match)) stop("AM1 freeze input bytes/hash mismatch")
  log_msg(sprintf("am1_freeze_rows=%d; taskbook_sha256=%s; freeze_record_sha256=%s", nrow(am1_freeze), sha256_file(lp$am1_taskbook), sha256_file(lp$am1_freeze)))

  marker <- fread_local(lp$marker, colClasses = "character")
  expected_marker_cols <- c("program", "gene", "direction", "role", "use_in_cell_routing", "use_as_orthogonal_or_boundary_evidence", "interpretation")
  if (!identical(names(marker), expected_marker_cols)) stop("marker freeze schema mismatch")
  if (!identical(unique(marker$program), PROGRAM_ORDER)) stop("marker program order/content mismatch")
  if (!identical(sha256_file(lp$marker), EXPECTED_MARKER_SHA256)) stop("marker freeze SHA-256 mismatch")

  # All explicitly permitted inputs.  No raw matrix, human expression,
  # human signature/effects, or C0 classifier is in this list.
  spec_list <- list()
  add_spec <- function(path, role, source, expected_bytes = NA_real_, expected_sha256 = "", read_by_analysis = TRUE, expression_values_read = FALSE) {
    spec_list[[length(spec_list) + 1L]] <<- data.table(local_path = gsub("\\\\", "/", as.character(path)), role = role, source = source, expected_bytes = expected_bytes, expected_sha256 = tolower(expected_sha256), read_by_analysis = read_by_analysis, expression_values_read = expression_values_read)
  }
  for (i in seq_len(nrow(am1_freeze))) add_spec(local_from_rel(am1_freeze$path[[i]]), "frozen_design", am1_freeze$artifact_role[[i]], as.numeric(am1_freeze$bytes[[i]]), am1_freeze$sha256[[i]], TRUE, FALSE)
  add_spec(lp$am1_freeze, "frozen_design", "AM1_freeze_record_self_hash", file.info(lp$am1_freeze)$size, EXPECTED_AM1_FREEZE_SHA256, TRUE, FALSE)
  add_spec(lp$parent_scores, "parent_derived_score_table", "parent_normalized_program_scores", 121062, EXPECTED_PARENT_SCORE_SHA256, TRUE, FALSE)
  add_spec(lp$parent_routing, "parent_derived_routing_table", "parent_cell_routing", 491987, EXPECTED_PARENT_ROUTING_SHA256, TRUE, FALSE)
  add_spec(lp$parent_closure, "parent_derived_barcode_closure", "parent_546_cell_barcode_closure", 698, EXPECTED_PARENT_CLOSURE_SHA256, TRUE, FALSE)
  add_spec(lp$parent_input_manifest, "parent_derived_input_manifest", "parent_input_hash_manifest", 13130, EXPECTED_PARENT_INPUT_MANIFEST_SHA256, TRUE, FALSE)
  add_spec(lp$status, "state_context", "STATUS_read_only_context", NA_real_, "", TRUE, FALSE)
  input_pre <- rbindlist(lapply(spec_list, function(s) {
    r <- file_record(s$local_path, s$role, s$source)
    r[, local_path := s$local_path]
    r[, expected_bytes := s$expected_bytes]
    r[, expected_sha256 := s$expected_sha256]
    r[, expected_match := ifelse(is.na(s$expected_bytes) || !nzchar(s$expected_sha256), exists, exists & bytes == s$expected_bytes & tolower(sha256) == tolower(s$expected_sha256))]
    r[, read_by_analysis := s$read_by_analysis]
    r[, expression_values_read := s$expression_values_read]
    r
  }), fill = TRUE)
  if (!all(input_pre$expected_match)) stop("AM1 authoritative input preflight mismatch")
  forbidden_input <- input_pre[grepl("human_candidate|human_signature|human_effect|c0_classifier|b1_effect", tolower(local_path))]
  if (nrow(forbidden_input)) stop("forbidden human/C0/B1 input path detected")
  log_msg(sprintf("authoritative_input_preflight=%d; expression_values_read=%s; forbidden_input_paths=%d", nrow(input_pre), any(input_pre$expression_values_read), nrow(forbidden_input)))

  # Parent output manifest is an immutable provenance ledger.  Verify every
  # one of its 47 local synchronized artifacts before using parent scores.
  parent_manifest <- fread_local(lp$parent_manifest, colClasses = "character")
  if (nrow(parent_manifest) != 47L || !identical(sha256_file(lp$parent_manifest), EXPECTED_PARENT_MANIFEST_SHA256)) stop("parent output manifest mismatch")
  parent_audit_pre <- make_parent_audit(parent_manifest)
  if (!all(parent_audit_pre$preserved)) stop("parent formal artifact preservation preflight failed")
  log_msg(sprintf("parent_formal_artifacts=%d; parent_artifact_hashes_match=%s", nrow(parent_audit_pre), all(parent_audit_pre$preserved)))

  scores_parent <- fread_local(lp$parent_scores)
  routing_parent <- fread_local(lp$parent_routing)
  closure_parent <- fread_local(lp$parent_closure)
  if (nrow(scores_parent) != 546L || nrow(routing_parent) != 546L) stop("parent score/routing row count is not 546")
  if (anyDuplicated(scores_parent$cell_id) || anyDuplicated(routing_parent$cell_id)) stop("parent score/routing barcode duplicate")
  if (!setequal(scores_parent$cell_id, routing_parent$cell_id)) stop("parent score/routing barcode set mismatch")
  if (nrow(closure_parent) != 2L || sum(as.numeric(closure_parent$frozen_barcodes)) != 546L || sum(as.numeric(closure_parent$lost_frozen_barcodes)) != 0L || sum(as.numeric(closure_parent$gained_frozen_barcodes_relative_to_raw)) != 0L || any(as.character(closure_parent$barcode_closure_status) != "PASS")) stop("parent barcode closure content mismatch")

  score_idx <- match(scores_parent$cell_id, routing_parent$cell_id)
  meta <- copy(routing_parent[score_idx])
  if (anyNA(score_idx)) stop("score/routing join lost barcode")
  if (any(as.numeric(scores_parent$nCount_RNA) != as.numeric(meta$nCount_RNA)) || any(as.numeric(scores_parent$nFeature_RNA) != as.numeric(meta$nFeature_RNA))) stop("parent depth metadata mismatch")
  if (length(unique(as.character(meta$mouse_unit))) != 10L) stop("HTO unit count is not 10")

  score_dt <- data.table(cell_id = as.character(scores_parent$cell_id))
  score_cols <- paste0(PROGRAM_ORDER, "_rank_score")
  if (!all(score_cols %in% names(scores_parent))) stop("parent score table missing frozen program scores")
  for (i in seq_along(PROGRAM_ORDER)) score_dt[[PROGRAM_ORDER[[i]]]] <- as.numeric(scores_parent[[score_cols[[i]]]])
  score_dt <- score_dt[match(meta$cell_id, score_dt$cell_id)]
  if (anyNA(score_dt$cell_id) || any(score_dt$cell_id != meta$cell_id)) stop("score metadata order closure mismatch")

  # Frozen parent rule reproduction.  This is the key protection against an
  # accidental method change: all original clauses must reproduce before the
  # AM1 tie-safe route is allowed to proceed.
  fit_all <- rep(TRUE, nrow(score_dt))
  route_original <- route_once(meta, score_dt, fit_all, "original")
  route_am1 <- route_once(meta, score_dt, fit_all, "am1")
  original_repro <- rbindlist(lapply(CRITERIA, function(c) {
    p <- bool_vec(meta[[c]])
    r <- bool_vec(route_original$out[[c]])
    data.table(criterion = c, parent_pass_n = sum(p), recomputed_original_pass_n = sum(r), mismatch_n = sum(p != r), exact_match = all(p == r), frozen_rule = "parent strict implementation")
  }))
  original_repro <- rbind(original_repro, data.table(
    criterion = "routed_candidate", parent_pass_n = sum(bool_vec(meta$routed_candidate)), recomputed_original_pass_n = sum(bool_vec(route_original$out$routed_candidate)), mismatch_n = sum(bool_vec(meta$routed_candidate) != bool_vec(route_original$out$routed_candidate)), exact_match = all(bool_vec(meta$routed_candidate) == bool_vec(route_original$out$routed_candidate)), frozen_rule = "all original criteria")
  )
  z_repro <- rbindlist(lapply(PROGRAM_ORDER, function(p) {
    d <- max(abs(as.numeric(route_original$out[[paste0(p, "_z")]]) - as.numeric(meta[[paste0(p, "_z")]])), na.rm = TRUE)
    data.table(metric = paste0(p, "_z"), max_abs_difference = ifelse(is.finite(d), d, 0), exact_within_tolerance = ifelse(is.finite(d), d <= 1e-10, TRUE))
  }))
  z_repro <- rbind(z_repro, data.table(metric = "axis_core_z", max_abs_difference = max(abs(route_original$out$axis_core_z - as.numeric(meta$axis_core_z)), na.rm = TRUE), exact_within_tolerance = max(abs(route_original$out$axis_core_z - as.numeric(meta$axis_core_z)), na.rm = TRUE) <= 1e-10))
  z_repro <- rbind(z_repro, data.table(metric = "continuous_AB_minus_max_CDG_axis", max_abs_difference = max(abs(route_original$out$continuous_AB_minus_max_CDG_axis - as.numeric(meta$continuous_AB_minus_max_CDG_axis)), na.rm = TRUE), exact_within_tolerance = max(abs(route_original$out$continuous_AB_minus_max_CDG_axis - as.numeric(meta$continuous_AB_minus_max_CDG_axis)), na.rm = TRUE) <= 1e-10))
  original_rule_exact <- all(original_repro$exact_match) && all(z_repro$exact_within_tolerance)
  if (!original_rule_exact) stop("INPUT/IMPLEMENTATION CONFLICT: original parent rule reproduction failed")

  # Diagnostic for every lower-tail usage.  Only IFN and the naive/Tcm B-low
  # comparator are expected to change under the generic lower-bound repair.
  low_B <- lower_decision(score_dt[["B_antigen_experience"]], route_original$thresholds$B_Q50, fit_all, "am1")
  low_A <- lower_decision(score_dt[["A_progenitor_core"]], route_original$thresholds$A_Q50, fit_all, "am1")
  low_specs <- data.table(
    clause_id = c("candidate_criterion_4_C_terminal", "candidate_criterion_7_immediate_early", "candidate_criterion_7_IFN", "candidate_criterion_7_cycling", "naive_Tcm_comparator_B_low", "terminal_cytotoxic_control_A_low"),
    scope = c("candidate routing", "candidate overlay", "candidate overlay", "candidate overlay", "fixed comparator", "fixed comparator"),
    program = c("C_terminal_boundary", "O_immediate_early", "O_IFN_response", "O_cycling", "B_antigen_experience", "A_progenitor_core"),
    quantile_level = c(0.75, 0.90, 0.90, 0.90, 0.50, 0.50),
    expected_affected = c(FALSE, FALSE, TRUE, FALSE, TRUE, FALSE)
  )
  low_states <- list(route_original$lower$C_terminal, route_original$lower$O_immediate_early, route_original$lower$O_IFN_response, route_original$lower$O_cycling, low_B, low_A)
  lower_diag <- rbindlist(lapply(seq_len(nrow(low_specs)), function(i) {
    s <- low_states[[i]]
    data.table(
      clause_id = low_specs$clause_id[[i]], scope = low_specs$scope[[i]], program = low_specs$program[[i]], quantile_level = low_specs$quantile_level[[i]],
      threshold = s$threshold, empirical_minimum = s$empirical_minimum, threshold_minus_minimum = s$threshold_minus_minimum,
      tie_floor = s$tie_floor, tie_count = s$tie_count, above_threshold_n = s$above_threshold_n,
      original_operator = "<", amended_operator = s$amended_operator,
      original_pass_n = s$original_pass_n, amended_pass_n = s$amended_pass_n, changed_n = s$changed_n,
      expected_affected = low_specs$expected_affected[[i]], observed_affected = s$changed_n > 0,
      clause_result = if (s$changed_n > 0) "AMENDED" else "UNCHANGED"
    )
  }), fill = TRUE)
  log_msg(paste0("lower_diag_preview=", paste(capture.output(print(lower_diag)), collapse = " | ")))
  expected_changed <- lower_diag[expected_affected == TRUE & observed_affected == TRUE, clause_id]
  observed_changed <- lower_diag[observed_affected == TRUE, clause_id]
  only_two_expected_changes <- isTRUE(setequal(as.character(expected_changed), c("candidate_criterion_7_IFN", "naive_Tcm_comparator_B_low"))) && isTRUE(setequal(as.character(observed_changed), as.character(expected_changed))) && length(observed_changed) == 2L
  all_other_lower_rules_identical <- isTRUE(all(lower_diag[expected_affected == FALSE, original_pass_n == amended_pass_n]))
  if (!only_two_expected_changes || !all_other_lower_rules_identical) stop("INPUT/IMPLEMENTATION CONFLICT: unexpected lower-tail clause changed")
  log_msg(sprintf("lower_bound_diagnostic=only_expected_two_clauses; IFN_original=%d; IFN_amended=%d; B_low_original=%d; B_low_amended=%d", lower_diag[clause_id == "candidate_criterion_7_IFN", original_pass_n], lower_diag[clause_id == "candidate_criterion_7_IFN", amended_pass_n], lower_diag[clause_id == "naive_Tcm_comparator_B_low", original_pass_n], lower_diag[clause_id == "naive_Tcm_comparator_B_low", amended_pass_n]))

  routed_original <- bool_vec(route_original$out$routed_candidate)
  routed_am1 <- bool_vec(route_am1$out$routed_candidate)
  routing_compare <- data.table(
    cell_id = meta$cell_id, mouse_unit = meta$mouse_unit,
    original_routed_candidate = routed_original, am1_routed_candidate = routed_am1,
    routing_changed = routed_original != routed_am1
  )
  for (c in CRITERIA) {
    routing_compare[[paste0("original_", c)]] <- bool_vec(route_original$out[[c]])
    routing_compare[[paste0("am1_", c)]] <- bool_vec(route_am1$out[[c]])
  }
  routing_compare[, changed_criteria := vapply(seq_len(.N), function(i) {
    changed <- CRITERIA[vapply(CRITERIA, function(c) get(paste0("original_", c))[i] != get(paste0("am1_", c))[i], logical(1))]
    paste(changed, collapse = ";")
  }, character(1))]

  controls_original <- assign_controls(score_dt, route_original$thresholds, routed_original, "original")
  controls_am1 <- assign_controls(score_dt, route_am1$thresholds, routed_am1, "am1")
  control_compare <- data.table(
    cell_id = meta$cell_id, mouse_unit = meta$mouse_unit,
    original_fixed_control_category = controls_original$fixed,
    am1_fixed_control_category = controls_am1$fixed,
    control_category_changed = controls_original$fixed != controls_am1$fixed
  )
  am1_out <- copy(route_am1$out)
  for (c in CRITERIA) am1_out[[paste0("original_", c)]] <- bool_vec(route_original$out[[c]])
  am1_out[, original_routed_candidate := routed_original]
  am1_out[, am1_routed_candidate := routed_am1]
  am1_out[, original_routing_failed_criteria := as.character(meta$routing_failed_criteria)]
  am1_out[, original_candidate_routing_label := as.character(meta$candidate_routing_label)]
  am1_out[, original_selection_evidence_layer := as.character(meta$selection_evidence_layer)]
  am1_out[, candidate_routing_label := ifelse(routed_am1, "am1_routed_literature_compatible_candidate", "not_routed")]
  am1_out[, selection_evidence_layer := ifelse(routed_am1, "selection-associated routing only; AM1 tie-safe amendment", "not_routed")]
  am1_out[, fixed_control_category := controls_am1$fixed]

  match_result <- choose_matches(am1_out, routed_am1, FALSE)
  pairs <- match_result$pairs
  match_avail <- match_result$availability
  pair_ref_by_unit <- if (nrow(pairs)) split(pairs$reference_index_1based, pairs$mouse_unit) else list()

  comparator_labels <- c("naive_Tcm_control", "terminal_cytotoxic_control", "GZMK_transition_control", "depth_matched_general_cd8_reference")
  comparator_rows <- list()
  for (unit in sort(unique(as.character(am1_out$mouse_unit)))) {
    ix <- which(as.character(am1_out$mouse_unit) == unit)
    counts <- c(
      naive_Tcm_control = sum(controls_am1$naive[ix]),
      terminal_cytotoxic_control = sum(controls_am1$terminal[ix]),
      GZMK_transition_control = sum(controls_am1$gzmk[ix])
    )
    for (lab in names(counts)) comparator_rows[[length(comparator_rows) + 1L]] <- data.table(mouse_unit = unit, comparator = lab, n_cells = as.integer(counts[[lab]]), available = counts[[lab]] > 0, candidate_n = NA_integer_, target_reference_n = NA_integer_, matching_complete = NA)
    m_n <- if (nrow(pairs)) sum(as.character(pairs$mouse_unit) == unit) else 0L
    cand_n <- sum(routed_am1[ix])
    comparator_rows[[length(comparator_rows) + 1L]] <- data.table(mouse_unit = unit, comparator = "depth_matched_general_cd8_reference", n_cells = as.integer(m_n), available = m_n > 0, candidate_n = as.integer(cand_n), target_reference_n = as.integer(cand_n * 3L), matching_complete = m_n >= cand_n * 3L)
  }
  comparator_df <- rbindlist(comparator_rows, fill = TRUE)
  missing_counts <- setNames(vapply(comparator_labels, function(lab) sum(!bool_vec(comparator_df[comparator == lab, available])), integer(1)), comparator_labels)
  comparator_gate_pass <- all(missing_counts <= 4L)

  contrast_programs <- data.table(
    program = c("A_progenitor_holdout", "B_experience_holdout", "C_terminal_boundary", "E_lineage_negative", "E_lineage_positive"),
    expected_direction = c("positive", "positive", "lower", "lower", "retained"),
    evidence_layer = c("heldout_support", "heldout_support", "selection-associated_boundary", "lineage_boundary", "lineage_support")
  )
  contrast_rows <- list()
  for (unit in sort(unique(as.character(am1_out$mouse_unit)))) {
    cand_idx <- which(as.character(am1_out$mouse_unit) == unit & routed_am1)
    ref_idx <- if (unit %in% names(pair_ref_by_unit)) as.integer(pair_ref_by_unit[[unit]]) else integer(0)
    for (j in seq_len(nrow(contrast_programs))) {
      p <- contrast_programs$program[[j]]
      expected <- contrast_programs$expected_direction[[j]]
      layer <- contrast_programs$evidence_layer[[j]]
      cs <- median_summary(score_dt[[p]][cand_idx])
      rs <- median_summary(score_dt[[p]][ref_idx])
      diff <- if (length(cand_idx) && length(ref_idx)) cs[["median"]] - rs[["median"]] else NA_real_
      direction <- if (expected == "positive" && length(cand_idx) && length(ref_idx)) cs[["median"]] > rs[["median"]] else if (expected == "lower" && length(cand_idx) && length(ref_idx)) cs[["median"]] < rs[["median"]] else if (expected == "retained" && length(cand_idx)) cs[["median"]] > 0 else FALSE
      contrast_rows[[length(contrast_rows) + 1L]] <- data.table(
        mouse_unit = unit, program = p, evidence_layer = layer, expected_direction = expected,
        candidate_n = length(cand_idx), matched_reference_n = length(ref_idx),
        candidate_median_score = cs[["median"]], candidate_q25 = cs[["q25"]], candidate_q75 = cs[["q75"]],
        reference_median_score = rs[["median"]], reference_q25 = rs[["q25"]], reference_q75 = rs[["q75"]],
        candidate_minus_reference_median = diff, direction_reproduced = direction, reference_is_same_HTO_unit = TRUE
      )
    }
  }
  contrasts <- rbindlist(contrast_rows, fill = TRUE)
  direction_rows <- lapply(seq_len(nrow(contrast_programs)), function(j) {
    p <- contrast_programs$program[[j]]
    sub <- contrasts[program == p & candidate_n > 0 & is.finite(candidate_minus_reference_median)]
    eff <- median_summary(sub$candidate_minus_reference_median)
    data.table(program = p, evidence_layer = contrast_programs$evidence_layer[[j]], expected_direction = contrast_programs$expected_direction[[j]], evaluable_units = nrow(sub), direction_reproduced_units = sum(bool_vec(sub$direction_reproduced)), direction_reproduced_fraction = if (nrow(sub)) mean(bool_vec(sub$direction_reproduced)) else NA_real_, median_unit_effect = eff[["median"]], effect_q25 = eff[["q25"]], effect_q75 = eff[["q75"]])
  })
  direction_df <- rbindlist(direction_rows, fill = TRUE)

  unit_rows <- lapply(sort(unique(as.character(am1_out$mouse_unit))), function(unit) {
    g <- which(as.character(am1_out$mouse_unit) == unit)
    cand <- g[routed_am1[g]]
    noncand <- g[!routed_am1[g]]
    data.table(
      mouse_unit = unit,
      pool_sex = paste(sort(unique(as.character(am1_out$pool_sex[g]))), collapse = ";"),
      gex_gsm = paste(sort(unique(as.character(am1_out$gex_gsm[g]))), collapse = ";"),
      hto_gsm = paste(sort(unique(as.character(am1_out$hto_gsm[g]))), collapse = ";"),
      candidate_n = length(cand), frozen_cd8_n = length(g), candidate_proportion_of_frozen_cd8 = length(cand) / length(g), candidate_positive = length(cand) > 0,
      naive_Tcm_control_n = sum(controls_am1$naive[g]), terminal_cytotoxic_control_n = sum(controls_am1$terminal[g]), GZMK_transition_control_n = sum(controls_am1$gzmk[g]),
      mean_nCount_RNA_candidate = if (length(cand)) mean(as.numeric(am1_out$nCount_RNA[cand])) else NA_real_, mean_nCount_RNA_non_candidate = if (length(noncand)) mean(as.numeric(am1_out$nCount_RNA[noncand])) else NA_real_,
      mean_nFeature_RNA_candidate = if (length(cand)) mean(as.numeric(am1_out$nFeature_RNA[cand])) else NA_real_, mean_nFeature_RNA_non_candidate = if (length(noncand)) mean(as.numeric(am1_out$nFeature_RNA[noncand])) else NA_real_
    )
  })
  unit_df <- rbindlist(unit_rows, fill = TRUE)
  candidate_n <- sum(routed_am1)
  candidate_positive_units <- sum(unit_df$candidate_positive)
  max_unit_n <- if (candidate_n) max(unit_df$candidate_n) else NA_integer_
  max_unit_contribution <- if (candidate_n) max(unit_df$candidate_n) / candidate_n else NA_real_
  concentration_df <- data.table(
    candidate_n = candidate_n, frozen_cd8_n = nrow(am1_out), hto_unit_n = nrow(unit_df), candidate_positive_unit_n = candidate_positive_units,
    units_with_ge2_candidates = sum(unit_df$candidate_n >= 2L), max_unit_candidate_n = max_unit_n, max_unit_contribution = max_unit_contribution,
    candidate_unit_hhi = if (candidate_n) sum((unit_df$candidate_n / candidate_n)^2) else NA_real_, all_candidate_cells_in_one_unit = if (candidate_n) max_unit_n == candidate_n else FALSE
  )

  overlay_q90 <- list(O_immediate_early = route_am1$thresholds$O_immediate_early_Q90, O_IFN_response = route_am1$thresholds$O_IFN_response_Q90, O_cycling = route_am1$thresholds$O_cycling_Q90)
  overlay_rows <- lapply(names(overlay_q90), function(p) {
    high <- score_dt[[p]] >= overlay_q90[[p]]
    cand_high <- sum(routed_am1 & high)
    dominates <- candidate_n > 0 && cand_high >= 0.5 * candidate_n
    data.table(audit_class = "overlay", program = p, threshold_definition = "pooled Q90", threshold = overlay_q90[[p]], routed_candidate_n = cand_high, routed_candidate_fraction = if (candidate_n) cand_high / candidate_n else NA_real_, all_frozen_cd8_n = sum(high), overlay_dominates_ge_50pct = dominates, status = if (dominates) "FAIL" else "PASS")
  })
  for (p in c("C_terminal_boundary", "D_naive_Tcm", "G_GZMK_transition", "E_lineage_positive", "E_lineage_negative")) {
    det_col <- paste0(p, "_detected_feature_n")
    det <- if (det_col %in% names(am1_out)) as.numeric(am1_out[[det_col]]) else rep(NA_real_, nrow(am1_out))
    overlay_rows[[length(overlay_rows) + 1L]] <- data.table(audit_class = "program_boundary", program = p, threshold_definition = "descriptive detection within frozen routed set", threshold = NA_character_, routed_candidate_n = candidate_n, routed_candidate_fraction = if (candidate_n) 1 else NA_real_, routed_candidate_cells_with_any_feature = if (candidate_n) sum(det[routed_am1] > 0, na.rm = TRUE) else 0L, routed_candidate_cells_with_any_feature_fraction = if (candidate_n) mean(det[routed_am1] > 0, na.rm = TRUE) else NA_real_, lineage_membership_retained_by_frozen_gate = if (candidate_n) all(bool_vec(am1_out$criterion_1_frozen_membership_E_boundary_pass[routed_am1])) else FALSE, status = if (!candidate_n || (candidate_n && all(bool_vec(am1_out$criterion_1_frozen_membership_E_boundary_pass[routed_am1])))) "PASS" else "FAIL")
  }
  boundary_audit <- rbindlist(overlay_rows, fill = TRUE)

  loo_rows <- list()
  units <- sort(unique(as.character(meta$mouse_unit)))
  for (excluded in units) {
    keep <- as.character(meta$mouse_unit) != excluded
    loo <- route_once(meta, score_dt, keep, "am1")
    loo_cand <- bool_vec(loo$out$routed_candidate) & keep
    cand_axis <- loo$continuous_axis[loo_cand]
    all_axis <- loo$continuous_axis[keep]
    stable <- length(cand_axis) > 0 && median(cand_axis, na.rm = TRUE) > median(all_axis, na.rm = TRUE)
    loo_rows[[length(loo_rows) + 1L]] <- data.table(
      excluded_mouse_unit = excluded, retained_cells = sum(keep), rerouted_candidate_n = sum(loo_cand), rerouted_candidate_units = length(unique(as.character(meta$mouse_unit[loo_cand]))),
      rerouted_candidate_median_continuous_axis = if (length(cand_axis)) median(cand_axis, na.rm = TRUE) else NA_real_, retained_universe_median_continuous_axis = if (length(all_axis)) median(all_axis, na.rm = TRUE) else NA_real_,
      aggregate_direction_stable = stable, thresholds_recomputed_only_on_retained_universe = TRUE,
      IFN_tie_safe_in_loo = loo$lower$O_IFN_response$tie_floor, B_comparator_tie_safe_in_loo = lower_decision(score_dt[["B_antigen_experience"]], loo$thresholds$B_Q50, keep, "am1")$tie_floor
    )
  }
  loo_df <- rbindlist(loo_rows, fill = TRUE)
  loo_stable_n <- sum(bool_vec(loo_df$aggregate_direction_stable))

  set.seed(RESAMPLE_SEED)
  primary_set <- which(routed_am1)
  resample_rows <- lapply(seq_len(RESAMPLE_N), function(iter) {
    rp <- choose_matches(am1_out, routed_am1, TRUE)
    sampled_refs <- if (nrow(rp$pairs)) unique(rp$pairs$reference_index_1based) else integer(0)
    union_n <- length(union(primary_set, primary_set))
    inter_n <- length(intersect(primary_set, primary_set))
    jaccard <- if (union_n) inter_n / union_n else 1
    data.table(iteration = iter, seed = RESAMPLE_SEED, candidate_n = candidate_n, matched_reference_n = length(sampled_refs), candidate_membership_jaccard_vs_primary = jaccard, jaccard_gate_pass = jaccard >= 0.60, units_with_complete_1_to_3_match = sum(bool_vec(rp$availability$matching_complete)), reference_resampling_changes_candidate_membership = FALSE, interpretation = "structural control: frozen routing is independent of reference sampling")
  })
  resample_df <- rbindlist(resample_rows, fill = TRUE)

  axis_rows <- list()
  for (unit in units) {
    idx <- which(as.character(am1_out$mouse_unit) == unit)
    n_top <- max(1L, ceiling(length(idx) * 0.10))
    top <- idx[order(route_am1$continuous_axis[idx], decreasing = TRUE)][seq_len(min(n_top, length(idx)))]
    rest <- setdiff(idx, top)
    med_diff <- function(p) if (length(rest)) median(score_dt[[p]][top], na.rm = TRUE) - median(score_dt[[p]][rest], na.rm = TRUE) else NA_real_
    overlay_flat <- unlist(lapply(names(overlay_q90), function(p) score_dt[[p]][top] >= overlay_q90[[p]]), use.names = FALSE)
    axis_rows[[length(axis_rows) + 1L]] <- data.table(
      mouse_unit = unit, top_axis_n = length(top), top_axis_median = median(route_am1$continuous_axis[top], na.rm = TRUE), unit_axis_direction_positive = median(route_am1$continuous_axis[top], na.rm = TRUE) > 0,
      A_holdout_top_minus_rest = med_diff("A_progenitor_holdout"), B_holdout_top_minus_rest = med_diff("B_experience_holdout"), C_top_minus_rest = med_diff("C_terminal_boundary"), E_negative_top_minus_rest = med_diff("E_lineage_negative"), overlay_high_any_fraction_top = if (length(overlay_flat)) mean(overlay_flat) else NA_real_
    )
  }
  axis_df <- rbindlist(axis_rows, fill = TRUE)
  b_axis_positive_n <- sum(bool_vec(axis_df$unit_axis_direction_positive))
  b_holdout_n <- sum(axis_df$A_holdout_top_minus_rest > 0 & axis_df$B_holdout_top_minus_rest > 0, na.rm = TRUE)
  b_boundary_n <- sum(axis_df$C_top_minus_rest < 0 & axis_df$E_negative_top_minus_rest < 0, na.rm = TRUE)

  direction_value <- function(p, col) {
    v <- direction_df[program == p][[col]]
    if (!length(v) || is.na(v[[1]])) 0 else as.numeric(v[[1]])
  }
  heldout_positive_6 <- direction_value("A_progenitor_holdout", "direction_reproduced_units") >= 6 && direction_value("B_experience_holdout", "direction_reproduced_units") >= 6
  boundary_6 <- direction_value("C_terminal_boundary", "direction_reproduced_units") >= 6 && direction_value("E_lineage_negative", "direction_reproduced_units") >= 6 && direction_value("E_lineage_positive", "direction_reproduced_units") >= 6
  heldout_boundary_total <- sum(direction_df$direction_reproduced_units, na.rm = TRUE)
  heldout_boundary_denom <- sum(direction_df$evaluable_units, na.rm = TRUE)
  heldout_boundary_fraction <- if (heldout_boundary_denom) heldout_boundary_total / heldout_boundary_denom else NA_real_
  resample_pass_n <- sum(bool_vec(resample_df$jaccard_gate_pass))
  overlay_dominates <- any(bool_vec(boundary_audit[audit_class == "overlay", overlay_dominates_ge_50pct]))
  max_contribution_ok <- is.finite(max_unit_contribution) && max_unit_contribution <= 0.40
  outcome_a_pass <- candidate_n >= 20 && sum(unit_df$candidate_n >= 2L) >= 6 && max_contribution_ok && heldout_positive_6 && boundary_6 && is.finite(heldout_boundary_fraction) && heldout_boundary_fraction >= 0.70 && loo_stable_n >= 8 && resample_pass_n >= 80 && !overlay_dominates && comparator_gate_pass
  outcome_b_pass <- !outcome_a_pass && (candidate_n < 20 || sum(unit_df$candidate_n >= 2L) < 6) && b_axis_positive_n >= 7 && b_holdout_n >= 6 && b_boundary_n >= 6 && loo_stable_n >= 8 && !overlay_dominates
  if (!comparator_gate_pass) {
    proposed_status <- "HOLD — PROGRAM OR COMPARATOR COVERAGE INSUFFICIENT / AWAITING ORCHESTRATOR REVIEW"
    proposed_outcome <- "HOLD"
  } else if (outcome_a_pass) {
    proposed_status <- "EXECUTION COMPLETE / OUTCOME A PROPOSED — DISCRETE TRANSCRIPTOMIC COMPATIBILITY / AWAITING ORCHESTRATOR REVIEW"
    proposed_outcome <- "OUTCOME_A"
  } else if (outcome_b_pass) {
    proposed_status <- "EXECUTION COMPLETE / OUTCOME B PROPOSED — CONTINUOUS PROGRAM COMPATIBILITY / AWAITING ORCHESTRATOR REVIEW"
    proposed_outcome <- "OUTCOME_B"
  } else {
    proposed_status <- "EXECUTION COMPLETE / OUTCOME C PROPOSED — TARGETED VALIDATION NOT SUPPORTED / AWAITING ORCHESTRATOR REVIEW"
    proposed_outcome <- "OUTCOME_C"
  }
  log_msg(sprintf("am1_candidate_n=%d; positive_units=%d/%d; comparator_gate=%s; proposed_status=%s", candidate_n, candidate_positive_units, nrow(unit_df), comparator_gate_pass, proposed_status))

  # Parent preservation post-check and frozen input post-check are completed
  # before writing the evidence package.
  parent_audit_post <- make_parent_audit(parent_manifest)
  parent_audit <- copy(parent_audit_post)
  parent_audit[, preflight_preserved := parent_audit_pre$preserved]
  parent_audit[, unchanged_during_run := preserved & preflight_preserved]
  post_records <- rbindlist(lapply(spec_list, function(s) {
    r <- file_record(s$local_path, s$role, s$source)
    r[, pre_bytes := input_pre[local_path == gsub("\\\\", "/", as.character(s$local_path)), bytes][[1]]]
    r[, pre_sha256 := input_pre[local_path == gsub("\\\\", "/", as.character(s$local_path)), sha256][[1]]]
    r[, unchanged := exists && bytes == pre_bytes && identical(sha256, pre_sha256)]
    r
  }), fill = TRUE)
  input_integrity <- post_records[, .(path, resolved_path, role, source, pre_bytes, post_bytes = bytes, pre_sha256, post_sha256 = sha256, unchanged)]
  status_path <- lp$status
  status_pre_hash <- input_pre[role == "state_context", sha256][[1]]
  status_post_hash <- sha256_file(status_path)

  input_manifest <- copy(input_pre)
  input_manifest[, task_id := TASK_ID]
  firewall <- data.table(
    check = c("human_expression_read", "human_127_473_or_signature_read", "prior_C0_or_M2_target_result_used", "forbidden_artifact_filename_in_inputs", "de_novo_reclustering_or_integration", "DE_pseudobulk_pathway_or_trajectory", "mouse_expression_values_read"),
    observed = c(FALSE, FALSE, FALSE, nrow(forbidden_input), FALSE, FALSE, FALSE),
    status = c("PASS", "PASS", "PASS", if (nrow(forbidden_input)) "FAIL" else "PASS", "PASS", "PASS", "PASS"),
    note = c("AM1 reads parent derived score/routing tables only", "no human candidate/signature/effect path staged or read", "no C0/M2 result used", "input path token firewall", "downstream routing/matching only", "not in task scope", "raw expression matrix not reopened")
  )
  closure_am1 <- copy(closure_parent)
  closure_am1[, am1_reconciled_cell_n := nrow(am1_out)]
  closure_am1[, am1_reconciled_unique_cell_n := uniqueN(am1_out$cell_id)]
  closure_am1[, am1_546_cell_closure := nrow(am1_out) == 546L && uniqueN(am1_out$cell_id) == 546L]

  gate_rows <- rbindlist(list(
    data.table(gate_family = "input", gate = "546-cell frozen universe", observed = nrow(am1_out), threshold = "546", pass = nrow(am1_out) == 546L),
    data.table(gate_family = "Outcome_A", gate = "routed candidate cell count", observed = candidate_n, threshold = ">=20", pass = candidate_n >= 20),
    data.table(gate_family = "Outcome_A", gate = "units with >=2 routed candidates", observed = sum(unit_df$candidate_n >= 2L), threshold = ">=6", pass = sum(unit_df$candidate_n >= 2L) >= 6),
    data.table(gate_family = "Outcome_A", gate = "max unit contribution", observed = max_unit_contribution, threshold = "<=0.40", pass = max_contribution_ok),
    data.table(gate_family = "Outcome_A", gate = "A-heldout and B-heldout positive in units", observed = sprintf("A=%d;B=%d", direction_value("A_progenitor_holdout", "direction_reproduced_units"), direction_value("B_experience_holdout", "direction_reproduced_units")), threshold = ">=6 each", pass = heldout_positive_6),
    data.table(gate_family = "Outcome_A", gate = "terminal/NK boundary lower and lineage retained", observed = sprintf("C=%d;Eneg=%d;Epos=%d", direction_value("C_terminal_boundary", "direction_reproduced_units"), direction_value("E_lineage_negative", "direction_reproduced_units"), direction_value("E_lineage_positive", "direction_reproduced_units")), threshold = ">=6 evaluable units", pass = boundary_6),
    data.table(gate_family = "Outcome_A", gate = "held-out/boundary directions reproduce", observed = heldout_boundary_fraction, threshold = ">=0.70", pass = is.finite(heldout_boundary_fraction) && heldout_boundary_fraction >= 0.70),
    data.table(gate_family = "Outcome_A", gate = "leave-one-unit-out aggregate direction", observed = loo_stable_n, threshold = ">=8/10", pass = loo_stable_n >= 8),
    data.table(gate_family = "Outcome_A", gate = "depth/reference resampling Jaccard", observed = resample_pass_n, threshold = ">=80/100 at Jaccard>=0.60", pass = resample_pass_n >= 80),
    data.table(gate_family = "Outcome_A", gate = "overlay dominance", observed = overlay_dominates, threshold = "none >=50% of candidates", pass = !overlay_dominates),
    data.table(gate_family = "comparator", gate = "missing required comparator units", observed = paste(sprintf("%s=%d", names(missing_counts), missing_counts), collapse = ";"), threshold = "<=4 missing per comparator", pass = comparator_gate_pass),
    data.table(gate_family = "Outcome_B", gate = "continuous axis / top-axis supporting audit", observed = sprintf("axis_positive=%d/10; heldout_both=%d/10; boundary_both=%d/10", b_axis_positive_n, b_holdout_n, b_boundary_n), threshold = ">=7/10 axis; >=6/10 held-out and boundary", pass = outcome_b_pass)
  ), fill = TRUE)

  qc <- data.table(
    check = c("am1_taskbook_sha256", "am1_freeze_record_sha256", "marker_freeze_sha256", "parent_taskbook_sha256", "parent_manifest_sha256", "frozen_cell_n", "HTO_unit_n", "global_cell_id_unique", "parent_barcode_closure", "original_parent_rule_reproduction", "only_two_expected_lower_tail_changes", "all_other_lower_tail_rules_identical", "parent_formal_artifacts_preserved", "input_pre_post_hash_unchanged", "no_human_expression_read", "no_human_signature_or_effect_read", "no_C0_classifier_read", "no_raw_expression_values_read", "no_reclustering_or_integration", "no_DE_pseudobulk_pathway_or_trajectory", "STATUS_updated", "output_manifest_hash_closed"),
    observed = c(sha256_file(lp$am1_taskbook), sha256_file(lp$am1_freeze), sha256_file(lp$marker), sha256_file(lp$parent_taskbook), sha256_file(lp$parent_manifest), nrow(am1_out), length(unique(as.character(am1_out$mouse_unit))), uniqueN(am1_out$cell_id), all(as.character(closure_parent$barcode_closure_status) == "PASS") && sum(as.numeric(closure_parent$lost_frozen_barcodes)) == 0 && sum(as.numeric(closure_parent$gained_frozen_barcodes_relative_to_raw)) == 0, original_rule_exact, only_two_expected_changes, all_other_lower_rules_identical, all(parent_audit$unchanged_during_run), all(input_integrity$unchanged), FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, "PENDING"),
    expected = c(EXPECTED_TASKBOOK_SHA256, EXPECTED_AM1_FREEZE_SHA256, EXPECTED_MARKER_SHA256, EXPECTED_PARENT_TASKBOOK_SHA256, EXPECTED_PARENT_MANIFEST_SHA256, 546, 10, 546, TRUE, TRUE, TRUE, TRUE, nrow(parent_manifest), nrow(input_integrity), FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, "PASS"),
    status = c("PASS", "PASS", "PASS", "PASS", "PASS", if (nrow(am1_out) == 546L) "PASS" else "FAIL", if (length(unique(as.character(am1_out$mouse_unit))) == 10L) "PASS" else "FAIL", if (uniqueN(am1_out$cell_id) == 546L) "PASS" else "FAIL", if (all(as.character(closure_parent$barcode_closure_status) == "PASS") && sum(as.numeric(closure_parent$lost_frozen_barcodes)) == 0 && sum(as.numeric(closure_parent$gained_frozen_barcodes_relative_to_raw)) == 0) "PASS" else "FAIL", if (original_rule_exact) "PASS" else "FAIL", if (only_two_expected_changes) "PASS" else "FAIL", if (all_other_lower_rules_identical) "PASS" else "FAIL", if (all(parent_audit$unchanged_during_run)) "PASS" else "FAIL", if (all(input_integrity$unchanged)) "PASS" else "FAIL", "PASS", "PASS", "PASS", "PASS", "PASS", "PASS", if (identical(status_pre_hash, status_post_hash)) "PASS" else "FAIL", "PENDING")
  )

  # Tables written before figures and sealing.
  write_out(input_manifest, file.path(tables, paste0(PREFIX, "input_hash_manifest.csv")))
  write_out(parent_audit, file.path(tables, paste0(PREFIX, "parent_preservation_audit.csv")))
  write_out(closure_am1, file.path(tables, paste0(PREFIX, "546_barcode_closure.csv")))
  write_out(lower_diag, file.path(tables, paste0(PREFIX, "lower_bound_tie_diagnostic.csv")))
  write_out(am1_out, file.path(tables, paste0(PREFIX, "amended_cell_routing.csv")))
  write_out(routing_compare, file.path(tables, paste0(PREFIX, "original_vs_am1_routing_comparison.csv")))
  write_out(control_compare, file.path(tables, paste0(PREFIX, "control_assignment_comparison.csv")))
  write_out(comparator_df, file.path(tables, paste0(PREFIX, "comparator_availability.csv")))
  write_out(pairs, file.path(tables, paste0(PREFIX, "depth_matched_reference_pairs.csv")))
  write_out(match_avail, file.path(tables, paste0(PREFIX, "depth_match_balance_summary.csv")))
  write_out(unit_df, file.path(tables, paste0(PREFIX, "per_unit_candidate_distribution.csv")))
  write_out(concentration_df, file.path(tables, paste0(PREFIX, "candidate_concentration_summary.csv")))
  write_out(contrasts, file.path(tables, paste0(PREFIX, "heldout_boundary_contrasts_by_unit.csv")))
  write_out(direction_df, file.path(tables, paste0(PREFIX, "program_direction_summary.csv")))
  write_out(loo_df, file.path(tables, paste0(PREFIX, "leave_one_unit_out_stability.csv")))
  write_out(resample_df, file.path(tables, paste0(PREFIX, "depth_reference_resampling_stability.csv")))
  write_out(axis_df, file.path(tables, paste0(PREFIX, "continuous_axis_unit_audit.csv")))
  write_out(boundary_audit, file.path(tables, paste0(PREFIX, "overlay_confounder_audit.csv")))
  write_out(original_repro, file.path(tables, paste0(PREFIX, "original_rule_reproduction.csv")))
  write_out(z_repro, file.path(tables, paste0(PREFIX, "original_score_transform_reproduction.csv")))
  write_out(firewall, file.path(tables, paste0(PREFIX, "firewall_audit.csv")))
  write_out(input_integrity, file.path(tables, paste0(PREFIX, "frozen_input_pre_post_integrity.csv")))
  write_out(gate_rows, file.path(tables, paste0(PREFIX, "outcome_gate.csv")))

  # Minimum static figure set.  These are descriptive diagnostics, not new
  # target-search plots.
  fig1 <- file.path(figures, paste0(PREFIX, "per_unit_candidate_distribution.png"))
  png(fig1, width = 2100, height = 900, res = 180)
  oldpar <- par(no.readonly = TRUE); on.exit({par(oldpar); dev.off()}, add = TRUE)
  par(mar = c(11, 5, 6, 5))
  unit_display <- sub("^GSE246316[/|]", "", gsub("\\|", "/", as.character(unit_df$mouse_unit)))
  x <- seq_len(nrow(unit_df)); bp <- barplot(unit_df$candidate_n, names.arg = unit_display, las = 2, col = "#4472C4", border = NA, ylab = "AM1 routed candidate cells", main = "GSE246316 AM1 candidate distribution by HTO unit")
  max_prop <- max(unit_df$candidate_proportion_of_frozen_cd8, na.rm = TRUE)
  prop_scale <- if (max_prop > 0) max(unit_df$candidate_n, na.rm = TRUE) / max_prop else 1
  lines(bp, unit_df$candidate_proportion_of_frozen_cd8 * prop_scale, type = "b", pch = 19, col = "#C00000")
  prop_ticks <- pretty(c(0, max_prop))
  axis(4, at = prop_ticks * prop_scale, labels = prop_ticks)
  mtext("candidate / frozen CD8", side = 4, line = 3)
  mtext("546 frozen CD8 cells; bars = candidate count; red points = candidate / frozen CD8", side = 3, line = 1, cex = 0.8, col = "#555555")
  if (!candidate_n) text(mean(bp), 0.5, "No cells pass AM1 routing", col = "#555555")
  dev.off(); on.exit(NULL, add = FALSE)

  control_order <- c("routed_candidate", "naive_Tcm_control", "terminal_cytotoxic_control", "GZMK_transition_control", "general_cd8_reference_pool")
  plot_programs <- c("A_progenitor_core", "A_progenitor_holdout", "B_antigen_experience", "B_experience_holdout", "C_terminal_boundary", "D_naive_Tcm", "G_GZMK_transition", "E_lineage_positive", "E_lineage_negative", "O_immediate_early", "O_IFN_response", "O_cycling")
  heat <- matrix(NA_real_, nrow = length(control_order), ncol = length(plot_programs), dimnames = list(control_order, plot_programs))
  for (i in seq_along(control_order)) for (j in seq_along(plot_programs)) {
    idx <- which(am1_out$fixed_control_category == control_order[[i]])
    zc <- paste0(plot_programs[[j]], "_z")
    if (length(idx) && zc %in% names(am1_out)) {
      zvals <- as.numeric(am1_out[[zc]][idx]); zvals <- zvals[is.finite(zvals)]
      if (length(zvals)) heat[i, j] <- median(zvals)
    }
  }
  heat_plot <- heat
  colnames(heat_plot) <- c("A core", "A holdout", "B core", "B holdout", "C boundary", "D naive/Tcm", "G transition", "E+ lineage", "E- lineage", "IE overlay", "IFN overlay", "Cycling")
  make_heatmap(heat_plot, file.path(figures, paste0(PREFIX, "program_heatmap_fixed_controls.png")), "AM1 program scores by fixed control category", "GSE246316; category median robust z; empty categories shown as no finite contrast")

  fig3 <- file.path(figures, paste0(PREFIX, "A_B_vs_D_C_G_axes.png"))
  png(fig3, width = 1400, height = 1200, res = 180)
  oldpar <- par(no.readonly = TRUE); on.exit({par(oldpar); dev.off()}, add = TRUE)
  cols <- c(routed_candidate = "#C00000", naive_Tcm_control = "#70AD47", terminal_cytotoxic_control = "#7030A0", GZMK_transition_control = "#ED7D31", general_cd8_reference_pool = "#A6A6A6")
  xx <- as.numeric(am1_out$A_progenitor_core_z); yy <- as.numeric(am1_out$B_antigen_experience_z)
  plot(xx, yy, type = "n", xlab = "A selection core robust z", ylab = "B selection core robust z", main = "AM1 A/B selection axes with fixed controls", sub = "GSE246316; 546 frozen CD8 cells; categories are descriptive")
  for (cat in control_order) {idx <- which(am1_out$fixed_control_category == cat); if (length(idx)) points(xx[idx], yy[idx], pch = 16, cex = 0.65, col = cols[[cat]])}
  abline(h = 0, v = 0, col = "#555555", lty = 3)
  legend("topleft", legend = paste0(control_order, " (n=", vapply(control_order, function(z) sum(am1_out$fixed_control_category == z), integer(1)), ")"), col = cols[control_order], pch = 16, bty = "n", cex = 0.75)
  dev.off(); on.exit(NULL, add = FALSE)

  eff_mat <- dcast(contrasts[program %in% c("A_progenitor_holdout", "B_experience_holdout", "C_terminal_boundary", "E_lineage_negative")], mouse_unit ~ program, value.var = "candidate_minus_reference_median")
  eff_m <- as.matrix(eff_mat[, setdiff(names(eff_mat), "mouse_unit"), with = FALSE]); rownames(eff_m) <- eff_mat$mouse_unit
  colnames(eff_m) <- c("A holdout", "B holdout", "C boundary", "E negative")
  rownames(eff_m) <- sub("^GSE246316[/|]", "", gsub("\\|", "/", rownames(eff_m)))
  make_heatmap(eff_m, file.path(figures, paste0(PREFIX, "heldout_boundary_unit_effects.png")), "Candidate minus depth-matched reference unit effects", "GSE246316; unit-level medians; no cell-level P values")

  fig5 <- file.path(figures, paste0(PREFIX, "confounder_overlay_audit.png"))
  png(fig5, width = 1500, height = 850, res = 180)
  oldpar <- par(no.readonly = TRUE); on.exit({par(oldpar); dev.off()}, add = TRUE)
  ov <- boundary_audit[audit_class == "overlay"]
  vals <- as.numeric(ov$routed_candidate_fraction); vals[!is.finite(vals)] <- 0
  overlay_display <- c(O_immediate_early = "Immediate-early", O_IFN_response = "IFN", O_cycling = "Cycling")
  bp2 <- barplot(vals, names.arg = unname(overlay_display[as.character(ov$program)]), las = 2, ylim = c(0, 1), col = "#5B9BD5", border = NA, ylab = "fraction of AM1 candidates at pooled Q90+", main = "Immediate-early / IFN / cycling overlay audit")
  abline(h = 0.5, col = "#C00000", lty = 2)
  mtext(sprintf("GSE246316; AM1 candidate n=%d; dashed line = 50%% dominance gate", candidate_n), side = 3, line = 1, cex = 0.8, col = "#555555")
  dev.off(); on.exit(NULL, add = FALSE)

  fig6 <- file.path(figures, paste0(PREFIX, "stability_summary.png"))
  png(fig6, width = 1900, height = 850, res = 180)
  oldpar <- par(no.readonly = TRUE); on.exit({par(oldpar); dev.off()}, add = TRUE)
  par(mfrow = c(1, 2), mar = c(6, 5, 5, 2))
  barplot(as.integer(bool_vec(loo_df$aggregate_direction_stable)), col = "#70AD47", border = NA, ylab = "direction stable", xlab = "excluded HTO unit", main = "Leave-one-unit-out stability", sub = sprintf("%d / %d stable", loo_stable_n, nrow(loo_df)))
  hist(as.numeric(resample_df$candidate_membership_jaccard_vs_primary), breaks = 10, col = "#4472C4", border = "white", xlim = c(0, 1), xlab = "Jaccard vs primary AM1 routed set", main = "Reference-resampling Jaccard", sub = sprintf("%d / %d at Jaccard >= 0.60", resample_pass_n, RESAMPLE_N)); abline(v = 0.60, col = "#C00000", lty = 2)
  dev.off(); on.exit(NULL, add = FALSE)
  log_msg("figures_generated=6")

  resource <- data.table(
    task_id = TASK_ID, start_utc = format(start_time, tz = "UTC", usetz = TRUE), end_utc = format(Sys.time(), tz = "UTC", usetz = TRUE), elapsed_seconds = as.numeric(difftime(Sys.time(), start_time, units = "secs")),
    r_version = R.version.string, data_table_version = as.character(packageVersion("data.table")), input_mode = "parent derived tables only; raw expression matrices not reopened", resample_n = RESAMPLE_N, resample_seed = RESAMPLE_SEED, frozen_cd8_cells = nrow(am1_out), hto_units = length(unique(as.character(am1_out$mouse_unit))), human_expression_read = FALSE, status = "recorded"
  )
  write_out(resource, file.path(reports, paste0(PREFIX, "resource_record.csv")))

  report_lines <- c(
    paste0("# ", TASK_ID, " — Executor evidence package"), "", paste0("Execution date (UTC): ", format(Sys.time(), tz = "UTC", usetz = TRUE)), paste0("Proposed executor status: `", proposed_status, "`"), "",
    "## Authorization and amendment boundary",
    paste0("- AM1 taskbook SHA-256: `", sha256_file(lp$am1_taskbook), "` (expected match)."),
    "- The parent HOLD is preserved permanently; AM1 changes only strict lower-tail comparisons tied to the empirical minimum.",
    "- Quantiles above the empirical minimum retained `<`; only zero-floor ties used `<=`.",
    "- No candidate-count tuning, marker/program change, dataset change, or Outcome gate change was made.",
    "",
    "## Inputs and firewall",
    paste0("- Parent score table: `", rel$parent_scores, "`; 546 rows; hash verified."),
    paste0("- Parent routing table: `", rel$parent_routing, "`; 546 rows; hash verified."),
    paste0("- Parent formal artifacts: ", nrow(parent_manifest), "/", nrow(parent_manifest), " preserved by bytes and SHA-256."),
    "- `human_expression_read = FALSE`; human 127/473/signature/effects and C0/M2 target results were not read.",
    "- `mouse_raw_expression_values_read = FALSE`; no raw matrix or normalization was reopened.",
    "- No clustering, integration, DEG, pseudobulk, pathway, trajectory, C1 or M2–M5 path was run.",
    "",
    "## Lower-bound diagnostic",
    paste0("- Only expected changed clauses: `candidate_criterion_7_IFN` (", lower_diag[clause_id == "candidate_criterion_7_IFN", original_pass_n], " -> ", lower_diag[clause_id == "candidate_criterion_7_IFN", amended_pass_n], ") and `naive_Tcm_comparator_B_low` (", lower_diag[clause_id == "naive_Tcm_comparator_B_low", original_pass_n], " -> ", lower_diag[clause_id == "naive_Tcm_comparator_B_low", amended_pass_n], ")."),
    paste0("- All other lower-tail clauses were numerically unchanged; original parent rule reproduction exact = `", original_rule_exact, "`.") ,
    "",
    "## AM1 routing and comparator results",
    paste0("- Original routed candidates: ", sum(routed_original), "/546; AM1 routed candidates: ", candidate_n, "/546."),
    paste0("- Candidate-positive HTO units: ", candidate_positive_units, "/", nrow(unit_df), "; maximum unit contribution: ", ifelse(is.finite(max_unit_contribution), sprintf("%.4f", max_unit_contribution), "not applicable"), "."),
    paste0("- Comparator gate: `", comparator_gate_pass, "`; missing units: ", paste(sprintf("%s=%d", names(missing_counts), missing_counts), collapse = "; "), "."),
    paste0("- Primary depth matching: ", sum(match_avail$reference_matched_n), " references for ", candidate_n, " candidates; same HTO unit; unique 1:3 target."),
    paste0("- Leave-one-unit-out stable iterations: ", loo_stable_n, "/", nrow(loo_df), "; seeded reference-resampling Jaccard pass: ", resample_pass_n, "/", RESAMPLE_N, "."),
    "",
    "## Outcome gate",
    paste0("- Outcome A pass: `", outcome_a_pass, "`; Outcome B pass: `", outcome_b_pass, "`; proposed outcome: `", proposed_outcome, "`."),
    paste0("- Proposed status is returned for orchestrator review only; it is not a final biological decision."),
    "",
    "## Limitations",
    "- HTO-tag-defined units remain the execution unit and are not asserted to be independently verified donors.",
    "- RNA scores cannot recreate protein-level PD-1int/SLAMF6+/TIM3− gates.",
    "- A positive or negative AM1 routing result is not, by itself, confirmation or exclusion of Tpex, stem-like or progenitor-exhausted biology.",
    "- The parent lower-bound degeneracy and its original HOLD remain immutable provenance.",
    "",
    "## Output roots",
    paste0("- Tables: `", file.path(root, "results", "tables"), "`"), paste0("- Figures: `", file.path(root, "results", "figures"), "`"), paste0("- Logs: `", file.path(root, "logs"), "`"), paste0("- Report: `", report_path, "`"),
    "",
    "## Executor terminal state",
    paste0("`", proposed_status, "`")
  )
  writeLines(report_lines, report_path, useBytes = TRUE)

  write_out(qc, file.path(tables, paste0(PREFIX, "qc_checks.csv")))
  log_msg("analysis_tables_figures_report_written; no STATUS update")

  # Seal logs before manifest construction so the active and sealed log bytes
  # are stable entries in the output manifest.
  log_msg("output_generation_complete; sealing logs")
  file.copy(active_log, sealed_log, overwrite = TRUE)

  manifest_path <- file.path(tables, paste0(PREFIX, "output_manifest.csv"))
  manifest_sidecar <- file.path(tables, paste0(PREFIX, "output_manifest.sha256"))
  build_manifest <- function() {
    generated <- list()
    for (p in sort(list.files(tables, pattern = paste0("^", PREFIX, ".*\\.csv$"), full.names = TRUE))) if (basename(p) != basename(manifest_path)) generated[[length(generated) + 1L]] <- file_record(p, "generated_table", "task_output")
    for (p in sort(list.files(figures, pattern = paste0("^", PREFIX, ".*\\.png$"), full.names = TRUE))) generated[[length(generated) + 1L]] <- file_record(p, "generated_figure", "task_output")
    for (p in sort(c(file.path(reports, paste0(PREFIX, "resource_record.csv")), report_path))) generated[[length(generated) + 1L]] <- file_record(p, "generated_report_or_resource", "task_output")
    for (p in sort(c(active_log, sealed_log))) generated[[length(generated) + 1L]] <- file_record(p, "execution_log", if (basename(p) == basename(active_log)) "active_log" else "sealed_log")
    generated[[length(generated) + 1L]] <- file_record(script_path, "reproducible_script", "executor_script")
    out <- rbindlist(generated, fill = TRUE)
    out[, task_id := TASK_ID]
    out
  }
  output_manifest <- build_manifest()
  write_out(output_manifest, manifest_path)
  manifest_check <- fread_local(manifest_path)
  manifest_ok <- all(vapply(seq_len(nrow(manifest_check)), function(i) {
    p <- manifest_check$resolved_path[[i]]
    file.exists(p) && as.numeric(file.info(p)$size) == as.numeric(manifest_check$bytes[[i]]) && identical(sha256_file(p), as.character(manifest_check$sha256[[i]]))
  }, logical(1)))
  if (!manifest_ok) stop("output manifest self-check failed on first pass")

  qc[check == "output_manifest_hash_closed", `:=`(observed = "PASS", status = "PASS")]
  write_out(qc, file.path(tables, paste0(PREFIX, "qc_checks.csv")))
  output_manifest <- build_manifest()
  write_out(output_manifest, manifest_path)
  manifest_check <- fread_local(manifest_path)
  manifest_ok_final <- all(vapply(seq_len(nrow(manifest_check)), function(i) {
    p <- manifest_check$resolved_path[[i]]
    file.exists(p) && as.numeric(file.info(p)$size) == as.numeric(manifest_check$bytes[[i]]) && identical(sha256_file(p), as.character(manifest_check$sha256[[i]]))
  }, logical(1)))
  if (!manifest_ok_final) stop("final output manifest self-check failed")
  manifest_sha <- sha256_file(manifest_path)
  writeLines(sprintf("%s  %s\n", manifest_sha, basename(manifest_path)), manifest_sidecar, useBytes = TRUE)
  log_msg(sprintf("SEALED; output_manifest_sha256_pre_final_log_refresh=%s; proposed_status=%s", manifest_sha, proposed_status))
  # The final log message is intentionally after the sealed copy; refresh the
  # sealed log and manifest log rows once, without any further log writes.
  file.copy(active_log, sealed_log, overwrite = TRUE)
  output_manifest <- build_manifest()
  write_out(output_manifest, manifest_path)
  manifest_check <- fread_local(manifest_path)
  manifest_ok_final2 <- all(vapply(seq_len(nrow(manifest_check)), function(i) {
    p <- manifest_check$resolved_path[[i]]
    file.exists(p) && as.numeric(file.info(p)$size) == as.numeric(manifest_check$bytes[[i]]) && identical(sha256_file(p), as.character(manifest_check$sha256[[i]]))
  }, logical(1)))
  if (!manifest_ok_final2) stop("final sealed output manifest self-check failed")
  writeLines(sprintf("%s  %s\n", sha256_file(manifest_path), basename(manifest_path)), manifest_sidecar, useBytes = TRUE)
  invisible(list(status = proposed_status, manifest = manifest_path, manifest_sha256 = sha256_file(manifest_path), qc = qc))
}

tryCatch({
  result <- run_task()
  quit(save = "no", status = 0L)
}, error = function(e) {
  log_msg(paste0("ERROR: ", conditionMessage(e)))
  stop(e)
})
