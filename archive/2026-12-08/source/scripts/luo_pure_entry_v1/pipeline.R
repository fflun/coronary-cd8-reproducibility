args <- commandArgs(TRUE)
phase <- args[1]
setwd(args[2])
options(warn = 1, mc.cores = 1)
.libPaths(c(
  "/home/data/t130627/coronary_Tcell/atlas/results/LUO_UPSTREAM_RECOMPUTE_v1/run01/task_library",
  "/home/data/t130627/R_libs",
  .libPaths()
))
suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
  library(Matrix)
  library(jsonlite)
  library(data.table)
  library(digest)
  library(reticulate)
})
future::plan("sequential")
setDTthreads(4)
cfg <- fromJSON("config.json", simplifyVector = TRUE)
seed <- as.integer(cfg$seed)

for (e in parse("h30_pipeline_source.R")) {
  if (is.call(e) && identical(e[[1]], as.name("<-")) && is.symbol(e[[2]]) &&
      as.character(e[[2]]) %in% c("check", "step", "fit_upstream", "fit_umap")) {
    eval(e, .GlobalEnv)
  }
}

check(as.character(packageVersion("Seurat")) == "5.6.0", "same_Seurat")
check(as.character(packageVersion("harmony")) == "2.0.5", "same_Harmony")
use_python(Sys.getenv("RETICULATE_PYTHON"), required = TRUE)
py_run_string("import umap, numpy, scipy, sklearn, numba, importlib.metadata as md\nassert md.version('umap-learn')=='0.5.12'\nassert numba.get_num_threads()==1")

json_out <- function(x, p) write_json(x, p, auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null")
gz_out <- function(x, p) {
  con <- gzfile(p, "wt")
  on.exit(close(con))
  write.csv(x, con, row.names = FALSE, na = "NA")
}
ct <- function(o) GetAssayData(o, assay = "RNA", layer = "counts")
dat <- function(o) GetAssayData(o, assay = "RNA", layer = "data")

hashes <- function() {
  files <- c(
    "pipeline.R", "config.json", "h30_pipeline_source.R",
    "selected_features.csv", "LUO_CD8AB_members.csv",
    "LUO_CD8A_members.csv", "reference_10gene_counts.csv.gz"
  )
  as.list(vapply(files, function(p) digest(file = p, algo = "sha256"), character(1)))
}

score_luo_sets <- function(o, sets_list) {
  dmat <- dat(o)
  out_df <- data.frame(barcode = colnames(o), stringsAsFactors = FALSE)
  valid_sets <- list()
  for (nm in names(sets_list)) {
    gs <- intersect(sets_list[[nm]], rownames(o))
    check(length(gs) >= 1L, paste0("geneset_nonempty_", nm))
    valid_sets[[nm]] <- gs
    out_df[[paste0(nm, "_meanLog")]] <- as.numeric(Matrix::colMeans(dmat[gs, , drop = FALSE]))
  }
  set.seed(seed)
  ctrl_n <- if (nrow(o) >= 5000L) 100L else 30L
  o_mod <- AddModuleScore(o, features = valid_sets, name = "LUOMOD_", ctrl = ctrl_n, seed = seed, assay = "RNA")
  for (i in seq_along(valid_sets)) {
    nm <- names(valid_sets)[i]
    out_df[[paste0(nm, "_SeuratMod")]] <- as.numeric(o_mod@meta.data[[paste0("LUOMOD_", i)]])
  }
  ucell_info <- list(used = FALSE, version = "not_installed")
  if (requireNamespace("UCell", quietly = TRUE)) {
    u_ver <- as.character(packageVersion("UCell"))
    u_try <- tryCatch({
      UCell::AddModuleScore_UCell(o, features = valid_sets, assay = "RNA", name = "_UCell", ncores = 1L)
    }, error = function(e) NULL)
    if (!is.null(u_try)) {
      for (nm in names(valid_sets)) {
        col_u <- paste0(nm, "_UCell")
        if (col_u %in% colnames(u_try@meta.data)) {
          out_df[[col_u]] <- as.numeric(u_try@meta.data[[col_u]])
        }
      }
      ucell_info <- list(used = TRUE, version = u_ver)
    } else {
      ucell_info <- list(used = FALSE, version = u_ver, note = "Assay5_incompatible_fallback_to_meanLog_and_SeuratMod")
    }
  }
  list(scores = out_df, ucell = ucell_info)
}

aggregate_panel <- function(m, md, groups, prefix, logdata = NULL) {
  key <- paste(md$sample_batch, groups, sep = "::")
  lev <- unique(key)
  ix <- match(key, lev)
  design <- sparseMatrix(i = seq_along(ix), j = ix, x = 1, dims = c(length(ix), length(lev)))
  raw <- as.matrix(m %*% design)
  de <- as.matrix((m > 0) %*% design)
  unit <- paste0("U", seq_along(lev))
  colnames(raw) <- colnames(de) <- unit
  fwrite(
    data.frame(
      unit = unit,
      sample_batch = md$sample_batch[match(lev, key)],
      cluster = groups[match(lev, key)],
      cells = tabulate(ix, nbins = length(lev)),
      library_size = colSums(raw)
    ),
    paste0(prefix, "_units.csv")
  )
  gz_out(data.frame(gene = rownames(m), raw, check.names = FALSE), paste0(prefix, "_sum.csv.gz"))
  gz_out(data.frame(gene = rownames(m), de, check.names = FALSE), paste0(prefix, "_detected.csv.gz"))
  if (!is.null(logdata)) {
    av <- sweep(as.matrix(logdata %*% design), 2, tabulate(ix, nbins = length(lev)), "/")
    colnames(av) <- unit
    gz_out(data.frame(gene = rownames(logdata), av, check.names = FALSE), paste0(prefix, "_mean_log.csv.gz"))
  }
}

export_fit <- function(o, prefix, sets_list) {
  md <- o@meta.data
  sc <- score_luo_sets(o, sets_list)
  sc_df <- sc$scores
  check(identical(sc_df$barcode, colnames(o)), "score_barcode_alignment")
  umap_df <- cbind(
    data.frame(
      barcode = colnames(o),
      sample_batch = md$sample_batch,
      parent_H_cluster = md$parent_H_cluster,
      old_entry = md$old_entry,
      old_H30 = md$old_H30,
      in_old_12688 = md$in_old_12688,
      in_B5_829 = md$in_B5_829,
      in_B5_817 = md$in_B5_817,
      new_cluster = o$luo_cluster,
      Embeddings(o, "luo_umap"),
      check.names = FALSE
    ),
    sc_df[, setdiff(colnames(sc_df), "barcode"), drop = FALSE]
  )
  gz_out(umap_df, paste0(prefix, "_umap.csv.gz"))
  gz_out(data.frame(barcode = colnames(o), Embeddings(o, "luo_harmony")), paste0(prefix, "_luo_harmony.csv.gz"))
  fwrite(data.frame(gene = VariableFeatures(o)), paste0(prefix, "_hvg.csv"))
  panel <- intersect(cfg$panel, rownames(o))
  aggregate_panel(ct(o)[panel, , drop = FALSE], md, o$luo_cluster, paste0(prefix, "_panel"), dat(o)[panel, , drop = FALSE])

  step(paste0("FindAllMarkers_", prefix))
  Idents(o) <- o$luo_cluster
  set.seed(seed)
  de_mk <- FindAllMarkers(
    o, assay = "RNA", only.pos = TRUE,
    min.pct = 0.15, logfc.threshold = 0.25,
    max.cells.per.ident = 800, random.seed = seed, verbose = FALSE
  )
  gz_out(de_mk, paste0(prefix, "_cluster_DE_markers.csv.gz"))
  sc$ucell
}

if (phase == "preflight") {
  check(!file.exists("preflight.json"), "new_preflight")
  set.seed(seed)
  m <- Matrix(
    matrix(rpois(2500 * 300, 1.2), 2500, dimnames = list(paste0("SYNG", 1:2500), paste0("SYN_C", 1:300))),
    sparse = TRUE
  )
  for (i in 1:3) {
    m[((i - 1) * 70 + 1):(i * 70), ((i - 1) * 100 + 1):(i * 100)] <-
      m[((i - 1) * 70 + 1):(i * 70), ((i - 1) * 100 + 1):(i * 100)] + 6
  }
  md <- data.frame(
    sample_batch = rep(c("SYN_A", "SYN_B", "SYN_C"), 100),
    parent_H_cluster = rep("3", 300),
    old_entry = rep("KEEP", 300),
    old_H30 = rep("7", 300),
    in_old_12688 = rep(TRUE, 300),
    in_B5_829 = rep(FALSE, 300),
    in_B5_817 = rep(FALSE, 300),
    row.names = colnames(m)
  )
  o <- CreateSeuratObject(m, meta.data = md, min.cells = 0, min.features = 0)
  o <- fit_upstream(o)
  o <- fit_umap(o)
  check(identical(ct(o), m), "synthetic_counts_preserved")
  check(abs(dat(o)[1, 1] - log1p(m[1, 1] / sum(m[, 1]) * 10000)) < 1e-8, "lognormalize_arithmetic")
  cfg$panel <- rownames(o)[1:20]
  gz_out(data.frame(barcode = colnames(o)[1:5], SYNG1 = as.integer(m[1, 1:5])), "synthetic_ref.csv.gz")
  syn_ref <- read.csv(gzfile("synthetic_ref.csv.gz"), check.names = FALSE, stringsAsFactors = FALSE)
  check(nrow(syn_ref) == 5L && identical(syn_ref$barcode, colnames(o)[1:5]), "gzfile_read_csv_check")
  syn_sets <- list(
    Luo_Stemness = rownames(o)[1:4],
    Luo_Cytotoxicity = rownames(o)[71:76]
  )
  u_info <- export_fit(o, "synthetic", syn_sets)
  capture.output(sessionInfo(), file = "preflight_sessionInfo.txt")
  json_out(
    list(
      status = "PREFLIGHT_PASS",
      real_data_read = FALSE,
      ucell_info = u_info,
      hashes = hashes()
    ),
    "preflight.json"
  )
  quit(status = 0)
}

pr <- fromJSON("preflight.json", simplifyVector = FALSE)
check(pr$status == "PREFLIGHT_PASS" && identical(pr$hashes, hashes()), "same_preflight_configuration")

if (phase == "extract") {
  check(!file.exists("extract_started.json"), "no_duplicate_extraction")
  src_before <- digest(file = cfg$source, algo = "sha256")
  check(src_before == cfg$source_sha, "frozen_source_RDS_hash")
  json_out(list(time = as.character(Sys.time()), source_sha = src_before), "extract_started.json")

  genes <- fread("selected_features.csv")$gene
  check(length(genes) == 14275L && !anyDuplicated(genes), "frozen_14275_genes")
  ab_md <- as.data.frame(fread("LUO_CD8AB_members.csv"))
  a_md <- as.data.frame(fread("LUO_CD8A_members.csv"))
  rownames(ab_md) <- ab_md$barcode
  rownames(a_md) <- a_md$barcode
  check(nrow(ab_md) == 16657L && nrow(a_md) == 15583L && all(a_md$barcode %in% ab_md$barcode), "frozen_member_counts")

  step("Read_GSE314596_slim_once")
  src <- readRDS(cfg$source)
  check(all(genes %in% rownames(src)), "all_14275_genes_in_source")
  check(all(ab_md$raw_id %in% colnames(src)) && !anyDuplicated(ab_md$raw_id), "exact_source_barcodes")
  check(all(as.character(src@meta.data[ab_md$raw_id, "sample_batch"]) == ab_md$sample_batch), "exact_sample_batches")

  m_ab <- ct(src)[genes, ab_md$raw_id, drop = FALSE]
  colnames(m_ab) <- ab_md$barcode
  rm(src)
  gc()

  check(inherits(m_ab, "sparseMatrix") && all(m_ab@x >= 0 & m_ab@x == floor(m_ab@x)), "integer_sparse_counts")
  check(all(Matrix::colSums(m_ab) > 0), "nonempty_cells")

  # Verify 10 reference genes across all 16,657 cells against parent55719
  ref <- read.csv(gzfile("reference_10gene_counts.csv.gz"), check.names = FALSE, stringsAsFactors = FALSE)
  check(identical(ref$barcode, ab_md$barcode), "ref_barcode_order")
  ref_genes <- setdiff(colnames(ref), "barcode")
  ref_mat <- t(as.matrix(ref[, ref_genes, drop = FALSE]))
  check(Matrix::nnzero(m_ab[ref_genes, , drop = FALSE] - ref_mat) == 0L, "exact_10gene_16657cell_match")

  # Verify Luo entry rules directly on extracted matrix
  check(all((m_ab["CD8A", ] + m_ab["CD8B", ]) > 0) && all(m_ab["CD4", ] == 0), "LUO_CD8AB_matrix_gate_verified")
  m_a <- m_ab[, a_md$barcode, drop = FALSE]
  check(all(m_a["CD8A", ] > 0) && all(m_a["CD4", ] == 0), "LUO_CD8A_matrix_gate_verified")

  # Export 110-gene panel raw integer counts + library size for all 16,657 cells
  pp <- intersect(cfg$panel, genes)
  gz_out(
    data.frame(
      barcode = colnames(m_ab),
      library_size_14275 = as.numeric(Matrix::colSums(m_ab)),
      nFeature_14275 = as.numeric(Matrix::colSums(m_ab > 0)),
      t(as.matrix(m_ab[pp, , drop = FALSE])),
      check.names = FALSE
    ),
    "LUO_CD8AB_panel_counts.csv.gz"
  )

  # Compute normalized SHA on shared 15,583 cells for cross-arm invariance verification
  b_tmp <- NormalizeData(CreateSeuratObject(m_a, min.cells = 0, min.features = 0), verbose = FALSE)
  shared_norm_sha <- digest(dat(b_tmp), algo = "sha256")
  rm(b_tmp)
  gc()

  saveRDS(list(counts = m_ab, metadata = ab_md, shared_a_barcodes = a_md$barcode, shared_norm_sha = shared_norm_sha), "LUO_CD8AB_input.rds")
  saveRDS(list(counts = m_a, metadata = a_md, shared_a_barcodes = a_md$barcode, shared_norm_sha = shared_norm_sha), "LUO_CD8A_input.rds")

  src_after <- digest(file = cfg$source, algo = "sha256")
  check(identical(src_before, src_after), "source_RDS_unchanged_after_extract")
  json_out(
    list(
      status = "EXTRACT_COMPLETE",
      LUO_CD8AB = ncol(m_ab),
      LUO_CD8A = ncol(m_a),
      genes = nrow(m_ab),
      panel_exported = length(pp),
      ref_values_checked = nrow(ab_md) * length(ref_genes),
      source_sha_before_after = src_after,
      shared_norm_sha = shared_norm_sha
    ),
    "extract_done.json"
  )
  quit(status = 0)
}

check(phase %in% c("LUO_CD8AB", "LUO_CD8A"), "known_arm")
check(file.exists("extract_done.json"), "extracted_inputs")
check(!file.exists(paste0(phase, "_started.json")), "no_duplicate_fit")
json_out(list(time = as.character(Sys.time())), paste0(phase, "_started.json"))

inp_file <- paste0(phase, "_input.rds")
inp_sha <- digest(file = inp_file, algo = "sha256")
x <- readRDS(inp_file)
counts_sha <- digest(x$counts, algo = "sha256")
shared_bcs <- x$shared_a_barcodes
expected_norm <- x$shared_norm_sha

o <- CreateSeuratObject(x$counts, meta.data = x$metadata, min.cells = 0, min.features = 0)
rm(x)
gc()
o <- fit_upstream(o)
o <- fit_umap(o)

check(digest(dat(o)[, shared_bcs, drop = FALSE], algo = "sha256") == expected_norm, "shared_15583_normalized_data_invariant")
check(digest(ct(o), algo = "sha256") == counts_sha, "counts_preserved_after_fit")
check(identical(rownames(o), fread("selected_features.csv")$gene), "all_14275_rows_preserved")

sets_list <- fromJSON("config.json", simplifyVector = FALSE)$luo_table210_gene_sets
sets_list <- lapply(sets_list, unlist)
u_info <- export_fit(o, phase, sets_list)

saveRDS(o, paste0(phase, "_result.rds"))
capture.output(sessionInfo(), file = paste0(phase, "_sessionInfo.txt"))
check(digest(file = inp_file, algo = "sha256") == inp_sha, "input_rds_unchanged")

json_out(
  list(
    status = "FIT_COMPLETE",
    arm = phase,
    cells = ncol(o),
    genes = nrow(o),
    clusters = length(unique(o$luo_cluster)),
    counts_sha = counts_sha,
    object_sha = digest(file = paste0(phase, "_result.rds"), algo = "sha256"),
    shared_normalized_sha = expected_norm,
    ucell_info = u_info
  ),
  paste0(phase, "_done.json")
)
