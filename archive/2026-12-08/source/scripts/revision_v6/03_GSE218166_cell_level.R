# GSE218166: cell-level rescue, not fine subtypes.
# Read only coronary_Tcell GSE218166 T object. Write only revision_v6.

source("/home/data/t130627/coronary_Tcell/revision_v6/scripts/00_lib.R")

base <- "/home/data/t130627/coronary_Tcell"
in_path <- file.path(base, "GSE218166_TCells_annotated.rds")
clean_path <- file.path(base, "revision_v4", "objects", "GSE218166_TCells_clean_singlets.rds")
out_tab <- file.path(base, "revision_v6", "results", "tables")
dir.create(out_tab, recursive = TRUE, showWarnings = FALSE)

obj <- readRDS(in_path)
obj <- join_rna(obj)
data <- GetAssayData(obj, assay = "RNA", layer = "data")
pos <- function(g) {
  if (!g %in% rownames(data)) return(rep(FALSE, ncol(data)))
  as.numeric(data[g, ] > 0)
}
cd3e <- pos("CD3E"); cd3d <- pos("CD3D")
cd8a <- pos("CD8A"); cd8b <- pos("CD8B"); cd4 <- pos("CD4")
hbb <- pos("HBB"); ms4a1 <- pos("MS4A1"); cd79a <- pos("CD79A")
foxp3 <- pos("FOXP3"); gzmk <- pos("GZMK"); fgf <- pos("FGFBP2")

cd8_any <- (cd8a + cd8b) > 0
lineage <- rep("mixed_T", ncol(obj))
subtype <- rep("mixed_conventional_T", ncol(obj))
state <- rep("memory", ncol(obj))
qc <- rep("rbc_ambient", ncol(obj))
conf <- rep("Low", ncol(obj))
status <- rep("RELABEL", ncol(obj))
include <- rep(TRUE, ncol(obj))

dbl <- cd8_any & cd4 > 0
rbc_heavy <- hbb > 0 & ms4a1 > 0
b_t <- ms4a1 > 0 & cd79a > 0 & cd3e > 0
low_t <- (cd3e + cd3d) == 0

in_clean <- if (file.exists(clean_path)) {
  cln <- readRDS(clean_path)
  colnames(obj) %in% colnames(cln)
} else {
  rep(TRUE, ncol(obj))
}

excl <- (dbl & (ms4a1 > 0 | cd79a > 0)) | b_t | low_t | !in_clean
status[excl] <- "EXCLUDE"
subtype[excl] <- ifelse(!in_clean[excl], "v4_doublet",
                        ifelse(b_t[excl], "B_T_doublet",
                               ifelse(dbl[excl], "CD4_CD8_doublet", "low_T_identity")))
lineage[excl] <- "unresolved"
include[excl] <- FALSE
qc[excl] <- ifelse(!in_clean[excl], "v4_doublet", "doublet_or_lowT")

cd8_lock <- cd8_any & cd4 == 0 & !excl & hbb == 0
cd4_lock <- cd4 > 0 & !cd8_any & !excl & hbb == 0
lineage[cd8_lock] <- "CD8_T"
subtype[cd8_lock] <- ifelse(gzmk[cd8_lock] > 0 & fgf[cd8_lock] == 0, "CD8_GZMK_em", "CD8_T")
state[cd8_lock] <- ifelse(gzmk[cd8_lock] > 0, "GZMK_em", "none")
conf[cd8_lock] <- "Low"
qc[cd8_lock] <- ifelse(hbb[cd8_lock] > 0, "HBB_leak", "plate_seq")
lineage[cd4_lock] <- "CD4_T"
subtype[cd4_lock] <- ifelse(foxp3[cd4_lock] > 0, "Treg_pending", "CD4_memory")
state[cd4_lock] <- "memory"
conf[cd4_lock] <- "Low"
qc[cd4_lock] <- ifelse(hbb[cd4_lock] > 0, "HBB_leak", "plate_seq")

tab <- data.frame(
  barcode = colnames(obj),
  dataset = "GSE218166",
  source_object = "GSE218166_cell_level",
  cluster = as.character(Idents(obj)),
  Individual = if ("Individual" %in% colnames(obj@meta.data)) as.character(obj$Individual) else NA,
  Level_nature2016 = if ("Level_nature2016" %in% colnames(obj@meta.data)) as.character(obj$Level_nature2016) else NA,
  final_major_lineage = lineage,
  final_subtype = subtype,
  final_state = state,
  qc_flag = qc,
  confidence = conf,
  annotation_status = status,
  keep_for_type_analysis = include & status != "EXCLUDE",
  include_in_conventional_T = include,
  in_v4_clean_singlets = in_clean,
  rna_CD8 = cd8_any,
  rna_CD4 = cd4 > 0,
  rna_HBB = hbb > 0,
  stringsAsFactors = FALSE
)
write_safe(tab, file.path(out_tab, "GSE218166_standalone_Tcell_annotation.csv"))
cd8 <- tab[tab$final_major_lineage == "CD8_T" &
             tab$keep_for_type_analysis &
             tab$confidence %in% c("High", "Moderate"), ]
write_safe(cd8, file.path(out_tab, "GSE218166_standalone_CD8_annotation.csv"))

summ <- as.data.frame(table(tab$final_subtype, tab$annotation_status), stringsAsFactors = FALSE)
names(summ) <- c("subtype", "status", "n")
write_safe(summ, file.path(out_tab, "GSE218166_standalone_subtype_counts.csv"))
nsum <- data.frame(
  dataset = "GSE218166",
  n_input = nrow(tab),
  n_EXCLUDE = sum(tab$annotation_status == "EXCLUDE"),
  n_kept = sum(tab$keep_for_type_analysis),
  n_CD4_lock = sum(tab$final_major_lineage == "CD4_T" & tab$keep_for_type_analysis),
  n_CD8_lock = sum(tab$final_major_lineage == "CD8_T" & tab$keep_for_type_analysis),
  n_mixed_kept = sum(tab$final_subtype == "mixed_conventional_T" & tab$keep_for_type_analysis),
  n_all_low = sum(tab$keep_for_type_analysis & tab$confidence == "Low")
)
write_safe(nsum, file.path(out_tab, "GSE218166_standalone_summary.csv"))
cat("GSE218166 subtypes\n")
print(table(tab$final_subtype, tab$keep_for_type_analysis))
cat("GSE218166_STANDALONE_DONE\n")
