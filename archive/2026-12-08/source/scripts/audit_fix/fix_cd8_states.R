source("config/paths.R")
suppressMessages(library(Seurat))
cd8 <- readRDS(paths$obj(paths$GSE314596_CD8))
DefaultAssay(cd8) <- "RNA"

cat("cd8_state before:\n")
print(table(cd8$cd8_state))

# Fix per review:
#  cl9 (691)  -> Stem_like_CD8_candidate  (strong stem-like)
#  cl1 (1434) -> Memory_transition_CD8_candidate (GZMK 66.4/NKG7 61.9/PRF1 31.7)
#  cl6 (911)  -> withdraw "Proliferating_cytotoxic" (MKI67 0.22%, TOP2A 1.10%) -> Effector_CD8_high_cytotoxic
st <- as.character(cd8$cd8_state)
st[cd8$seurat_clusters == "9"]  <- "Stem_like_CD8_candidate"
st[cd8$seurat_clusters == "1"]  <- "Memory_transition_CD8_candidate"
st[cd8$seurat_clusters == "6"]  <- "Effector_CD8_high_cytotoxic"
cd8$cd8_state <- factor(st, levels = c(
  "Stem_like_CD8_candidate", "Memory_transition_CD8_candidate",
  "Effector_CD8", "Effector_CD8_high_cytotoxic", "Terminal_Temra_like"))

cat("\ncd8_state after:\n")
print(table(cd8$cd8_state))

# marker verification per state
data <- GetAssayData(cd8, assay="RNA", layer="data")
markers <- c("TCF7","LEF1","CCR7","SELL","IL7R","BCL2","CD27","CD28",
             "GZMK","GZMH","GZMB","PRF1","NKG7","GNLY","KLRG1","CX3CR1","MKI67","TOP2A")
present <- intersect(markers, rownames(cd8))
cat("\nstate x marker %positive:\n")
res <- do.call(rbind, lapply(levels(cd8$cd8_state), function(s) {
  cells <- WhichCells(cd8, idents = NULL)
  cells <- colnames(cd8)[cd8$cd8_state == s]
  n <- length(cells)
  v <- sapply(present, function(g) round(100*mean(data[g, cells] > 0), 1))
  data.frame(state = s, n = n, t(v), check.names=FALSE)
}))
print(res, digits=3)
write.csv(res, paths$tab("GSE314596_cd8_state_markers_v2.csv"), row.names=FALSE)

# state x HF / sample
write.csv(as.data.frame.matrix(table(cd8$cd8_state, cd8$HF)), paths$tab("GSE314596_cd8_state_x_HF_v2.csv"))
write.csv(as.data.frame.matrix(table(cd8$cd8_state, cd8$sampleID)), paths$tab("GSE314596_cd8_state_x_sample_v2.csv"))

saveRDS(cd8, paths$obj(paths$GSE314596_CD8))
cat("\nSAVED (states split)\n")
cat("STATE_FIX_DONE\n")
