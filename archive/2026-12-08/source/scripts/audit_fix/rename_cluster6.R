source("config/paths.R")
suppressMessages(library(Seurat))
cd8 <- readRDS(paths$obj(paths$GSE314596_CD8))

cat("cd8_state before:\n")
print(table(cd8$cd8_state))

st <- as.character(cd8$cd8_state)
st[cd8$seurat_clusters == "6"] <- "Effector_CD8_cluster6"
cd8$cd8_state <- factor(st, levels = c(
  "Stem_like_CD8_candidate", "Memory_transition_CD8_candidate",
  "Effector_CD8", "Effector_CD8_cluster6", "Terminal_Temra_like"))

cat("\ncd8_state after:\n")
print(table(cd8$cd8_state))
cat("NA:", sum(is.na(cd8$cd8_state)), "\n")

# cluster-state mapping check
tab <- table(cd8$seurat_clusters, cd8$cd8_state)
write.csv(as.data.frame.matrix(tab), paths$tab("GSE314596_cd8_cluster_x_state_v2.csv"))

saveRDS(cd8, paths$obj(paths$GSE314596_CD8))
cat("\nSAVED (cluster6 relabeled)\n")
cat("RENAME_DONE\n")
