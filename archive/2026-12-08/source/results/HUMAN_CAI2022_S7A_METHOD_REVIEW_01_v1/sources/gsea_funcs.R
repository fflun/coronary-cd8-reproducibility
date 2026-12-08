###
# Contains some utility functions for doing gene set enrichment analysis (GSEA).
###
# install.packages("msigdbr")
# BiocManager::install("fgsea")
library(msigdbr)
library(fgsea)


# Gets the log2 fold changes in the target conditions compared to the base condition.
getFoldChangesForGSEA <- function(de_results, baseCondition, targetConditions) {
  gsea_stats <- list()
  for(targetCondition in targetConditions) {
    key <- paste(targetCondition, "-", baseCondition)
    if (key %in% names(de_results)) {
      #cat("Using", key, "unchanged.\n")
      gsea_stats[[targetCondition]] <- de_results[[key]] %>% { setNames(.$log2_fc, rownames(.)) }
    } else {
      # The pair wasn't found. Try to find the reverse pair and invert the fold change.
      key <- paste(baseCondition, "-", targetCondition)
      if (key %in% names(de_results)) {
        #cat("Using", key, "inverted.\n")
        de <- de_results[[key]] %>% { setNames(.$log2_fc, rownames(.)) }
        de <- -(de)
        gsea_stats[[targetCondition]] <- de
      } else {
        stop("Pair ", pairs[i,], " not found in de_results.")
      }
    }
  }
  return(gsea_stats)
}

# Run GSEA using the fgsea package
runGSEA <- function(stats, gene_sets, gene_metadata, convert_to_entrez) {
  if (is(gene_metadata, "SingleCellExperiment")) gene_metadata <- rowData(gene_metadata)
  if (convert_to_entrez) {
    entrez_ids <- gene_metadata[names(stats), 'entrezgene_id']
    stats <- stats[!is.na(entrez_ids)]
    entrez_id_map <- names(stats)
    names(stats) <- entrez_ids[!is.na(entrez_ids)]
    names(entrez_id_map) <- names(stats)
  }
  stats <- stats[!duplicated(names(stats))]
  gsea_results <- fgsea(pathways=gene_sets, stats=stats, nperm=10000)
  if (convert_to_entrez) {
    gsea_results$leadingEdge %>% 
      lapply(function(x) unname(entrez_id_map[x])) ->
      gsea_results$leadingEdge
  }
  return(gsea_results)
}

# Extract the top gene sets from GSEA results for plotting
getTopGeneSets <- function(gsea_results_list, n, p_value_cutoff=0.05) {
  gsea_results_list <- lapply(gsea_results_list, as.data.frame)
  gene_set_names <- gsea_results_list[[1]][,"pathway"]
  fdrs <- lapply(gsea_results_list, function(x) x[match(gene_set_names, x$pathway), "padj"]) %>% 
  { do.call(cbind.data.frame, .) }
  nes <- lapply(gsea_results_list, function(x) x[match(gene_set_names, x$pathway), "NES"]) %>% 
  { do.call(cbind.data.frame, .) }
  sig_gene_sets <- rowMins(fdrs %>% as.matrix(), na.rm=T) < p_value_cutoff
  nes[sig_gene_sets,] %>%
    mutate(maxNES=rowMaxs(as.matrix(.), na.rm=T)) %>%
    mutate(pathway=gene_set_names[sig_gene_sets]) %>%
    top_n(n, maxNES) %>%
    select(-maxNES) %>%
    gather(key="condition", value="NES", -pathway)
}

