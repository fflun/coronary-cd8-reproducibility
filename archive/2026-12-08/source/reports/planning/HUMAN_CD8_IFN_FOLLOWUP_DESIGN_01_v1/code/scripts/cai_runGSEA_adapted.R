# Cai et al. 2022, Zenodo 7309628, CC-BY-4.0; original runGSEA function.
# Only changed line: explicit namespace and project frozen arguments on fgsea call.
# Caller sets seed/order and validates unique symbols; conversion remains FALSE.
# See ../reference/ATTRIBUTION.md and ../../CODE_PROVENANCE.json.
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
  gsea_results <- fgsea::fgsea(pathways=gene_sets, stats=stats, nperm=10000, minSize=5, maxSize=500, scoreType='std', gseaParam=1, BPPARAM=BiocParallel::SerialParam())
  if (convert_to_entrez) {
    gsea_results$leadingEdge %>% 
      lapply(function(x) unname(entrez_id_map[x])) ->
      gsea_results$leadingEdge
  }
  return(gsea_results)
}
