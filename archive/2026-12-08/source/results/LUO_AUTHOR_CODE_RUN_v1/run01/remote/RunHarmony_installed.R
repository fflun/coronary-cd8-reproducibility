function (object, group.by.vars, reduction.use = "pca", dims.use = NULL, 
    reduction.save = "harmony", project.dim = TRUE, ...) 
{
    if (!requireNamespace("Seurat", quietly = TRUE)) {
        stop("Running Harmony on a Seurat object requires Seurat")
    }
    if (!reduction.use %in% Seurat::Reductions(object = object)) {
        stop(paste(reduction.use, "cell embeddings not found in Seurat object.", 
            "For a Seurat preprocessing walkthrough, please refer to the vignette"))
    }
    embedding <- Seurat::Embeddings(object, reduction = reduction.use)
    if (is.null(dims.use)) {
        dims.use <- seq_len(ncol(embedding))
    }
    dims_avail <- seq_len(ncol(embedding))
    if (!all(dims.use %in% dims_avail)) {
        stop("trying to use more dimensions than computed. Rerun dimension reduction\n         with more dimensions or run Harmony with fewer dimensions")
    }
    if (length(dims.use) == 1) {
        stop("only specified one dimension in dims.use")
    }
    metavars_df <- Seurat::FetchData(object, group.by.vars, cells = Seurat::Cells(x = object[[reduction.use]]))
    harmonyEmbed <- RunHarmony(data_mat = embedding[, dims.use], 
        meta_data = metavars_df, vars_use = group.by.vars, return_object = FALSE, 
        ...)
    reduction.key <- Seurat::Key(reduction.save, quiet = TRUE)
    rownames(harmonyEmbed) <- rownames(embedding)
    colnames(harmonyEmbed) <- paste0(reduction.key, seq_len(ncol(harmonyEmbed)))
    object[[reduction.save]] <- Seurat::CreateDimReducObject(embeddings = harmonyEmbed, 
        stdev = as.numeric(apply(harmonyEmbed, 2, stats::sd)), 
        assay = Seurat::DefaultAssay(object = object[[reduction.use]]), 
        key = reduction.key)
    if (project.dim) {
        object <- Seurat::ProjectDim(object, reduction = reduction.save, 
            overwrite = TRUE, verbose = FALSE)
    }
    return(object)
}
<bytecode: 0x55a8aa5770f0>
<environment: namespace:harmony>
