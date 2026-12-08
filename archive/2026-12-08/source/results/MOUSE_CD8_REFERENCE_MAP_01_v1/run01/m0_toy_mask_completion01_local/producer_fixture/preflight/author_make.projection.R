function (query, ref = NULL, filter.cells = TRUE, query.assay = NULL, 
    direct.projection = FALSE, STACAS.anchor.coverage = 0.7, 
    STACAS.correction.scale = 100, STACAS.k.anchor = 5, STACAS.k.weight = "max", 
    skip.normalize = FALSE, fast.umap.predict = FALSE, ortholog_table = NULL, 
    scGate_model = NULL, ncores = 1, progressbar = TRUE) 
{
    if (is.null(query)) {
        return(NULL)
    }
    if (is.null(ref)) {
        ref <- load.reference.map()
    }
    assays <- Assays(ref)
    varfeat <- VariableFeatures(ref)
    for (a in assays) {
        ref <- convert_to_v3(ref, assay = a, layer = "data")
    }
    VariableFeatures(ref) <- varfeat
    projected.list <- list()
    if (is.null(ortholog_table)) {
        data(Hs2Mm.convert.table)
        ortholog_table <- Hs2Mm.convert.table
    }
    if (!is.list(query)) {
        query.list <- list(query = query)
    }
    else {
        query.list <- query
        if (is.null(names(query.list))) {
            names(query.list) <- paste0("query", c(1:length(query.list)))
        }
    }
    rm(query)
    ncores <- min(ncores, length(query.list))
    param <- set_parall(ncores, progressbar = progressbar)
    projected.list <- BiocParallel::bplapply(X = 1:length(query.list), 
        BPPARAM = param, FUN = function(i) {
            projection.helper(query = query.list[[i]], ref = ref, 
                filter.cells = filter.cells, query.assay = query.assay, 
                direct.projection = direct.projection, fast.umap.predict = fast.umap.predict, 
                STACAS.k.anchor = STACAS.k.anchor, STACAS.k.weight = STACAS.k.weight, 
                STACAS.anchor.coverage = STACAS.anchor.coverage, 
                STACAS.correction.scale = STACAS.correction.scale, 
                remove.thr = 0, alpha = 0.5, ncores = ncores, 
                ortholog_table = ortholog_table, skip.normalize = skip.normalize, 
                id = names(query.list)[i], scGate_model = scGate_model)
        })
    names(projected.list) <- names(query.list)
    if (length(projected.list) == 1) 
        projected.list <- projected.list[[1]]
    return(projected.list)
}
