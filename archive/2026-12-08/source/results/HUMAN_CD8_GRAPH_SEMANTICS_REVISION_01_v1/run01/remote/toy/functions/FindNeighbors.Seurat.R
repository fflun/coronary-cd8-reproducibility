function (object, reduction = "pca", dims = 1:10, assay = NULL, 
    features = NULL, k.param = 20, return.neighbor = FALSE, compute.SNN = !return.neighbor, 
    prune.SNN = 1/15, nn.method = "annoy", n.trees = 50, annoy.metric = "euclidean", 
    nn.eps = 0, verbose = TRUE, do.plot = FALSE, graph.name = NULL, 
    l2.norm = FALSE, cache.index = FALSE, ...) 
{
    CheckDots(...)
    if (!is.null(x = dims)) {
        assay <- DefaultAssay(object = object[[reduction]])
        data.use <- Embeddings(object = object[[reduction]])
        if (max(dims) > ncol(x = data.use)) {
            stop("More dimensions specified in dims than have been computed")
        }
        data.use <- data.use[, dims]
        neighbor.graphs <- FindNeighbors(object = data.use, k.param = k.param, 
            compute.SNN = compute.SNN, prune.SNN = prune.SNN, 
            nn.method = nn.method, n.trees = n.trees, annoy.metric = annoy.metric, 
            nn.eps = nn.eps, verbose = verbose, l2.norm = l2.norm, 
            return.neighbor = return.neighbor, cache.index = cache.index, 
            ...)
    }
    else {
        assay <- assay %||% DefaultAssay(object = object)
        neighbor.graphs <- FindNeighbors(object = object[[assay]], 
            features = features, k.param = k.param, compute.SNN = compute.SNN, 
            prune.SNN = prune.SNN, nn.method = nn.method, n.trees = n.trees, 
            annoy.metric = annoy.metric, nn.eps = nn.eps, verbose = verbose, 
            l2.norm = l2.norm, return.neighbor = return.neighbor, 
            cache.index = cache.index, ...)
    }
    if (length(x = neighbor.graphs) == 1) {
        if (length(x = neighbor.graphs) == 1 && !identical(names(neighbor.graphs), 
            "nn")) {
            neighbor.graphs <- list(nn = neighbor.graphs)
        }
    }
    graph.name <- graph.name %||% if (return.neighbor) {
        paste0(assay, ".", names(x = neighbor.graphs))
    }
    else {
        paste0(assay, "_", names(x = neighbor.graphs))
    }
    if (length(x = graph.name) == 1) {
        message("Only one graph name supplied, storing nearest-neighbor graph only")
    }
    for (ii in 1:length(x = graph.name)) {
        if (inherits(x = neighbor.graphs[[ii]], what = "Graph")) {
            DefaultAssay(object = neighbor.graphs[[ii]]) <- assay
        }
        object[[graph.name[[ii]]]] <- neighbor.graphs[[ii]]
    }
    if (do.plot) {
        if (!"tsne" %in% names(x = object@reductions)) {
            warning("Please compute a tSNE for SNN visualization. See RunTSNE().")
        }
        else {
            if (nrow(x = Embeddings(object = object[["tsne"]])) != 
                ncol(x = object)) {
                warning("Please compute a tSNE for SNN visualization. See RunTSNE().")
            }
            else {
                net <- graph.adjacency(adjmatrix = as.matrix(x = neighbor.graphs[[2]]), 
                  mode = "undirected", weighted = TRUE, diag = FALSE)
                plot.igraph(x = net, layout = as.matrix(x = Embeddings(object = object[["tsne"]])), 
                  edge.width = E(graph = net)$weight, vertex.label = NA, 
                  vertex.size = 0)
            }
        }
    }
    object <- LogSeuratCommand(object = object)
    return(object)
}
<bytecode: 0x58d651826ed8>
<environment: namespace:Seurat>
