function (object, assay = NULL, normalization.method = "LogNormalize", 
    scale.factor = 10000, margin = 1, verbose = TRUE, ...) 
{
    assay <- assay %||% DefaultAssay(object = object)
    if (!(assay %in% Assays(object = object))) {
        stop("Assay ", assay, " not found in object")
    }
    slot(object, "assays")[[assay]] <- NormalizeData(object = slot(object, 
        "assays")[[assay]], normalization.method = normalization.method, 
        scale.factor = scale.factor, verbose = verbose, margin = margin, 
        ...)
    object <- LogSeuratCommand(object = object)
    return(object)
}
<bytecode: 0x55a8aa49a980>
<environment: namespace:Seurat>
function (object, reduction = "pca", dims = 1:10, assay = NULL, 
    features = NULL, k.param = 20, return.neighbor = FALSE, compute.SNN = !return.neighbor, 
    prune.SNN = 1/15, nn.method = "annoy", n.trees = 50, annoy.metric = "euclidean", 
    nn.eps = 0, verbose = TRUE, do.plot = FALSE, graph.name = NULL, 
    l2.norm = FALSE, cache.index = FALSE, ...) 
{
    CheckDots(..., fxns = c("AnnoyNN", "nn2"))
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
<bytecode: 0x55a8aa48cb60>
<environment: namespace:Seurat>
function (object, graph.name = NULL, cluster.name = NULL, modularity.fxn = 1, 
    initial.membership = NULL, node.sizes = NULL, resolution = 0.8, 
    method = NULL, algorithm = 1, leiden_method = c("leidenbase", 
        "igraph"), leiden_objective_function = c("modularity", 
        "CPM"), n.start = 10, n.iter = 10, random.seed = 0, group.singletons = TRUE, 
    temp.file.location = NULL, edge.file.name = NULL, verbose = TRUE, 
    ...) 
{
    CheckDots(...)
    if (!is.null(method)) {
        deprecate_soft(when = "5.2.0", what = "FindClusters(method)")
    }
    graph.name <- graph.name %||% paste0(DefaultAssay(object = object), 
        "_snn")
    if (!graph.name %in% names(x = object)) {
        stop("Provided graph.name not present in Seurat object")
    }
    if (!is(object = object[[graph.name]], class2 = "Graph")) {
        stop("Provided graph.name does not correspond to a graph object.")
    }
    clustering.results <- FindClusters(object = object[[graph.name]], 
        modularity.fxn = modularity.fxn, initial.membership = initial.membership, 
        node.sizes = node.sizes, resolution = resolution, algorithm = algorithm, 
        leiden_method = leiden_method, leiden_objective_function = leiden_objective_function, 
        n.start = n.start, n.iter = n.iter, random.seed = random.seed, 
        group.singletons = group.singletons, temp.file.location = temp.file.location, 
        edge.file.name = edge.file.name, verbose = verbose, ...)
    default.cluster.name <- paste(graph.name, names(clustering.results), 
        sep = "_")
    cluster.name <- cluster.name %||% default.cluster.name
    names(x = clustering.results) <- cluster.name
    for (col in names(clustering.results)) {
        levels.col <- levels(clustering.results[[col]])
        is_int <- grepl("^[0-9]+$", levels.col)
        levels.sorted <- c(levels.col[is_int][order(as.integer(levels.col[is_int]))], 
            sort(levels.col[!is_int]))
        clustering.results[[col]] <- factor(x = as.character(clustering.results[[col]]), 
            levels = levels.sorted)
    }
    idents.use <- names(x = clustering.results)[ncol(x = clustering.results)]
    object[[]] <- clustering.results
    Idents(object = object, replace = TRUE) <- object[[idents.use, 
        drop = TRUE]]
    levels <- levels(x = object)
    levels <- tryCatch(expr = as.numeric(x = levels), warning = function(...) levels, 
        error = function(...) levels)
    Idents(object = object) <- factor(x = Idents(object = object), 
        levels = sort(x = levels))
    object[["seurat_clusters"]] <- Idents(object = object)
    cmd <- LogSeuratCommand(object = object, return.command = TRUE)
    slot(object = cmd, name = "assay.used") <- DefaultAssay(object = object[[graph.name]])
    object[[slot(object = cmd, name = "name")]] <- cmd
    return(object)
}
<bytecode: 0x55a8aa472460>
<environment: namespace:Seurat>
function (object, dims = NULL, reduction = "pca", features = NULL, 
    graph = NULL, assay = DefaultAssay(object = object), nn.name = NULL, 
    slot = "data", umap.method = "uwot", reduction.model = NULL, 
    return.model = FALSE, n.neighbors = 30L, n.components = 2L, 
    metric = "cosine", n.epochs = NULL, learning.rate = 1, min.dist = 0.3, 
    spread = 1, set.op.mix.ratio = 1, local.connectivity = 1L, 
    repulsion.strength = 1, negative.sample.rate = 5L, a = NULL, 
    b = NULL, uwot.sgd = FALSE, uwot.approx_pow = FALSE, uwot.init = "spectral", 
    seed.use = 42L, metric.kwds = NULL, angular.rp.forest = FALSE, 
    densmap = FALSE, dens.lambda = 2, dens.frac = 0.3, dens.var.shift = 0.1, 
    verbose = TRUE, reduction.name = "umap", reduction.key = NULL, 
    ...) 
{
    CheckDots(...)
    if (sum(c(is.null(x = dims), is.null(x = features), is.null(x = graph))) < 
        2) {
        stop("Please specify only one of the following arguments: dims, features, or graph")
    }
    if (sum(!is.null(x = dims), !is.null(x = nn.name), !is.null(x = graph), 
        !is.null(x = features)) != 1) {
        stop("Only one parameter among 'dims', 'nn.name', 'graph', or 'features' ", 
            "should be used at a time to run UMAP")
    }
    if (!is.null(x = features)) {
        data.use <- as.matrix(x = t(x = GetAssayData(object = object, 
            layer = slot, assay = assay)[features, , drop = FALSE]))
        if (ncol(x = data.use) < n.components) {
            stop("Please provide as many or more features than n.components: ", 
                length(x = features), " features provided, ", 
                n.components, " UMAP components requested", call. = FALSE)
        }
    }
    else if (!is.null(x = dims)) {
        data.use <- Embeddings(object[[reduction]])[, dims]
        assay <- DefaultAssay(object = object[[reduction]])
        if (length(x = dims) < n.components) {
            stop("Please provide as many or more dims than n.components: ", 
                length(x = dims), " dims provided, ", n.components, 
                " UMAP components requested", call. = FALSE)
        }
    }
    else if (!is.null(x = nn.name)) {
        if (!inherits(x = object[[nn.name]], what = "Neighbor")) {
            stop("Please specify a Neighbor object name, ", "instead of the name of a ", 
                class(object[[nn.name]]), " object", call. = FALSE)
        }
        data.use <- object[[nn.name]]
    }
    else if (!is.null(x = graph)) {
        if (!inherits(x = object[[graph]], what = "Graph")) {
            stop("Please specify a Graph object name, ", "instead of the name of a ", 
                class(object[[graph]]), " object", call. = FALSE)
        }
        data.use <- object[[graph]]
    }
    else {
        stop("Please specify one of dims, features, or graph")
    }
    object[[reduction.name]] <- RunUMAP(object = data.use, reduction.model = reduction.model, 
        return.model = return.model, assay = assay, umap.method = umap.method, 
        n.neighbors = n.neighbors, n.components = n.components, 
        metric = metric, n.epochs = n.epochs, learning.rate = learning.rate, 
        min.dist = min.dist, spread = spread, set.op.mix.ratio = set.op.mix.ratio, 
        local.connectivity = local.connectivity, repulsion.strength = repulsion.strength, 
        negative.sample.rate = negative.sample.rate, a = a, b = b, 
        uwot.sgd = uwot.sgd, uwot.approx_pow = uwot.approx_pow, 
        uwot.init = uwot.init, seed.use = seed.use, metric.kwds = metric.kwds, 
        angular.rp.forest = angular.rp.forest, densmap = densmap, 
        dens.lambda = dens.lambda, dens.frac = dens.frac, dens.var.shift = dens.var.shift, 
        reduction.key = reduction.key %||% Key(object = reduction.name, 
            quiet = TRUE), verbose = verbose)
    object <- LogSeuratCommand(object = object)
    return(object)
}
<bytecode: 0x55a8aa456300>
<environment: namespace:Seurat>
