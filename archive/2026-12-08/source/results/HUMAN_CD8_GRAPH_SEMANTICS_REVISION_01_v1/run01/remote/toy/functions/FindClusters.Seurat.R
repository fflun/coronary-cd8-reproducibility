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
    levels <- tryCatch(expr = as.numeric(x = levels), warning = function(...) {
        return(levels)
    }, error = function(...) {
        return(levels)
    })
    Idents(object = object) <- factor(x = Idents(object = object), 
        levels = sort(x = levels))
    object[["seurat_clusters"]] <- Idents(object = object)
    cmd <- LogSeuratCommand(object = object, return.command = TRUE)
    slot(object = cmd, name = "assay.used") <- DefaultAssay(object = object[[graph.name]])
    object[[slot(object = cmd, name = "name")]] <- cmd
    return(object)
}
<bytecode: 0x58d651856bd8>
<environment: namespace:Seurat>
