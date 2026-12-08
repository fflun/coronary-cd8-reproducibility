function (object, modularity.fxn = 1, initial.membership = NULL, 
    node.sizes = NULL, resolution = 0.8, method = deprecated(), 
    algorithm = 1, leiden_method = c("leidenbase", "igraph"), 
    leiden_objective_function = c("modularity", "CPM"), n.start = 10, 
    n.iter = 10, random.seed = 0, group.singletons = TRUE, temp.file.location = NULL, 
    edge.file.name = NULL, verbose = TRUE, ...) 
{
    CheckDots(...)
    if (is_present(method)) {
        deprecate_soft(when = "5.2.0", what = "FindClusters(method)")
    }
    if (is.null(x = object)) {
        stop("Please provide an SNN graph")
    }
    if (tolower(x = algorithm) == "louvain") {
        algorithm <- 1
    }
    if (tolower(x = algorithm) == "leiden") {
        algorithm <- 4
    }
    leiden_method <- match.arg(leiden_method)
    leiden_objective_function <- match.arg(leiden_objective_function)
    if (nbrOfWorkers() > 1) {
        clustering.results <- future_lapply(X = resolution, FUN = function(r) {
            if (algorithm %in% c(1:3)) {
                ids <- RunModularityClustering(SNN = object, 
                  modularity = modularity.fxn, resolution = r, 
                  algorithm = algorithm, n.start = n.start, n.iter = n.iter, 
                  random.seed = random.seed, print.output = verbose, 
                  temp.file.location = temp.file.location, edge.file.name = edge.file.name)
            }
            else if (algorithm == 4) {
                ids <- RunLeiden(object = object, leiden_method = leiden_method, 
                  leiden_objective_function = leiden_objective_function, 
                  partition.type = "RBConfigurationVertexPartition", 
                  initial.membership = initial.membership, node.sizes = node.sizes, 
                  resolution.parameter = r, random.seed = random.seed, 
                  n.iter = n.iter)
            }
            else {
                stop("algorithm not recognised, please specify as an integer or string")
            }
            names(x = ids) <- colnames(x = object)
            ids <- GroupSingletons(ids = ids, SNN = object, verbose = verbose)
            results <- list(factor(x = ids))
            names(x = results) <- paste0("res.", r)
            return(results)
        })
        clustering.results <- as.data.frame(x = clustering.results)
    }
    else {
        clustering.results <- data.frame(row.names = colnames(x = object))
        for (r in resolution) {
            if (algorithm %in% c(1:3)) {
                ids <- RunModularityClustering(SNN = object, 
                  modularity = modularity.fxn, resolution = r, 
                  algorithm = algorithm, n.start = n.start, n.iter = n.iter, 
                  random.seed = random.seed, print.output = verbose, 
                  temp.file.location = temp.file.location, edge.file.name = edge.file.name)
            }
            else if (algorithm == 4) {
                ids <- RunLeiden(object = object, leiden_method = leiden_method, 
                  leiden_objective_function = leiden_objective_function, 
                  method = method, partition.type = "RBConfigurationVertexPartition", 
                  initial.membership = initial.membership, node.sizes = node.sizes, 
                  resolution.parameter = r, random.seed = random.seed, 
                  n.iter = n.iter)
            }
            else {
                stop("algorithm not recognised, please specify as an integer or string")
            }
            names(x = ids) <- colnames(x = object)
            ids <- GroupSingletons(ids = ids, SNN = object, group.singletons = group.singletons, 
                verbose = verbose)
            clustering.results[, paste0("res.", r)] <- factor(x = ids)
        }
    }
    return(clustering.results)
}
<bytecode: 0x58d65183bce8>
<environment: namespace:Seurat>
