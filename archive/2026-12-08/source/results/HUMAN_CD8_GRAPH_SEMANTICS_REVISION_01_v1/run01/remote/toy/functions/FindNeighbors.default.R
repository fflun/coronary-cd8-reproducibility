function (object, query = NULL, distance.matrix = FALSE, k.param = 20, 
    return.neighbor = FALSE, compute.SNN = !return.neighbor, 
    prune.SNN = 1/15, nn.method = "annoy", n.trees = 50, annoy.metric = "euclidean", 
    nn.eps = 0, verbose = TRUE, l2.norm = FALSE, cache.index = FALSE, 
    index = NULL, ...) 
{
    CheckDots(...)
    if (is.null(x = dim(x = object))) {
        warning("Object should have two dimensions, attempting to coerce to matrix", 
            call. = FALSE)
        object <- as.matrix(x = object)
    }
    if (is.null(rownames(x = object))) {
        stop("Please provide rownames (cell names) with the input object")
    }
    n.cells <- nrow(x = object)
    if (n.cells < k.param) {
        warning("k.param set larger than number of cells. Setting k.param to number of cells - 1.", 
            call. = FALSE)
        k.param <- n.cells - 1
    }
    if (l2.norm) {
        object <- L2Norm(mat = object)
        query <- query %iff% L2Norm(mat = query)
    }
    query <- query %||% object
    if (!distance.matrix) {
        if (verbose) {
            if (return.neighbor) {
                message("Computing nearest neighbors")
            }
            else {
                message("Computing nearest neighbor graph")
            }
        }
        nn.ranked <- NNHelper(data = object, query = query, k = k.param, 
            method = nn.method, n.trees = n.trees, searchtype = "standard", 
            eps = nn.eps, metric = annoy.metric, cache.index = cache.index, 
            index = index)
        if (return.neighbor) {
            if (compute.SNN) {
                warning("The SNN graph is not computed if return.neighbor is TRUE.", 
                  call. = FALSE)
            }
            return(nn.ranked)
        }
        nn.ranked <- Indices(object = nn.ranked)
    }
    else {
        if (verbose) {
            message("Building SNN based on a provided distance matrix")
        }
        knn.mat <- matrix(data = 0, ncol = k.param, nrow = n.cells)
        knd.mat <- knn.mat
        for (i in 1:n.cells) {
            knn.mat[i, ] <- order(object[i, ])[1:k.param]
            knd.mat[i, ] <- object[i, knn.mat[i, ]]
        }
        nn.ranked <- knn.mat[, 1:k.param]
    }
    j <- as.numeric(x = t(x = nn.ranked))
    i <- ((1:length(x = j)) - 1)%/%k.param + 1
    nn.matrix <- as(object = sparseMatrix(i = i, j = j, x = 1, 
        dims = c(nrow(x = object), nrow(x = object))), Class = "Graph")
    rownames(x = nn.matrix) <- rownames(x = object)
    colnames(x = nn.matrix) <- rownames(x = object)
    neighbor.graphs <- list(nn = nn.matrix)
    if (compute.SNN) {
        if (verbose) {
            message("Computing SNN")
        }
        snn.matrix <- ComputeSNN(nn_ranked = nn.ranked, prune = prune.SNN)
        rownames(x = snn.matrix) <- rownames(x = object)
        colnames(x = snn.matrix) <- rownames(x = object)
        snn.matrix <- as.Graph(x = snn.matrix)
        neighbor.graphs[["snn"]] <- snn.matrix
    }
    return(neighbor.graphs)
}
<bytecode: 0x58d6517f3b18>
<environment: namespace:Seurat>
