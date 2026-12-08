function (ref, query, reduction = "pca", ndim = NULL, k = 5, 
    min.confidence = 0.2, nn.decay = 0.1, labels.col = "functional.cluster") 
{
    if (is.null(query)) {
        return(NULL)
    }
    if (is.null(ndim)) {
        if (!is.null(ref@misc$umap_object$data)) {
            ndim <- ncol(ref@misc$umap_object$data)
        }
        else {
            stop("Please specify ndim parameter.")
        }
    }
    ref.red <- Reductions(ref, slot = reduction)
    query.red <- Reductions(query, slot = reduction)
    tdim <- ncol(ref.red@cell.embeddings)
    if (ndim > tdim) {
        warning(sprintf("Number of dimensions ndim=%i is larger than the dimensions in reduction %s - Using only first %i dimensions", 
            ndim, reduction, tdim))
        ndim = tdim
    }
    labels <- ref[[labels.col]][, 1]
    levs <- levels(labels)
    ref.space <- ref.red@cell.embeddings[, 1:ndim]
    query.space <- query.red@cell.embeddings[, 1:ndim]
    querysize <- nrow(query.space)
    pred.type <- rep("Unknown", dim(query.space)[1])
    pred.conf <- numeric(dim(query.space)[1])
    nn.toref <- queryKNN(ref.space, query.space, k = k, BNPARAM = AnnoyParam())
    nn.self <- queryKNN(query.space, query.space, k = min(k, 
        querysize), BNPARAM = AnnoyParam())
    nn.w <- (1 - nn.decay)^(seq(0, min(k, querysize) - 1))
    ext.nn <- apply(nn.toref$index, 1, function(x) {
        top.k.lab <- factor(labels[x], levels = levs)
        table(top.k.lab)/k
    })
    comb.nn <- apply(nn.self$index, 1, function(x) {
        wgts <- vapply(x, FUN.VALUE = vector("numeric", length = length(levs)), 
            FUN = function(y) {
                ext.nn[, y]
            })
        (wgts %*% nn.w)/sum(nn.w)
    })
    rownames(comb.nn) <- row.names(ext.nn)
    .capture_sink$last <- list(nn.toref = nn.toref, nn.self = nn.self, 
        nn.w = nn.w, ext.nn = ext.nn, comb.nn = comb.nn, labels = labels, 
        levs = levs, query_order = row.names(query.space))
    pred.type <- rownames(comb.nn)[apply(comb.nn, 2, which.max)]
    pred.conf <- apply(comb.nn, 2, max)
    pred.type[pred.conf < min.confidence] <- NA
    pred.conf[pred.conf < min.confidence] <- NA
    pred <- as.data.frame(cbind(row.names(query.space), pred.type, 
        pred.conf), stringsAsFactors = FALSE)
    row.names(pred) <- row.names(query.space)
    colnames(pred) <- c("id", "pred.state", "confidence")
    pred$confidence <- as.numeric(pred$confidence)
    query <- AddMetaData(query, metadata = pred$pred.state, col.name = labels.col)
    query <- AddMetaData(query, metadata = pred$confidence, col.name = paste0(labels.col, 
        ".conf"))
    return(query)
}
