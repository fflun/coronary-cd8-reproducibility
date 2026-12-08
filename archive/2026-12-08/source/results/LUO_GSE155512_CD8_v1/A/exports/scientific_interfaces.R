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
<bytecode: 0x5bb5c28ba438>
<environment: namespace:Seurat>
function (object, reduction.key = "UMAP_", assay = NULL, reduction.model = NULL, 
    return.model = FALSE, umap.method = "uwot", n.neighbors = 30L, 
    n.components = 2L, metric = "cosine", n.epochs = NULL, learning.rate = 1, 
    min.dist = 0.3, spread = 1, set.op.mix.ratio = 1, local.connectivity = 1L, 
    repulsion.strength = 1, negative.sample.rate = 5, a = NULL, 
    b = NULL, uwot.sgd = FALSE, uwot.approx_pow = FALSE, uwot.init = "spectral", 
    seed.use = 42, metric.kwds = NULL, angular.rp.forest = FALSE, 
    densmap = FALSE, dens.lambda = 2, dens.frac = 0.3, dens.var.shift = 0.1, 
    verbose = TRUE, ...) 
{
    CheckDots(...)
    if (!is.null(x = seed.use)) {
        set.seed(seed = seed.use)
    }
    if (umap.method == "uwot-learn") {
        warning("'uwot-learn' is deprecated. Set umap.method = 'uwot' and return.model = TRUE")
        umap.method <- "uwot"
        return.model <- TRUE
    }
    if (densmap && umap.method != "umap-learn") {
        warning("densmap is only supported by umap-learn method. Method is changed to 'umap-learn'")
        umap.method <- "umap-learn"
    }
    if (return.model) {
        if (verbose) {
            message("UMAP will return its model")
        }
        umap.method = "uwot"
    }
    if (inherits(x = object, what = "Neighbor")) {
        object <- list(idx = Indices(object), dist = Distances(object))
    }
    if (!is.null(x = reduction.model)) {
        if (verbose) {
            message("Running UMAP projection")
        }
        umap.method <- "uwot-predict"
    }
    nthreads <- getThreads(verbose = FALSE)
    umap.output <- switch(EXPR = umap.method, `umap-learn` = {
        if (!py_module_available(module = "umap")) {
            stop("Cannot find UMAP, please install through pip (e.g. pip install umap-learn).")
        }
        if (!py_module_available(module = "sklearn")) {
            stop("Cannot find sklearn, please install through pip (e.g. pip install scikit-learn).")
        }
        if (!is.null(x = seed.use)) {
            py_set_seed(seed = seed.use)
        }
        if (typeof(x = n.epochs) == "double") {
            n.epochs <- as.integer(x = n.epochs)
        }
        umap_import <- import(module = "umap", delay_load = TRUE)
        sklearn <- import("sklearn", delay_load = TRUE)
        if (densmap && numeric_version(x = umap_import$`__version__`) < 
            numeric_version(x = "0.5.0")) {
            stop("densmap is only supported by versions >= 0.5.0 of umap-learn. Upgrade umap-learn (e.g. pip install --upgrade umap-learn).")
        }
        random.state <- sklearn$utils$check_random_state(seed = as.integer(x = seed.use))
        umap.args <- list(n_neighbors = as.integer(x = n.neighbors), 
            n_components = as.integer(x = n.components), metric = metric, 
            n_epochs = n.epochs, learning_rate = learning.rate, 
            min_dist = min.dist, spread = spread, set_op_mix_ratio = set.op.mix.ratio, 
            local_connectivity = local.connectivity, repulsion_strength = repulsion.strength, 
            negative_sample_rate = negative.sample.rate, random_state = random.state, 
            a = a, b = b, metric_kwds = metric.kwds, angular_rp_forest = angular.rp.forest, 
            verbose = verbose)
        umap_ver <- umap_import$`__version__`
        umap_ver_clean <- paste(regmatches(umap_ver, gregexpr("[0-9]+", 
            umap_ver))[[1]][1:3], collapse = ".")
        if (numeric_version(x = umap_ver_clean) >= numeric_version(x = "0.5.0")) {
            umap.args <- c(umap.args, list(densmap = densmap, 
                dens_lambda = dens.lambda, dens_frac = dens.frac, 
                dens_var_shift = dens.var.shift, output_dens = FALSE))
        }
        umap <- do.call(what = umap_import$UMAP, args = umap.args)
        umap$fit_transform(as.matrix(x = object))
    }, uwot = {
        if (is.list(x = object)) {
            umap(X = NULL, nn_method = object, n_threads = nthreads, 
                n_components = as.integer(x = n.components), 
                metric = metric, n_epochs = n.epochs, learning_rate = learning.rate, 
                min_dist = min.dist, spread = spread, set_op_mix_ratio = set.op.mix.ratio, 
                local_connectivity = local.connectivity, repulsion_strength = repulsion.strength, 
                negative_sample_rate = negative.sample.rate, 
                a = a, b = b, init = uwot.init, fast_sgd = uwot.sgd, 
                approx_pow = uwot.approx_pow, verbose = verbose, 
                ret_model = return.model)
        } else {
            umap(X = object, n_threads = nthreads, n_neighbors = as.integer(x = n.neighbors), 
                n_components = as.integer(x = n.components), 
                metric = metric, n_epochs = n.epochs, learning_rate = learning.rate, 
                min_dist = min.dist, spread = spread, set_op_mix_ratio = set.op.mix.ratio, 
                local_connectivity = local.connectivity, repulsion_strength = repulsion.strength, 
                negative_sample_rate = negative.sample.rate, 
                a = a, b = b, init = uwot.init, fast_sgd = uwot.sgd, 
                approx_pow = uwot.approx_pow, verbose = verbose, 
                ret_model = return.model)
        }
    }, uwot2 = {
        if (is.list(x = object)) {
            umap2(X = NULL, nn_method = object, n_threads = nthreads, 
                n_components = as.integer(x = n.components), 
                metric = metric, n_epochs = n.epochs, learning_rate = learning.rate, 
                min_dist = min.dist, spread = spread, set_op_mix_ratio = set.op.mix.ratio, 
                local_connectivity = local.connectivity, repulsion_strength = repulsion.strength, 
                negative_sample_rate = negative.sample.rate, 
                a = a, b = b, init = uwot.init, fast_sgd = uwot.sgd, 
                verbose = verbose, ret_model = return.model)
        } else {
            umap2(X = object, n_threads = nthreads, n_neighbors = as.integer(x = n.neighbors), 
                n_components = as.integer(x = n.components), 
                metric = metric, n_epochs = n.epochs, learning_rate = learning.rate, 
                min_dist = min.dist, spread = spread, set_op_mix_ratio = set.op.mix.ratio, 
                local_connectivity = local.connectivity, repulsion_strength = repulsion.strength, 
                negative_sample_rate = negative.sample.rate, 
                a = a, b = b, init = uwot.init, fast_sgd = uwot.sgd, 
                verbose = verbose, ret_model = return.model)
        }
    }, `uwot-predict` = {
        if (is.null(x = reduction.model) || !inherits(x = reduction.model, 
            what = "DimReduc")) {
            stop("If running projection UMAP, please pass a DimReduc object with the model stored to reduction.model.", 
                call. = FALSE)
        }
        model <- Misc(object = reduction.model, slot = "model")
        if (!"num_precomputed_nns" %in% names(model)) {
            model$num_precomputed_nns <- 1
        }
        if (length(x = model) == 0) {
            stop("The provided reduction.model does not have a model stored. Please try running umot-learn on the object first", 
                call. = FALSE)
        }
        if (!"num_precomputed_nns" %in% names(x = model)) {
            model$num_precomputed_nns <- 0
        }
        if (is.list(x = object)) {
            if (ncol(object$idx) != model$n_neighbors) {
                warning("Number of neighbors between query and reference ", 
                  "is not equal to the number of neighbors within reference")
                model$n_neighbors <- ncol(object$idx)
            }
            umap_transform(X = NULL, nn_method = object, model = model, 
                n_threads = nthreads, n_epochs = n.epochs, verbose = verbose)
        } else {
            umap_transform(X = object, model = model, n_threads = nthreads, 
                n_epochs = n.epochs, verbose = verbose)
        }
    }, stop("Unknown umap method: ", umap.method, call. = FALSE))
    if (return.model) {
        umap.output$nn_index <- NULL
        umap.model <- umap.output
        umap.output <- umap.output$embedding
    }
    colnames(x = umap.output) <- paste0(reduction.key, 1:ncol(x = umap.output))
    if (inherits(x = object, what = "dist")) {
        rownames(x = umap.output) <- attr(x = object, "Labels")
    }
    else if (is.list(x = object)) {
        rownames(x = umap.output) <- rownames(x = object$idx)
    }
    else {
        rownames(x = umap.output) <- rownames(x = object)
    }
    umap.reduction <- CreateDimReducObject(embeddings = umap.output, 
        key = reduction.key, assay = assay, global = TRUE)
    if (return.model) {
        Misc(umap.reduction, slot = "model") <- umap.model
    }
    return(umap.reduction)
}
<bytecode: 0x5bb5c2901928>
<environment: namespace:Seurat>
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
<bytecode: 0x5bb5b38782a8>
<environment: namespace:harmony>
function (alpha = 0.2, tau = 0, block.size = 0.05, max.iter.cluster = 4, 
    epsilon.cluster = 0.001, epsilon.harmony = 0.01, batch.prop.cutoff = 1e-05) 
{
    block.size <- validate_block.size(block.size)
    out <- list(alpha = alpha, tau = tau, block.size = block.size, 
        max.iter.cluster = max.iter.cluster, epsilon.cluster = epsilon.cluster, 
        epsilon.harmony = epsilon.harmony, batch.prop.cutoff = batch.prop.cutoff)
    out <- structure(out, class = "harmony_options")
    return(out)
}
<bytecode: 0x5bb5b33c3408>
<environment: namespace:harmony>
