function (object = NULL, assay = NULL, layers = NULL, orig = NULL, 
    new.reduction = "integrated.dr", reference = NULL, features = NULL, 
    normalization.method = c("LogNormalize", "SCT"), dims = 1:30, 
    k.filter = NA, scale.layer = "scale.data", dims.to.integrate = NULL, 
    k.weight = 100, weight.reduction = NULL, sd.weight = 1, sample.tree = NULL, 
    preserve.order = FALSE, verbose = TRUE, ...) 
{
    op <- options(Seurat.object.assay.version = "v3", Seurat.object.assay.calcn = FALSE)
    on.exit(expr = options(op), add = TRUE)
    normalization.method <- match.arg(arg = normalization.method)
    features <- features %||% SelectIntegrationFeatures5(object = object)
    assay <- assay %||% "RNA"
    layers <- layers %||% Layers(object = object, search = "data")
    ndims <- max(dims)
    ncells <- sapply(X = layers, FUN = function(x) {
        ncell <- dim(object[x])[2]
        return(ncell)
    })
    if (min(ncells) < ndims) {
        abort(message = "At least one layer has fewer cells than dimensions specified, please lower 'dims' accordingly.")
    }
    if (normalization.method == "SCT") {
        groups <- CreateIntegrationGroups(object, layers = layers, 
            scale.layer = scale.layer)
        object.sct <- CreateSeuratObject(counts = object, assay = "SCT")
        object.sct$split <- groups[, 1]
        object.list <- SplitObject(object = object.sct, split.by = "split")
        object.list <- PrepSCTIntegration(object.list = object.list, 
            anchor.features = features)
        object.list <- lapply(X = object.list, FUN = function(x) {
            x <- RunPCA(object = x, features = features, verbose = FALSE, 
                npcs = ndims)
            return(x)
        })
    }
    else {
        object.list <- vector(mode = "list", length = length(x = layers))
        for (i in seq_along(along.with = layers)) {
            data.layer <- object[layers[i]][features, , drop = FALSE]
            object.list[[i]] <- suppressMessages(CreateSeuratObject(counts = NULL, 
                data = data.layer))
            VariableFeatures(object = object.list[[i]]) <- features
            object.list[[i]] <- suppressWarnings(ScaleData(object = object.list[[i]], 
                verbose = FALSE))
            suppressWarnings(object.list[[i]][["RNA"]]$counts <- NULL)
            object.list[[i]] <- RunPCA(object = object.list[[i]], 
                verbose = FALSE, npcs = ndims)
        }
    }
    anchor <- FindIntegrationAnchors(object.list = object.list, 
        anchor.features = features, scale = FALSE, reduction = "rpca", 
        normalization.method = normalization.method, dims = dims, 
        k.filter = k.filter, reference = reference, verbose = verbose, 
        ...)
    slot(object = anchor, name = "object.list") <- lapply(X = slot(object = anchor, 
        name = "object.list"), FUN = function(x) {
        suppressWarnings(expr = x <- DietSeurat(x, features = features[1:2]))
        return(x)
    })
    object_merged <- IntegrateEmbeddings(anchorset = anchor, 
        reductions = orig, new.reduction.name = new.reduction, 
        dims.to.integrate = dims.to.integrate, k.weight = k.weight, 
        weight.reduction = weight.reduction, sd.weight = sd.weight, 
        sample.tree = sample.tree, preserve.order = preserve.order, 
        verbose = verbose)
    output.list <- list(object_merged[[new.reduction]])
    names(output.list) <- c(new.reduction)
    return(output.list)
}
<bytecode: 0x64387ce47458>
<environment: namespace:Seurat>
attr(,"Seurat.method")
[1] "integration"
function (object, assay = "RNA", new.assay.name = "SCT", reference.SCT.model = NULL, 
    do.correct.umi = TRUE, ncells = 5000, residual.features = NULL, 
    variable.features.n = 3000, variable.features.rv.th = 1.3, 
    vars.to.regress = NULL, do.scale = FALSE, do.center = TRUE, 
    clip.range = c(-sqrt(x = ncol(x = object[[assay]])/30), sqrt(x = ncol(x = object[[assay]])/30)), 
    vst.flavor = "v2", conserve.memory = FALSE, return.only.var.genes = TRUE, 
    seed.use = 1448145, verbose = TRUE, ...) 
{
    if (!is.null(x = seed.use)) {
        set.seed(seed = seed.use)
    }
    if (any(vars.to.regress %in% colnames(x = object[[]]))) {
        vars.to.regress.subset <- vars.to.regress[vars.to.regress %in% 
            colnames(x = object[[]])]
        latent.data <- object[[vars.to.regress.subset]]
    }
    else {
        latent.data <- NULL
    }
    assay <- assay %||% DefaultAssay(object = object)
    if (assay == "SCT") {
        assay <- "RNA"
        warning("Running SCTransform on the RNA assay while default assay is SCT.")
    }
    if (verbose) {
        message("Running SCTransform on assay: ", assay)
    }
    cell.attr <- slot(object = object, name = "meta.data")[colnames(object[[assay]]), 
        ]
    assay.data <- SCTransform(object = object[[assay]], cell.attr = cell.attr, 
        reference.SCT.model = reference.SCT.model, do.correct.umi = do.correct.umi, 
        ncells = ncells, residual.features = residual.features, 
        variable.features.n = variable.features.n, variable.features.rv.th = variable.features.rv.th, 
        vars.to.regress = vars.to.regress, latent.data = latent.data, 
        do.scale = do.scale, do.center = do.center, clip.range = clip.range, 
        vst.flavor = vst.flavor, conserve.memory = conserve.memory, 
        return.only.var.genes = return.only.var.genes, seed.use = seed.use, 
        verbose = verbose, ...)
    assay.data <- SCTAssay(assay.data, assay.orig = assay)
    sct_models <- slot(object = assay.data, name = "SCTModel.list")
    slot(object = assay.data, name = "SCTModel.list") <- lapply(sct_models, 
        function(model) {
            slot(model, name = "umi.assay") <- assay
            model
        })
    object[[new.assay.name]] <- assay.data
    if (verbose) {
        message(paste("Set default assay to", new.assay.name))
    }
    DefaultAssay(object = object) <- new.assay.name
    object <- LogSeuratCommand(object = object)
    return(object)
}
<bytecode: 0x6438a69f8038>
<environment: namespace:Seurat>
function (umi, cell_attr = NULL, latent_var = c("log_umi"), batch_var = NULL, 
    latent_var_nonreg = NULL, n_genes = 2000, n_cells = NULL, 
    method = "poisson", do_regularize = TRUE, theta_regularization = "od_factor", 
    res_clip_range = c(-sqrt(ncol(umi)), sqrt(ncol(umi))), bin_size = 500, 
    min_cells = 5, residual_type = "pearson", return_cell_attr = FALSE, 
    return_gene_attr = TRUE, return_corrected_umi = FALSE, min_variance = -Inf, 
    bw_adjust = 3, gmean_eps = 1, theta_estimation_fun = "theta.ml", 
    theta_given = NULL, exclude_poisson = FALSE, use_geometric_mean = TRUE, 
    use_geometric_mean_offset = FALSE, fix_intercept = FALSE, 
    fix_slope = FALSE, scale_factor = NA, vst.flavor = NULL, 
    verbosity = 2) 
{
    if (!is.null(vst.flavor)) {
        if (vst.flavor == "v2") {
            if (verbosity > 0) {
                message("vst.flavor='v2' set. Using model with fixed slope and excluding poisson genes.")
            }
            glmGamPoi_check <- requireNamespace("glmGamPoi", 
                quietly = TRUE)
            method <- "glmGamPoi_offset"
            if (!glmGamPoi_check) {
                message("`vst.flavor` is set to 'v2' but could not find glmGamPoi installed.\n", 
                  "Please install the glmGamPoi package for much faster estimation.\n", 
                  "--------------------------------------------\n", 
                  "install.packages('BiocManager')\n", "BiocManager::install('glmGamPoi')\n", 
                  "--------------------------------------------\n", 
                  "Falling back to native (slower) implementation.\n")
                method <- "nb_offset"
            }
            exclude_poisson <- TRUE
            if (min_variance == -Inf) 
                min_variance <- "umi_median"
            if (is.null(n_cells)) 
                n_cells <- 2000
        }
    }
    arguments <- as.list(environment())
    arguments <- arguments[!names(arguments) %in% c("umi", "cell_attr")]
    if (method %in% c("glmGamPoi", "glmGamPoi_offset")) {
        glmGamPoi_check <- requireNamespace("glmGamPoi", quietly = TRUE)
        if (!glmGamPoi_check) {
            stop("Please install the glmGamPoi package. See https://github.com/const-ae/glmGamPoi for details.")
        }
    }
    if (startsWith(x = method, prefix = "offset")) {
        cell_attr <- NULL
        latent_var <- c("log_umi")
        batch_var <- NULL
        latent_var_nonreg <- NULL
        n_genes <- NULL
        n_cells <- NULL
        do_regularize <- FALSE
        if (is.null(theta_given)) {
            theta_given <- 100
        }
        else {
            theta_given <- theta_given[1]
        }
    }
    times <- list(start_time = Sys.time())
    cell_attr <- make_cell_attr(umi, cell_attr, latent_var, batch_var, 
        latent_var_nonreg, verbosity)
    if (!is.null(batch_var)) {
        cell_attr[, batch_var] <- as.factor(cell_attr[, batch_var])
        batch_levels <- levels(cell_attr[, batch_var])
    }
    genes_cell_count <- rowSums(umi >= 0.01)
    genes <- rownames(umi)[genes_cell_count >= min_cells]
    umi <- umi[genes, ]
    if (use_geometric_mean) {
        genes_log_gmean <- log10(row_gmean(umi, eps = gmean_eps))
    }
    else {
        genes_log_gmean <- log10(rowMeans(umi))
    }
    if (!do_regularize && !is.null(n_genes)) {
        if (verbosity > 0) {
            message("do_regularize is set to FALSE, will use all genes")
        }
        n_genes <- NULL
    }
    if (!is.null(n_cells) && n_cells < ncol(umi)) {
        cells_step1 <- sample(x = colnames(umi), size = n_cells)
        if (!is.null(batch_var)) {
            dropped_batch_levels <- setdiff(batch_levels, levels(droplevels(cell_attr[cells_step1, 
                batch_var])))
            if (length(dropped_batch_levels) > 0) {
                stop("Dropped batch levels ", dropped_batch_levels, 
                  ", set n_cells higher")
            }
        }
        genes_cell_count_step1 <- rowSums(umi[, cells_step1] > 
            0)
        genes_step1 <- rownames(umi)[genes_cell_count_step1 >= 
            min_cells]
        if (use_geometric_mean) {
            genes_log_gmean_step1 <- log10(row_gmean(umi[genes_step1, 
                ], eps = gmean_eps))
        }
        else {
            genes_log_gmean_step1 <- log10(rowMeans(umi[genes_step1, 
                ]))
        }
    }
    else {
        cells_step1 <- colnames(umi)
        genes_step1 <- genes
        genes_log_gmean_step1 <- genes_log_gmean
    }
    genes_amean <- NULL
    genes_var <- NULL
    if (do_regularize && exclude_poisson) {
        genes_amean <- rowMeans(umi)
        genes_var <- row_var(umi)
        overdispersion_factor <- genes_var - genes_amean
        overdispersion_factor_step1 <- overdispersion_factor[genes_step1]
        is_overdispersed <- (overdispersion_factor_step1 > 0)
        if (verbosity > 1) {
            message(paste("Total Step 1 genes:", length(genes_step1)))
            message(paste("Total overdispersed genes:", sum(is_overdispersed)))
            message(paste("Excluding", length(genes_step1) - 
                sum(is_overdispersed), "genes from Step 1 because they are not overdispersed."))
        }
        genes_step1 <- genes_step1[is_overdispersed]
        genes_log_gmean_step1 <- genes_log_gmean[genes_step1]
    }
    data_step1 <- cell_attr[cells_step1, , drop = FALSE]
    if (!is.null(n_genes) && n_genes < length(genes_step1)) {
        log_gmean_dens <- density(x = genes_log_gmean_step1, 
            bw = "nrd", adjust = 1)
        sampling_prob <- 1/(approx(x = log_gmean_dens$x, y = log_gmean_dens$y, 
            xout = genes_log_gmean_step1)$y + .Machine$double.eps)
        genes_step1 <- sample(x = genes_step1, size = n_genes, 
            prob = sampling_prob)
        if (use_geometric_mean) {
            genes_log_gmean_step1 <- log10(row_gmean(umi[genes_step1, 
                ], eps = gmean_eps))
        }
        else {
            genes_log_gmean_step1 <- log10(rowMeans(umi[genes_step1, 
                ]))
        }
    }
    if (!is.null(batch_var)) {
        model_str <- paste0("y ~ (", paste(latent_var, collapse = " + "), 
            ") : ", batch_var, " + ", batch_var, " + 0")
    }
    else {
        model_str <- paste0("y ~ ", paste(latent_var, collapse = " + "))
    }
    bin_ind <- ceiling(x = 1:length(x = genes_step1)/bin_size)
    max_bin <- max(bin_ind)
    if (verbosity > 0) {
        message("Variance stabilizing transformation of count matrix of size ", 
            nrow(umi), " by ", ncol(umi))
        message("Model formula is ", model_str)
    }
    times$get_model_pars = Sys.time()
    model_pars <- get_model_pars(genes_step1, bin_size, umi, 
        model_str, cells_step1, method, data_step1, theta_given, 
        theta_estimation_fun, exclude_poisson, fix_intercept, 
        fix_slope, use_geometric_mean, use_geometric_mean_offset, 
        verbosity)
    min_theta <- 1e-07
    if (any(model_pars[, "theta"] < min_theta)) {
        if (verbosity > 0) {
            msg <- sprintf("There are %d estimated thetas smaller than %g - will be set to %g", 
                sum(model_pars[, "theta"] < min_theta), min_theta, 
                min_theta)
            message(msg)
        }
        model_pars[, "theta"] <- pmax(model_pars[, "theta"], 
            min_theta)
    }
    times$reg_model_pars = Sys.time()
    if (do_regularize) {
        model_pars_fit <- reg_model_pars(model_pars, genes_log_gmean_step1, 
            genes_log_gmean, cell_attr, batch_var, cells_step1, 
            genes_step1, umi, bw_adjust, gmean_eps, theta_regularization, 
            genes_amean, genes_var, exclude_poisson, fix_intercept, 
            fix_slope, use_geometric_mean, use_geometric_mean_offset, 
            verbosity)
        model_pars_outliers <- attr(model_pars_fit, "outliers")
    }
    else {
        model_pars_fit <- model_pars
        model_pars_outliers <- rep(FALSE, nrow(model_pars))
    }
    regressor_data <- model.matrix(get_model_formula(model_str), 
        cell_attr)
    if (!is.null(latent_var_nonreg)) {
        if (verbosity > 0) {
            message("Estimating parameters for following non-regularized variables: ", 
                latent_var_nonreg)
        }
        if (!is.null(batch_var)) {
            model_str_nonreg <- paste0("y ~ (", paste(latent_var_nonreg, 
                collapse = " + "), ") : ", batch_var, " + ", 
                batch_var, " + 0")
        }
        else {
            model_str_nonreg <- paste0("y ~ ", paste(latent_var_nonreg, 
                collapse = " + "))
        }
        times$get_model_pars_nonreg = Sys.time()
        model_pars_nonreg <- get_model_pars_nonreg(genes, bin_size, 
            model_pars_fit, regressor_data, umi, model_str_nonreg, 
            cell_attr, verbosity)
        regressor_data_nonreg <- model.matrix(get_model_formula(model_str_nonreg), 
            cell_attr)
        model_pars_final <- cbind(model_pars_fit, model_pars_nonreg)
        regressor_data_final <- cbind(regressor_data, regressor_data_nonreg)
    }
    else {
        model_str_nonreg <- ""
        model_pars_nonreg <- c()
        model_pars_final <- model_pars_fit
        regressor_data_final <- regressor_data
    }
    times$get_residuals = Sys.time()
    if (!residual_type == "none") {
        if (min_variance == "umi_median") {
            min_var <- (get_nz_median2(umi)/5)^2
            if (verbosity > 1) {
                message(paste("Setting min_variance based on median UMI: ", 
                  min_var))
            }
            arguments$set_min_var <- min_var
        }
        else {
            min_var <- min_variance
        }
        if (verbosity > 0) {
            message("Second step: Get residuals using fitted parameters for ", 
                length(x = genes), " genes")
        }
        bin_ind <- ceiling(x = 1:length(x = genes)/bin_size)
        max_bin <- max(bin_ind)
        if (verbosity > 1) {
            pb <- txtProgressBar(min = 0, max = max_bin, style = 3)
        }
        res <- matrix(NA_real_, length(genes), nrow(regressor_data_final), 
            dimnames = list(genes, rownames(regressor_data_final)))
        for (i in 1:max_bin) {
            genes_bin <- genes[bin_ind == i]
            mu <- exp(tcrossprod(model_pars_final[genes_bin, 
                -1, drop = FALSE], regressor_data_final))
            y <- as.matrix(umi[genes_bin, , drop = FALSE])
            if (min_variance == "model_mean") {
                mu_mean_var <- matrixStats::rowMeans2(mu)
                res[genes_bin, ] <- switch(residual_type, pearson = pearson_residual2(y, 
                  mu, model_pars_final[genes_bin, "theta"], min_vars = mu_mean_var), 
                  deviance = deviance_residual(y, mu, model_pars_final[genes_bin, 
                    "theta"]), stop("residual_type ", residual_type, 
                    " unknown - only pearson and deviance supported at the moment"))
            }
            else if (min_variance == "model_median") {
                mu_median_var <- matrixStats::rowMedians(mu)
                res[genes_bin, ] <- switch(residual_type, pearson = pearson_residual2(y, 
                  mu, model_pars_final[genes_bin, "theta"], min_vars = mu_median_var), 
                  deviance = deviance_residual(y, mu, model_pars_final[genes_bin, 
                    "theta"]), stop("residual_type ", residual_type, 
                    " unknown - only pearson and deviance supported at the moment"))
            }
            else {
                res[genes_bin, ] <- switch(residual_type, pearson = pearson_residual(y, 
                  mu, model_pars_final[genes_bin, "theta"], min_var = min_var), 
                  deviance = deviance_residual(y, mu, model_pars_final[genes_bin, 
                    "theta"]), stop("residual_type ", residual_type, 
                    " unknown - only pearson and deviance supported at the moment"))
            }
            if (verbosity > 1) {
                setTxtProgressBar(pb, i)
            }
        }
        if (verbosity > 1) {
            close(pb)
        }
    }
    else {
        if (verbosity > 0) {
            message("Skip calculation of full residual matrix")
        }
        res <- matrix(data = NA, nrow = 0, ncol = 0)
    }
    rv <- list(y = res, model_str = model_str, model_pars = model_pars, 
        model_pars_outliers = model_pars_outliers, model_pars_fit = model_pars_fit, 
        model_str_nonreg = model_str_nonreg, model_pars_nonreg = model_pars_nonreg, 
        arguments = arguments, genes_log_gmean_step1 = genes_log_gmean_step1, 
        cells_step1 = cells_step1, cell_attr = cell_attr)
    rm(res)
    gc(verbose = FALSE)
    times$correct_umi = Sys.time()
    if (return_corrected_umi) {
        if (residual_type != "pearson") {
            message("Will not return corrected UMI because residual type is not set to 'pearson'")
        }
        else {
            rv$umi_corrected <- sctransform::correct(rv, do_round = TRUE, 
                do_pos = TRUE, scale_factor = scale_factor, verbosity = verbosity)
            rv$umi_corrected <- make.sparse(mat = rv$umi_corrected)
        }
    }
    rv$y <- clip_matrix_values(rv$y, res_clip_range)
    if (!return_cell_attr) {
        rv[["cell_attr"]] <- NULL
    }
    times$get_gene_attr = Sys.time()
    if (return_gene_attr) {
        if (verbosity > 0) {
            message("Calculating gene attributes")
        }
        gene_attr <- data.frame(detection_rate = genes_cell_count[genes]/ncol(umi), 
            gmean = 10^genes_log_gmean, amean = rowMeans(umi), 
            variance = row_var(umi))
        if (ncol(rv$y) > 0) {
            gene_attr$residual_mean = rowMeans(rv$y)
            gene_attr$residual_variance = row_var(rv$y)
        }
        rv[["gene_attr"]] <- gene_attr
    }
    if (verbosity > 0) {
        message("Wall clock passed: ", capture.output(print(Sys.time() - 
            times$start_time)))
    }
    times$done = Sys.time()
    rv$times <- times
    return(rv)
}
<bytecode: 0x64389f122358>
<environment: namespace:sctransform>
