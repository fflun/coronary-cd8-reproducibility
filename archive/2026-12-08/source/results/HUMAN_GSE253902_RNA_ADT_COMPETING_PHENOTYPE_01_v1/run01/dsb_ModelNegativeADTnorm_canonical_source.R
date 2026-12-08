function (cell_protein_matrix, denoise.counts = TRUE, use.isotype.control = TRUE, 
    isotype.control.name.vec = NULL, define.pseudocount = FALSE, 
    pseudocount.use, fast.km = FALSE, quantile.clipping = FALSE, 
    quantile.clip = c(0.001, 0.9995), return.stats = FALSE) 
{
    paste0("using empirical background estimate, ubiquitously expressed proteins", 
        " may be 0-centered;\n recommended usage of dsb: provide background ADT", 
        " matrix from\n  empty droplets as argument to empty_drop_matrix ")
    a = isotype.control.name.vec
    cm = rownames(cell_protein_matrix)
    iso_detect = cm[grepl(pattern = "sotype|Iso|iso|control|CTRL|ctrl|Ctrl|ontrol", 
        x = cm)]
    if (!is.null(a) & !isTRUE(all(a %in% cm))) {
        stop(paste0("some elements of isotype.control.name.vec are not in input data rownames: \n", 
            setdiff(a, cm)))
    }
    if (isFALSE(denoise.counts)) {
        print(paste0("Not running dsb step II (removal of cell to cell technical noise)", 
            " Setting use.isotype.control and isotype.control.name.vec to FALSE and NULL"))
        use.isotype.control = FALSE
        isotype.control.name.vec = NULL
        if (length(iso_detect) > 0) {
            print("potential isotype controls detected: ")
            print(iso_detect)
        }
    }
    if (isTRUE(use.isotype.control) & is.null(isotype.control.name.vec)) {
        if (length(iso_detect) > 0) {
            print("potential isotype controls detected: ")
            print(iso_detect)
        }
        stop("if use.isotype.control = TRUE, set isotype.control.name.vec to rownames of isotype controls")
    }
    if (isTRUE(denoise.counts) & isFALSE(use.isotype.control)) {
        warning(paste0("`use.isotype.control` = FALSE is not recommended if setting `denoise.counts` = TRUE", 
            " \nwhen isotype controls are available.\n If data include isotype controls", 
            " set `denoise.counts` = TRUE `use.isotype.control` = TRUE", 
            " \and set `isotype.control.name.vec` to a vector of isotype control rownames"))
        if (length(iso_detect) > 0) {
            print("potential isotype controls detected: ")
            print(iso_detect)
        }
    }
    adt = as.matrix(cell_protein_matrix)
    if (isTRUE(define.pseudocount)) {
        adt_log = log(adt + pseudocount.use)
    }
    else {
        adt_log = log(adt + 1)
    }
    p.model = apply(adt_log, 1, function(x) {
        mclust::Mclust(data = x, G = 2, verbose = FALSE, warn = FALSE)
    })
    mu1 = unlist(lapply(p.model, function(x) x$parameters$mean[[1]]))
    if (isFALSE(length(mu1) == length(rownames(adt_log)))) {
        ad_name = setdiff(rownames(adt_log), names(mu1))
        warning(paste0("empirical background cound not be fit for ", 
            length(ad_name), " proteins: ", paste(ad_name, collapse = ", "), 
            ". Value returned will be log transformed without background correction."))
        ad = as.numeric(rep(x = 0, length(ad_name)))
        names(ad) = ad_name
        mu1 = c(mu1, ad)
        mu1 = mu1[match(rownames(adt_log), names(mu1))]
    }
    norm_adt = apply(adt_log, 2, function(x) (x - mu1))
    if (isTRUE(denoise.counts)) {
        print(paste0("fitting models to each cell for dsb technical component and", 
            " removing cell to cell technical noise"))
        if (isTRUE(fast.km)) {
            error_cols <- character(0)
            cellwise_background_mean <- sapply(seq_len(ncol(norm_adt)), 
                function(i) {
                  tryCatch({
                    km <- stats::kmeans(norm_adt[, i], centers = 2, 
                      iter.max = 100, nstart = 5)
                    min(km$centers)
                  }, error = function(e) {
                    error_cols <<- c(error_cols, colnames(norm_adt)[i])
                    cat(sprintf("km.fast issue detecting background for cell %s: %s\n", 
                      colnames(norm_adt)[i], e$message))
                    NULL
                  })
                })
            if (length(error_cols) > 0) {
                cat("issues detecting background mean occurred in cells:", 
                  paste(error_cols, collapse = ", "), "\n")
            }
        }
        else {
            cellwise_background_mean = apply(norm_adt, 2, function(x) {
                g = mclust::Mclust(x, G = 2, warn = FALSE, verbose = FALSE)
                return(g$parameters$mean[1])
            })
        }
        gc()
        if (isTRUE(use.isotype.control)) {
            noise_matrix = rbind(norm_adt[isotype.control.name.vec, 
                ], cellwise_background_mean)
            get_noise_vector = function(noise_matrix) {
                g = stats::prcomp(t(noise_matrix), scale = TRUE)
                return(g$x[, 1])
            }
            noise_vector = get_noise_vector(noise_matrix)
            norm_adt = limma::removeBatchEffect(norm_adt, covariates = noise_vector)
        }
        else {
            noise_vector = cellwise_background_mean
            norm_adt = limma::removeBatchEffect(norm_adt, covariates = noise_vector)
        }
    }
    if (isTRUE(quantile.clipping)) {
        ql = apply(norm_adt, 1, FUN = stats::quantile, quantile.clip[1])
        qh = apply(norm_adt, 1, FUN = stats::quantile, quantile.clip[2])
        for (i in 1:nrow(norm_adt)) {
            norm_adt[i, ] = ifelse(norm_adt[i, ] < ql[i], ql[i], 
                norm_adt[i, ])
            norm_adt[i, ] = ifelse(norm_adt[i, ] > qh[i], qh[i], 
                norm_adt[i, ])
        }
    }
    if (isTRUE(return.stats)) {
        print("returning stats and results in a list; access normalized matrix with x$dsb_normalized_matrix")
        protein_stats = list(`raw cell matrix stats` = data.frame(cell_mean = apply(adt_log, 
            1, mean), cell_sd = apply(adt_log, 1, sd)), `dsb normalized matrix stats` = data.frame(dsb_mean = apply(norm_adt, 
            1, mean), dsb_sd = apply(adt_log, 1, sd)))
        if (isTRUE(denoise.counts)) {
            technical_stats = cbind(t(noise_matrix), dsb_technical_component = noise_vector)
        }
        else {
            technical_stats = NULL
        }
        ret_obj = list(dsb_normalized_matrix = norm_adt, technical_stats = technical_stats, 
            protein_stats = protein_stats)
        return(ret_obj)
    }
    else {
        return(norm_adt)
    }
}
