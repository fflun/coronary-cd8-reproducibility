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
<bytecode: 0x604a9517c158>
<environment: namespace:Seurat>
attr(,"Seurat.method")
[1] "integration"
