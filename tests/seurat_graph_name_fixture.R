# Synthetic graph-name contract only. No real object read, no clustering.
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L)
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(Matrix))
set.seed(20260916)
cells <- paste0("SYNTHETIC_", seq_len(30))
counts <- matrix(sample(1:5, 300, replace=TRUE), nrow=10,
                 dimnames=list(paste0("FAKE_GENE_", seq_len(10)), cells))
object <- CreateSeuratObject(counts=counts)
emb <- matrix(rnorm(90), nrow=30, dimnames=list(cells, paste0("PC_",1:3)))
object[["pca"]] <- CreateDimReducObject(embeddings=emb, key="PC_", assay="RNA")
set.seed(20260916)
one <- FindNeighbors(object, reduction="pca", dims=1:3, k.param=5,
                     graph.name="cd8_snn", verbose=FALSE)
set.seed(20260916)
two <- FindNeighbors(object, reduction="pca", dims=1:3, k.param=5,
                     graph.name=c("cd8_nn","true_snn"), verbose=FALSE)
nn_equal <- identical(as.matrix(one[["cd8_snn"]]), as.matrix(two[["cd8_nn"]]))
snn_equal <- identical(as.matrix(one[["cd8_snn"]]), as.matrix(two[["true_snn"]]))
result <- list(test="Seurat_5.5.1_single_graph_name_semantics", Seurat=as.character(packageVersion("Seurat")),
  SeuratObject=as.character(packageVersion("SeuratObject")), R=R.version.string,
  synthetic_cells=30, no_real_RDS=TRUE, no_clustering=TRUE,
  single_named_graph_equals_NN=nn_equal, single_named_graph_equals_SNN=snn_equal,
  observed_single_weights=sort(unique(one[["cd8_snn"]]@x)),
  true_SNN_has_fractional_weights=any(two[["true_snn"]]@x != 1),
  pass=nn_equal && !snn_equal)
jsonlite::write_json(result, args[1], pretty=TRUE, auto_unbox=TRUE)
stopifnot(result$pass)
cat("SYNTHETIC_GRAPH_CONTRACT_CONFIRMED\n")
