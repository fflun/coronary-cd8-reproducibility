# Independent read-only arithmetic verification; no Seurat clustering or neighbor search.
suppressPackageStartupMessages({library(SeuratObject);library(Matrix);library(jsonlite)})
pkg <- 'results/HUMAN_CD8_GRAPH_SEMANTICS_REVISION_01_v1/run01'
out <- 'reports/audits/HUMAN-CD8-GRAPH-SEMANTICS-REVISION-01'
dir.create(out,recursive=TRUE,showWarnings=FALSE)
paths <- c(file.path(pkg,'remote/science/saved_NN_graph.rds'),
           file.path(pkg,'remote/recovery01/recovered_neighbor_sets.rds'),
           file.path(pkg,'remote/recovery01/shadow_snn_v1.rds'))
stopifnot(all(file.info(paths)$size < 10000000), all(file.exists(paths)))
a <- as(readRDS(paths[1]),'dgCMatrix')
k <- readRDS(paths[2])
b <- as(readRDS(paths[3]),'dgCMatrix')
n <- nrow(a)
stopifnot(n==16323L,ncol(a)==n,identical(dim(b),dim(a)),identical(dim(k),c(n,20L)),
          all(a@x==1),all(rowSums(a)==20),all(k>=1 & k<=n))
from_k <- sparseMatrix(i=rep(seq_len(n),each=20L),j=c(t(k)),x=1,dims=c(n,n),dimnames=dimnames(a))
# Independent formula from shared-neighbor counts, not the executor's ComputeSNN call.
common <- tcrossprod(a)
common@x <- common@x/(40-common@x)
common@x[common@x < 1/15] <- 0
expected <- drop0(common)
delta <- drop0(expected-b)
max_error <- if(length(delta@x))max(abs(delta@x)) else 0
checks <- list(
  recovered_neighbors_match_saved_NN=nnzero(from_k-a)==0,
  unique_twenty_neighbors=all(vapply(seq_len(n),function(i)length(unique(k[i,]))==20L,logical(1))),
  ordered_graph_keys_identical=identical(dimnames(a),dimnames(b)),
  independent_SNN_support_exact=nnzero((expected!=0)-(b!=0))==0,
  independent_SNN_weight_tolerance=max_error<1e-14,
  SNN_symmetric=isSymmetric(b),NN_is_directed=nnzero(a-t(a))>0,
  NN_self_preserved=all(diag(a)==1),SNN_self_preserved=all(diag(b)==1))
result <- list(checks=checks,all_passed=all(unlist(checks)),
  n=n,NN_nonzero=nnzero(a),SNN_nonzero=nnzero(b),NN_lower_triangle=nnzero(tril(a,-1)),
  SNN_lower_triangle=nnzero(tril(b,-1)),SNN_max_weight_error=max_error,
  source_RDS_reads=0,small_shadow_RDS_reads=3,new_neighbor_search=FALSE,new_clustering=FALSE,
  method='A*A_transpose; weight=c/(2k-c); prune weight<1/15; exact sparse support + numerical weights',
  local_runtime=list(R=as.character(getRversion()),Matrix=as.character(packageVersion('Matrix')),SeuratObject=as.character(packageVersion('SeuratObject'))))
write_json(result,file.path(out,'independent_graph_recheck.json'),pretty=TRUE,auto_unbox=TRUE,digits=17)
print(result)
stopifnot(result$all_passed)
