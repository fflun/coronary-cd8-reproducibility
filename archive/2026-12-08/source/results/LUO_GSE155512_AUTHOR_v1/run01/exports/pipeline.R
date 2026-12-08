args <- commandArgs(TRUE)
phase <- args[1]
setwd(args[2])
.libPaths(c('task_library', '/home/data/t130627/R_libs', .libPaths()))
suppressPackageStartupMessages({
  library(Seurat); library(harmony); library(Matrix)
  library(data.table); library(jsonlite); library(digest); library(reticulate)
})
options(warn=1, mc.cores=1)
future::plan('sequential')
setDTthreads(4)
cfg <- fromJSON('config.json')
seed <- as.integer(cfg$seed)
set.seed(seed)
panel <- cfg$panel
check <- function(value, label) {
  if (!isTRUE(value)) stop(paste('CHECK_FAIL', label))
  cat('PASS', label, '\n'); flush.console()
}
step <- function(label) {cat('STAGE', label, as.character(Sys.time()), '\n'); flush.console()}
hashes <- function() {
  paths <- c('pipeline.R','config.json','author_GSE155512.R','evidence_methods.R')
  as.list(vapply(paths, function(p) digest(file=p, algo='sha256'), character(1)))
}
check(as.character(packageVersion('Seurat'))==cfg$versions$Seurat, 'Seurat_version')
check(as.character(packageVersion('harmony'))==cfg$versions$harmony, 'Harmony_version')
use_python(Sys.getenv('RETICULATE_PYTHON'), required=TRUE)
py_run_string("import umap, numba, importlib.metadata as im\nassert im.version('umap-learn')=='0.5.12'\nassert numba.get_num_threads()==1")
for (line in parse('evidence_methods.R')) {
  if (is.call(line) && identical(line[[1]], as.name('<-')) && as.character(line[[2]]) %in% c('markers','gzwrite')) eval(line, .GlobalEnv)
}
record_environment <- function(prefix) {
  capture.output(sessionInfo(), file=paste0(prefix, '_sessionInfo.txt'))
  packages <- loadedNamespaces()
  fwrite(data.frame(package=packages,version=vapply(packages,function(p) as.character(packageVersion(p)),character(1)),path=vapply(packages,find.package,character(1))),paste0(prefix,'_R_versions.csv'))
  capture.output(getS3method('RunUMAP','Seurat'),getS3method('RunUMAP','default'),getS3method('RunHarmony','Seurat'),harmony::harmony_options,file=paste0(prefix,'_interfaces.R'))
  write_json(list(hashes=hashes(),umap_default_reduction=formals(getS3method('RunUMAP','Seurat'))$reduction),paste0(prefix,'_method.json'),auto_unbox=TRUE,pretty=TRUE)
}
read_samples <- function(files, synthetic=FALSE) {
  objects <- list(); info <- list()
  for (i in seq_along(files)) {
    step(paste('read_sample', i))
    tab <- read.table(files[i],header=TRUE,sep='\t',check.names=TRUE)
    check('gene' %in% names(tab),'gene_column')
    genes <- as.character(tab$gene)
    check(!anyNA(genes) && !anyDuplicated(genes), 'unique_genes')
    tab$gene <- NULL
    mat <- as.matrix(tab); rownames(mat) <- genes
    check(is.numeric(mat) && all(is.finite(mat)) && all(mat>=0) && all(mat==floor(mat)), 'integer_UMI')
    check(!anyDuplicated(colnames(mat)), 'unique_sample_barcodes')
    project <- c('004','005','006')[i]
    object <- CreateSeuratObject(as(mat,'dgCMatrix'),project=project,min.cells=0,min.features=0)
    objects[[i]] <- object
    info[[i]] <- data.frame(sample=project,genes=nrow(mat),cells=ncol(mat),file=basename(files[i]))
    rm(tab,mat,object); gc()
  }
  merged <- merge(x=objects[[1]],y=objects[-1],add.cell.ids=c('004','005','006'))
  merged <- JoinLayers(merged,assay='RNA')
  fwrite(rbindlist(info),'input_dimensions.csv')
  merged
}
author_qc <- function(alldata) {
  alldata <- PercentageFeatureSet(alldata,'^MT-',col.name='percent_mito')
  alldata <- PercentageFeatureSet(alldata,'^RP[SL]',col.name='percent_ribo')
  alldata <- PercentageFeatureSet(alldata,'^HB[^(P)]',col.name='percent_hb')
  before <- alldata[[]]
  selected_c <- WhichCells(alldata,expression=nFeature_RNA>200)
  # Test the author's legacy object arithmetic before applying the Assay5 adapter.
  legacy <- tryCatch(Matrix::rowSums(alldata),error=function(e) conditionMessage(e))
  counts <- GetAssayData(alldata,assay='RNA',layer='counts')
  if (is.numeric(legacy) && length(legacy)==nrow(counts)) {
    selected_f <- rownames(alldata)[legacy>10]
    adapter <- 'legacy object rowSums succeeded'
  } else {
    selected_f <- rownames(alldata)[Matrix::rowSums(counts)>10]
    adapter <- paste('Assay5 counts adapter for Matrix::rowSums(Seurat):',paste(legacy,collapse=' '))
  }
  data.filt <- subset(alldata,features=selected_f,cells=selected_c)
  selected_mito <- WhichCells(data.filt,expression=percent_mito<0.2)
  selected_ribo <- WhichCells(data.filt,expression=percent_ribo>0.05)
  before$barcode <- rownames(before)
  before$selected_nFeature <- before$barcode %in% selected_c
  before$kept_author <- before$barcode %in% colnames(data.filt)
  before$unused_selected_mito <- before$barcode %in% selected_mito
  before$unused_selected_ribo <- before$barcode %in% selected_ribo
  fwrite(before,'cell_QC_flow.csv')
  write_json(list(cells_before=ncol(alldata),cells_after=ncol(data.filt),genes_before=nrow(alldata),genes_after=nrow(data.filt),unused_mito_list=length(selected_mito),unused_ribo_list=length(selected_ribo),rowSums_adapter=adapter),'QC_receipt.json',auto_unbox=TRUE,pretty=TRUE)
  data.filt
}
fit_author <- function(alldata) {
  DefaultAssay(alldata) <- 'RNA'
  step('NormalizeData_and_HVG1500')
  alldata <- NormalizeData(alldata,verbose=FALSE)
  alldata <- FindVariableFeatures(alldata,selection.method='vst',nfeatures=1500,loess.span=.3,clip.max='auto',num.bin=20,binning.method='equal_width',verbose=FALSE)
  check(length(VariableFeatures(alldata))==1500,'HVG1500')
  alldata <- ScaleData(alldata,features=rownames(alldata),verbose=FALSE)
  step('PCA50_and_Harmony_author_defaults')
  alldata <- RunPCA(alldata,features=VariableFeatures(alldata),npcs=50,seed.use=seed,verbose=FALSE)
  alldata <- RunHarmony(alldata,'orig.ident',plot_convergence=FALSE)
  alldata <- FindNeighbors(alldata,dims=1:10,k.param=20,reduction='harmony',verbose=FALSE)
  alldata <- FindClusters(alldata,resolution=.5,random.seed=seed,verbose=FALSE)
  saveRDS(alldata,paste0(phase,'_after_graph.rds'))
  step('UMAP_original_call_without_reduction_argument')
  alldata <- RunUMAP(alldata,dims=1:10,umap.method='umap-learn',n.epochs=200,n.neighbors=50,min.dist=.5,seed.use=seed,verbose=FALSE)
  command <- alldata@commands[['RunUMAP.RNA.pca']]
  # Verify the actual recorded input, rather than infer it from plotting shape.
  if (is.null(command)) {
    umap_commands <- alldata@commands[grepl('RunUMAP',names(alldata@commands))]
    check(length(umap_commands)==1,'single_UMAP_command')
    command <- umap_commands[[1]]
  }
  write_json(command@params,'actual_UMAP_params.json',auto_unbox=TRUE,pretty=TRUE)
  check(identical(as.character(command@params$reduction),'pca'),'actual_UMAP_uses_PCA')
  check(all(is.finite(Embeddings(alldata,'umap'))),'UMAP_finite')
  alldata
}
export_evidence <- function(object,synthetic=FALSE) {
  counts <- GetAssayData(object,layer='counts')
  md <- object[[]]; md$barcode <- rownames(md); md$sample_batch <- as.character(md$orig.ident); md$dataset <- 'GSE155512'
  labs <- as.character(Idents(object))
  fwrite(data.frame(barcode=colnames(object),cluster=labs,Embeddings(object,'umap')),'embedding.csv')
  fwrite(data.frame(barcode=colnames(object),Embeddings(object,'pca')),'PCA50.csv')
  fwrite(data.frame(barcode=colnames(object),Embeddings(object,'harmony')),'Harmony50.csv')
  fwrite(md,'metadata.csv'); fwrite(data.frame(gene=VariableFeatures(object)),'HVG.csv'); fwrite(data.frame(gene=rownames(object)),'gene_universe.csv')
  found <- intersect(panel,rownames(object))
  write_json(list(author=setdiff(cfg$author_panel,rownames(object)),paper=setdiff(cfg$paper_3_11_panel,rownames(object)),supplementary=setdiff(cfg$supplementary_panel,rownames(object))),'missing_markers.json',auto_unbox=TRUE)
  gzwrite(data.frame(barcode=colnames(object),library_size=Matrix::colSums(counts),t(as.matrix(counts[found,,drop=FALSE])),check.names=FALSE),'marker_counts.csv.gz')
  markers(counts,md,labs,'author')
}
if (phase=='preflight') {
  check(!file.exists('preflight.json'),'fresh_preflight')
  synthetic_dir <- 'synthetic_inputs';dir.create(synthetic_dir)
  genes <- c(cfg$panel,paste0('MT-SYN',1:4),paste0('SYNG',1:2100))
  files <- character()
  for (i in 1:3) {
    mat <- matrix(rpois(length(genes)*160,1.2),nrow=length(genes),dimnames=list(genes,paste0('C',1:160)))
    for (j in 1:4) mat[((j-1)*35+1):(j*35),((j-1)*40+1):(j*40)] <- mat[((j-1)*35+1):(j*35),((j-1)*40+1):(j*40)] + 7
    mat[,160] <- 0;mat[1,160] <- 5
    mat[nrow(mat),] <- 0;mat[nrow(mat),1] <- 1
    file <- file.path(synthetic_dir,paste0(i,'.txt.gz'))
    fwrite(data.frame(gene=genes,mat,check.names=FALSE),file,sep='\t',compress='gzip');files <- c(files,file)
  }
  merged <- read_samples(files,TRUE); object <- author_qc(merged)
  check(ncol(object)==477,'synthetic_QC_expected_members')
  object <- fit_author(object);export_evidence(object,TRUE);record_environment('preflight')
  write_json(list(status='PREFLIGHT_PASS',synthetic_cells=ncol(object),real_input_read=FALSE,hashes=hashes()),'preflight.json',auto_unbox=TRUE,pretty=TRUE)
  quit(status=0)
}
pre <- fromJSON('preflight.json')
check(pre$status=='PREFLIGHT_PASS' && identical(pre$hashes,hashes()),'valid_preflight')
check(!file.exists('science_started.json'),'no_duplicate_science')
inputs <- cfg$samples$filename
paths <- file.path('inputs',inputs)
check(all(file.exists(paths)),'three_raw_files_present')
before <- as.list(vapply(paths,function(p)digest(file=p,algo='sha256'),character(1)))
write_json(list(start=as.character(Sys.time()),input_hashes=before),'science_started.json',auto_unbox=TRUE,pretty=TRUE)
merged <- read_samples(paths); object <- author_qc(merged)
rm(merged);gc()
counts_hash <- digest(GetAssayData(object,layer='counts'),algo='sha256')
object <- fit_author(object);export_evidence(object)
check(digest(GetAssayData(object,layer='counts'),algo='sha256')==counts_hash,'counts_preserved_after_upstream')
saveRDS(object,'author_alldata.rds');record_environment('scientific')
after <- as.list(vapply(paths,function(p)digest(file=p,algo='sha256'),character(1)))
check(identical(before,after),'raw_inputs_unchanged')
write_json(list(status='COMPLETE',cells=ncol(object),genes=nrow(object),clusters=length(unique(Idents(object))),input_hashes=before,counts_hash=counts_hash,hashes=hashes(),scope=cfg$scope),'done.json',auto_unbox=TRUE,pretty=TRUE)
