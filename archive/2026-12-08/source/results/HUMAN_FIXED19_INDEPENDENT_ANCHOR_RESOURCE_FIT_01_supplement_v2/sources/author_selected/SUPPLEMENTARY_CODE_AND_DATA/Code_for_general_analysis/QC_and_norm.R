####
# This script creates gene metadata, loads cell metadata and saves them to the data folder.
####

# Parameters
data_path <- "~/Documents/Jerome/Kirby/HCV"

# Load packages
library(SingleCellExperiment)
library(Seurat)
library(scater)
library(scran)
library(Matrix)
library(ggpubr)
library(tidyverse)

# Paths
raw_path <- file.path(data_path, "1_raw")
cleaned_path <- file.path(data_path, "2_cleaned_morecells")

# Load raw data
raw_counts <- readMM(file.path(raw_path, "counts.mtx.gz"))
raw_tpm <- readMM(file.path(raw_path, "tpm.mtx.gz"))
raw_scaled_tpm <- readMM(file.path(raw_path, "scaled_tpm.mtx.gz"))
sample_info <- read.delim(file.path(raw_path, "sample_info.tsv"), quote="")
gene_annotation <- read.delim(file.path(raw_path, "gene_annotation.tsv"), quote="")
colnames(raw_counts) <- colnames(raw_tpm) <- colnames(raw_scaled_tpm) <- rownames(sample_info)
rownames(raw_counts) <- rownames(raw_tpm) <- rownames(raw_scaled_tpm) <- rownames(gene_annotation)

#UPDATED
# Add a column for subject_epitope_timepoint
sample_info$sub_epi_tim <- paste(sample_info$Subject, 
                                 sample_info$Epitope, 
                                 sample_info$DPI, sep = "_")

sce.raw <- SingleCellExperiment(
  assays=c(counts=raw_counts, tpm=raw_tpm, scaled_tpm=raw_scaled_tpm),
  colData=sample_info,
  rowData=gene_annotation
)

# Remove genes with no data to speed processing
sce.raw <- sce.raw[rowSums(counts(sce.raw) != 0) > 0,]

# Pre QC plots
sce.raw <- addPerCellQC(sce.raw, exprs_values="counts",
                        subsets=list(Mito=grep("MT-", rownames(sce.raw))))
logcounts(sce.raw) <- log2(counts(sce.raw) + 1)
sce.raw <- runPCA(sce.raw)
plotReducedDim(sce.raw, "PCA", colour_by="batch.sequence", size_by="detected")
vars <- getVarianceExplained(sce.raw, 
                             variables=c("batch.sequence", "detected", "sum", 
                                         "Subject", "DPI", "Epitope"))
plotExplanatoryVariables(vars)
plotExplanatoryPCs(sce.raw, variables=c("detected", "sum"))

###
# Cell QC
###

# Initial plots 
#  - 25% looks like a god cutoff for mitochondrial percentage
#  - There seems to be differences in efficiency between batches, so total count and gene
#     count filtering will have to be done per batch
#  - Will not do any filtering on batch 8 as there are too few cell and no obvious outliers
plotColData(sce.raw, x="sum", y="subsets_Mito_percent", 
            colour_by="Bulk_Curtis", other_fields="batch.sequence")  + 
  facet_wrap(~batch.sequence)
plotColData(sce.raw, x="detected", y="subsets_Mito_percent", 
            colour_by="Bulk_Curtis", other_fields="batch.sequence")  + 
  scale_x_log10() +
  facet_wrap(~batch.sequence)

# For each batch, filter out cells with > 25% mitochondrial genes, 
#  total count or no. genes outside quantile range 5%-95%,
#  total count below 100,000 or no. gene below 500,
#  no. gene above 25th percentile for bulk sample no. genes,
#  and bulk samples.
colData(sce.raw)$use <- NA
for(batch_name in sort(unique(colData(sce.raw)$batch.sequence))) {
  batch <- colData(sce.raw)$batch.sequence == batch_name
  sce.raw.batch <- sce.raw[,batch]
  if (ncol(sce.raw.batch) > 50) {
    cutoffs <- list(mito=30, #UPDATED
                    sum_min=30000, #UPDATED
                    sum_max=quantile(colData(sce.raw.batch)$sum, 0.98), #UPDATED
                    detected_min=400, #UPDATED
                    detected_max=quantile(colData(sce.raw.batch)$detected, 0.98)) #UPDATED
    #mito=25,
    #sum_min=quantile(colData(sce.raw.batch)$sum, 0.05) %>% max(100000),
    #sum_max=quantile(colData(sce.raw.batch)$sum, 0.95), 
    #detected_min=quantile(colData(sce.raw.batch)$detected, 0.05) %>% max(500),
    #detected_max=quantile(colData(sce.raw.batch)$detected, 0.95))
    bulk_detected <- colData(sce.raw.batch)[colData(sce.raw.batch)$Bulk_Curtis,"detected"]
    if (quantile(bulk_detected, 0.25) < cutoffs$detected_max) {
      cat("detected_max adjusted down from", cutoffs$detected_max, "to cover 75% of bulks.\n")
      cutoffs$detected_max <- quantile(bulk_detected, 0.25)
    }
  } else {
    # Batch too small - skip (Batch 8)
    cutoffs <- list(mito=25, sum_min=0, sum_max=2e7, detected_min=0, detected_max=1e4)
  }
  cat("Cutoffs for batch", batch_name, "\n")
  print(cutoffs %>% as.data.frame(row.names=""))
  # p <- ggarrange(
  #   plotColData(sce.raw.batch, x="sum", y="subsets_Mito_percent", 
  #               colour_by="Bulk_Curtis", other_fields="batch.sequence") +
  #     geom_hline(yintercept=cutoffs$mito) +
  #     geom_vline(xintercept=cutoffs$sum_min) +
  #     geom_vline(xintercept=cutoffs$sum_max),
  #   plotColData(sce.raw.batch, x="detected", y="subsets_Mito_percent", 
  #               colour_by="Bulk_Curtis", other_fields="batch.sequence")  + 
  #     scale_x_log10() +
  #     geom_hline(yintercept=cutoffs$mito) +
  #     geom_vline(xintercept=cutoffs$detected_min) +
  #     geom_vline(xintercept=cutoffs$detected_max),
  #   nrow=1, ncol=2, common.legend=T, legend="bottom") 
  # p <- annotate_figure(p, top=paste("Batch", batch_name))
  # print(p)
  colData(sce.raw)[batch,"use"] <- 
    colData(sce.raw.batch)$subsets_Mito_percent < cutoffs$mito &
    colData(sce.raw.batch)$sum > cutoffs$sum_min &
    colData(sce.raw.batch)$sum < cutoffs$sum_max & 
    colData(sce.raw.batch)$detected > cutoffs$detected_min &
    colData(sce.raw.batch)$detected < cutoffs$detected_max &
    colData(sce.raw.batch)$Bulk_Curtis == F
}

table(colData(sce.raw)$use, useNA="always")
stopifnot(sum(is.na(colData(sce.raw)$use)) == 0)

# Remove filtered cells
sce.qc <- sce.raw[,colData(sce.raw)$use]

#UPDATED
checking1 <- data.frame(beforeQC = table(sce.raw$sub_epi_tim),
                        afterQC = table(sce.qc$sub_epi_tim))
checking2 <- data.frame(beforeQC = table(sce.raw$batch.sequence),
                        afterQC = table(sce.qc$batch.sequence))
sum(sce.qc$Disease_Outcome == "Chronic")
sum(ncol(sce.qc))

###
# Normalisation
###

# Normalise counts using scran with clustering
qclust <- quickCluster(sce.qc, min.size=100, assay.type="counts")
table(qclust)
sce.norm <- computeSumFactors(sce.qc, clusters=qclust, assay.type="counts")
sce.norm <- logNormCounts(sce.norm, exprs_values="counts", log=F)
logcounts(sce.norm) <- log2(normcounts(sce.norm) + 1)

# Repeat the normalisation using scaled TPMs
qclust2 <- quickCluster(sce.qc, min.size=100, assay.type="scaled_tpm")
table(qclust2)
sce.norm.st <- computeSumFactors(sce.qc, clusters=qclust2, assay.type="scaled_tpm")
sce.norm.st <- logNormCounts(sce.norm.st, exprs_values="scaled_tpm", log=F)
cor(sizeFactors(sce.norm), sizeFactors(sce.norm.st))
assay(sce.norm, "norm_scaled_tpm") <- normcounts(sce.norm.st)

###
# Gene Selection
###

# Start by removing gene expressed in less than 1% of cells
sce.clean <- sce.norm[rowSums(counts(sce.norm) != 0) > ncol(sce.norm)/100,]

# Drop the data into Seurat so we can us its FindVariableFeatures method.
seurat_norm <- CreateSeuratObject(counts=assay(sce.clean, "norm_scaled_tpm"))
seurat_norm <- AddMetaData(seurat_norm, as.data.frame(colData(sce.clean)))
seurat_norm[["RNA"]] <- AddMetaData(seurat_norm[["RNA"]], as.data.frame(rowData(sce.clean)))

# Rank genes by variability
seurat_norm <- FindVariableFeatures(seurat_norm, selection.method = "vst", nfeatures = 7500)
top10_var_genes <- head(VariableFeatures(seurat_norm), 10)
var_gene_plot <- VariableFeaturePlot(seurat_norm) %>% 
  LabelPoints(points = top10_var_genes, repel = TRUE)
print(var_gene_plot)
hvf_info <- HVFInfo(seurat_norm)
hvf_info$rank <- rank(-hvf_info$variance.standardized, ties.method="first")

# Add metadata for gene varaibility
rowData(sce.clean)$mean <- hvf_info$mean
rowData(sce.clean)$variance <- hvf_info$variance
rowData(sce.clean)$variance_standardised <- hvf_info$variance.standardized
rowData(sce.clean)$variance_rank <- hvf_info$rank

# Post QC plots
sce.clean <- runPCA(sce.clean)
plotReducedDim(sce.clean, "PCA", colour_by="batch.sequence", size_by="detected")
vars <- getVarianceExplained(sce.clean, 
                             variables=c("batch.sequence", "detected", "sum", 
                                         "Subject", "DPI", "Epitope"))
plotExplanatoryVariables(vars)
plotExplanatoryPCs(sce.clean, variables=c("detected", "sum"))

# Plot some UMAPs
colData(sce.clean)$library_size <- colData(sce.clean)$sum
colData(sce.clean)$gene_count <- colData(sce.clean)$detected
colData(sce.clean)$batch.sequence <- factor(colData(sce.clean)$batch.sequence)
#pdf("Umap_all_data_normcounts_log.pdf", width=7, height=6)
#logcounts(sce.clean) <- log2(assay(sce.clean, "norm_scaled_tpm") + 1)
sce.clean <- runUMAP(sce.clean)
vars_to_umap <- c("batch.sequence", "Subject", "DPI", "Epitope", 
                  "library_size", "gene_count", "CD45RA", "CD45RA_MFI",
                  "CCR7", "CCR7_MFI", "GZMA", "GZMH")
for (v in vars_to_umap) {
  p <- plotReducedDim(sce.clean, dimred="UMAP", colour_by=v)
  print(p)
}
#dev.off()

###
# Save Results
###

writeMM(counts(sce.clean), file.path(cleaned_path, "counts.mtx"))
writeMM(normcounts(sce.clean), file.path(cleaned_path, "normcounts.mtx"))
writeMM(assay(sce.clean, "scaled_tpm"), file.path(cleaned_path, "scaled_tpm.mtx"))
writeMM(assay(sce.clean, "norm_scaled_tpm"), file.path(cleaned_path, "norm_scaled_tpm.mtx"))
clean_gene_annotation <- gene_annotation[rownames(sce.clean),]
clean_gene_annotation$mean <- rowData(sce.clean)$mean
clean_gene_annotation$variance <- rowData(sce.clean)$variance
clean_gene_annotation$variance_standardised <- rowData(sce.clean)$variance_standardised
clean_gene_annotation$variance_rank <- rowData(sce.clean)$variance_rank
write.table(clean_gene_annotation, file.path(cleaned_path, "gene_annotation.tsv"), sep="\t", quote=F)
clean_sample_info <- sample_info[colnames(sce.clean),]
clean_sample_info$raw_library_size <- colData(sce.clean)$sum
clean_sample_info$raw_gene_count <- colData(sce.clean)$detected
write.table(clean_sample_info, file.path(cleaned_path, "sample_info.tsv"), sep="\t", quote=F)