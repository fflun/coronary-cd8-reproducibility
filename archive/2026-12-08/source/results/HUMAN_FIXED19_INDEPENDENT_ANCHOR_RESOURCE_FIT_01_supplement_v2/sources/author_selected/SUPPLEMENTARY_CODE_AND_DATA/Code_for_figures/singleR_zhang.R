library(SingleCellExperiment)
library(Seurat)
library(scater)
library(scran)
library(SingleR)
library(RColorBrewer)
library(ggplot2)
library(Matrix)
library(plyr)
library(tidyverse)

# Parameters
data_path <- "~/Documents/Jerome/Kirby/HCV"

# Load utility functions
source(file.path(data_path, "SingleR_external_data_funcs.R"))

# Paths
sct_data_path = file.path(data_path, "sct_combine")
output_path <- file.path(data_path, "SingleR")
external_data_path <- file.path(data_path, "SingleR")

# Load Zhang data
sce_zhang <-  readRDS(file.path(external_data_path, "sce_zhang_cd8.rds"))

# load metadata
sample_info = read.csv(file.path(data_path, "HCV_metadata_August20_2022.csv"), stringsAsFactors = FALSE)
rownames(sample_info) = sample_info$CellID

sct_matrix <- readMM(file.path(sct_data_path, "matrix.mtx"))
gene_annotation <- read.delim(file.path(sct_data_path, "genes.tsv"), quote="", header = F)
barcodes <- read.delim(file.path(sct_data_path, "barcodes.tsv"), quote="", header = F)
colnames(sct_matrix) = barcodes$V1
rownames(sct_matrix) = gene_annotation$V1

# Remove -ve DPI
sample_info = sample_info[sample_info$DPI >= 0,]  
sample_info = sample_info[colnames(sct_matrix),]

# Create SingleCellExperiment with normalised data
sce_hcv <- SingleCellExperiment(
  assays=c(counts=sct_matrix),
  colData=sample_info,
  rowData=rownames(sct_matrix)
)
logcounts(sce_hcv) <- log2(counts(sce_hcv) + 1)

# Filter both datasets to common genes
common_genes <- rownames(sce_zhang)[rownames(sce_zhang) %in% rownames(sce_hcv)]
common_genes <- common_genes[!grepl("^TR[A|B|G|D][V|J|C]", common_genes)]
sce_zhang <- sce_zhang[common_genes,]
sce_hcv <- sce_hcv[common_genes,]

# Execute SingleR
annotation <- SingleR(test=logcounts(sce_hcv),ref=logcounts(sce_zhang),labels=sce_zhang$majorCluster,quantile = 0.8)
annotation$CellID = rownames(annotation)

stopifnot(all(rownames(annotation) == colnames(sce_hcv)))

write.csv(data.frame(annotation), file.path(output_path, "zhang_annotation_no_tcr.csv"), row.names = F, quote = F)
annotation = read.csv(file.path(output_path, "zhang_annotation_no_tcr.csv"))

new_met = merge(sample_info, as.data.frame(annotation[c('CellID', 'pruned.labels')]),by='CellID')
new_met$pruned.labels %>% revalue(c(
  'C01_CD8.LEF1'='Resting (Naïve, Memory)',
  'C02_CD8.CX3CR1'='Effector Memory',
  'C03_CD8.SLC4A10'='MAIT',
  'C04_CD8.LAYN'='Exhausted',
  'C05_CD8.GZMK'='Transitional'
)) -> new_met$pruned.labels

pdf(file.path(output_path, "New_zhang_subsets_no_tcr.pdf"), height = 4, width = 8)
ggplot(new_met %>% filter(!is.na(MemLike)), aes(MemLike, y=..count.., fill=pruned.labels)) +
  geom_bar(position=position_fill()) +
  theme_classic() +
  scale_fill_manual(values=brewer.pal(8, "Set2")) +
  theme(axis.text.x = element_text(angle=90,hjust=1,vjust=0.5)) +
  labs(x="Phenotype",y='Frequency',fill="Zhang subset") +
  scale_x_discrete(limits = c("Ex", "PD-1int CD127low", "ML", "Mem", "PD-1low CD127low"),
                   labels = c(bquote(bold("T"["EX"])),
                              bquote(bold("T"["PINT"])),
                              bquote(bold("T"["ML"])),
                              bquote(bold("T"["MEM"])),
                              bquote(bold("T"["EFF"]))))
egg::ggarrange(
  ggplot(new_met %>% filter(!is.na(Disease_Stage)), aes(Disease_Stage, y=..count.., fill=pruned.labels)) +
    geom_bar(position=position_fill()) +
    theme_classic() +
    scale_fill_manual(values=brewer.pal(8, "Set2")) +
    labs(x="Disease Stage",y='Frequency',fill="Zhang Subset"),
  ggplot(new_met %>% filter(!is.na(Disease_Outcome)), aes(Disease_Outcome, y=..count.., fill=pruned.labels)) +
    geom_bar(position=position_fill()) +
    theme_classic() +
    scale_fill_manual(values=brewer.pal(8, "Set2")) +
    labs(x="Disease Outcome",y='Frequency',fill="Zhang Subset"),
  ncol = 2, nrow = 1)

ggplot(new_met %>% filter(!is.na(New_Ch_PAGA__NOINT_Clusters)), aes(factor(New_Ch_PAGA__NOINT_Clusters, levels = 0:12), y=..count.., fill=pruned.labels)) +
  geom_bar(position=position_fill()) +
  theme_classic() +
  scale_fill_manual(values=brewer.pal(8, "Set2")) +
  labs(x="Chronic PAGA clusters",y='Frequency',fill="Zhang Subset")

ggplot(new_met %>% filter(!is.na(integrated_snn_res.1)), aes(as.character(integrated_snn_res.1), y=..count.., fill=pruned.labels)) +
  geom_bar(position=position_fill()) +
  theme_classic() +
  scale_fill_manual(values=brewer.pal(8, "Set2")) +
  labs(x="Clusters",y='Frequency',fill="Zhang Subset")
dev.off()