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

# Load Miller data
seurat_miller <-  readRDS(file.path(external_data_path, "Miller_Sen_NI_Cl13_dataset.RDS"))
seurat_miller <- UpdateSeuratObject(seurat_miller)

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

# Find common genes between Miller and HCV. Exclude TCR genes.
sce_miller <- as.SingleCellExperiment(seurat_miller)
remove(seurat_miller)

mouse_human_genes = read.csv("http://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt",sep="\t")

mouse_genes = merge(data.frame("Symbol" = rownames(sce_miller)), mouse_human_genes[mouse_human_genes$Common.Organism.Name=="mouse, laboratory", c('Symbol', 'DB.Class.Key')], by='Symbol',all.x=T,all.y=F)
mouse_genes = mouse_genes %>% filter(!is.na(DB.Class.Key))
merged_mouse_genes = merge(mouse_genes, mouse_human_genes[mouse_human_genes$Common.Organism.Name=="human",] %>% dplyr::select(Symbol, DB.Class.Key), by='DB.Class.Key',all.x=T, all.y=F)
colnames(merged_mouse_genes) = c("Key", "mid", "hid")
# merged_mouse_genes = merged_mouse_genes %>% filter(! hid %like% "^TR[A|B|G|D][V|J|C]")
sce_miller = sce_miller[merged_mouse_genes$mid,]
rownames(sce_miller) = merged_mouse_genes$hid

common_genes = intersect(rownames(sce_miller), rownames(sce_hcv))
sce_hcv = sce_hcv[common_genes,]
sce_miller = sce_miller[common_genes,]


# DimPlot(seurat_miller)
sce_miller$ident <- plyr::revalue(sce_miller$ident, c("0"="Effector-like",
                                                      "1"="Terminally Exh.",
                                                      "2"="Progenitor Exh.",
                                                      "3"="Proliferating",
                                                      "4"="Unknown"))
sce_miller <- sce_miller[,sce_miller$ident != "Unknown"]
sce_miller$ident <- droplevels(sce_miller$ident)

# Execute SingleR
annotation <- SingleR(test=logcounts(sce_hcv),ref=logcounts(sce_miller),labels=sce_miller$ident,quantile = 0.8)
stopifnot(all(rownames(annotation) == colnames(sce_hcv)))
annotation$CellID = rownames(annotation)
write.csv(data.frame(annotation), file.path(output_path, "miller_annotation_with_tcr_sct_combine.csv"), row.names = F, quote = F)
annotation = read.csv(file.path(output_path, "miller_annotation_with_tcr_sct_combine.csv"))
new_met = merge(sample_info, as.data.frame(annotation[c('CellID', 'pruned.labels')]),by='CellID')


pdf(file.path(output_path, "New_miller_subsets_with_tcr_genes.pdf"), height = 4)
  ggplot(new_met %>% filter(!is.na(MemLike)), aes(MemLike, y=..count.., fill=pruned.labels)) +
    geom_bar(position=position_fill()) +
    theme_classic() +
    theme(axis.text.x = element_text(angle=90,hjust=1,vjust=0.5)) +
    labs(x="Phenotype",y='Frequency',fill="Miller Subset") +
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
    labs(x="Disease Stage",y='Frequency',fill="Miller Subset"),
  ggplot(new_met %>% filter(!is.na(Disease_Outcome)), aes(Disease_Outcome, y=..count.., fill=pruned.labels)) +
    geom_bar(position=position_fill()) +
    theme_classic() +
    labs(x="Disease Outcome",y='Frequency',fill="Miller Subset"),
  ncol = 2, nrow = 1)

ggplot(new_met %>% filter(!is.na(New_Ch_PAGA__NOINT_Clusters)), aes(factor(New_Ch_PAGA__NOINT_Clusters, levels = 0:12), y=..count.., fill=pruned.labels)) +
  geom_bar(position=position_fill()) +
  theme_classic() +
  labs(x="Chronic PAGA clusters",y='Frequency',fill="Miller Subset")

ggplot(new_met %>% filter(!is.na(integrated_snn_res.1)), aes(as.character(integrated_snn_res.1), y=..count.., fill=pruned.labels)) +
  geom_bar(position=position_fill()) +
  theme_classic() +
  labs(x="Clusters",y='Frequency',fill="Miller Subset")
dev.off()