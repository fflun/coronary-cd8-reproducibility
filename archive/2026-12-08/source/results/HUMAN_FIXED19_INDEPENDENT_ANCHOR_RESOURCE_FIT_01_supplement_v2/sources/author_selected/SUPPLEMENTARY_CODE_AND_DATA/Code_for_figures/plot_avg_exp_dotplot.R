library(dplyr)
library(ggplot2)
library(cowplot)
library(RColorBrewer)
library(Matrix)
library(Seurat)
library(data.table)
library(SingleCellExperiment)
library(data.table)
library(scater)
library(scales)
library(ggsignif)
library(ggpubr)
library(immunarch)
source("~/Documents/Jerome/Kirby/HCV/metadata_colours.R")

# Paths
data_path = "~/Documents/Jerome/Kirby/HCV"
inpath = file.path(data_path, "TF_dotplots")
sct_data_path = file.path(data_path, "sct_combine")

# load metadata
sample_info = read.csv(file.path(data_path, "HCV_metadata_August20_2022.csv"), stringsAsFactors = FALSE)
rownames(sample_info) = sample_info$CellID

# Load GEX
sct_matrix <- readMM(file.path(sct_data_path, "matrix.mtx"))
gene_annotation <- read.delim(file.path(sct_data_path, "genes.tsv"), quote="", header = F)
barcodes <- read.delim(file.path(sct_data_path, "barcodes.tsv"), quote="", header = F)
colnames(sct_matrix) = barcodes$V1
rownames(sct_matrix) = gene_annotation$V1

# Remove -ve DPI
sample_info = sample_info[sample_info$DPI >= 0,]  
sample_info = sample_info[colnames(sct_matrix),]

# Combine metadata and GE into one dataframe
total_matrix = cbind(log10(1+t(sct_matrix)), sample_info)
colnames(total_matrix)[which(duplicated(colnames(total_matrix)))] = paste0(colnames(total_matrix)[which(duplicated(colnames(total_matrix)))], "_met")

TF_to_show = c(
  "ID2",
  "NFATC2",
  "NFAT5",
  "TCF7",
  "BATF",
  "FOXP1",
  "IRF2",
  "KLF6",
  "FOS",
  "STAT3",
  "PRDM1",
  "NR4A2",
  "KLF3",
  "STAT4",
  "JUNB",
  "CREM",
  "TOX",
  "FOSB",
  "NFATC1",
  "GATA3",
  "RUNX1",
  "NFATC3",
  "SATB1",
  "LEF1",
  "BCL6",
  "KLF2",
  "TBX21",
  "TOX4",
  "JUN",
  "STAT1",
  "IRF1"
)

dot_plot_pdf = function(df, cluster_column, genes, filename, additions = NULL) {
  dot_plot_data = data.frame()
  df = df[!is.na(df[[cluster_column]]),]
  for (c in unique(df[[cluster_column]])) {
    for (g in intersect(genes, colnames(df))) {
      tmp = df[df[[cluster_column]] == c, g]
        dot_plot_data = rbind(dot_plot_data, data.frame("gene" = g,
                                                        "cluster" = c,
                                                        "avg_exp" = mean(tmp[tmp > 0], na.rm = T),
                                                        "median_exp" = median(tmp[tmp > 0], na.rm = T),
                                                        "avg_exp_inc_zero" = mean(tmp, na.rm = T),
                                                        "median_exp_inc_zero" = median(tmp, na.rm = T),
                                                        "perc_exp" = length(tmp[tmp > 0])/length(tmp)))
      
    }
  }

  dot_plot_data$cluster = factor(dot_plot_data$cluster, levels = unique(dot_plot_data$cluster))
  
  # order genes by colours per cluster
  tmp = as.data.table(dot_plot_data)
  tmp = tmp[,.SD[which.max(avg_exp)],by=gene]
  gene_order = as.character(tmp[order(-tmp$cluster, tmp$avg_exp),]$gene)
  dot_plot_data$gene <- factor(dot_plot_data$gene, levels = gene_order)
  print(dot_plot_data)
  
  g1 = ggplot(dot_plot_data, aes(as.factor(cluster), gene, size=perc_exp, color = avg_exp)) +
    geom_point() +
    theme_bw() +
    theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
          panel.background = element_blank(), axis.line = element_line(colour = "black")) +
    labs(color = "Avg. Expression", size=("% Expressed"), x=NULL, y= NULL) +
    scale_color_gradientn(colours = c("navy", purple, "orange", red))
  
  if (max(nchar(as.character(dot_plot_data$cluster)),na.rm = T) > 3) {
    g1 = g1 + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1, face = "bold"))
  }
  
  if (!is.null(additions)) {
    g1 = g1 + additions
  }
  
  pdf(file.path(inpath, filename),
      height = length(gene_order)/5.5 + # for number of genes
        2, # for axis labels and title
      width = (length(unique(dot_plot_data$cluster)) * 0.28) + # for clusters
        1.18 + 0.45 + # For legend + whitespace
        max(nchar(gene_order)) *0.08 # for gene names
  )
  print(g1)
  dev.off()
}


dot_plot_pdf(total_matrix, "MemLike", TF_to_show, filename = "TF_phenotype.pdf",
             additions = scale_x_discrete(limits = c("Ex", "PD-1int CD127low", "ML", "Mem", "PD-1low CD127low"),
                                                                     labels = c(bquote(bold("T"["EX"])),
                                                                                bquote(bold("T"["PINT"])),
                                                                                bquote(bold("T"["ML"])),
                                                                                bquote(bold("T"["MEM"])),
                                                                                bquote(bold("T"["EFF"])))))
