# LOESS plots for figure 3
library(dplyr)
library(data.table)
library(ggplot2)
library(RColorBrewer)
library(Matrix)
library(Seurat)
library(egg)


cols = c(brewer.pal(9, "Set1"), brewer.pal(8, "Set2"), brewer.pal(12, "Set3"))

# Paths
data_path = "~/Documents/Jerome/Kirby/HCV"
cleaned_path = file.path(data_path, "2_cleaned_morecells")
sample_info = read.csv(file.path(data_path, "HCV_metadata_August20_2022.csv"), stringsAsFactors = FALSE)

# load metadata
sample_info2 = read.delim(file.path(cleaned_path, "sample_info.tsv"), quote="")
rownames(sample_info) = sample_info$CellID
rownames(sample_info2) = gsub("[.]", "-", sample_info2$CellID)
sample_info = sample_info[rownames(sample_info2),]
remove(sample_info2)
sample_info$sub_epi = paste(sample_info$Subject, sample_info$Epitope, sep = "-")
sample_info$sub_epi_dpi = paste(sample_info$Subject, sample_info$Epitope, sample_info$DPI, sep = "-")

# load and configure GE matrix
clean_norm_scaled_tpm = readMM(file.path(cleaned_path, "norm_scaled_tpm.mtx"))
gene_annotation = read.delim(file.path(cleaned_path, "gene_annotation.tsv"), quote="")
colnames(clean_norm_scaled_tpm) = rownames(sample_info)
rownames(clean_norm_scaled_tpm) = rownames(gene_annotation)

# Remove -ve DPI
sample_info = sample_info[sample_info$DPI >= 0,]
clean_norm_scaled_tpm = clean_norm_scaled_tpm[,colnames(clean_norm_scaled_tpm) %in% rownames(sample_info)]

# Combine metadata and GE into one dataframe
total_matrix = cbind(log10(1+t(clean_norm_scaled_tpm)), sample_info)
colnames(total_matrix)[which(duplicated(colnames(total_matrix)))] = paste0(colnames(total_matrix)[which(duplicated(colnames(total_matrix)))], "_met")


plot_loess_2 = function(df = total_matrix, trajectory, gene_of_interest, use_set1_colours = TRUE, xAxisTitle = NULL, show_points = FALSE, se_opacity = 0.2, plotTitle = NULL, yAxisTitle = "log10(Expression + 1)") {
  df = df[!is.na(df[trajectory]),]
  cols = c(brewer.pal(9, "Set1"), brewer.pal(12, "Set3"))
  if (length(gene_of_interest) > 21) {
    cols = colorRampPalette(cols)[length(gene_of_interest)]
  } else {
    cols = cols[1:length(gene_of_interest)]
  }
  
  tmp = data.frame()
  for (gene in gene_of_interest) {
    if (! gene %in% colnames(df)) {
      print(paste0("Cannot find ", gene))
    } else {
      if (nrow(tmp) == 0) {
        tmp = data.frame(df[trajectory], df[gene], gene)
        colnames(tmp) = c("x", "y", "Genes")
      } else {
        tmp2 = data.frame(df[trajectory], df[gene], gene)
        colnames(tmp2) = c("x", "y", "Genes")
        tmp = rbind(tmp, tmp2)
      }
    }
  }
  
  if (is.null(xAxisTitle)) {
    xAxisTitle = trajectory
  }
  
  if (is.null(plotTitle)) {
    plotTitle = "Loess plot"
  }
  
  p = ggplot(tmp, aes(x,y,color=Genes)) + 
    ggtitle(plotTitle) +
    xlab(xAxisTitle) +
    ylab(yAxisTitle) +
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          panel.background = element_blank(),
          axis.line = element_line(colour = "black"),
          text = element_text(size = 13))
  
  if (use_set1_colours) p = p + scale_color_manual(values = cols) + scale_fill_manual(values = cols)
  if (show_points) p = p + geom_point(aes(fill=Genes))
  
  return(p + geom_smooth(span = 1, se = TRUE, method = "loess", aes(fill=Genes), alpha=se_opacity))
}


pdf(file.path(data_path, "loess_plot_elispot.pdf"), height = 4, width = 6)
plot_loess_2(total_matrix, "ELISPOT", c("IL7R", "FOS", "JUNB", "DUSP1",
                                        "IFNG", "NKG7", "GZMA", "TBX21",
                                        "CD27", "LCK", "HLA-DRA")) +
  ggtitle(NULL) +
  xlab(expression(bold("IFN-"*gamma~"ELISpot (SFU/10"^"6"~"PBMC)"))) +
  ylab(expression(bold("Expression (log"[10]*"(TPM + 1))"))) + 
  scale_colour_manual(values = c(cols[-6][1:9], "green", "yellow"))
dev.off()