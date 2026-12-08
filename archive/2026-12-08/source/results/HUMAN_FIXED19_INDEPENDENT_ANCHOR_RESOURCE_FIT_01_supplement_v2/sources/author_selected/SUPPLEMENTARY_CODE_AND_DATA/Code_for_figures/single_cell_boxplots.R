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
cleaned_path = file.path(data_path, "2_cleaned_morecells")
sct_data_path = file.path(data_path, "sct_combine")
colours_list = c(brewer.pal(9, "Set1"),
                 brewer.pal(12, "Set3"))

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


# Combine metadata and GE into one dataframe
total_matrix = cbind(log10(1+t(sct_matrix)), sample_info)
colnames(total_matrix)[which(duplicated(colnames(total_matrix)))] = paste0(colnames(total_matrix)[which(duplicated(colnames(total_matrix)))], "_met")

total_matrix$MemLike = gsub("_", "\n", total_matrix$MemLike)
total_matrix$MemLike = gsub(" ", "\n", total_matrix$MemLike)

# Scale MFI values
total_matrix$CD122_MFI <- log10(total_matrix$CD122_MFI - min(total_matrix$CD122_MFI, 0, na.rm = T))
total_matrix$CD45RA_MFI <- log10(total_matrix$CD45RA_MFI - min(total_matrix$CD45RA_MFI, 0, na.rm = T))
total_matrix$CD127_MFI <- log10(total_matrix$CD127_MFI - min(Mtotal_matrix$CD127_MFI,0,na.rm = T))
total_matrix$CD38_MFI <- log10(total_matrix$CD38_MFI - min(total_matrix$CD38_MFI,0,na.rm = T))
total_matrix$CD45_MFI <- log10(total_matrix$CD45_MFI - min(total_matrix$CD45_MFI,0,na.rm = T))
total_matrix$PD1_MFI <- log10(total_matrix$PD1_MFI - min(total_matrix$PD1_MFI,0,na.rm = T))
total_matrix$CCR7_MFI  <- log10(total_matrix$CCR7_MFI - min(total_matrix$CCR7_MFI,0,na.rm = T))
total_matrix$CD95_MFI <- log10(total_matrix$CD95_MFI - min(total_matrix$CD95_MFI,0,na.rm = T))
total_matrix$KLRG1_MFI <- log10(total_matrix$KLRG1_MFI - min(total_matrix$KLRG1_MFI,0,na.rm = T))
total_matrix$CD3_MFI  <- log10(total_matrix$CD3_MFI - min(total_matrix$CD3_MFI,0,na.rm = T))
total_matrix$MFI_SSC.A  <- log10(total_matrix$MFI_SSC.A - min(total_matrix$MFI_SSC.A,0,na.rm = T))
total_matrix$CD28_MFI  <- log10(total_matrix$CD28_MFI - min(total_matrix$CD28_MFI,0,na.rm = T))
total_matrix$CD19_MFI  <- log10(total_matrix$CD19_MFI - min(total_matrix$CD19_MFI,0,na.rm = T))
total_matrix$CD127_MFI  <- log10(total_matrix$CD127_MFI - min(total_matrix$CD127_MFI,0,na.rm = T))

plot_box <- function(input, marker, xaxis, group, ylb=NULL, xlb=NULL, rotate_x_axis=T, sigs = T, remove_ns = T, distance_to_add = .4, show_points = T, distance_above = 0.5) {
  tmp = input[c(marker, xaxis, group)]
  tmp = tmp[! is.na(tmp[[marker]]),]
  tmp[[xaxis]] = gsub(" ", "\n", tmp[[xaxis]])
  tmp[[xaxis]] = as.factor(tmp[[xaxis]])
  tmp[[group]] = as.factor(tmp[[group]])
  tmp = tmp[!is.na(tmp[[xaxis]]) & !is.na(tmp[[group]]),]
  
  p = ggplot(tmp,  aes_string(y=marker, x=xaxis, color=group)) +
    geom_boxplot(outlier.shape = NA, size = 1) + theme_classic() +
    scale_color_manual(values=brewer.pal(8, "Set1")) +
    xlab(xlb) + ylab(ifelse(is.null(ylb), marker, ylb))+
    theme(axis.title.y = element_text(size = 14, face = "bold"),
          axis.text.x = element_text(size = 12, face = "bold"),
          axis.text.y = element_text(size = 12),
          legend.title = element_blank(),
          legend.position = "top",
          legend.text = element_text(size=14))
  if (show_points) p = p + geom_point(position=position_jitterdodge(seed = 1234),
                                      show.legend = F,
                                      size = 0.5)
  if (rotate_x_axis) p = p + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
  if (sigs) {
    p.values <- sapply(split(tmp, tmp[[xaxis]]), function(x){wilcox.test(get(marker)~get(group), x)$p.value})
    if (length(unique(tmp[[xaxis]])) == 2) {
      p.values = c(p.values,
                   sapply(split(tmp, tmp[[group]]), function(x){wilcox.test(get(marker)~get(xaxis), x)$p.value}))
    }
    labels <- symnum(p.values, corr = FALSE, cutpoints = c(0,  .001,.01,.05, 1), symbols = c("***","**","*","n.s."))
    if (show_points) {
      y.values <- sapply(split(tmp, tmp[xaxis]), function(x){max(sapply(split(x, x[group]), function(xx){max(x[marker])}))})+distance_to_add
    } else {
      y.values <- sapply(split(tmp, tmp[xaxis]), function(x){max(sapply(split(x, x[group]), function(xx){boxplot(x[marker], plot=F)$stats[5, ]}))})+distance_to_add
    }
    max_y_val = max(y.values, na.rm = T)
    y.values = c(y.values, max_y_val + distance_above, max_y_val + distance_above*2)[1:length(p.values)]
    xmin.values = c(sort(unique(as.numeric(tmp[[xaxis]])))-.19, rep(sort(unique(as.numeric(tmp[[group]])))[1], length(unique(as.numeric(tmp[[group]])))) + c(-.19, .19))[1:length(p.values)]
    xmax.values = c(sort(unique(as.numeric(tmp[[xaxis]])))+.19, rep(sort(unique(as.numeric(tmp[[group]])))[2], length(unique(as.numeric(tmp[[group]])))) + c(-.19, .19))[1:length(p.values)]
    
    if (remove_ns) {
      n.s <- which(p.values>=.05)
      if (length(n.s)<length(p.values) && length(n.s) > 0) {
        p.values <- p.values[-n.s]
        labels <- labels[-n.s]
        y.values <- y.values[-n.s]
        xmin.values <- xmin.values[-n.s]
        xmax.values <- xmax.values[-n.s]
      }
    }
    p = p + geom_signif(y_position = y.values, xmin =xmin.values, xmax = xmax.values, annotations = labels, color = 'black') + ylim(NA, max(max(y.values + 0.2), max_y_val))
  }
  return(p)
}


non_na_comparisons = function(data, marker, xaxis) {
  Comparisons <- combn(names(table(data[[xaxis]])), 2, simplify=FALSE)
  Filtered <- list()
  for (i in 1:length(Comparisons)) {
    res <- wilcox.test(data[data[[xaxis]] == Comparisons[[i]][1], marker], data[data[[xaxis]] == Comparisons[[i]][2], marker])
    if (res$p.value < 0.05) Filtered = c(Filtered, list(Comparisons[[i]]))
  }
  return(Filtered)
}


non_grouped_boxplots = function(data, marker, xaxis) {
  if (marker %like% "_MFI") {
    ylb = gsub("PD1_MFI", "PD-1_MFI", marker)
    ylb = gsub("_MFI", "", marker)
    ylb = bquote(bold(.(ylb)~"(log"[10]*"(MFI))"))
  } else {
    ylb = gsub("_MFI", "", marker)
    ylb = bquote(bolditalic(.(ylb))~bold("(log"[10]*"(Expression))"))
  }
  
  p = plot_box(data,  marker, xaxis, xaxis, rotate_x_axis=T, sigs = F) +
    stat_compare_means(comparisons = non_na_comparisons(data,marker,xaxis), method = "wilcox.test", label = "p.signif") +
    NoLegend() +
    ylab(ylb)
  if (xaxis == "MemLike") {
    p = p + scale_color_manual(values = met_colours)
  }
  return(p)
}


ch_xaxis = scale_x_discrete(limits = c("Ex", "PD-1int\nCD127low", "ML", "Mem", "PD-1low\nCD127low"),
                                  labels = c(bquote(bold("T"["EX"])),
                                             bquote(bold("T"["PINT"])),
                                             bquote(bold("T"["ML"])),
                                             bquote(bold("T"["MEM"])),
                                             bquote(bold("T"["EFF"]))
                                  ))
cl_xaxis = scale_x_discrete(limits = c("PD-1int\nCD127low", "ML", "Mem", "PD-1low\nCD127low"),
                            labels = c(bquote(bold("T"["PINT"])),
                                       bquote(bold("T"["ML"])),
                                       bquote(bold("T"["MEM"])),
                                       bquote(bold("T"["EFF"]))
                            ))


pdf(file.path(data_path, "Boxplots", "supp_figure6c_boxplots_new.pdf"), height = 7, width = 9, onefile = F)
egg::ggarrange(
  non_grouped_boxplots(total_matrix[total_matrix$CCR7_MFI > sort(as.numeric(names(table(total_matrix$CCR7_MFI))),decreasing = F)[2],], "CCR7_MFI", "MemLike") + ch_xaxis,
  non_grouped_boxplots(total_matrix[total_matrix$KLRG1_MFI > sort(total_matrix$KLRG1_MFI, decreasing = F)[2],], "KLRG1_MFI", "MemLike") + ch_xaxis,
  non_grouped_boxplots(total_matrix[total_matrix$CD122_MFI > sort(total_matrix$CD122_MFI, decreasing = F)[2],], "CD122_MFI", "MemLike") + ch_xaxis,
  non_grouped_boxplots(total_matrix, "CCR7", "MemLike") + ch_xaxis,
  non_grouped_boxplots(total_matrix, "KLRG1", "MemLike") + ch_xaxis,
  non_grouped_boxplots(total_matrix, "IL2RB", "MemLike") + ch_xaxis,
  ncol = 3, nrow = 2
)
dev.off()

pdf(file.path(data_path, "Boxplots", "Figure_3d_boxplots_new.pdf"), height = 7, width = 12, onefile = F)
egg::ggarrange(
  non_grouped_boxplots(total_matrix[total_matrix$CD127_MFI > sort(total_matrix$CD127_MFI, decreasing = F)[2],], "CD127_MFI", "MemLike") + ch_xaxis,
  non_grouped_boxplots(total_matrix[total_matrix$PD1_MFI > sort(total_matrix$PD1_MFI, decreasing = F)[2],], "PD1_MFI", "MemLike") + ch_xaxis,
  non_grouped_boxplots(total_matrix[total_matrix$CD38_MFI > sort(total_matrix$CD38_MFI, decreasing = F)[2],], "CD38_MFI", "MemLike") + ch_xaxis,
  non_grouped_boxplots(total_matrix[total_matrix$CD95_MFI > sort(total_matrix$CD95_MFI, decreasing = F)[2],], "CD95_MFI", "MemLike") + ch_xaxis,
  non_grouped_boxplots(total_matrix, "IL7R", "MemLike") + ch_xaxis,
  non_grouped_boxplots(total_matrix, "PDCD1", "MemLike") + ch_xaxis,
  non_grouped_boxplots(total_matrix, "CD38", "MemLike") + ch_xaxis,
  non_grouped_boxplots(total_matrix, "FAS", "MemLike") + ch_xaxis,
  ncol = 4, nrow = 2
)
dev.off()
