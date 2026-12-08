# Load packages
library(SingleCellExperiment)
library(Seurat)
library(ggplot2)
library(Matrix)
library(tidyverse)
library(reticulate)
library(ggpubr)
library(data.table)
library(RColorBrewer)
library(gridExtra)
library(forcats)
library(immunarch)
library(dplyr)
library(asbio)
library(openxlsx)
library(msigdbr)
source("~/Documents/Jerome/Kirby/HCV/metadata_colours.R")

# Paths
data_path = "~/Documents/Jerome/Kirby/HCV"
sct_data_path = file.path(data_path, "sct_combine")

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


# recalculate clone size since we have removed some cells
clone_sizes = data.frame(table(sample_info$clone_id))
colnames(clone_sizes) = c("clone_id", "clone_size")
sample_info$clone_size = NULL
sample_info = merge(sample_info, clone_sizes, by = "clone_id", all.x = TRUE)
rownames(sample_info) = sample_info$CellID
sample_info = sample_info[colnames(sct_matrix),]
remove(clone_sizes)

sample_info$clone_size_bracket = "Singleton"
sample_info[!is.na(sample_info$clone_size) & sample_info$clone_size >= 2,]$clone_size_bracket = "Small clone (2-5)"
sample_info[!is.na(sample_info$clone_size) & sample_info$clone_size >= 6,]$clone_size_bracket = "Large clone (6+)"
sample_info[is.na(sample_info$clone_size),]$clone_size_bracket = NA
sample_info$clone_size_bracket = factor(sample_info$clone_size_bracket, levels = c("Singleton", "Small clone (2-5)", "Large clone (6+)"))

# Create information about clone persistance over early -> late
sample_info = within(sample_info, { persistant_clone <- ave(Disease_Stage, clone_id, FUN=function(x) length(unique(x)))})
sample_info[sample_info$persistant_clone == "1" & sample_info$Disease_Stage == "Early", "persistant_clone"] = "Early only"
sample_info[sample_info$persistant_clone == "1" & sample_info$Disease_Stage == "Late", "persistant_clone"] = "Late only"
sample_info[sample_info$persistant_clone == "2", "persistant_clone"] = "Persistent"
sample_info[sample_info$persistant_clone %in% unique(sample_info$Disease_Stage), "persistant_clone"] = NA
sample_info$persistant_clone = as.factor(sample_info$persistant_clone)

# Combine metadata and GE into one dataframe
total_matrix = cbind(log10(1+t(sct_matrix)), sample_info)
colnames(total_matrix)[which(duplicated(colnames(total_matrix)))] = paste0(colnames(total_matrix)[which(duplicated(colnames(total_matrix)))], "_met")

d = sample_info
d$sub_epi = paste0(d$Full_Subject, "-", d$Epitope)
d$new_clone_id = paste(d$Full_Subject, d$Epitope, d$clone_id, sep = "-")
dm = d[d$clone_size < 100,]
de = dm[dm$Disease_Stage == "Early",]
dl = dm[dm$Disease_Stage == "Late",]

pclones = d[!is.na(d$persistant_clone) & !is.na(d$MemLike) & d$clone_size != 1,]
bclones = d[!is.na(d$clone_size_bracket) & !is.na(d$MemLike),]

pdf(file.path(data_path, "figure3_clone_intro.pdf"), width = 15, height = 4, onefile = F)
egg::ggarrange(
  ggplot(data.frame(table(d[!is.na(d$clone_size_bracket),]$clone_size_bracket)), aes(x="", y=Freq, fill=Var1)) +
    geom_bar(width = 1, stat = "identity") +
    coord_polar("y", start = 0) +
    theme_minimal() +
    theme(
      axis.title.x = element_blank(),
      axis.title.y = element_blank(),
      axis.text.x=element_blank(),
      plot.title = element_text(size = 20, hjust = 0.5),
      panel.border = element_blank(),
      panel.grid=element_blank(),
      axis.ticks = element_blank(),
      legend.text = element_text(size = 12)
    ) + scale_fill_manual(values = brewer.pal(8, "Set2")) +
    labs(fill = "") +
    ggtitle("Clone size"),
  
  ggplot(dm, aes(x = clone_size, fill = Disease_Stage)) +
    geom_histogram(binwidth = 1) +
    scale_fill_manual(values = met_colours) +
    labs(fill = "Disease Stage") +
    theme_bw() +
    theme(plot.title = element_text(size = 20, hjust = 0.5),
          legend.title = element_text(size = 14),
          legend.text = element_text(size = 12)) +
    xlab("Clone size") +
    ylab("Count") +
    ggtitle("Clone size distribution"),
  
  ggplot(pclones, aes(x = persistant_clone, fill = MemLike)) + 
    geom_bar(position = "fill") +
    labs(fill = NULL) +
    scale_fill_manual(values = met_colours,
                      limits = c("Ex", "PD-1int CD127low", "ML", "Mem", "PD-1low CD127low"),
                      labels = c(bquote("T"["EX"]),
                                 bquote("T"["PINT"]),
                                 bquote("T"["ML"]),
                                 bquote("T"["MEM"]),
                                 bquote("T"["EFF"]))) +
    theme_classic() +
    theme(panel.grid=element_blank(),
          plot.title = element_text(size = 20, hjust = 0.5),
          axis.ticks.x = element_blank(),
          legend.title = element_text(size = 14),
          legend.text = element_text(size = 12, hjust=0)) +
    ggtitle("Clone persistence") +
    ylab("Frequency") +
    xlab("Persistence") +
    scale_x_discrete(labels = paste0(names(table(pclones$persistant_clone)),
                                     "\nN = ",
                                     table(pclones$persistant_clone),
                                     " (",
                                     c(length(unique(pclones[pclones$persistant_clone == "Early only", "clone_id"])),
                                       length(unique(pclones[pclones$persistant_clone == "Late only", "clone_id"])),
                                       length(unique(pclones[pclones$persistant_clone == "Persistent", "clone_id"]))),
                                     ")")),
  ncol = 3, nrow = 1)
dev.off()


# All cells
pdf(file.path(data_path, "Figure5B_MCRL_clone_phenotypes.pdf"), height = 2.5, width = 4.3, onefile = F)
ggplot(d[d$sub_epi == "CL-MCRL-GPR" & !is.na(d$MemLike),], aes(x = as.factor(DPI), fill = MemLike)) + 
  geom_bar(position = "fill") +
  labs(fill = NULL) +
  scale_fill_manual(values = met_colours,
                    limits = c("Ex", "PD-1int CD127low", "ML", "Mem", "PD-1low CD127low"),
                    labels = c(bquote("T"["EX"]),
                               bquote("T"["PINT"]),
                               bquote("T"["ML"]),
                               bquote("T"["MEM"]),
                               bquote("T"["EFF"]))) +
  theme_bw() +
  theme(
    panel.grid=element_blank(),
    axis.ticks.x = element_blank(),
    legend.text = element_text(hjust = 0)) +
  ggtitle("GPR-specific T cells from CL-MCRL") +
  ylab("Frequency") +
  xlab("DPI") +
  scale_x_discrete(labels = paste0(ceiling(as.numeric(names(table(d[d$sub_epi == "CL-MCRL-GPR" & !is.na(d$MemLike),]$DPI)))),
                                   "\n(N=",
                                   table(d[d$sub_epi == "CL-MCRL-GPR" & !is.na(d$MemLike),]$DPI),
                                   ")")
  )
dev.off()
