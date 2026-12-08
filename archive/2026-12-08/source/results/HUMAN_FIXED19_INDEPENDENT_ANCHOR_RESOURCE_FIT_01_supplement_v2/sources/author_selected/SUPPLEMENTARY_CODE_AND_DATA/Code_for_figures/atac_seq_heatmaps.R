library(data.table)
library(dplyr)
library(plyr)
library(RColorBrewer)
library(pheatmap)
library(dplyr)
library(ggplot2)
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
library(tidyverse)
library(msigdbr)
library(openxlsx)
library(cowplot)
purple = "#a5469e"
blue = "#0089d0"
red = "#cc0000"
subject_order = c("CH-3023", "CH-HOKD", "CH-THDS", "CL-MCRL")

output_path = file.path("~/Documents/Jerome/Kirby/HCV/ATACseq_heatmaps")

# load csv files
gene_functions = read.csv(file.path(output_path, "gene_functions_v2.csv"), stringsAsFactors = F)
rownames(gene_functions) = gene_functions$Gene
gene_functions$Gene = NULL

all_input = read.csv(file.path(output_path, "ATACSeq_Tetpos_ALL_PEAKS_normalised_annotated_v2.csv"), stringsAsFactors = F, row.names = 1)
column_to_use = "csaw"
plot_path = file.path(output_path, column_to_use)
# Split into a single row per gene and average per gene
if (column_to_use %in% c("genes", "GeneHancer")) {
  all_input[["genes"]] = all_input[[column_to_use]]
  all = all_input %>% filter(genes != "") %>% separate_rows(genes, sep = ";", convert = FALSE) %>% as.data.frame()
} else if (column_to_use == "csaw") {
  all_input[["genes"]] = paste(all_input[["csaw.overlap"]],all_input[["csaw.left"]],all_input[["csaw.right"]],sep=',')
  all = all_input %>% filter(genes != ",,")
  all$genes = 
    lapply(
      strsplit(all$genes, ','),
      function(x) {
        paste0(unique(gsub(":.*$", "", x)), collapse = ',')
      }
    )
  all = all %>% separate_rows(genes, sep = ",", convert = FALSE) %>% as.data.frame()
  all = all %>% filter(genes != "")
} else if (column_to_use == "csaw.overlap") {
  all_input[["genes"]] = all_input[[column_to_use]]
  all = all_input %>% filter(genes != "")
  all = all %>% separate_rows(genes, sep = ",", convert = FALSE) %>% as.data.frame()
  all$genes = gsub(":.*$", "", all$genes)
}

# all[all$genes == "KLRC4-KLRK1", "genes"] = "KLRC3"
dge_results = read.csv("/Users/jeromesamir/Documents/Jerome/Kirby/HCV/NEW_GSEA_MAST_and_Dotplots/DGE CSV files/DGE_sub_epi.csv")
dge_results = dge_results %>% filter(p_val <= 0.05)
DEGs = unique(dge_results$gene)

all_filtered_for_just_DEGs = all %>% filter(genes %in% DEGs) %>% arrange(genes)
colnames(all_filtered_for_just_DEGs)[6:9] = c("CH-3023", "CH-HOKD", "CL-MCRL", "CH-THDS")
rownames(all_filtered_for_just_DEGs) = make.names(all_filtered_for_just_DEGs$genes, unique = T)
rows_to_label = all_filtered_for_just_DEGs$genes
rows_to_label[which(duplicated(rows_to_label))] = ""
all_filtered_for_just_DEGs_aggregated = aggregate(all_filtered_for_just_DEGs[, 6:9], list(all_filtered_for_just_DEGs$genes), mean) %>% transform(row.names = Group.1, Group.1 = NULL)
colnames(all_filtered_for_just_DEGs_aggregated) = c("CH-3023", "CH-HOKD", "CL-MCRL", "CH-THDS")

chromatin = aggregate(all[, 6:9], list(all$genes), mean) %>% transform(row.names = Group.1, Group.1 = NULL)
colnames(chromatin) = colnames(all)[6:9] = c("CH-3023", "CH-HOKD", "CL-MCRL", "CH-THDS")
rownames(all) = make.names(all$genes, unique = T)
all = all[subject_order]
chromatin = chromatin[subject_order]

# sort
df_sort = function(df){
  df$maxCol = colnames(df)[apply(df, 1, which.max)]
  output_df = data.frame()
  for (c in subject_order) {
    tmp_df = df[df$maxCol == c,]
    tmp_df = tmp_df[order(-tmp_df[[c]]),]
    output_df = rbind(output_df, tmp_df)
  }
  output_df$maxCol = NULL
  return(output_df)
}

df_rescale_rows = function(df) {
  df_scaled = df
  for (i in 1:nrow(df)) {
    df_scaled[i,] = suppressWarnings(rescale(as.numeric(df[i,])))
  }
  rownames(df_scaled) = gsub("[.]", "-", rownames(df))
  return(df_scaled)
}

df_ranking = function(df) {
  df_ranked = data.frame(t(apply(-df, 1, rank)))
  colnames(df_ranked) = colnames(df)
  return(df_ranked)
}

df_by_func = function(df, gs = total_gene_sets) {
  df_by_func = merge(df, gs, by.x = "row.names", by.y = "gene", all.y = F)
  df_by_func = df_by_func[! is.na(df_by_func$`CL-MCRL`), ] # remove NAs
  df_by_func = transform(aggregate(df_by_func[, 2:5], list(df_by_func$pathway), mean), Group.1 = NULL, row.names = Group.1)
  colnames(df_by_func) = subject_order
  return(df_by_func)
}

chromatin = df_sort(chromatin)
chromatin_by_var = chromatin[order(rowVars(as.matrix(chromatin), cols = 1:4), decreasing = T),]


# compare genes to chromatin accessiblity
# Paths
data_path = "~/Documents/Jerome/Kirby/HCV"
source("~/Documents/Jerome/Kirby/HCV/metadata_colours.R")
sct_data_path = file.path(data_path, "sct_combine")

# Load metadata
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
total_matrix = total_matrix %>%
  filter((Subject == "THDS" | Subject == "HOKD" | (Subject == "3023" & Epitope == "CIN") | (Subject == "MCRL" & Epitope == "GPR") ) & Disease_Stage == "Early")

boxplot_matrix = total_matrix
boxplot_matrix = cbind(boxplot_matrix, sample_info[rownames(boxplot_matrix),! colnames(sample_info) %in% colnames(boxplot_matrix)])
# Scale MFI values
MinCD38=min(boxplot_matrix$MFI_CD38,na.rm = TRUE)
MinPD1=min(boxplot_matrix$MFI_PD1,na.rm = TRUE)
MinCD127=min(boxplot_matrix$MFI_CD127,na.rm = TRUE)
MinKLRG1=min(min(boxplot_matrix$MFI_KLRG1.BV650.V670_30,na.rm = TRUE),min(boxplot_matrix$MFI_KLRG1.PerCPCy55.B695_40,na.rm = TRUE))

boxplot_matrix_max <- boxplot_matrix
boxplot_matrix_max$CD127_MFI <- log10(boxplot_matrix$CD127_MFI- min(MinCD127,0,na.rm = T ) )
boxplot_matrix_max$CD38_MFI <- log10(boxplot_matrix$CD38_MF - min(MinCD38,0,na.rm = T ))
boxplot_matrix_max$PD1_MFI <- log10(boxplot_matrix$PD1_MFI- min(MinPD1,0,na.rm = T ))
boxplot_matrix_max$KLRG1_MFI <- log10(boxplot_matrix$KLRG1_MFI- min(boxplot_matrix$KLRG1_MFI,0,na.rm = T ))
boxplot_matrix_max$CD122_MFI <- log10(boxplot_matrix$CD122_MFI- min(boxplot_matrix$CD122_MFI,0,na.rm = T ))
boxplot_matrix_max$CD95_MFI <- log10(boxplot_matrix$CD95_MFI- min(boxplot_matrix$CD95_MFI,0,na.rm = T ))
boxplot_matrix_max$CCR7_MFI <- log10(boxplot_matrix$CCR7_MFI- min(boxplot_matrix$CCR7_MFI,0,na.rm = T ))
boxplot_matrix<-boxplot_matrix_max
remove(MinPD1, MinCD127, MinKLRG1, MinCD38, boxplot_matrix_max)


total_matrix = total_matrix[colnames(total_matrix) %in% c("Full_Subject", rownames(chromatin))]
# colnames(total_matrix)[which(colnames(total_matrix) %like% "KLRC3")] = "KLRC4-KLRK1"

# This line takes about 5 minutes
gene_exp = total_matrix %>%
  group_by(Full_Subject) %>%
  summarise_if(is.numeric, mean) %>%
  transform(row.names=Full_Subject, Full_Subject=NULL) %>%
  t()
gene_exp = gene_exp[,subject_order]
# SAVED = gene_exp
rownames(gene_exp)[which(rownames(gene_exp) %like% "KLRC4.*KLRK1")] = "KLRC4-KLRK1"


sigFunc = function(x){
  if(x < 0.001){"***"}
  else if(x < 0.01){"**"}
  else if(x < 0.05){"*"}
  else{NA}}

boxplot = function(marker, xaxis = "Full_Subject", xlb = NULL, color = NULL, step_increase = 0.15, comparisons = list(c("CH-3023", "CH-HOKD"),
                                                                                                                      c("CH-3023", "CH-THDS"),
                                                                                                                      c("CH-3023", "CL-MCRL"),
                                                                                                                      c("CH-HOKD", "CH-THDS"),
                                                                                                                      c("CH-HOKD", "CL-MCRL"),
                                                                                                                      c("CH-THDS", "CL-MCRL"))) {
  if (is.null(color)) color = xaxis
  if (is.null(xlb)) xlb = xaxis
  ggplot(boxplot_matrix, aes_string(y=marker, x=xaxis, color=color)) +
    geom_boxplot(outlier.shape = NA, size = 1) +
    geom_jitter(position=position_jitterdodge(seed = 1234),
                show.legend = F,
                size = 0.5) +
    theme_classic() +
    theme(axis.title = element_text(size = 14, face = "bold"),
          axis.text.x = element_text(face = "bold")) +
    xlab(xlb) +
    geom_signif(comparisons = comparisons,
                test = "wilcox.test",
                color = "black",
                step_increase = step_increase,
                map_signif_level = sigFunc,
                na.rm = T) +
    scale_color_manual(values = met_colours) +
    NoLegend()
}

comparisons = list(c("CH-3023", "CH-HOKD"),
                   c("CH-3023", "CH-THDS"),
                   c("CH-3023", "CL-MCRL"),
                   c("CH-HOKD", "CH-THDS"),
                   c("CH-HOKD", "CL-MCRL"),
                   c("CH-THDS", "CL-MCRL"))


pdf(file.path(plot_path, "Atacseq_comparison_boxplots.pdf"), height = 18, width = 8, onefile = F)
ggpubr::ggarrange(
  chromatin[c("PDCD1", "IL7R", "CD38", "KLRG1", "IL2RB", "FAS"),subject_order] %>% 
    as.data.frame() %>%
    rownames_to_column("f_id") %>%
    pivot_longer(-c(f_id), names_to = "samples", values_to = "counts") %>%
    ggplot(aes(x=samples, y=factor(f_id, levels=rev(c("PDCD1", "IL7R", "CD38", "KLRG1", "IL2RB", "FAS"))), fill=counts)) + 
    geom_tile(color = "black",
              linetype = 1) +
    # coord_fixed() +
    labs(x=NULL, y=NULL, fill=NULL) +
    scale_fill_gradientn(colors = colorRampPalette(rev(brewer.pal(n = 7, name =
                                                                    "RdYlBu")))(100)) +
    theme_bw() +
    theme(legend.position = 'left',
          axis.ticks = element_blank(),
          axis.text.x = element_text(face = "bold",angle=90,hjust=1,vjust=0.5),
          axis.text.y = element_text(face = "bold",angle=90,hjust=0.5),
          panel.border = element_blank(),
          panel.grid = element_blank()),
  
  ggpubr::ggarrange(
    boxplot("PDCD1", xlb = "", comparisons = comparisons[c(-3,-4)], color = "Epitope") + ylab(expression(bolditalic("PDCD1"))) + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank()),
    boxplot("PD1_MFI", xlb = "", comparisons = comparisons[-4], color = "Epitope") + ylab(expression(bold("PD-1"))) + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank()),
    boxplot("IL7R", xlb = "", comparisons = comparisons[c(1,2,3)], color = "Epitope") + ylab(expression(bolditalic("IL7R"))) + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank()),
    boxplot("CD127_MFI", xlb = "", comparisons = comparisons[-5], color = "Epitope") + ylab(expression(bold("CD127"))) + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank()),
    boxplot("CD38", xlb = "", comparisons = comparisons[c(-3,-4)], color = "Epitope") + ylab(expression(bolditalic("CD38"))) + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank()),
    boxplot("CD38_MFI", xlb = "", comparisons = comparisons[-4], color = "Epitope") + ylab(expression(bold("CD38"))) + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank()),
    boxplot("KLRG1", xlb = "", comparisons = comparisons[-5], color = "Epitope") + ylab(expression(bolditalic("KLRG1"))) + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank()),
    boxplot("KLRG1_MFI", xlb = "", comparisons = comparisons[-4], color = "Epitope") + ylab(expression(bold("KLRG1"))) + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank()),
    # boxplot("CCR7", xlb = "", comparisons = comparisons, color = "Epitope") + ylab(expression(bolditalic("CCR7"))) + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank()),
    # boxplot("CCR7_MFI", xlb = "", comparisons = comparisons, color = "Epitope") + ylab(expression(bold("CCR7"))) + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank()),
    boxplot("IL2RB", xlb = "", comparisons = comparisons[-4], color = "Epitope") + ylab(expression(bolditalic("IL2RB"))) + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank()),
    boxplot("CD122_MFI", xlb = "", comparisons = comparisons[-1], color = "Epitope") + ylab(expression(bold("CD122"))) + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank()),
    boxplot("FAS", xlb = "", comparisons = comparisons[c(-3,-4)], color = "Epitope") + ylab(expression(bolditalic("FAS"))) + theme(axis.ticks.x = element_blank(), axis.text.x = element_text(angle=90,hjust=1,vjust=0.5)),
    boxplot("CD95_MFI", xlb = "", comparisons = comparisons, color = "Epitope") + ylab(expression(bold("CD95"))) + theme(axis.ticks.x = element_blank(), axis.text.x = element_text(angle=90,hjust=1,vjust=0.5)),
    ncol = 2, nrow = 6, heights = c(1,1,1,1,1,1.2)
  ),
  ncol = 2, nrow = 1, widths = c(1.5,2.5))
dev.off()

pdf(file.path(plot_path, "top_50_most_variable_chromatin_openings.pdf"), height = 50/15, width = 1.8)
pheatmap(mat = df_sort(chromatin_by_var[1:50,])[subject_order],
             scale = "none",
             cluster_cols = F,
             cluster_rows = F,
             show_colnames = T,
             show_rownames = T,
             legend = T,
             border_color = NA,
             fontsize = 4,
             main = "chromatin accessibility")[[4]]
dev.off()


# Functional group plot
msig_data <- msigdbr(species = "Homo sapiens")
msig_data = msig_data[msig_data$gs_cat == "H" | msig_data$gs_subcat %in% c("CP:PID", "CP:KEGG"),]
gene_sets = c(#"HALLMARK_OXIDATIVE_PHOSPHORYLATION",
              # "HALLMARK_MTORC1_SIGNALING",
              # "HALLMARK_INTERFERON_GAMMA_RESPONSE",
              "HALLMARK_GLYCOLYSIS",
              # "HALLMARK_FATTY_ACID_METABOLISM",
              # unique(msig_data$gs_name),
              # "CD8_naive",
              # "Central_memory",
              "Effector_memory",
              # "Exhausted",
              # "Terminally.exhausted",
              # "Progenitor.exhausted",
              "Tcell.exhaustion.ZhangCell2017",
              # "Interferon.alpha_beta.signaling",
              "T.CD8.CYTOTOXIC"
)
filtered_msig_sets <- msig_data %>% filter(gs_name %in% gene_sets) %>% split(x = .$gene_symbol, f = .$gs_name) 

# Load gene sets derived from other papers
custom_gene_sets <- openxlsx::read.xlsx(file.path(data_path, "GENE_SIGNATURE_CURATED_HCV.xlsx"), colNames=T)
custom_gene_sets <- custom_gene_sets %>% 
  as.list() %>%
  lapply(function(x) unique(x[!is.na(x)]))
custom_gene_sets = custom_gene_sets[names(custom_gene_sets) %in% gene_sets]
sapply(custom_gene_sets, function(x) sum(x %in% colnames(total_matrix)))
sapply(custom_gene_sets, function(x) mean(x %in% colnames(total_matrix)))
custom_gene_sets <- custom_gene_sets[sapply(custom_gene_sets, function(x) sum(x %in% colnames(total_matrix))) > 10]
total_gene_sets = c(filtered_msig_sets, custom_gene_sets)
tmp = data.frame()
for (n in names(total_gene_sets)) {
  tmp = rbind(tmp, data.frame(gene = total_gene_sets[[n]], "pathway" = n))  
}
total_gene_sets = tmp
total_gene_sets = rbind(total_gene_sets, data.frame("gene" = rownames(chromatin)[which(rownames(chromatin) %like% "(JUN|FOS)")], "pathway" = "FOS, JUN"))

chromatin_by_func = df_by_func(chromatin)
gene_exp_by_func = df_by_func(gene_exp)


# Supplementary
fig7a_genes = rev(c("ENTPD1","HAVCR2","LAG3","TOX","TIGIT","SIRPG","TBX21","EOMES","CCL5","HLA-DRA","LCK",
                    "CD27","TNFAIP3","CXCR3","CXCR4","NKG7","GZMA","NFATC3","SLC3A2","KLF6","S1PR1","LDHA","STAT3",
                    "KLRG1",
                    "CCR7",
                    "CD38",
                    "FAS",
                    "CCL3", "DUX4", "LZTS1", "KLRC4-KLRK1", "KLRC4", 
                    "GZMK","ZFP36L2","TCF7","FOS","JUN","RUNX3","LEF1","SELL","LTB","IL7R","FTH1","ZFP36L2"))

genes_to_show = intersect(intersect(c(fig7a_genes, "BATF", "IFNG", "CTLA4", "LTBP1", "GZMB"), rownames(chromatin)), rownames(gene_exp))
genes_in_order_of_chromatin = rownames(df_sort(chromatin[genes_to_show,]))

pdf(file.path(plot_path, "Supplementary_chromatin_ge_comparison.pdf"), height = 3.5, width = 2.2, onefile = F)
ggpubr::ggarrange(pheatmap(mat = df_rescale_rows(chromatin[genes_in_order_of_chromatin,]),
                           scale = "none",
                           cluster_cols = F,
                           cluster_rows = F,
                           show_rownames = F,
                           show_colnames = T,
                           border_color = "darkgrey",
                           labels_col = c("CIN (CH-3023)", "HPV (CH-HOKD)", "KLV (CH-THDS)", "GPR (CL-MCRL)"),
                           legend = F,
                           fontsize = 4,
                           color = colorRampPalette(c("white", purple))(100),
                           labels_row = genes_in_order_of_chromatin,
                           main = "ATAC-seq\nChromatin accessibility")[[4]],
                  pheatmap(mat = df_rescale_rows(gene_exp[genes_in_order_of_chromatin,]),
                           scale = "none",
                           cluster_cols = F,
                           cluster_rows = F,
                           show_rownames = T,
                           show_colnames = T,
                           border_color = "darkgrey",
                           labels_col = c("CIN (CH-3023)", "HPV (CH-HOKD)", "KLV (CH-THDS)", "GPR (CL-MCRL)"),
                           legend = F,
                           fontsize = 4,
                           color = colorRampPalette(c("white", blue))(100),
                           main = "scRNA-seq\nGene expression")[[4]],
                  ncol = 2, nrow = 1, widths = c(1,1.55))
dev.off()