# Load libraries
library(dplyr)
library(ggplot2)
library(Seurat)
library(grid)
require(gridExtra)
library(data.table)
library(knitr)
library(stringr)
library(RColorBrewer)
library(Matrix)
library(plyr)
library(viridis)
library(pheatmap)
library(scater)
library(msigdbr)
library(openxlsx)
library(tidyr)
library(pdftools)
source("~/Documents/Jerome/Kirby/HCV/metadata_colours.R")

# Paths
data_path = "~/Documents/Jerome/Kirby/HCV"
cleaned_path = file.path(data_path, "2_cleaned_morecells")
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




# Combine metadata and GE into one dataframe
total_matrix = cbind(log10(1+t(sct_matrix)), sample_info)
colnames(total_matrix)[which(duplicated(colnames(total_matrix)))] = paste0(colnames(total_matrix)[which(duplicated(colnames(total_matrix)))], "_met")

small_genes_to_show = c("IFNG","LAG3","CTLA4", "HAVCR2", "CD38",
                        "PDCD1", "TCF7" ,"TIGIT","KLRC3")
big_genes_to_show = c("IL7R", "GZMA","NKG7" ,"LCK", "HLA-DRA","CD27","FOS", "JUNB","JUN","KLRG1")
small_MFI_to_show = c("CD95_MFI","CD127_MFI","KLRG1_MFI","CXCR3_MFI","CD122_MFI")
big_MFI_to_show = c("CD38_MFI","PD1_MFI")
for (x in c(small_MFI_to_show, big_MFI_to_show)) {
  total_matrix[[paste0("log_",x)]] = log10(total_matrix[[x]] - min(0, total_matrix[[x]], na.rm = T) +1)
}
log_MFI_to_show = paste0("log_", c(small_MFI_to_show, big_MFI_to_show))


DPI_to_show = "DPI"
genesets_to_show = c(
  "Tcell.exhaustion.(ZhangCell2017)",
  "CD8+.EM",
  "NK-like.cytotoxicity",
  "PID_TCR_PATHWAY",
  "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
  "PID_AP1_PATHWAY",
  "Proliferating.T.cells",
  "CD8+.cytotoxic",
  "Progenitor.exhausted",
  "Effector.memory"
)

pathways_of_interest = c(
  "PID_IL2_1PATHWAY",
  "PID_CXCR4_PATHWAY",
  "HALLMARK_INTERFERON_GAMMA_RESPONSE",
  "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
  "PID_IL2_STAT5_PATHWAY",
  "REACTOME_RUNX3_REGULATES_BCL2L11_BIM_TRANSCRIPTION",
  "PID_NFAT_TFPATHWAY",
  "REACTOME_RESPIRATORY_ELECTRON_TRANSPORT",
  "HALLMARK_MYC_TARGETS_V1",
  "HALLMARK_GLYCOLYSIS",
  "PID_AP1_PATHWAY",
  "KEGG_GLYCOLYSIS_GLUCONEOGENESIS",
  "HALLMARK_FATTY_ACID_METABOLISM",
  # "KEGG_FATTY_ACID_METABOLISM",
  # "REACTOME_FATTY_ACID_METABOLISM",
  "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
  "HALLMARK_PI3K_AKT_MTOR_SIGNALING",
  "REACTOME_PD_1_SIGNALING",
  "KEGG_PROTEASOME",
  "PID_TCR_PATHWAY" ,
  # "PID_TCR_CALCIUM_PATHWAY",
  # "PID_CD8_TCR_DOWNSTREAM_PATHWAY",
  "KEGG_JAK_STAT_SIGNALING_PATHWAY",
  # "KEGG_PROTEASOME",
  "REACTOME_ANTIGEN_PROCESSING_CROSS_PRESENTATION",#
  "HALLMARK_G2M_CHECKPOINT",#
  "REACTOME_PD_1_SIGNALING",
  # metabolism 
  "HALLMARK_MTORC1_SIGNALING",
  # "KEGG_OXIDATIVE_PHOSPHORYLATION", #
  "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
  # "KEGG_FATTY_ACID_METABOLISM",
  "HALLMARK_FATTY_ACID_METABOLISM",
  # "KEGG_GLYCOLYSIS_GLUCONEOGENESIS",
  "HALLMARK_GLYCOLYSIS",
  "HALLMARK_MTORC1_SIGNALING", #
  "HALLMARK_MYC_TARGETS_V1",
  # "REACTOME_RESPIRATORY_ELECTRON_TRANSPORT",
  # "REACTOME_NEGATIVE_REGULATION_OF_NOTCH4_SIGNALING", #
  # transcription factors 
  "PID_NFAT_TFPATHWAY", #(FOS JUN IFNG and TBX21) 
  "PID_AP1_PATHWAY",
  # "REACTOME_REGULATION_OF_RUNX2_EXPRESSION_AND_ACTIVITY", #
  # "REACTOME_RUNX3_REGULATES_BCL2L11_BIM_TRANSCRIPTION", 
  # functions 
  # "PID_IL12_2PATHWAY", #
  # "PID_IFNG_PATHWAY", #
  # "PID_IL2_STAT5_PATHWAY", 
  "HALLMARK_IL2_STAT5_SIGNALING", #
  "HALLMARK_TGF_BETA_SIGNALING",  #
  "HALLMARK_TNFA_SIGNALING_VIA_NFKB", 
  "HALLMARK_INTERFERON_GAMMA_RESPONSE", 
  # "HALLMARK_INTERFERON_ALPHA_RESPONSE",  #
  "PID_TCR_PATHWAY"
)


shorten_geneset_names = function(x) {
  x = gsub("Tcell[.]exhaustion[.][(]ZhangCell2017[)]", "Exhaustion (Zhang)", x)
  x = gsub("HALLMARK_OXIDATIVE_PHOSPHORYLATION", "HALLMARK_OXPHOS", x)
  x = gsub("HALLMARK", "HM", x)
  x = gsub("[_]*PATHWAY", "", x)
  x = gsub("[.]", " ", x)
  return(x)
}

if (!exists("msig_data")) {
  msig_data = msigdbr(species = "Homo sapiens")
  msig_data = msig_data %>% filter(gs_name %in% pathways_of_interest)
}
gene_sets <- msig_data %>% split(x = .$gene_symbol, f = .$gs_name)

custom_gene_sets <- read.xlsx(file.path(data_path, "GENE_SIGNATURE_CURATED_HCV.xlsx"),sheet=1, colNames=T)
custom_gene_sets <- custom_gene_sets %>% 
  as.list() %>%
  lapply(function(x) x[!is.na(x)])
custom_gene_sets <- custom_gene_sets[sapply(custom_gene_sets, function(x) sum(x %in% colnames(total_matrix))) > 4]
gene_sets = c(gene_sets, custom_gene_sets)
gene_sets = sapply(gene_sets, function(x) unique(x))
names(gene_sets) = shorten_geneset_names(names(gene_sets))

# Calculate means for genes in each gene set per cell.
all_gene_sets = c() # Names and values of each gene set
for (gene_set_name in names(gene_sets)) {
  genes = gene_sets[[gene_set_name]]
  total_matrix[gene_set_name] = rowMeans(total_matrix[colnames(total_matrix) %in% genes])
  all_gene_sets[[gene_set_name]] = intersect(colnames(total_matrix), genes)
}

traj_plot = function(trajectory, type, show_legend = T) {
  if (toupper(type) == "CH") {
    g=ggplot(total_matrix, aes(New_ch_fa1, New_ch_fa2))
  } else if (toupper(type) == "CL") {
    g=ggplot(total_matrix, aes(New_CL_fa1, New_CL_fa2))
  } else if (toupper(type)  %in% c("MCRL", "GPR")) {
    g=ggplot(total_matrix, aes(New_mcrl_gpr_fa1, New_mcrl_gpr_fa2))
  } else {
    return()
  }
  
  g = g +
    geom_point(color = "darkgrey") +
    geom_point(data = total_matrix[!is.na(total_matrix[[trajectory]]),], aes_string(color=trajectory)) +
    xlab("FA1") +
    ylab("FA2") + 
    ggtitle(toupper(gsub("(T[0-9])[a-zA-Z]", "\\1", gsub("gpr","M",gsub("_","-",gsub("(New_|_scaled)", '', trajectory)))))) +
    theme(axis.ticks.x = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks.y = element_blank(),
          axis.text.y = element_blank(),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          panel.background = element_blank(),
          axis.line = element_line(colour = "black"),
          plot.title = element_text(hjust = 0.5, size = 22),
          text = element_text(size = 16),
          legend.title=element_text(size=16)
    ) +
    scale_color_continuous(name = "Pseudotime")
  
  if (show_legend) {
    return(g) 
  } else {
    return(g + NoLegend())
  }
}


draw_cumsum_growth = function(trajectory, window_size = 0.01, to_plot='Phenotype', legend = F, xAxisTitle = NULL, yAxisTitle = "Growth rate", growth = T) {
  df = data.frame()
  for (p in unique(total_matrix[[to_plot]])) {
    t = data.frame("cum_sum" = cumsum(table(cut(total_matrix[!is.na(total_matrix[[to_plot]]) & !is.na(total_matrix[[trajectory]]) & total_matrix[[to_plot]] == p,][[trajectory]],
                                                seq(0, 1+window_size, by=window_size),
                                                right = F))))
    t$pseudotime = seq(0, 1, by=window_size)
    t = t %>%
      arrange(pseudotime) %>%
      mutate(growth = cum_sum - lag(cum_sum))
    t$growth[1] = t$cum_sum[1]
    t$phenotype = p
    df = rbind(df, t)
  }
  
  df$pseudotime = seq(0, 1, by=window_size)
  if (growth) {
    plt = ggplot(df, aes(pseudotime, growth, color = phenotype)) +
      geom_smooth(se=0)
  } else {
    plt = ggplot(df, aes(pseudotime, cum_sum, color = phenotype)) +
      geom_line(size = 1)
  }
  plt = plt + 
    theme_classic() +
    ylab(yAxisTitle) +
    xlab(xAxisTitle)
  
  if (to_plot == "MemLike") {
    plt = plt + 
      scale_color_manual(values=met_colours, na.translate = F,
                         name = "Phenotype",
                         limits = c("Ex", "PD-1int CD127low", "ML", "Mem", "PD-1low CD127low"),
                         labels = c(bquote("T"["EX"]),
                                    bquote("T"["PINT"]),
                                    bquote("T"["ML"]),
                                    bquote("T"["MEM"]),
                                    bquote("T"["EFF"])
                         ))
  } else {
    plt = plt + scale_color_manual(values = met_colours, name = to_plot, na.translate = F)
  }
  if (legend) {
    return(plt)
  } else {
    return(plt + NoLegend())
  }
}

plot_loess_2 = function(df = total_matrix, trajectory, gene_of_interest, use_set1_colours = TRUE, xAxisTitle = NULL, show_points = FALSE, se_opacity = 0.2, plotTitle = NULL, yAxisTitle = "log10(Expression+1)", show_legend = T) {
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
  p = p + geom_smooth(span = 1, se = TRUE, method = "loess", aes(fill=Genes), alpha=se_opacity)
  if (show_legend) {
    return(p) 
  } else {
    return(p + NoLegend())
  }
}



trajectories_ch = c("New_CH_T1", "New_CH_T2", "New_CH_T3")
# trajectories_cl = c("New_CL_T1b", "New_CL_T2a")
trajectories_cl = c("CL_T1b", "CL_T2a")
trajectories_mcrl = c("New_gpr_T1a", "New_gpr_T2a")

# Scale pseudotime
for (t in c(trajectories_ch, trajectories_cl, trajectories_mcrl)) {
  total_matrix[[paste0(t, "_scaled")]] = rank(total_matrix[[t]], na.last = "keep", ties.method = "first")/length(which(!is.na(total_matrix[[t]])))
}
trajectories_ch = paste0(trajectories_ch, "_scaled")
trajectories_cl = paste0(trajectories_cl, "_scaled")
trajectories_mcrl = paste0(trajectories_mcrl, "_scaled")

rows = 8
pdf(file.path(data_path, "ch_trajectories.pdf"), height = 4*rows, width = 4.5*length(trajectories_ch)+1, onefile = F)
egg::ggarrange(plots = c(
  lapply(trajectories_ch, function(x) traj_plot(trajectory = x, type = "ch", show_legend = (x==trajectories_ch[length(trajectories_ch)]))),
  lapply(trajectories_ch, function(x) plot_loess_2(total_matrix, x, gene_of_interest = small_MFI_to_show, show_legend = (x==trajectories_ch[length(trajectories_ch)])) + labs(color="Protein", fill="Protein", y="Expression")),
  lapply(trajectories_ch, function(x) plot_loess_2(total_matrix, x, gene_of_interest = big_MFI_to_show, show_legend = (x==trajectories_ch[length(trajectories_ch)])) + labs(color="Protein", fill="Protein", y="Expression")),
  lapply(trajectories_ch, function(x) plot_loess_2(total_matrix, x, gene_of_interest = big_genes_to_show, show_legend = (x==trajectories_ch[length(trajectories_ch)])) + labs(color="Gene", fill="Gene")),
  lapply(trajectories_ch, function(x) plot_loess_2(total_matrix, x, gene_of_interest = small_genes_to_show, show_legend = (x==trajectories_ch[length(trajectories_ch)]), xAxisTitle = "Pseudotime") + labs(color="Gene", fill="Gene")),
  lapply(trajectories_ch, function(x) draw_cumsum_growth(trajectory = x, to_plot = "MemLike", window_size = 0.05, legend=(x==trajectories_ch[length(trajectories_ch)]))),
  lapply(trajectories_ch, function(x) plot_loess_2(total_matrix, x, gene_of_interest = "DPI", show_legend = (x==trajectories_ch[length(trajectories_ch)])) + ylab("DPI") + NoLegend()),
  lapply(trajectories_ch, function(x) plot_loess_2(total_matrix, x, gene_of_interest = shorten_geneset_names(genesets_to_show), xAxisTitle = "Pseudotime", show_legend = (x==trajectories_ch[length(trajectories_ch)])) + labs(color="Gene set",fill="Gene set"))
),
ncol = length(trajectories_ch), nrow = rows)
dev.off()

rows = 7
pdf(file.path(data_path, "cl_trajectories.pdf"), height = 4*rows, width = 4.5*length(trajectories_cl)+1, onefile = F)
egg::ggarrange(plots = c(
  lapply(trajectories_cl, function(x) traj_plot(trajectory = x, type = "cl", show_legend = (x==trajectories_cl[length(trajectories_cl)]))),
  lapply(trajectories_cl, function(x) plot_loess_2(total_matrix, x, gene_of_interest = small_MFI_to_show, show_legend = (x==trajectories_cl[length(trajectories_cl)])) + labs(color="Protein", fill="Protein", y="Expression")),
  lapply(trajectories_cl, function(x) plot_loess_2(total_matrix, x, gene_of_interest = big_MFI_to_show, show_legend = (x==trajectories_cl[length(trajectories_cl)])) + labs(color="Protein", fill="Protein", y="Expression")),
  lapply(trajectories_cl, function(x) plot_loess_2(total_matrix, x, gene_of_interest = big_genes_to_show, show_legend = (x==trajectories_cl[length(trajectories_cl)])) + labs(color="Gene", fill="Gene")),
  lapply(trajectories_cl, function(x) plot_loess_2(total_matrix, x, gene_of_interest = small_genes_to_show, show_legend = (x==trajectories_cl[length(trajectories_cl)])) + labs(color="Gene", fill="Gene")),
  lapply(trajectories_cl, function(x) draw_cumsum_growth(trajectory = x, to_plot = "MemLike", window_size = 0.05, legend=(x==trajectories_cl[length(trajectories_cl)]))),
  lapply(trajectories_cl, function(x) plot_loess_2(total_matrix, x, gene_of_interest = "DPI", show_legend = (x==trajectories_cl[length(trajectories_cl)]), xAxisTitle = "Pseudotime") + ylab("DPI") + NoLegend())
  # lapply(trajectories_cl, function(x) plot_loess_2(total_matrix, x, gene_of_interest = shorten_geneset_names(genesets_to_show), xAxisTitle = "Pseudotime", show_legend = (x==trajectories_cl[length(trajectories_cl)])) + labs(color="Gene set",fill="Gene set"))
),
ncol = length(trajectories_cl), nrow = rows)
dev.off()

rows = 7
pdf(file.path(data_path, "mcrl_trajectories.pdf"), height = 4*rows, width = 4.5*length(trajectories_mcrl)+1, onefile = F)
egg::ggarrange(plots = c(
  lapply(trajectories_mcrl, function(x) traj_plot(trajectory = x, type = "mcrl", show_legend = (x==trajectories_mcrl[length(trajectories_mcrl)]))),
  lapply(trajectories_mcrl, function(x) plot_loess_2(total_matrix, x, gene_of_interest = small_MFI_to_show, show_legend = (x==trajectories_mcrl[length(trajectories_mcrl)])) + labs(color="Protein", fill="Protein", y="Expression")),
  lapply(trajectories_mcrl, function(x) plot_loess_2(total_matrix, x, gene_of_interest = big_MFI_to_show, show_legend = (x==trajectories_mcrl[length(trajectories_mcrl)])) + labs(color="Protein", fill="Protein", y="Expression")),
  lapply(trajectories_mcrl, function(x) plot_loess_2(total_matrix, x, gene_of_interest = big_genes_to_show, show_legend = (x==trajectories_mcrl[length(trajectories_mcrl)])) + labs(color="Gene", fill="Gene")),
  lapply(trajectories_mcrl, function(x) plot_loess_2(total_matrix, x, gene_of_interest = small_genes_to_show, show_legend = (x==trajectories_mcrl[length(trajectories_mcrl)])) + labs(color="Gene", fill="Gene")),
  lapply(trajectories_mcrl, function(x) draw_cumsum_growth(trajectory = x, to_plot = "MemLike", window_size = 0.05, legend=(x==trajectories_mcrl[length(trajectories_mcrl)]))),
  lapply(trajectories_mcrl, function(x) plot_loess_2(total_matrix, x, gene_of_interest = "DPI", show_legend = (x==trajectories_mcrl[length(trajectories_mcrl)]), xAxisTitle = "Pseudotime") + ylab("DPI") + NoLegend())
  # lapply(trajectories_mcrl, function(x) plot_loess_2(total_matrix, x, gene_of_interest = shorten_geneset_names(genesets_to_show), xAxisTitle = "Pseudotime", show_legend = (x==trajectories_mcrl[length(trajectories_mcrl)])) + labs(color="Gene set",fill="Gene set"))
),
ncol = length(trajectories_mcrl), nrow = rows)
dev.off()




# PLOT METADATA OVER FA PLOT
paga_plot = function(c, type, continuous = F) {
  data = total_matrix
  if (c=='HLA-DRA') {
    c = "HLA.DRA"
    data[['HLA.DRA']] = total_matrix[['HLA-DRA']]
  }
  
  if (toupper(type) == "CH") {
    g=ggplot(data %>% filter(!is.na(New_ch_fa1)), aes(New_ch_fa1, New_ch_fa2))
  } else if (toupper(type) == "CL") {
    g=ggplot(data %>% filter(!is.na(New_CL_fa1)), aes(New_CL_fa1, New_CL_fa2))
  } else if (toupper(type)  %in% c("MCRL", "GPR")) {
    g=ggplot(data %>% filter(!is.na(New_mcrl_gpr_fa1)), aes(New_mcrl_gpr_fa1, New_mcrl_gpr_fa2))
  } else {
    return()
  }
  
  g = g +
    geom_point(color = "darkgrey") +
           geom_point(aes_string(color=c)) +
           xlab("FA1") +
           ylab("FA2") +
           theme(axis.ticks.x = element_blank(),
                 axis.text.x = element_blank(),
                 axis.ticks.y = element_blank(),
                 axis.text.y = element_blank(),
                 panel.grid.major = element_blank(),
                 panel.grid.minor = element_blank(),
                 panel.background = element_blank(),
                 axis.line = element_line(colour = "black"),
                 plot.title = element_text(hjust = 0.5, size = 22),
                 text = element_text(size = 16),
                 legend.title=element_text(size=16)
           )
  if (c == "MemLike") {
    g = g + scale_color_manual(values=met_colours, na.translate = F,
                               limits = c("Ex", "PD-1int CD127low", "ML", "Mem", "PD-1low CD127low"),
                               labels = c(bquote("T"["EX"]),
                                          bquote("T"["PINT"]),
                                          bquote("T"["ML"]),
                                          bquote("T"["MEM"]),
                                          bquote("T"["EFF"])
                               ))
  } else if (! continuous) {
    g = g+scale_color_manual(values=met_colours, na.translate=F)
  }
  return(g)
}

pdf(file.path(data_path, "ch_paga.pdf"), height = 4*6, width = 5.6, onefile = F)
egg::ggarrange(
  ggplot(total_matrix %>% filter(!is.na(New_ch_fa1)), aes(New_ch_fa1, New_ch_fa2)) +
    geom_point(color = "darkgrey") +
    geom_point(aes(color=as.factor(New_Ch_PAGA__NOINT_Clusters))) +
    xlab("FA1") +
    ylab("FA2") +
    theme(axis.ticks.x = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks.y = element_blank(),
          axis.text.y = element_blank(),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          panel.background = element_blank(),
          axis.line = element_line(colour = "black"),
          plot.title = element_text(hjust = 0.5, size = 22),
          text = element_text(size = 16),
          legend.title=element_text(size=16)
    ) +
    labs(color='Cluster') + 
    scale_color_manual(values=c("#2073a3","#ed7900","#009668","#ce1531","#b825e7","#8a5750","#e473bc","#a8b76a","#00b0bb","#b3c7e2","#f5b984","#8ddc95","#ff8c92")),
  paga_plot("Epitope", type='CH'),
  paga_plot("Disease_Stage", type='CH') + labs(color="Disease stage"),
  paga_plot("ELISPOT_cat", type='CH') + labs(color="ELISpot"),
  paga_plot("Escape_speed", type='CH') + labs(color="Escape rate"),
  paga_plot("log_clone_size", type='CH', continuous = T) + labs(color="log(Clone size)"),
  ncol = 1, nrow = 6)
dev.off()


pdf(file.path(data_path, "cl_paga.pdf"), height = 4*7, width = 5.6, onefile = F)
egg::ggarrange(
    ggplot(total_matrix %>% filter(!is.na(New_CL_fa1)), aes(New_CL_fa1, New_CL_fa2)) +
      geom_point(color = "darkgrey") +
      geom_point(aes(color=as.factor(New_CL_PAGA__NOINT_Clusters))) +
      xlab("FA1") +
      ylab("FA2") +
      theme(axis.ticks.x = element_blank(),
            axis.text.x = element_blank(),
            axis.ticks.y = element_blank(),
            axis.text.y = element_blank(),
            panel.grid.major = element_blank(),
            panel.grid.minor = element_blank(),
            panel.background = element_blank(),
            axis.line = element_line(colour = "black"),
            plot.title = element_text(hjust = 0.5, size = 22),
            text = element_text(size = 16),
            legend.title=element_text(size=16)
      ) +
      labs(color='Cluster') + 
      scale_color_manual(values=c("#2073a3","#ed7900","#009668","#ce1531","#b825e7","#8a5750","#e473bc","#a8b76a","#00b0bb","#b3c7e2","#f5b984","#8ddc95","#ff8c92")),
  paga_plot("MemLike", type='CL') + labs(color='Phenotype'),
  paga_plot("Disease_Stage", type='CL') + labs(color="Disease stage"),
  paga_plot("ELISPOT_cat", type='CL') + labs(color="ELISpot"),
  paga_plot("Epitope", type='CL'),
  paga_plot("log_clone_size", type='CL', continuous = T) + labs(color="log(Clone size)"),
  paga_plot("VL", type='CL') + labs(color="Viraemia"),
  ncol = 1, nrow = 7)
dev.off()


pdf(file.path(data_path, "mcrl_paga.pdf"), height = 4*5, width = 5.6, onefile = F)
egg::ggarrange(
  ggplot(total_matrix %>% filter(!is.na(New_mcrl_gpr_fa1)), aes(New_mcrl_gpr_fa1, New_mcrl_gpr_fa2)) +
    geom_point(color = "darkgrey") +
    geom_point(aes(color=as.factor(New_mcrl_gpr_PAGA_Clusters))) +
    xlab("FA1") +
    ylab("FA2") +
    theme(axis.ticks.x = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks.y = element_blank(),
          axis.text.y = element_blank(),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          panel.background = element_blank(),
          axis.line = element_line(colour = "black"),
          plot.title = element_text(hjust = 0.5, size = 22),
          text = element_text(size = 16),
          legend.title=element_text(size=16)
    ) +
    labs(color='Cluster') + 
    scale_color_manual(values=c("#2073a3","#ed7900","#009668","#ce1531","#b825e7","#8a5750","#e473bc","#a8b76a","#00b0bb","#b3c7e2","#f5b984","#8ddc95","#ff8c92")),
  paga_plot("VL", type='MCRL') + labs(color="Viraemia"),
  paga_plot("MemLike", type='MCRL') + labs(color='Phenotype'),
  paga_plot("Disease_Stage", type='MCRL') + labs(color="Disease stage"),
  paga_plot("ELISPOT", type='MCRL', continuous = T) + labs(color=bquote(bold("IFN-"*gamma~"ELISpot"))),
  ncol = 1, nrow = 5)
dev.off()






# DPI VIOLIN PLOTS
pdf(file.path(data_path, "ch_dpi_violin.pdf"), height = 3, width = 5)
ggplot(total_matrix %>% filter(!is.na(New_Ch_PAGA__NOINT_Clusters)),
       aes(as.factor(New_Ch_PAGA__NOINT_Clusters), DPI, fill = as.factor(New_Ch_PAGA__NOINT_Clusters))) + 
  geom_violin(scale = "width") +
  scale_fill_manual(values=c("#2073a3","#ed7900","#009668","#ce1531","#b825e7","#8a5750","#e473bc","#a8b76a","#00b0bb","#b3c7e2","#f5b984","#8ddc95","#ff8c92"), guide = "none") +
  theme_classic() +
  theme(axis.title.x = element_text(size=13, face='bold'),
        axis.text.x = element_text(size=12, face='bold')) +
  xlab("PAGA Cluster")
dev.off()

pdf(file.path(data_path, "cl_dpi_violin.pdf"), height = 3, width = 5)
ggplot(total_matrix %>% filter(!is.na(New_CL_PAGA__NOINT_Clusters)),
       aes(as.factor(New_CL_PAGA__NOINT_Clusters), DPI, fill = as.factor(New_CL_PAGA__NOINT_Clusters))) + 
  geom_violin(scale = "width") +
  scale_fill_manual(values=c("#2073a3","#ed7900","#009668","#ce1531","#b825e7","#8a5750","#e473bc","#a8b76a","#00b0bb","#b3c7e2","#f5b984","#8ddc95","#ff8c92"), guide = "none") +
  theme_classic() +
  theme(axis.title.x = element_text(size=13, face='bold'),
        axis.text.x = element_text(size=12, face='bold')) +
  xlab("PAGA Cluster")
dev.off()

pdf(file.path(data_path, "mcrl_dpi_violin.pdf"), height = 3, width = 4)
ggplot(total_matrix %>% filter(!is.na(New_mcrl_gpr_PAGA_Clusters)),
       aes(as.factor(New_mcrl_gpr_PAGA_Clusters), DPI, fill = as.factor(New_mcrl_gpr_PAGA_Clusters))) + 
  geom_violin(scale = "width") +
  scale_fill_manual(values=c("#2073a3","#ed7900","#009668","#ce1531","#b825e7","#8a5750","#e473bc","#a8b76a","#00b0bb","#b3c7e2","#f5b984","#8ddc95","#ff8c92"), guide = "none") +
  theme_classic() +
  theme(axis.title.x = element_text(size=13, face='bold'),
        axis.text.x = element_text(size=12, face='bold')) +
  xlab("PAGA Cluster")
dev.off()

