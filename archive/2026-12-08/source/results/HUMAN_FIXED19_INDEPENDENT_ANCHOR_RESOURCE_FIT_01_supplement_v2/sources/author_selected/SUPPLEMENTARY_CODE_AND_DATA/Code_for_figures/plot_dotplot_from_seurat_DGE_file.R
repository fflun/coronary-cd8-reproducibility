library(dplyr)
library(ggplot2)
library(RColorBrewer)
library(Matrix)
library(data.table)
library(scales)
library(ggsignif)
library(ggpubr)
source("~/Documents/Jerome/Kirby/HCV/metadata_colours.R")

# Paths
data_path = "~/Documents/Jerome/Kirby/HCV"
dge_path = file.path(data_path, "NEW_GSEA_MAST_and_Dotplots", "DGE CSV files")
out_path = file.path(data_path, "NEW_GSEA_MAST_and_Dotplots", "Gene Dotplots")
colours_list = c(brewer.pal(9, "Set1"),
                 brewer.pal(12, "Set3"))
# source(file.path(data_path, "de_funcs.R"))

purple = "#a5469e"
blue = "#0089d0"
red = "#cc0000"

genes = c()

memlike_axis = scale_x_discrete(limits = c("Ex", "PD-1int CD127low", "ML", "Mem", "PD-1low CD127low"),
                                labels = c(bquote(bold("T"["EX"])),
                                           bquote(bold("T"["PINT"])),
                                           bquote(bold("T"["ML"])),
                                           bquote(bold("T"["MEM"])),
                                           bquote(bold("T"["EFF"]))
                                ))

ch_t_axis = scale_x_discrete(limits = c("CH-T1_E", "CH-T1_L", "CH-T2_E", "CH-T2_L", "CH-T3_E", "CH-T3_L"),
                             labels = c(bquote(bold("CH-T1 (early)")),
                                        bquote(bold("CH-T1 (late)")),
                                        bquote(bold("CH-T2 (early)")),
                                        bquote(bold("CH-T2 (late)")),
                                        bquote(bold("CH-T3 (early)")),
                                        bquote(bold("CH-T4 (late)"))
                             ))

cl_t_axis = scale_x_discrete(limits = c("CL_T1b_early", "CL_T1b_late", "CL_T2a_early", "CL_T2a_late"),
                             labels = c(bquote(bold("CL-T1 (early)")),
                                        bquote(bold("CL-T1 (late)")),
                                        bquote(bold("CL-T2 (early)")),
                                        bquote(bold("CL-T2 (late)"))
                             ))

mcrl_t_axis = scale_x_discrete(limits = c("M-T1_E", "M-T1_L", "M-T2_E", "M-T2_L"),
                               labels = c(bquote(bold("M-T1 (early)")),
                                          bquote(bold("M-T1 (late)")),
                                          bquote(bold("M-T2 (early)")),
                                          bquote(bold("M-T2 (late)"))
                               ))

outcome_stage_axis = scale_x_discrete(limits = c("CH-Early", "CH-Late", "CL-Early", "CL-Late"),
                                      labels = c(bquote(bold("CH (early)")),
                                                 bquote(bold("CH (late)")),
                                                 bquote(bold("CL (early)")),
                                                 bquote(bold("CL (late)"))
                                      ))


genes[["MemLike"]] = c(
  "NKG7","FOS", "JUN", "JUNB", "TCF7", "IL7R","GZMH","CD27","GZMA","GZMB","GZMK","S1PR1","PRF1","LTB","BATF","CXCR4",
  "HOPX","FABP5","CD74","ITGB2","KLRF1",
  "KLRC2","IDH2","COTL1","HLA-DRA","CYTOR","GNLY", "TOX", "PDCD1", "TIGIT", "TBX21",
  "ENTPD1", "MKI67", "GZMB", "PRF1", "KLRG1", "TNFAIP3",
  "TBX21","IL12RB1","IL2RB","ZAP70","DUSP2", "FCRL6",
  # Addition AND ALSO STATISTICALLYU
  "KLRF1", "KLRC2", "KLRC3", "STMN1", "PDCD1", "TOX", "LAG3", "CTLA4",
  "MKI67","FOS", "IL12RB1" , "IL2RB" , "TNFSF14", "CD38" 
  # "APOBEC3C","CORO1A","ANXA5","LAT","TAP1","LIME1""LY6E"
)


genes[["ELISPOT_cat"]] = c(
  "HLA-DRA","HLA-DRB1",  "STMN1",  "PSMA2",  "FABP5",  "GZMA",  "IFNG",  "PTPN2",  "LAIR2",  "CX3CR1",  "TRBV4-2",  
  "ITGB7",  "IL7R",  "FOS",  "CD27",  "TOX",  "TCF7",  "JUNB",  "SELL",  "CCL5",  "TNFAIP3", "GNLY","FOXP1",  
  "GZMB",  "IFITM3",  "CD69",  "CD160",  "JUN",  "TRBV4",  "NKG7",  "GZMA",  "GZMH",  "CCL4",  "ZFP36L2",  
  "TPT1","NFATC1",  "CST7",  "CCR7",  "CXCR4",  "JUN",  "NR4A2",  "LCK","TPT1","LTB","SARAF","TXNIP","EEF1B2",
  "PIK3IP1","TOX","TBX21","FLI1","IFNG",
  "ENTPD1", "MKI67", "GZMB", "PRF1", "KLRG1", "TNFAIP3",
  # Addition AND ALSO STATISTICALLYU
  "BEX5","KLRF1","CLIC3", "KLRC2","CCL4","CXCL16"
)

genes[["Disease_Stage"]] = c(
  "GZMA","GZMH","CLIC1","CREM","LIME1","FOS","PSMB9","CD3G","CD27","LCK",
  "LAT","APOBEC3C","IL2RG","KLF6","FCRL6","CD27","PTPRCAP","PSMB9","FOS","LIME1",
  "CREM","CORO1A","NKG7","CLIC1","GZMH","GZMA","PASK","SARAF","CXCR4","IFITM2","CCR7",
  "PIK3IP1","S1PR1","ARID5A","ZFP36L2","FLI1","JUNB","IFNG",
  "ENTPD1", "MKI67", "GZMB", "PRF1", "KLRG1", "TNFAIP3"
)

# order genes by colours per cluster
# cluster_de_results = read.csv(file.path(data_path, "DGE_elispot_regressBatch_all.csv"))
# cluster_de_results = read.csv(file.path(data_path, "DGE_phenotype_regressBatch_all.csv"))
# cluster_de_results = read.csv(file.path(data_path, "DGE_res1_noclust10_regressBatch_all.csv"))
# cluster_de_results = openxlsx::read.xlsx(file.path(data_path, "DGE_res1_noclust10_regressBatch_all_FL.xlsx")) %>%
#   filter(gene %in% c(openxlsx::read.xlsx(file.path(data_path, "DGE_res1_noclust10_regressBatch_all_FL.xlsx")) %>%
#            filter(USE == 2 | USE == 1) %>% pull(gene)))

# input_csv = "DGE_mcrl_gpr_trajectories_split_EarlyLate.csv"
# input_csv = "DGE_ch_trajectories.csv"
# input_csv = "DGE_mcrl_gpr_trajectories.csv"
# input_csv = "DGE_ch_trajectories_split_EarlyLate.csv"
# input_csv = "DGE_New_mcrl_gpr_PAGA_Clusters.csv"
# input_csv = "DGE_New_Ch_PAGA__NOINT_Clusters.csv"
# input_csv = "DGE_integrated_snn_res.1.csv"
input_csv = "DGE_cl_trajectories_split_EarlyLate.csv"
# input_csv = "DGE_cl_trajectories.csv"
# input_csv = "DGE_New_CL_PAGA__NOINT_Clusters.csv"
# input_csv = "DGE_MemLike.csv"
# input_csv = "DGE_MemLike_CH.csv"
# input_csv = "DGE_MemLike_MCRL.csv"
# input_csv = "DGE_ELISPOT_cat.csv"
# input_csv = "DGE_Disease_Stage.csv"

cluster_de_results = read.csv(file.path(dge_path,input_csv))

# genes = openxlsx::read.xlsx("/Users/jeromesamir/Downloads/DGE_res1_noclust10_regressBatch_all_FL.xlsx",sheet=1)
# genes = genes %>% filter(USE == 1) %>% pull(gene) %>% unique()

cluster_de_results = cluster_de_results %>% 
  filter(
    # gene %in% names(which(table(cluster_de_results$gene) > 1)) &
    # ! gene %ilike% "(^MT-|^RP[SL][0-9]|^AC[0-9])" &
    # gene %in% genes$MemLike &
    # gene %in% genes$ELISPOT_cat &
      # gene %in% genes$Disease_Stage &
      # gene %in% genes &
    gene %in% c("HLA−DRA",
                "STAT1",
                "GZMH",
                "CD160",
                "IFNG",
                "CD74",
                "KLRC4−KLRK1",
                "TOX",
                "GZMA",
                "NKG7",
                "PFN1",
                "CCL4",
                "CCL5",
                "CD47",
                "FCRL6",
                "KLRG1",
                "GZMM",
                "TNFRSF10A",
                "ISG15",
                "JUN",
                "LAT",
                "CD27",
                "BCL3",
                "JUNB",
                "KLRK1",
                "S1PR1",
                "CCR7",
                "FOXP1",
                "GNLY",
                "FOSB",
                "FOS",
                "TXNIP",
                "EEF1A1",
                "IL7R",
                "TNFAIP3",
                "FP671120.8",
                "FTL",
                "CXCR4",
                "ID2",
                "TRBC1") &
    p_val <= 0.05
  )

# Order genes
tmp = as.data.table(cluster_de_results)
tmp = tmp[,.SD[which.max(avg_logFC)],by=gene]
gene_order = as.character(tmp[order(-tmp$cluster, tmp$avg_logFC),]$gene)
cluster_de_results$gene <- factor(cluster_de_results$gene, levels = gene_order)

g = ggplot(cluster_de_results, aes(as.factor(cluster), gene, size=pct.1, color = avg_logFC)) +
  geom_point() +
  theme_bw() +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        panel.background = element_blank(), axis.line = element_line(colour = "black")) +
  labs(color = "log(FC)", size=("% Expressed")) +
  # xlab(bquote(bold("Clusters"))) +
  xlab(bquote(bold("Trajectory"))) +
  # xlab(bquote(bold("IFN-"*gamma~"(Elispot)"))) +
  # xlab(bquote(bold("Cluster"))) +
  # xlab(bquote(bold("Disease Stage"))) +
  # xlab(bquote(bold("Subset"))) +
  # scale_x_discrete(limits = c("Ex", "PD-1int CD127low", "ML", "Mem", "PD-1low CD127low"),
  #                  labels = c(bquote(bold("T"["EX"])),
  #                             bquote(bold("T"["PINT"])),
  #                             bquote(bold("T"["ML"])),
  #                             bquote(bold("T"["MEM"])),
  #                             bquote(bold("T"["EFF"])))) +
  cl_t_axis +
  ylab(NULL) +
  scale_color_gradientn(colours = c("navy", purple, "light grey", "orange", red, red))

if (max(nchar(as.character(cluster_de_results$cluster)),na.rm = T) > 3) {
  g = g + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1, face = "bold"))
}

pdf(file.path(out_path, gsub("[.]csv", "_Dotplot_all.pdf", input_csv)),
    height = length(gene_order)/5.5 + # for number of genes
      2, # for axis labels and title
    width = (length(unique(cluster_de_results$cluster)) * 0.28) + # for clusters
      1.18 + 0.45 + # For legend + whitespace
      max(nchar(gene_order)) *0.08 # for gene names
)
g
dev.off()
