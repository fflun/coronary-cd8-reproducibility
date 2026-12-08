library(msigdbr)
library(scater)
library(Matrix)
library(data.table)
library(dplyr)
library(egg)
library(ggplot2)
library(openxlsx)
library(fgsea)
library(tidyverse)
source("/Users/jeromesamir/Documents/Jerome/Kirby/HCV/GSEA_and_MAST_and_dotplots/gsea_funcs.R")
data_path = "~/Documents/Jerome/Kirby/HCV/NEW_GSEA_MAST_and_Dotplots"
dge_path = file.path(data_path, "DGE CSV files")
out_path = file.path(data_path, "GSEA")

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

# Get gene sets from databases and csv files
if (!exists("msig_data")) {
  msig_data = msigdbr(species = "Homo sapiens")
}
gene_sets = msig_data %>% filter(gs_name %in% pathways_of_interest) %>% split(x = .$gene_symbol, f = .$gs_name)

custom_gene_sets = read.xlsx(file.path(data_path, "GENE_SIGNATURE_CURATED_HCV.xlsx"), sheet=1, colNames=T)
custom_gene_sets <- custom_gene_sets %>% 
  as.list() %>%
  lapply(function(x) x[!is.na(x)])
# custom_gene_sets = custom_gene_sets[names(custom_gene_sets) %in% pathways_of_interest]
# custom_gene_sets <- custom_gene_sets[sapply(custom_gene_sets, function(x) sum(x %in% dge$gene)) > 10] # Keep only gene sets with more than 10 genes im our data
all_gene_sets = c(gene_sets, custom_gene_sets)


# Read in DGE csv
for (input_csv in c(
  # "DGE_clustMemLike.csv",
  # "DGE_ch_tr_earlylate.csv",
  # "DGE_CL_tr_earlylate.csv",
  # "DGE_mcrl_tr_earlylate.csv",
  # "DGE_clustOutcome_Stage.csv",
  # "DGE_integrated_snn_res.1.csv"
  "DGE_cl_trajectories_split_EarlyLate.csv"
)) {
  dge = read.csv(file.path(dge_path, input_csv))
  clusters_ordered = as.character(sort(names(table(dge$cluster))))
  colnames(dge)[colnames(dge) %like% "avg_log2FC"] = "avg_logFC"
  gsea_results = list()
  for (c in clusters_ordered) {
    dge_of_cluster = dge %>% filter(cluster == c)
    genelist = dge_of_cluster$avg_logFC
    names(genelist) = dge_of_cluster$gene
    gsea_results[[c]] <- fgsea(pathways=all_gene_sets, stats=genelist, nperm=10000)
  }
  
  # Save GSEA results to CSV
  write.csv(
    apply(do.call(rbind,lapply(names(gsea_results), function(x) data.frame("condition" = x, gsea_results[[x]]))),2,as.character),
    file.path(out_path, gsub("[.]csv", "_GSEA_results.csv", input_csv)),
    row.names = F
  )
  
  # Take only GSEA results which have low adjusted pvalue for at least one condition
  gsea_plot_data = do.call(rbind,lapply(names(gsea_results), function(x) data.frame("condition" = x, gsea_results[[x]])))
  if (input_csv %in% c("DGE_CL_tr_earlylate.csv", "DGE_cl_trajectories_split_EarlyLate.csv", "DGE_mcrl_tr_earlylate.csv")) {
    gsea_plot_data = gsea_plot_data %>% filter(pathway %in% c(gsea_plot_data[gsea_plot_data$pval <= 0.05, "pathway"]))
  } else {
    gsea_plot_data = gsea_plot_data %>% filter(pathway %in% c(gsea_plot_data[gsea_plot_data$padj <= 0.05, "pathway"]))
  }
  # gsea_plot_data = getTopGeneSets(gsea_results, n = 10000, p_value_cutoff = 0.05)
  if (nrow(gsea_plot_data) > 0) {
    gsea_plot_data = gsea_plot_data %>% complete(condition,pathway) # add NAs for plot
    
    # Clean up pathway names:
    gsea_plot_data$pathway = gsub("HALLMARK_(.*)", "\\1 (HM)", gsea_plot_data$pathway)
    gsea_plot_data$pathway = gsub("REACTOME_(.*)", "\\1 (REACTOME)", gsea_plot_data$pathway)
    gsea_plot_data$pathway = gsub("PID_(.*)", "\\1 (PID)", gsea_plot_data$pathway)
    gsea_plot_data$pathway = gsub("KEGG_(.*)", "\\1 (KEGG)", gsea_plot_data$pathway)
    gsea_plot_data$pathway = gsub("[.][.]", " (", gsea_plot_data$pathway)
    gsea_plot_data$pathway = gsub("[.]$", ")", gsea_plot_data$pathway)
    gsea_plot_data$pathway = gsub("[._]+", " ", gsea_plot_data$pathway)
    gsea_plot_data$pathway = gsub("PD 1", "PD-1", gsea_plot_data$pathway)
    
    # Order pathways by condition
    tmp = as.data.table(gsea_plot_data)
    tmp = tmp[,.SD[which.max(NES)],by=pathway]
    pathway_order = as.character(tmp[order(-tmp$condition, tmp$NES),]$pathway)
    gsea_plot_data$pathway = factor(gsea_plot_data$pathway, levels = pathway_order)
    gsea_plot_data$condition = factor(gsea_plot_data$condition, unique(gsea_plot_data$condition))
    
    
    # plot
    g = ggplot(gsea_plot_data, aes(y=pathway, x=condition)) +
      geom_tile(aes(fill = NES), colour = "white", size=0.25) + 
      theme_classic() +
      labs(x=NULL,y=NULL,title=NULL) +
      scale_fill_gradientn(colours=c("blue", "white", "red"), 
                           # colours=c("blue", "white", "red", "darkred"), 
                           na.value = 'darkgrey',
                           guide=guide_colourbar(),
                           name="NES",
                           limits=c(min(gsea_plot_data$NES, na.rm = TRUE), max(gsea_plot_data$NES, na.rm = TRUE))) + 
      scale_x_discrete(expand=c(0,0)) +
      scale_y_discrete(expand=c(0,0)) +
      coord_fixed() +
      theme(legend.position = "right",
            panel.border = element_rect(colour='black',size=0.7,fill=NA))
    if (max(nchar(as.character(gsea_plot_data$condition))) >= 3) {
      g = g + theme(axis.text.x = element_text(angle=90,hjust=1,vjust=0.5,face='bold'))
    } else {
      g = g + theme(axis.text.x = element_text(face='bold'))
    }
    pdf(file.path(out_path, gsub("[.]csv", "_GSEA_heatmap.pdf", input_csv)),
        height = (length(pathway_order)/9 + # for number of genes
          2)*1.3, # for axis labels and title
        width = ((length(unique(gsea_plot_data$condition)) * 0.28) + # for clusters
          0.5 + 0.45 + # For legend + whitespace
          max(nchar(pathway_order)) *0.05) * 1.3 # for gene names
    )
    if (input_csv == "DGE_clustMemLike.csv") {
      print(g + memlike_axis)
    } else if (input_csv == "DGE_ch_tr_earlylate.csv") {
      print(g + ch_t_axis)
    } else if (input_csv %in% c("DGE_CL_tr_earlylate.csv", "DGE_cl_trajectories_split_EarlyLate.csv")) {
      print(g + cl_t_axis)
    } else if (input_csv == "DGE_mcrl_tr_earlylate.csv") {
      print(g + mcrl_t_axis)
    } else if (input_csv == "DGE_clustOutcome_Stage.csv") {
      print(g + outcome_stage_axis)
    } else {
      print(g)
    }
    dev.off()
  }
}


