library(ggplot2)
library(RColorBrewer)
library(data.table)
library(egg)
source("~/Documents/Jerome/Kirby/HCV/metadata_colours.R")
# Paths
data_path = "~/Documents/Jerome/Kirby/HCV"
met = read.csv(file.path(data_path, 'HCV_metadata_August20_2022.csv'))
met = met[!is.na(met$UMAP_1),]
met$integrated_snn_res.1 = as.factor(met$integrated_snn_res.1)
met[met$Epitope_escapes == 'TRUE', "Epitope_escapes"] = 'Escape'
met[met$Epitope_escapes == 'FALSE', "Epitope_escapes"] = 'No escape'
met[,"Infection_status"] = 'Non-viraemic'
met[met$viral_load_IU_mL > 0, "Infection_status"] = 'Viraemic'


umap = function(colour, title = colour, continuous = F, log = F) {
  tmp = met
  if (log) {
    tmp[[colour]] = log(tmp[[colour]] + 1)
  }
  g = ggplot(tmp, aes_string("UMAP_1", "UMAP_2", color = colour)) + 
    geom_point(size=0.7) + 
    theme_classic() + 
    theme(
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      legend.title = element_blank(),
      plot.title = element_text(hjust=0.5, face='bold', size = 14),
      legend.text = element_text(size=12)
    ) +
    ggtitle(title)
  if (colour == "MemLike") {
    g = g + 
      guides(color = guide_legend(override.aes = list(size=3))) +
      scale_color_manual(values=met_colours, na.translate = F,
                               limits = c("Ex", "PD-1int CD127low", "ML", "Mem", "PD-1low CD127low"),
                               labels = c(bquote("T"["EX"]),
                                          bquote("T"["PINT"]),
                                          bquote("T"["ML"]),
                                          bquote("T"["MEM"]),
                                          bquote("T"["EFF"])
                               ))
  } else if (all(names(table(tmp[[colour]])) %in% names(met_colours))) {
    g = g + 
      guides(color = guide_legend(override.aes = list(size=3))) +
      scale_color_manual(values=met_colours, na.translate = F)
  } else if (continuous == F) {
    g = g + 
      guides(color = guide_legend(override.aes = list(size=3))) +
      scale_color_manual(values=c(brewer.pal(9, "Set1"), brewer.pal(12, "Set3")), na.translate = F)
  } else if (continuous == T) {
    g = g + scale_color_viridis_c(na.value = NA)
  }
  return(g)
}

pdf(file.path(data_path, "UMAP_and_barcharts_and_varplot", "all_UMAPs.pdf"), height = 18.3, width = 8, onefile = F)
egg::ggarrange(
  umap('integrated_snn_res.1', "Cluster"),
  umap("Disease_Outcome", "Disease Outcome"),
  umap("MemLike", "Phenotype"), #Sometimes may have to re-run this line multiple times until plot loads (i dont know why)
  umap("Disease_Stage", "Disease Stage"),
  umap("Epitope"),
  umap("Full_Subject", "Subject"),
  umap("Epitope_escapes"),
  umap("Escape_speed"),
  umap("ELISPOT_cat", bquote(bold("IFN-"*gamma~"ELISpot"))),
  umap('clone_size', "Clone size (log-transformed)", T, T),
  umap("Infection_status"),
ncol = 2, nrow = 6)
dev.off()
