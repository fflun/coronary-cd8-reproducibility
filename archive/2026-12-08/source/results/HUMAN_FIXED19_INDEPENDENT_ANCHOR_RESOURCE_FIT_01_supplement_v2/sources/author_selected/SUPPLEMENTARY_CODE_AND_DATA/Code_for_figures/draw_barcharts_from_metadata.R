library(ggplot2)
library(RColorBrewer)
library(data.table)
library(egg)
library(dplyr)
source("~/Documents/Jerome/Kirby/HCV/metadata_colours.R")
# Paths
data_path = "~/Documents/Jerome/Kirby/HCV"
sct_data_path = file.path(data_path, 'sct_combine')
met = read.csv(file.path(data_path, 'HCV_metadata_August20_2022.csv'))

chr = met %>% filter(!is.na(met$New_ch_fa1))
clr = met %>% filter(!is.na(met$New_CL_fa1))
mcrl = met %>% filter(!is.na(met$New_mcrl_gpr_fa1))

pdf(file.path(data_path, "chronic_and_clearer_barcharts_by_memlike.pdf"), height = 3, width = 3)
ggplot(clr[!is.na(clr$MemLike),], aes(x=MemLike, fill=Disease_Stage)) + geom_bar(stat = "count", position = "stack") +
  theme_classic() +
  theme(axis.title.y = element_text(size = 14, face = "bold"),
        axis.text.x = element_text(size = 12, face = "bold",angle = 90, vjust = 0.5, hjust = 1),
        axis.text.y = element_text(size = 12),
        legend.title = element_blank(),
        legend.text = element_text(size = 12),
        legend.position = "top") + 
  scale_fill_manual(values=met_colours) +
  scale_x_discrete(limits = c("Ex", "PD-1int CD127low", "ML", "Mem", "PD-1low CD127low"),
                   labels = c(
                     bquote(bold("T"["EX"])),
                     bquote(bold("T"["PINT"])),
                     bquote(bold("T"["ML"])),
                     bquote(bold("T"["MEM"])),
                     bquote(bold("T"["EFF"]))
                   )) +
  xlab(NULL) + ylab("# Cells")
dev.off()


barchart = function(data, xaxis, colour, xaxis_title = xaxis, legend_title = NULL) {
  tmp = data[!is.na(data[[colour]]) & !is.na(data[[xaxis]]),]
  tmp[[xaxis]] = factor(tmp[[xaxis]], levels=sort(unique(tmp[[xaxis]])))
  g = ggplot(tmp, aes_string(xaxis, fill = colour)) + 
    geom_bar(position="fill") + 
    theme_classic() + 
    labs(fill=legend_title,x=xaxis_title,y="Frequency") +
    guides(fill = guide_legend(override.aes = list(size=3)))
  
  if (max(nchar(as.character(tmp[[xaxis]])),na.rm = T) > 3) {
    g = g + theme(
      legend.text = element_text(size=12),
      legend.title = element_text(size=12),
      axis.title.x = element_text(size=13, face='bold'),
      axis.text.x = element_text(angle=90,hjust=1,vjust=0.5,face='bold',size=12)
    )
  } else {
    g = g + theme(
      legend.text = element_text(size=12),
      legend.title = element_text(size=12),
      axis.title.x = element_text(size=13, face='bold'),
      axis.text.x = element_text(size=12, face='bold')
    )
  }
  
  if (colour == "MemLike") {
    g = g + 
      scale_fill_manual(values=met_colours, na.translate = F,
                        limits = c("Ex", "PD-1int CD127low", "ML", "Mem", "PD-1low CD127low"),
                        labels = c(bquote("T"["EX"]),
                                   bquote("T"["PINT"]),
                                   bquote("T"["ML"]),
                                   bquote("T"["MEM"]),
                                   bquote("T"["EFF"])
                        ))
  } else if (all(names(table(tmp[[colour]])) %in% names(met_colours))) {
    g = g + 
      scale_fill_manual(values=met_colours, na.translate = F)
  } else if (continuous == F) {
    g = g + 
      scale_fill_manual(values=c(brewer.pal(9, "Set1"), brewer.pal(12, "Set3")), na.translate = F)
  }
  return(g)
}

pdf(file.path(data_path, "metadata_barcharts.pdf"), height = 3*2.5, width = 5, onefile = F)
egg::ggarrange(
  barchart(met, "integrated_snn_res.1", "MemLike", xaxis_title = "Cluster", legend_title = "Phenotype"),
  barchart(met, "integrated_snn_res.1", "Epitope", xaxis_title = "Cluster", legend_title = "Epitope"),
  barchart(chr, "New_Ch_PAGA__NOINT_Clusters", "MemLike", xaxis_title = "PAGA Cluster", "Phenotype"),
  ncol = 1, nrow = 3
)
dev.off()
