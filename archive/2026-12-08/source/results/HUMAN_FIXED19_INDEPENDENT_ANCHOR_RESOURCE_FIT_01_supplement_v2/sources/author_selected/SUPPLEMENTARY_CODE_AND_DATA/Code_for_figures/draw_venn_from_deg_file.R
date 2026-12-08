library(dplyr)
library(ggplot2)
library(RColorBrewer)
library(data.table)
library(scales)
library(ggsignif)
library(ggpubr)
library(VennDiagram)
library(UpSetR)
source("~/Documents/Jerome/Kirby/HCV/metadata_colours.R")

# Paths
data_path = "~/Documents/Jerome/Kirby/HCV/"
futile.logger::flog.threshold(futile.logger::ERROR, name = "VennDiagramLogger")

# Jerome DEG
cluster_de_results = read.csv(file.path(data_path, "NEW_GSEA_MAST_and_Dotplots/DGE CSV files/DGE_MemLike.csv")) %>%
  filter(
    p_val_adj <= 0.05
  )

# Chart
clusters = c("Ex", "Mem", "ML", "PD-1int CD127low", "PD-1low CD127low")
input = lapply(clusters, function(x) {
  cluster_de_results[cluster_de_results$cluster == x, "gene"]
})
names(input) = c("T_EX",
                 "T_MEM",
                 "T_ML",
                 "T_PINT",
                 "T_EFF")

# Upset plot
pdf(file.path("~/Documents/Jerome/Kirby/HCV/venn_and_upset_plots/",  "fig3_upsetplot_phenotype_jeromeDEG_adjp_0.05.pdf"), height = 4, width = 6, onefile = F)
upset(
  fromList(input),
  
  mainbar.y.label = "# Commonly DE genes",
  sets.x.label = "# DE genes", 
  order.by = "freq",
  sets.bar.color=met_colours[clusters]
)
dev.off()


# Venn diagram of only up-regulated
upreg = lapply(clusters, function(x) {
  cluster_de_results[cluster_de_results$cluster == x & cluster_de_results[[which(colnames(cluster_de_results) %like% "avg_log")]] > 0, "gene"]
})

mat = matrix(0, nrow = 5, ncol = 5)
for (row in 1:5) {
  for (col in 1:5) {
    mat[row,col] = round(length(intersect(upreg[[row]], upreg[[col]]))/max(1,length(upreg[[row]]),na.rm = T) * 100,1)
  }
}
rownames(mat) = colnames(mat) = clusters

pdf(file.path("~/Documents/Jerome/Kirby/HCV/venn_and_upset_plots/", "fig3_venn_dotplot_jeromeDEG_adjp_0.05.pdf"), height = 2.2, width = 4)
ggplot(melt(mat) %>% filter(value > 0), aes(Var2,Var1,size=value,color=Var2)) + 
  geom_point() +
  scale_color_manual(values=met_colours,guide="none") +
  labs(x=NULL,y=NULL,color=NULL,size="Value (%)") +
  theme(axis.text.y = element_text(color = met_colours[rev(c("Ex", "PD-1int CD127low", "ML", "Mem", "PD-1low CD127low"))])) +
  scale_y_discrete(limits = rev(c("Ex", "PD-1int CD127low", "ML", "Mem", "PD-1low CD127low")),
                   labels = rev(c(
                     bquote("DEGs"^"up"~"in T"["EX"]),
                     bquote("DEGs"^"up"~"in T"["PINT"]),
                     bquote("DEGs"^"up"~"in T"["ML"]),
                     bquote("DEGs"^"up"~"in T"["MEM"]),
                     bquote("DEGs"^"up"~"in T"["EFF"])))) +
  scale_x_discrete(limits = c("Ex", "PD-1int CD127low", "ML", "Mem", "PD-1low CD127low"),
                   labels = c(bquote("T"["EX"]),
                              bquote("T"["PINT"]),
                              bquote("T"["ML"]),
                              bquote("T"["MEM"]),
                              bquote("T"["EFF"]))) +
  theme_classic()
dev.off()
