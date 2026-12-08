###干CD8 CD8与CD4
library(Seurat)
library(dplyr)
library(ggplot2)
library(RColorBrewer)
library(ggpubr)

setwd("D:/GO和KEGG富集分析练习/代码数据")
T_cells <- readRDS("干CD8终终版.rds")

new_idents <- as.character(Idents(T_cells))
new_idents <- case_when(
  new_idents %in% c("Tcf7hi CD8T", "Naive CD8T", "Tcf7lo CD8T") ~ "CD8T",
  new_idents %in% c("Tfh", "CD4 Teff", "CD4 Tmem", "Treg") ~ "CD4T",
  TRUE ~ new_idents  # 保留其他原有标识
)
T_cells$merged_ident <- factor(new_idents)
Idents(T_cells) <- "merged_ident"
DimPlot(T_cells , reduction = "umap", label = T,label.size = 2)
###细胞比例
cluster_cell_counts <- table(Idents(T_cells))
total_cells <- nrow(T_cells@meta.data)
cluster_frequencies <- cluster_cell_counts / total_cells

cluster_freq_df <- data.frame(Cluster = names(cluster_frequencies),
                              Frequency = as.numeric(cluster_frequencies)) 
ggplot(cluster_freq_df, aes(x = Cluster, y = Frequency, fill = Cluster)) +
  geom_bar(stat = "identity") +
  labs(title = "Cell Frequency per Cluster",
       x = "Cluster",
       y = "Cell Frequency") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  geom_text(aes(label = sprintf("%.2f%%", Frequency * 100)), vjust = -0.5, size = 3)
#####  不同组别的细胞比例分析图####
colours <- c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00", 
             "#FFFF33", "#A65628", "#F781BF", "#999999", "#66C2A5", 
             "#FC8D62", "#8DA0CB", "#E78AC3", "#A6D854", "#FFD92F")

library(tidyr)
cluster_cell_counts <- table(Idents(T_cells))
group <- T_cells@meta.data$group
group_cell_counts <- table(group, Idents(T_cells))
group_frequencies_long<- as.data.frame(group_cell_counts)
names(group_frequencies_long) <- c("group", "cluster", "CellNumber")
total_cells <- nrow(T_cells@meta.data)
group_frequencies_long <- group_frequencies_long %>%
  group_by(group) %>%
  mutate(Frequency = CellNumber / total_cells)
ggplot(group_frequencies_long, aes(x = cluster, y = Frequency, fill = group)) +
  geom_bar(stat = "identity", position = "dodge") +
  #geom_text(aes(label = sprintf("%.2f", Frequency)), 
  #position = position_dodge(width = 0.9), 
  #vjust = -0.5, 
  #size = 2, 
  #color = "black") +  # 添加文本标签，显示频率并保留两位小数
  labs(title = "Cell Frequency per Cluster ",
       x = "cluster",
       y = "Frequency") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_fill_discrete(name = "group")


###堆叠柱状图细胞比例
prop_all <- T_cells@meta.data %>%
  group_by(group, merged_ident) %>%
  summarise(n_cells = n(), .groups = "drop") %>%
  group_by(group) %>%
  mutate(prop = n_cells / sum(n_cells)) %>%
  ungroup()

ggplot(prop_all, aes(x = group, y = prop, fill = merged_ident)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_y_continuous(labels = scales::percent) +
  labs(title = "Cell Type Composition by Group",
       y = "Percentage", x = "Group") +
  theme_minimal()

