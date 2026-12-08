library(Matrix)
library(Seurat)
library(dplyr)
library(harmony)
library(cowplot)
library(ggplot2)
library(clustree)
setwd("D:/GO和KEGG富集分析练习/代码数据")
T_cells <- readRDS("T_cell_new_0.8_3000_25_400_30_0.3.rds")

DimPlot(T_cells, reduction = "umap", label = TRUE)
DimPlot(T_cells, reduction = "umap",  split.by = "group")
FeaturePlot(T_cells, features = markergenes,split.by = "group") 
FeaturePlot(T_cells, features = markergenes) 
###调整参数
T_cells <- FindClusters(T_cells,resolution = 7.5)
DimPlot(T_cells, reduction = "umap", label = TRUE, pt.size = 0.5)

###分59个群,去掉46，49,55,56,59
T_cells_filter <- subset(T_cells, idents = c(0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19
                                             ,20,21,22,23,24,25,26,27,28,29,30,31,32,33,34,35,
                                             36,37,38,39,40,41,42,43,44,45,47,48,50,51,52,53,54,57,58))

DimPlot(T_cells_filter, reduction = "umap", label = TRUE)

##合并注释
celltype=data.frame(ClusterID=0:59,
                    celltype= 0:59) 
celltype[celltype$ClusterID %in% c(47),2]='Tox+T'   
celltype[celltype$ClusterID %in% c(1,3,4,5,6,10,11,14,17,34,35),2]='Naive CD8T' 
celltype[celltype$ClusterID %in% c(50,38,26,58,18,20),2]='CD8 Tcm'
celltype[celltype$ClusterID %in% c(19,41),2]='NK_like CD8T'
celltype[celltype$ClusterID %in% c(25),2]='Gzmk+CD8T'  
##注释Tcf7hi CD8T 
#celltype[celltype$ClusterID %in% c(50,38,26,58,18,20,19,41),2]='Tcf7hi CD8T'
##注释Tcf7lo CD8T
#celltype[celltype$ClusterID %in% c(25),2]='Tcf7lo CD8T'  

celltype[celltype$ClusterID %in% c(36),2]='MIX T'
celltype[celltype$ClusterID %in% c(37),2]='NK'
celltype[celltype$ClusterID %in% c(51),2]='NKT'
celltype[celltype$ClusterID %in% c(13),2]='γδT'
celltype[celltype$ClusterID %in% c(12),2]='CD4 Teff'
celltype[celltype$ClusterID %in% c(2),2]='CD4 Tmem'
celltype[celltype$ClusterID %in% c(24,27,48),2]='Tfh'
celltype[celltype$ClusterID %in% c(8,15,30,33,29),2]='Treg'
celltype[celltype$ClusterID %in% c(28,31,40,42,43,44,45,57),2]='prolif.DP T'
celltype[celltype$ClusterID %in% c(0,53,9,22,16,7,32,21,23,39,52,54),2]='Rag1+DP T'

T_cells_filter@meta.data$celltype = "NA"
for(i in 1:nrow(celltype)){
  T_cells_filter@meta.data[which(T_cells_filter@meta.data$seurat_clusters == celltype$ClusterID[i]),'celltype'] <- celltype$celltype[i]}
table(T_cells_filter@meta.data$celltype)

Idents(T_cells_filter) <- "celltype"
DimPlot(object = T_cells_filter, reduction = 'umap', label = T,label.size = 3)
saveRDS(T_cells_filter, file = "干CD8终终版.rds")

###绘制下差异基因谱
##见T细胞重聚类.R
T_cells <- T_cells_filter
##marker可视化##
marker_gene=c("Pdcd1","Havcr2","Slamf6","Cd101","Cd69","Klrg1","Mki67","Ccr5","Cx3cr1","Cxcr3","Cxcr5") 
marker_gene=c("Klrg1","Il7r","Eomes","Tbx21")  ##Il7r/Cd127,Tbet/Tbx21
marker_gene=c("Cd4","Cd8a","Cd3e") 
marker_gene=c("Klrb1c","Ncr1","Itga2","Itgam")  #Klrb1c/NK1.1  Ncr1/nkp46  Itgam/Cd11b  Cd49b/Itga2
marker_gene=c("Cd160","Cd247","Nkg7","Prf1","Ccl3","Gzmb","Znf683") 
marker_gene=c("Tcf7","Sell","Ccr7","Bcl6","Foxo1","Stat3","Id3","Myb","Bach2","Eomes") 
marker_gene=c("Pdcd1","Lag3","Cd200","Cxcr5","Slamf6","Nt5e","Tox") 
marker_gene=c("Tox","Gzmb") 
marker_gene=c("Cd44","Fas","Sell","Ccr7")
marker_gene=c("Tcrg-C1","Kit","Il17a") 
marker_gene=c("Cd8a","Cd4")

DimPlot(T_cells, reduction = "umap", group.by='group') 
FeaturePlot(T_cells, features = marker_gene) 
DimPlot(T_cells, reduction = "umap", label = TRUE)
DimPlot(T_cells, reduction = "umap", label = TRUE, group.by = "seurat_clusters")
###如果想提取某个组数据分析
unique(T_cells@meta.data$group)
HFD_T_cells <- subset(T_cells, group == "LDLR_HFD(sampleB)")
DimPlot(HFD_T_cells, reduction = "umap", pt.size = 0.5)
FeaturePlot(HFD_T_cells, features = marker_gene) 

marker_gene=c("Tcf7","Cd4","Cd8a","Cd3e","Mr1","Ncam1","Sell","Cd44") ##Mr1就是Cd1d，CD56就是Ncam1，NKT中表达
FeaturePlot(T_cells, reduction = "umap",features = marker_gene) 
FeaturePlot(T_cells, reduction = "umap",features = "Tcf7",split.by = "group") 

###如果想提取某个亚群进行分析
CD8_subset <- subset(T_cells, idents = c("CD8_2","CD8_3"))
CD8_subset <- subset(T_cells, idents = c("CD8_2"))
saveRDS(T_cells, file = "自己数据CD8T_2和CD8T_3.rds")

####1、每个cluster基因表达数量分析（去掉表达0的数量）###

expression_data <- T_cells@assays$RNA@counts
total_expression_per_cluster <- rowSums(expression_data)
cluster_expression_counts <- tapply(1:ncol(expression_data), Idents(T_cells), 
                                    function(cells) Matrix::rowSums(expression_data[, cells]))

cluster_gene_counts_df <- data.frame(
  Cluster = names(cluster_expression_counts),
  Gene_Count = sapply(cluster_expression_counts, function(x) sum(x > 0))
)
cluster_gene_counts_df$Cluster <- factor(cluster_gene_counts_df$Cluster)
ggplot(cluster_gene_counts_df, aes(y = Cluster, x = Gene_Count, fill = Cluster)) +
  geom_bar(stat = "identity") +
  geom_text(aes(label = Gene_Count), hjust = -0.3, size = 3) +
  theme_minimal() +
  labs(title = "Gene Expression Counts per Cluster",
       y = "Cluster",
       x = "Gene Expression Counts") +
  theme(legend.position = "none")

# 加载必要的库
library(Seurat)
library(ggplot2)
library(Matrix)

# 提取计数矩阵
expression_data <- T_cells@assays$RNA@counts
meta_data <- T_cells@meta.data

# 获取细胞亚群的identities
clusters <- Idents(T_cells)
groups <- meta_data$group  # 假设分组信息在meta_data中名为'group'

# 初始化一个数据框来存储每个cluster和group的基因数量
result <- data.frame()

# 计算每个cluster内不同group的基因数量
for (cluster in unique(clusters)) {
  for (group in unique(groups)) {
    cells <- which(clusters == cluster & groups == group)
    if (length(cells) > 0) {
      gene_count <- sum(rowSums(expression_data[, cells]) > 0)
      result <- rbind(result, data.frame(Cluster = cluster, Group = group, Gene_Count = gene_count))
    }
  }
}

# 绘制条形图
ggplot(result, aes(y = Cluster, x = Gene_Count, fill = Group)) + 
  geom_bar(stat = "identity", position = "dodge") + 
  geom_text(aes(label = Gene_Count), position = position_dodge(width = 0.9), hjust = -0.3, size = 3) + 
  theme_minimal() + 
  labs(title = "Gene Expression Counts per Cluster and Group", 
       y = "Cluster", 
       x = "Gene Expression Counts") + 
  theme(legend.position = "right")

###  1.2不同组别的cluster基因表达数量###
expression_data <- T_cells@assays$RNA@counts
meta_data <- T_cells@meta.data
meta_data$Cluster <- as.character(Idents(T_cells))
meta_data$Cell <- rownames(meta_data)
result <- data.frame()
for (cluster in unique(meta_data$Cluster)) {
  for (group in unique(meta_data$group)) {

    cells <- meta_data$Cell[meta_data$Cluster == cluster & meta_data$group == group]
    sub_data <- expression_data[, cells, drop = FALSE]
    gene_count <- sum(rowSums(sub_data) > 0)
    result <- rbind(result, data.frame(Cluster = cluster, Group = group, GeneCount = gene_count))
  }
}

ggplot(result, aes(x = Cluster, y = GeneCount, fill = Group)) +
  geom_bar(stat = "identity", position = "dodge") +
  geom_text(aes(label = GeneCount), vjust = -0.3, position = position_dodge(width = 0.9)) +
  theme_minimal() +
  labs(title = "Gene Expression Counts per Cluster in Different Groups",
       x = "Cluster",
       y = "Gene Expression Counts",
       fill = "Group") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  coord_flip()  # 添加这行来翻转坐标轴




###  2.每个cluster的cell frequency分析###

cluster_cell_counts <- table(Idents(T_cells))
total_cells <- nrow(T_cells)
cluster_frequencies <- cluster_cell_counts / total_cells
cluster_freq_df <- data.frame(Cluster = names(cluster_frequencies),
                              Frequency = as.numeric(cluster_frequencies)) 
##绘图##
ggplot(cluster_freq_df, aes(x = Cluster, y = Frequency, fill = Cluster)) +
  geom_bar(stat = "identity") +
  labs(title = "Cell Frequency per Cluster",
       x = "Cluster",
       y = "Cell Frequency") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  geom_text(aes(label = sprintf("%.2f%%", Frequency * 100)), vjust = -0.5, size = 3)


######2.2 不同组别的cell frequency分析###分开的柱状图，显示值
library(tidyr)
library(ggplot2)
cluster_cell_counts <- table(Idents(T_cells))
group <- T_cells@meta.data$group
group_cell_counts <- table(group, Idents(T_cells))
group_frequencies_long<- as.data.frame(group_cell_counts)
names(group_frequencies_long) <- c("group", "celltype", "CellNumber")
total_cells <- nrow(T_cells@meta.data)
group_frequencies_long <- group_frequencies_long %>%
  group_by(group) %>%
  mutate(Frequency = CellNumber / total_cells)
ggplot(group_frequencies_long, aes(x = celltype, y = Frequency, fill = group)) +
  geom_bar(stat = "identity", position = "dodge") +
  labs(title = "Cell Frequency per Celltype ",
       x = "celltype",
       y = "Frequency") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_fill_discrete(name = "group") +  # 添加标签，显示频率并保留两位小数
  geom_text(aes(label = sprintf("%.2f", Frequency)), 
                                                 position = position_dodge(width = 0.9), 
                                                 vjust = -0.5, 
                                                 size = 2, 
                                                 color = "black") 

#####  3.不同组别的细胞比例分析  堆叠柱状图  
group_table <- as.data.frame(table(T_cells@meta.data$group,T_cells@meta.data$celltype))
names(group_table) <- c("group","celltype","CellNumber")
colours <- c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#E67E22", 
             "#FFFF33", "#A65628", "#F781BF", "#999999", "#66C2A5", 
             "#FC8D62", "#8DA0CB", "#FF4136", "#A6D854", "#FFD92F")

plot_group<-ggplot(T_cells@meta.data,aes(x=group,fill=celltype))+
  geom_bar(position="fill")+
  scale_fill_manual(values=colours) + 
  theme(panel.grid = element_blank(),
        panel.background = element_rect(fill = "transparent",colour = NA),
        axis.line.x = element_line(colour = "black") ,
        axis.line.y = element_line(colour = "red") ,
        plot.title = element_text(lineheight=.8, face="bold", hjust=0.5, size =16)
  )+labs(y="Percentage")
plot_group




#####   4.计算CD8数量##
CD8_cells = T_cells[, Idents(T_cells) %in% c( "CD8_1","CD8_2","CD8_3" )]
group_counts <- table(CD8_cells@meta.data$group)
num_hfd <- group_counts["LDLR_HFD(sampleB)"] ###或者直接查看table
num_hfd <- group_counts["LDLR_ND(sampleA)"] 

##计算表达TCF7细胞数量
gene_of_interest <- "Tcf7"

# 提取 HF 组和 ND 组中表达该基因的细胞索引
hf_gene_indices <- which(CD8_cells @meta.data$group == "LDLR_HFD(sampleB)" & CD8_cells @assays$RNA[gene_of_interest, ] > 0)
nd_gene_indices <- which(CD8_cells @meta.data$group == "LDLR_ND(sampleA)" & CD8_cells @assays$RNA[gene_of_interest, ] > 0)
wt_gene_indices <- which(CD8_cells @meta.data$group == "WT_ND(sampleC)" & CD8_cells @assays$RNA[gene_of_interest, ] > 0)
# 计算 HF 组和 ND 组中表达该基因的细胞数量
num_hf_gene_cells <- length(hf_gene_indices)
num_nd_gene_cells <- length(nd_gene_indices)
num_WT_gene_cells <- length(wt_gene_indices)