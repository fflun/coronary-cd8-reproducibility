library(Seurat)
library(dplyr)
library(ggplot2)
library(RColorBrewer)
library(ggpubr)

##library(scCustomize)#seurat需要4.3.0.1，R需要4.3.3 暂不可用
setwd("D:/GO和KEGG富集分析练习/代码数据")
T_cells <- readRDS("干CD8终终版.rds")
#T_cells <- readRDS("干CD8.rds")
DimPlot(T_cells , reduction = "umap", label = T,label.size = 2)

CD8_cells <- subset(T_cells, subset = celltype %in% c("Naive CD8T","CD8 Tcm","NK_like CD8T","Gzmk+CD8T")) 
CD8_cells<- subset(T_cells,subset = celltype %in% c("Naive CD8T","Tcf7hi CD8T", "Tcf7lo CD8T"))
CD4_cells <- subset(T_cells,subset = celltype %in% c("Treg","CD4 Tmem", "Tfh","CD4 Teff"))
DimPlot(CD8_cells , reduction = "umap", label = TRUE)
Idents(T_cells)
unique(T_cells@active.ident)
rm(T_cells )
##过滤掉周围的散在细胞
filter_min <- -8  # UMAP_1的最小值
filter_max <- 5   # UMAP_1的最大值
filter_min_2 <- -5 # UMAP_2的最小值
filter_max_2 <- 5 # UMAP_2的最大值
CD8_cells<- subset(CD8_cells, subset = (UMAP_1 > filter_min & UMAP_1 < filter_max) & (UMAP_2 > filter_min_2 & UMAP_2 < filter_max_2))
DimPlot(CD8_cells, reduction = "umap", label = TRUE,label.size = 2)

###cluster规定顺序
celltype_order <- c("Naive CD8T","Tcf7hi CD8T",
                    "Tcf7lo CD8T","Tox+T","Treg","Tfh","CD4Teff",
                    "CD4 Tmem","Mix T","prolif.DP T","Rag1+DP T","NKT","NK")
celltype_order <- c("Naive CD8T","Tcf7hi CD8T", "Tcf7lo CD8T")
CD8_cells$celltype <- factor(CD8_cells$celltype, levels = celltype_order)
###自定义基因列表的可视化（低配气泡图）
DefaultAssay(CD8_cells) <- "RNA"
##markers <- FindAllMarkers(CD8_cells, only.pos = F)
my36colors <- rainbow(36) ##自定义36种颜色
markergenes <- c("Sell","Ccr7","Lef1", "Tcf7","Il7r",
                 "Gzmk","Gzma","Gzmb","Ifng","Nkg7","Fasl","Tnf",
                 "Mki67","Top2a","Ly6a",
                 "Pdcd1","Ctla4","Lag3","Entpd1","Tox",
                 "Cd27","Cd28",
                 #"Xcl1","Ccr5","Cxcl10","Cxcr5","Ccl3","Cxcr3",
               "Ccl5",
                "Id3","Id2","Eomes","Foxo1","Tbx21","Slamf6",
                 "Cd69","Cd38","Cd44")
markergenes <- c("Sell","Cd44","Cd8a","Gzmk")
markergenes <- c("Cd8a","Cd4")
markergenes <- c("Gzmb","Gzma","Ifng")
markergenes <- c("B3gat1","Cd27","Cd28")
markergenes <- c("Gzmb","Cd8a","Tcf7","Gzmk","Sell","Cd44","Ccr7")
markergenes <- c("Klrc2","Klrk1","Klra7","Klre1","Klrc1","Klra1")
markergenes <- c("Cd69")
markergenes <- c("Lef1","Tmsb10","Klrc1","Ccl5","Stat1","Xcl1")
markergenes <- c("Bcl2","Atxn1","Il2rb","Cxcr3","Fas")
markergenes <- c("Cxcr3","Ifng")
markergenes <- c("Tcf7","Gzmk")
markergenes <- c("Tgfb1","Smad3","Itgb7")
markergenes <- c("Tox","Klrg1","Slamf6","Id3","Ikzf2","Hif1a")  ##慢性感染TCF7hi细胞marker（Id2低表达）
markergenes <- c("Myc","Ly6a","Cxcr3","Nr4a1","Cxcr5","Ccna2","E2f1")  ##糖尿病模型TCF7hi细胞marker
markergenes <- c("Il7r","Ifng")

markergenes <- c("Gzmk")
markergenes <- c("Itgae","Cd69")
markergenes <- c("Tcf7")
markergenes <- c("Bcl6","Irf3","Ltb","Cxcl13")
markergenes <- c("Trgc1")
DimPlot(T_cells, reduction = "umap", label = F,split.by = "group")
FeaturePlot(T_cells, features = markergenes) 
VlnPlot(CD8_cells, features = markergenes,split.by = "group")

FeaturePlot(T_cells, features = markergenes) 
VlnPlot(CD8_cells, features = markergenes,group.by = "celltype",split.by = "group")
VlnPlot(T_cells, features = markergenes,group.by = "celltype",split.by = "group")
p1 <- DotPlot(T_cells, features = markergenes,
               group.by = "celltype") + coord_flip()
p2 <- DotPlot(CD8_cells, features = markergenes,
              cols =  rainbow(36), group.by = "celltype",split.by = "group") + coord_flip()
###文献复现各细胞群基因表达图
library(ggplot2)
library(ggpubr)
library(dplyr)

# 构建示例数据
gene_groups <- list(
  `TCF7hi` = c("TCF7", "LEF1", "FAS", "CXCR5"),
  `Thi-like` = c("IL7R", "CD28", "CCR7", "GPR183"),
  `Proliferation` = c("BCL6", "IL21", "E2F8", "MKI67", "CXCL13", "TNFSF8", "PCNA", "MCM2"),
  `Cytotoxic` = c("EOMES", "NKG7", "GZMB", "CCL4", "PRF1", "SLAMF7", "GZMK", "CCL5")
)

# 转换为长数据格式
df <- data.frame()
for(group in names(gene_groups)){
  temp_df <- data.frame(
    Group = group,
    Gene = gene_groups[[group]],
    x = seq_along(gene_groups[[group]]),
    y = 1
  )
  df <- rbind(df, temp_df)
}

# 颜色映射
group_colors <- c(
  "TCF1" = "#1B9E77",
  "Thi-like" = "#D95F02", 
  "Proliferation" = "#7570B3",
  "Cytotoxic" = "#E7298A"
)

# 创建基础图形
p <- ggplot(df, aes(x = x, y = y, fill = Group)) +
  geom_tile(width = 0.9, height = 0.9, color = "white", linewidth = 0.5) +
  geom_text(aes(label = Gene), color = "black", size = 4, vjust = 0.5) +
  scale_fill_manual(values = group_colors) +
  scale_y_continuous(expand = expansion(mult = 0.2)) +
  theme_void() +
  theme(
    legend.position = "none",
    plot.margin = margin(1, 1, 1, 1, "cm")
  )

# 添加分组标签
for(group in names(gene_groups)){
  n_genes <- length(gene_groups[[group]])
  p <- p + annotate("text",
                    x = median(1:n_genes),
                    y = 1.3,
                    label = group,
                    color = group_colors[group],
                    size = 5,
                    fontface = "bold")
}

# 添加主标题
p <- p + labs(title = "TCF1™") +
  theme(plot.title = element_text(hjust = 0.5, size = 18, face = "bold"))

# 输出图形
print(p)
##用箱线图展示这些特殊基因的组间表达水平差异
mysubset=CD8_cells 
gene_name <- c("Cd69","Id3", "Id2", "Xcl1","Cd27" ,"Cd28", "Tox", "Foxo1", "Tcf7")
gene_name <- c("Cxcr3","Ifng") 
gene_name <- c("Tcf7") 
## "Id3"
# 提取 RNA 表达矩阵
d <- as.matrix(GetAssayData(object = mysubset[["RNA"]], slot = "counts"))
d1 <- d[gene_name, , drop = FALSE]  # 提取特定基因的基因表达矩阵
rownames(d1) <- gene_name
d_df <- as.data.frame(d1)  # 将矩阵转换为数据框

# 设置类型因子的水平
mysubset$type <- factor(mysubset$orig.ident, levels = c("WT_ND", "LDLR_ND", "LDLR_HFD"))

col <- c("#5CB85C", "#337AB7", "#F0AD4E")
plist2 <- list()

for (i in 1:length(gene_name)) {
  # 提取基因表达数据和类型信息
  bar_tmp <- data.frame(Expression = FetchData(mysubset, vars = gene_name[i])[[gene_name[i]]], type = mysubset$type)
  # 去掉表达水平为0的值
 #bar_tmp <- subset(bar_tmp, Expression > 0)
  # 设置比较列表
  my_comparisons <- list(c("WT_ND", "LDLR_ND"), c("WT_ND", "LDLR_HFD"), c("LDLR_ND", "LDLR_HFD"))
  
  # 创建 ggplot 对象
  pb1 <- ggboxplot(
  bar_tmp,
  x = "type",
  y = "Expression",
  color = "type",
  fill = NULL,
  add = "jitter",
  bxp.errorbar.width = 0.6,
  width = 0.4,
  size = 0.01,
  font.label = list(size = 30),
  palette = col
) +
  geom_boxplot(outlier.shape = NA, color = "black", fill = "white", width = 0.4) +  # 设置箱子边框颜色为黑色
  theme(panel.background = element_blank()) +
  theme(axis.line = element_line(colour = "black")) +
  theme(axis.title.x = element_blank()) +
  theme(axis.title.y = element_blank()) +
  theme(axis.text.x = element_text(size = 12, angle = 45, vjust = 1, hjust = 1)) +
  theme(axis.text.y = element_text(size = 12)) +
  ggtitle(gene_name[i]) +
  theme(plot.title = element_text(hjust = 0.5, size = 12, face = "bold")) +
  theme(legend.position = "NA") +
  stat_compare_means(
    method = "t.test",
    hide.ns = FALSE,
    comparisons = my_comparisons,
    label = "p.signif",#label.size = 40, # 设置标签字体大小
    size = 2 # 设置比较线条宽度
  )
  plist2[[i]] <- pb1
}
#把图放在一起
library(cowplot)
combined_plot <- plot_grid(plotlist = plist2, ncol = 2)  
print(combined_plot)

###分析Tcf7hi CD8细胞
markergenes=c("Cxcr5") 
markergenes=c("Cd44") 
FeaturePlot(T_cells, features = markergenes,split.by = "group") 
VlnPlot(CD8_cells, features = markergenes, 
        group.by = "celltype",split.by = "group",split.plot = FALSE)

##分析Tcf7在Tcf7hi CD8细胞中的分布
DimPlot(CD8_cells , reduction = "umap", label = TRUE)

##如果图形celltype要按照你指定的顺序排列
celltype_order <- c("Naive CD8T","Tcf7hi CD8T", "Tcf7lo CD8T")
mysubset$celltype <- factor(mysubset$celltype, levels = celltype_order)

##markergenes可视化
DefaultAssay(mysubset) <- "RNA"
markergenes <- c("Sell","Ccr7", "Tcf7","Il7r","Lef1",
                 "Gzmk","Gzma","Gzmb","Ifng","Nkg7","Fasl","Tnf",
                 "Mki67","Top2a","Ly6a",
                 "Pdcd1","Ctla4","Lag3","Entpd1","Tox",
                 "Cd27","Cd28",
                 "Xcl1","Ccr5","Cxcl10","Cxcr5","Ccl3","Cxcr3",
                 "Id3","Id2","Eomes","Foxo1","Tbx21","Slamf6",
                 "Cd69","Cd38","Cd44")
markergenes <- c("Tcf7")
markergenes <- c("Cd3e","Cd4","Cd8a",
                 "Klrb1c","Ncr1","Itgam","Itga2",
                 "Tcrg-C1",
                "Sell","Ccr7", "Tcf7","Il7r","Cd44",
                 "Gzmb","Gzma","Gzmk","Ifng","Nkg7","Fasl","Tnf",
                "Mki67","Top2a",
                "Rag1",
                 "Il2ra","Foxp3",
                 "Pdcd1","Cxcr5","Icos","Bcl6","Il21",
                 "Il17a",
                 "Il2",
                 "Il22",
                 "Il4",
                "Tox")
 DotPlot(T_cells, features = markergenes,
              group.by = "celltype") + coord_flip() + 
  theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 10)) # 反转横坐标角度，改大小

VlnPlot(mysubset, features = markergenes, 
        group.by = "celltype")
FeaturePlot(mysubset, features = markergenes,split.by = "group") 
DotPlot(mysubset, features = markergenes,
        group.by = "celltype", cols =  rainbow(36),split.by = "group") 

###TCF7的表达水平柱状图
mysubset=CD8_cells
tcf7_data <- GetAssayData(mysubset, slot = "data")["Tcf7",]

tcf7_df <- data.frame(
  CellType = mysubset@meta.data$celltype,  # 假设细胞类型存储在 cell_type 列
  Group = mysubset@meta.data$group,        # 假设组信息存储在 group 列
  Expression = tcf7_data
)
celltype_order <- c("Naive CD8T", "Tcf7hi CD8T", "Tcf7lo CD8T")
tcf7_df$CellType <- factor(tcf7_df$CellType, levels =celltype_order)
tcf7_df$Group <- factor(tcf7_df$Group, levels = unique(tcf7_df$Group))
# 绘制柱状图
 ggplot(tcf7_df, aes(x = CellType, y = Expression, fill = Group)) +
  geom_bar(stat = "identity", position = position_dodge(), width = 0.7) +
  labs(x = "Cell Type", y = "Expression of TCF7", fill = "Group") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_fill_brewer(palette = "Paired")  # 使用颜色方案


###算一下TCF7/CD8的比例
 ##TCF7在Tcf7hi CD8T细胞不同GROUP表达比例分析##

 Tcf7hi_CD8T <- subset(T_cells, subset = celltype %in% c("Tcf7hi CD8T"))
 
Tcf7_expression <- table(Tcf7hi_CD8T@meta.data$group, Tcf7hi_CD8T@assays$RNA@data["Tcf7", ] > 0)
 