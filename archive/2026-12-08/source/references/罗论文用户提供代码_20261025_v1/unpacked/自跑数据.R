rm(list = ls())
library(dplyr)
library(Seurat)
library(patchwork)
library(Shiny)
setwd("C:/Users/罗仁飞/Desktop/GO和KEGG富集分析练习")

# 载入数据
data <- readRDS("C:/Users/罗仁飞/Desktop/GO和KEGG富集分析练习/代码数据/sc3_mouse_merge_celltype.rds")

data[["percent.mt"]] <- PercentageFeatureSet(data, pattern = "^MT-")
VlnPlot(data, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)

plot1 <- FeatureScatter(data, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(data, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot1 + plot2

data <- subset(data, subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & percent.mt < 5)

data <- FindVariableFeatures(data, selection.method = "vst", nfeatures = 2000)
top10 <- head(VariableFeatures(data), 10)
plot1 <- VariableFeaturePlot(data)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
plot1 + plot2

# 缩放数据
all.genes <- rownames(data)
data <- ScaleData(data, features = all.genes)

#pca降维
data <- RunPCA(data, features = VariableFeatures(object = data))
print(data[["pca"]], dims = 1:5, nfeatures = 5) # 可视化PC结果
VizDimLoadings(data, dims = 1:2, reduction = "pca")

DimPlot(data, reduction = "pca")

DimHeatmap(data, dims = 1, cells = 500, balanced = TRUE)
DimHeatmap(data, dims = 1:15, cells = 500, balanced = TRUE)

#不同分辨率的聚类结果不一样 
res.used <- c(0.05,1.2,0.05) 
data<- FindClusters(data, resolution=res.used, verbose = FALSE, n.start = 10) 
suppressMessages(library(clustree)) 
data_clustree <- clustree(data) 
ggsave("data_clustree_harmony.pdf",plot=data_clustree,width=18 ,height=16,limitsize=F) 
data <- RunUMAP(data, dims=1:25,  reduction = "harmony",verbose = FALSE) 
data_res <- sapply(res.used, function(x){ 
   p <- DimPlot(object = data, reduction = 'umap',label = TRUE, group.by = paste0("RNA_snn_res.", x)) 
   print(p) 
   })
dev.off()


#简单聚类
data <- FindNeighbors(data, dims = 1:10)
data <- FindClusters(data, resolution = 0.25)

# umap 降维
data<- RunUMAP(data, dims = 1:10)

DimPlot(data, reduction = "umap")

# 找高变基因
cluster2.markers <- FindMarkers(data, ident.1 = 2, min.pct = 0.25) # 第2组的差异基因
head(cluster2.markers, n = 5)

data.markers <- FindAllMarkers(data, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25) # 所有簇跟其他各组的差异基因
data.markers %>%
  group_by(cluster) %>%
  slice_max(n = 2, order_by = avg_log2FC)

# 基因小提琴图
VlnPlot(data, features = c("MS4A1", "CD79A"))
VlnPlot(data, features = c("NKG7", "PF4"), slot = "counts", log = TRUE) # 使用标准化前的数据

# 基因点图
FeaturePlot(data, features = c("MS4A1", "GNLY", "CD3E", "CD14", "FCER1A", "FCGR3A", "LYZ", "PPBP",
                               "CD8A"))

