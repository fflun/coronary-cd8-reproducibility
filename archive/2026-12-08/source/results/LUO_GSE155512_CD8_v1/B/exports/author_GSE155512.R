rm(list=ls())
options(stringsAsFactors = F) 
library(Seurat)
library(ggplot2)
library(clustree)
library(cowplot)
library(dplyr)
library(data.table)
setwd("C:/Users/罗仁飞/Desktop/主动脉GEO数据集/GSE155512/")

dir.create("raw")
dir.create("data")
dir.create("figure")
dir.create("result")


RPE004 <- read.table("GSE155512_RAW/GSM4705589_RPE004_matrix.txt.gz", header = T, sep = "\t")
rownames(RPE004) <- RPE004$gene
RPE004 <- subset(RPE004, select = -gene)
RPE005 <- read.table("raw/GSM4705590_RPE005_matrix.txt.gz", header = T, sep = "\t")
rownames(RPE005) <- RPE005$gene
RPE005 <- subset(RPE005, select = -gene)
RPE006 <- read.table("raw/GSM4705591_RPE006_matrix.txt.gz", header = T, sep = "\t")
rownames(RPE006) <- RPE006$gene
RPE006 <- subset(RPE006, select = -gene)

sdata.004 <- CreateSeuratObject(RPE004, project = "004")
sdata.005 <- CreateSeuratObject(RPE005, project = "005")
sdata.006 <- CreateSeuratObject(RPE006, project = "006")

alldata <- merge(x= sdata.004, y = c(sdata.005, sdata.006), add.cell.ids = c("004", "005", "006"))

rm(list = c("RPE004", "RPE005", "RPE006", "sdata.004", "sdata.005", "sdata.006"))

######质控####
# mitochondria
alldata <- PercentageFeatureSet(alldata , "^MT-", col.name = "percent_mito")
# Ribo
alldata <- PercentageFeatureSet(alldata, "^RP[SL]", col.name = "percent_ribo")
# Hb
alldata <- PercentageFeatureSet(alldata, "^HB[^(P)]", col.name = "percent_hb")
# show
feats <- c("nFeature_RNA", "nCount_RNA", "percent_mito", "percent_ribo", "percent_hb")
VlnPlot(alldata, group.by = "orig.ident", features = feats, pt.size = 0.1, ncol = 3) +
  NoLegend()

# filter
selected_c <- WhichCells(alldata, expression = nFeature_RNA > 200 )
selected_f <- rownames(alldata)[Matrix::rowSums(alldata) > 10]

data.filt <- subset(alldata, features = selected_f, cells = selected_c)
dim(data.filt) 
ncol(data.filt)
selected_mito <- WhichCells(data.filt, expression = percent_mito < 0.2)
selected_ribo <- WhichCells(data.filt, expression = percent_ribo > 0.05)
feats <- c("nFeature_RNA", "nCount_RNA", "percent_mito", "percent_ribo", "percent_hb")
VlnPlot(data.filt, group.by = "orig.ident", features = feats, pt.size = 0.1, ncol = 3) +
  NoLegend()

alldata = data.filt


########reduction and marker#######
library(harmony)
DefaultAssay(alldata) <- "RNA"
alldata <- NormalizeData(alldata)
alldata <- FindVariableFeatures(alldata,selection.method = 'vst', nfeatures = 1500, loess.span = 0.3, clip.max = "auto",num.bin = 20, binning.method = "equal_width", verbose = F)
all.genes <- rownames(x = alldata)
alldata <- ScaleData(object = alldata, features = all.genes, verbose=F)
alldata <- RunPCA(object = alldata, features = VariableFeatures(object = alldata), npcs = 50, verbose=F)
data_elbow <- ElbowPlot(object = alldata, ndims = 50)
suppressMessages(library(ggplot2))
ggsave("data_elbow.pdf", plot=data_elbow, width=12,height=10)
alldata <- RunHarmony(alldata,"orig.ident", plot_convergence = TRUE)
alldata <- FindNeighbors(alldata, dims = 1:10,k.param = 20,reduction = "harmony", verbose=FALSE)
alldata <- FindClusters(alldata, resolution=0.5, verbose = FALSE)
alldata <- RunUMAP(alldata, dims=1:10, umap.method = "umap-learn", n.epochs=200, n.neighbors=50,  min.dist=0.5, verbose = FALSE)
DimPlot(object = alldata, reduction = 'umap',label = TRUE, group.by = "seurat_clusters")

##########数据提取#######
#alldata <- readRDS(file = "data/alldata.rds")
DimPlot(object = alldata, reduction = 'umap',label = TRUE, group.by = "seurat_clusters", split.by = "orig.ident")
marker_gene <- c("CD4", "CD8A", "ICOS",
                 "FAS", "NKG7","RAG1",
                 "CD3E", "CD3D", "CD3G",
                 "CD79A","BANK1",
                 "PPARG",
                 "ACTA2", "MYH11", "FCGR1")
FeaturePlot(object = alldata, reduction = 'umap',label = TRUE, features = marker_gene , ncol = 3)

saveRDS(alldata, file = "data/alldata.rds")
