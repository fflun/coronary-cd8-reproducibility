rm(list = ls())
library(Seurat)
library(dplyr)
library(harmony)
library(cowplot)



setwd("E:/R work/project/jiang_sir/step2_recluster/")
# data <- readRDS("../step1_load_data/data/sc3_mouse_merge_celltype.rds")
# T_cells <- readRDS("data/T_cells_1.2_3000_25_200_15_0.2_harmony.rds")

########## 提取亚群 #####
T_cells = data[, Idents(data) %in% c( "NK" ,  "T cells" )]


# 高亮特定类型的细胞
# NK_cells <- subset(T_cells_new, celltype == "NK")
# DimPlot(object = T_cells_new, reduction = 'umap',label = TRUE, 
#         cells.highlight =  rownames(NK_cells@meta.data), group.by = "celltype")

naive <- subset(T_cells_new, RNA_snn_res.1.2 == c("8", "11", "12"))
DimPlot(object = T_cells_new, reduction = 'umap', label = T)
DimPlot(object = T_cells_new, reduction = 'umap',label = TRUE,
        cells.highlight =  rownames(naive@meta.data))
########## 去批次 ######
DefaultAssay(T_cells) <- "RNA"
T_cells <- NormalizeData(T_cells)
T_cells <- FindVariableFeatures(T_cells,selection.method = 'vst', nfeatures = 3000, loess.span = 0.3, clip.max = "auto",num.bin = 20, binning.method = "equal_width", verbose = F)
all.genes <- rownames(x = T_cells)
T_cells <- ScaleData(object = T_cells, features = all.genes, verbose=F)
T_cells <- RunPCA(object = T_cells, features = VariableFeatures(object = T_cells), npcs = 50, verbose=F)
T_cells <- RunHarmony(T_cells,"orig.ident", plot_convergence = TRUE)
T_cells <- FindNeighbors(T_cells, dims = 1:25,k.param = 20, reduction = "harmony", verbose=FALSE) #  n.trees = 50, prune.SNN = 1/8
T_cells <- FindClusters(T_cells, resolution=1.2, verbose = FALSE)
T_cells <- RunUMAP(T_cells, dims=1:25, umap.method = "umap-learn", reduction = "harmony",
                   n.epochs=200, n.neighbors=15,  min.dist=0.2, verbose = FALSE)
DimPlot(object = T_cells, reduction = 'umap',label = TRUE)
saveRDS(T_cells, file = "data/T_cells_1.2_3000_25_200_15_0.2_harmony.rds")
######### 去掉混进来的B细胞 ######

T_cells_new = T_cells[,T_cells@meta.data$seurat_clusters %in% 
                        c(1,2,3,4,5,6,7,8,9,10,11,13,15,16,17,18,19,20,21)] #去掉12，14群

DefaultAssay(T_cells_new_new) <- "RNA"
T_cells_new <- NormalizeData(T_cells_new)
T_cells_new <- FindVariableFeatures(T_cells_new,selection.method = 'vst', nfeatures = 3000, loess.span = 0.3, clip.max = "auto",num.bin = 20, binning.method = "equal_width", verbose = F)
all.genes <- rownames(x = T_cells_new)
T_cells_new <- ScaleData(object = T_cells_new, features = all.genes, verbose=F)
T_cells_new <- RunPCA(object = T_cells_new, features = VariableFeatures(object = T_cells_new), npcs = 50, verbose=F)
DimPlot(object = T_cells_new, reduction = "pca", pt.size = .1, group.by = "orig.ident")
T_cells_new <- RunHarmony(T_cells_new,"orig.ident", plot_convergence = TRUE)
DimPlot(object = T_cells_new, reduction = "harmony", pt.size = .1, group.by = "orig.ident")

T_cells_new_elbow <- ElbowPlot(object = T_cells_new, ndims = 50)
suppressMessages(library(ggplot2))
ggsave("T_cells_new_elbow.pdf", plot=T_cells_new_elbow, width=12,height=10)
T_cells_new <- FindNeighbors(T_cells_new, dims = 1:25,k.param = 20, reduction = "harmony", verbose=FALSE) #  n.trees = 50, prune.SNN = 1/8
res.used <- seq(0.05,1.2,0.05)
T_cells_new <- FindClusters(T_cells_new, resolution=res.used, verbose = FALSE, n.start = 10) # algorithm = 4
suppressMessages(library(clustree))
T_cells_new_clustree <- clustree(T_cells_new)
ggsave("T_cells_new_clustree.pdf", plot=T_cells_new_clustree, width=18 ,height=16, limitsize=F)
T_cells_new <- RunUMAP(T_cells_new, dims=1:25, umap.method = "umap-learn", reduction = "harmony",
                   n.epochs=200, n.neighbors=30,  min.dist=0.3, verbose = FALSE)
pdf(file="T_cells_new_res_plot.pdf")
T_cells_new_res <- sapply(res.used, function(x){
  p <- DimPlot(object = T_cells_new, reduction = 'umap',label = TRUE, group.by = paste0("RNA_snn_res.", x))
  print(p)
})
dev.off()
marker_gene = c("Cd4","Igfbp4","Trbc2","Cd44", "S100a4" ,"Icos","Izumo1r","Cxcr6",
                "Cd8a", "Cd8b1","Nkg7","Eomes",
                "Ms4a1",
                "Cd3e",
                "Tcf7", "Rag1", "Ccr9") # CD4, CD8
marker_gene = c("Lca")
marker_gene = c("Klrb1c", "Klra8") # NK细胞
marker_gene = c("Nek2", "Tubb4b", "Cenpf", "Ube2t", "Csrp1", "Aspm", "Uchl5") #Tscm
marker_gene = c("Ccr7", "Sell", "Lef1", "Cd45ra",'CCR7', "Cd62l",'Cd28', "Cd27")
pdf("marker.pdf", width=10 ,height=16)
VlnPlot(T_cells_new, features = marker_gene, ncol = 2, pt.size = 0)
FeaturePlot(T_cells_new, features = marker_gene, ncol = 3) # split.by = 'orig.ident'
# FeaturePlot(T_cells_new, features = marker_gene, ncol = 3,reduction = 'tsne')
dev.off()



# saveRDS(T_cells, file = "data/T_cells_3000_25_200_15_0.2_harmony.rds")

######### shinycell ######
library(Seurat)
library(ShinyCell)
library(rsconnect)
T_cells <- readRDS("data/T_cells_3000_25_200_15_0.2_harmony.rds")
scConf = createConfig(T_cells)
makeShinyApp(T_cells, scConf, gene.mapping = TRUE,
             shiny.title = "ShinyCell Quick Start") 
rsconnect::setAccountInfo(name='[REDACTED]',
                          token='[REDACTED]',
                          secret='[REDACTED]')
rsconnect::deployApp("shinyApp/")


######### 重新聚类完成 #####

# T_cells <- readRDS(file = "data/T_cells_3000_25_200_15_0.2.rds")

# DimPlot(object = T_cells, reduction = 'umap',label = TRUE)

####### marker gene ######

marker_gene = c("Cd4","Igfbp4","Trbc2","Cd44", "S100a4" ,"Icos","Izumo1r","Cxcr6",
                "Cd8a", "Cd8b1","Nkg7","Eomes",
                "Ms4a1",
                "CD3e") # CD4, CD8

marker_gene = c("Ccr7", "Sell", "Lef1", "Cd45ra", "Cxcr3", "Ccr4", "Crth2", "T-bet") # Naïve T

marker_gene = c("Tnfrsf18", "Cd134", "Tnfrs4", "NT5e", "Ctla4", "CD25", "Foxp3") # Tregs T

marker_gene = c("Cd127", "Il2r", "Cd3g", "Cd45ro", "Ccr7", "Cd44") # memory T

marker_gene = c("Aw112010", "Klra8", "Klrb1a", "S100a6", "Ccl5", "Cd52", "Ms4a4b", "Cxcr6", "Cd16",
               "Cd3", "Gzma", "Nkg7", "Trbc2", "Gxmg", "Cd56", "Cd49b", "Nk1.1"
               )  # NKTcells

marker_gene = c("Cd182", "Gzma", "Gzmk", "Ifngamma", "Cxcr3", "Ccr4", "Crth2", "T-bet") # TH1

marker_gene = c("Gata3", "Il-4r") # TH2

marker_gene = c("Rocr", "Roryt") # TH17

marker_gene = c("Tcf7", "Rag1", "Ccr9")

pdf("marker.pdf", width=10 ,height=16)
VlnPlot(T_cells_new, features = marker_gene, ncol = 2, pt.size = 0)
FeaturePlot(T_cells_new, features = marker_gene) # split.by = 'orig.ident'
# FeaturePlot(T_cells, features = marker_gene, ncol = 3,reduction = 'tsne')
dev.off()

# FeaturePlot(object = T_cells, features = marker_gene, split.by = 'orig.ident',
#            cols = c(rgb(220,212,213,180,maxColorValue = 255),rgb(174,27,52,50, maxColorValue = 255)),
#            label.size = 6,pt.size = 1.5,min.cutoff = "q10", max.cutoff = "q90") + theme(axis.line = element_blank(),
#            axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank())

########## 差异分析 #######

T_cells_new.diff <- FindAllMarkers(T_cells_new, logfc.threshold = 0.25, min.pct = 0.1, 
                          only.pos = TRUE, test.use = "wilcox")

write.table(T_cells_new.diff , file="data/T_cells_new.txt",quote=F,sep="\t",row.names=F,col.names=T)

T_cells_new.diff <- read.table("data/T_cells_new.txt", header = TRUE)

########## 富集分析 ######
library(org.Mm.eg.db)
library(clusterProfiler)
library(tidyverse)


markers <- T_cells.diff |> group_by(cluster) |> filter(p_val<0.05) |> ungroup()
gid <- bitr(unique(markers$gene), 'SYMBOL', 'ENTREZID', OrgDb = 'org.Mm.eg.db')
markers <- full_join(markers, gid, by=c('gene' = 'SYMBOL'))
Epi_GO_BP <- compareCluster(ENTREZID~cluster, data=markers, fun="enrichGO",
                            OrgDb="org.Mm.eg.db", ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 0.05,
                            qvalueCutoff = 0.05, readable = TRUE)
Epi_bp <- dotplot(Epi_GO_BP, showCategory=10,font.size = 8, label_format=80) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave("3000_25_200_15_0.2(choose)/enrich/final_merge_Epi_GO_BP.pdf", plot=Epi_bp, width=14, height=14)
write.csv(Epi_GO_BP@compareClusterResult,file="3000_25_200_15_0.2(choose)/enrich/final_merge_Epi_GO_BP_all.csv", row.names=F)



Epi_GO_CC <- compareCluster(ENTREZID~cluster, data=markers, fun="enrichGO",
                            OrgDb="org.Mm.eg.db", ont = "CC", pAdjustMethod = "BH", pvalueCutoff = 0.05,
                            qvalueCutoff = 0.05, readable = TRUE)
pdf("enrich/final_merge_Epi_GO_CC.pdf", width=14 ,height=14)
dotplot(Epi_GO_CC, showCategory=10,font.size = 8, label_format=40) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
dev.off()
write.csv(Epi_GO_CC@compareClusterResult,file="enrich/final_merge_Epi_GO_CC.csv", row.names=F)
Epi_GO_MF <- compareCluster(ENTREZID~cluster, data=markers, fun="enrichGO",
                            OrgDb="org.Mm.eg.db", ont = "MF", pAdjustMethod = "BH", pvalueCutoff = 0.05,
                            qvalueCutoff = 0.05, readable = TRUE)
pdf("enrich/final_merge_Epi_GO_MF.pdf", width=14 ,height=14)
dotplot(Epi_GO_MF, showCategory=10,font.size = 8, label_format=40) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
dev.off()
write.csv(Epi_GO_MF@compareClusterResult,file="3000_25_200_15_0.2(choose)/enrich/final_merge_Epi_GO_MF.csv", row.names=F)

###################

