library(dplyr)
library(ggplot2)
library(grid)
require(gridExtra)
library(data.table)
library(stringr)
library(Seurat)
library(RColorBrewer)
library(Matrix)
library(plyr)

load("1_batchseq_SCtransform_integration.RData")

set.seed(888)
input_dims=1:30

# Create different UMAPs
immune.combined.sct <- RunPCA(immune.combined.sct, verbose = FALSE)

min_dist_array=c(0.01,0.1,0.3,1)
n_neighbours_array = c(5,10,30)

for (i in 1:length(min_dist_array)){
  for (j in 1:length(n_neighbours_array)){
    
    min_dist = min_dist_array[[i]]
    n_neighbours = n_neighbours_array[[j]]
    
    immune.combined.sct <- RunUMAP(immune.combined.sct, reduction = "pca",
                                   dims = input_dims, min.dist = min_dist,
                                   n.neighbors=n_neighbours)
    print(DimPlot(immune.combined.sct, label = FALSE,
                  pt.size=5) + NoLegend()+
            ggtitle(paste0("NN= ",n_neighbours,
                           " min_dist= ",min_dist))+
            theme(plot.title=element_text(size=30)))
  }
}
# default parameters work well when I ran the above code (min_dist=0.3, nn=30)

immune.combined.sct <- RunUMAP(immune.combined.sct, reduction = "pca", 
                               dims = input_dims)
immune.combined.sct <- FindNeighbors(immune.combined.sct, dims = input_dims, verbose = FALSE)



res_array = c(0.1,0.3,0.5,0.7,0.8,1)
# res_array = seq(0.1,0.3,0.02)
# Perform clustering. Resolution has been adjusted to obtain 8 clusters
num_clusters=8
i=1
list_numclust = list()
for (i in 1:length(res_array)){
  curr_res = res_array[[i]]
  immune.combined.sct <- FindClusters(immune.combined.sct, verbose = FALSE,
                                      resolution=curr_res)
  print(curr_res)
  print(length(unique(immune.combined.sct@active.ident)))
  list_numclust[[i]]=length(unique(immune.combined.sct@active.ident))
}
list_numclust= unlist(list_numclust)
index_res = which(list_numclust %in% num_clusters)
choose_res = res_array[[index_res[[1]]]]
immune.combined.sct <- FindClusters(immune.combined.sct, verbose = FALSE,
                                    resolution=choose_res)

save(immune.combined.sct,
     file ="2_batchseq_createUMAP_cluster.RData")