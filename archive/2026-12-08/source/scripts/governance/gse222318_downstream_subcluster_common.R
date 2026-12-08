# Reuse the same official Seurat APIs; only subset/panel/output names vary.
library(Seurat);library(Matrix);library(jsonlite);library(ggplot2)
RhpcBLASctl::blas_set_num_threads(1);RhpcBLASctl::omp_set_num_threads(1)
future::plan("sequential");set.seed(222318)
subcluster<-function(o,prefix,panel,resolution=.4){
 stopifnot(ncol(o)>32)
 o<-NormalizeData(o,scale.factor=10000,verbose=FALSE)
 o<-FindVariableFeatures(o,selection.method="vst",nfeatures=2000,verbose=FALSE)
 o<-ScaleData(o,verbose=FALSE)
 o<-RunPCA(o,npcs=30,seed.use=222318,verbose=FALSE)
 o<-FindNeighbors(o,dims=1:30,verbose=FALSE)
 o<-FindClusters(o,resolution=resolution,random.seed=222318,verbose=FALSE)
 o<-RunUMAP(o,dims=1:30,seed.use=222318,verbose=FALSE)
 saveRDS(o,paste0("objects/",prefix,".rds"))
 write.csv(o[[]],paste0("tables/",prefix,"_METADATA.csv"))
 write.csv(Embeddings(o,"umap"),paste0("tables/",prefix,"_UMAP.csv"))
 m<-FindAllMarkers(o,only.pos=TRUE,min.pct=.1,logfc.threshold=.25,test.use="wilcox",verbose=FALSE)
 write.csv(m,paste0("tables/",prefix,"_MARKERS.csv"),row.names=FALSE)
 top<-do.call(rbind,lapply(split(m,m$cluster),function(d)head(d[order(-d$avg_log2FC),],35)))
 write.csv(top,paste0("tables/",prefix,"_TOP35.csv"),row.names=FALSE)
 panel<-intersect(panel,rownames(o))
 d<-DotPlot(o,features=panel)$data
 write.csv(d,paste0("tables/",prefix,"_PANEL.csv"),row.names=FALSE)
 caption<-"GSE222318 AZ-AT3; single donor; unit=cells. Seurat 5.5.1, DoubletFinder 2.0.6. Descriptive."
 p<-DimPlot(o,label=TRUE,repel=TRUE)+ggtitle(paste("AZ-AT3",prefix,"RNA clusters"))+labs(caption=caption)
 for(ext in c("png","pdf"))ggsave(paste0("figures/",prefix,"_clusters.",ext),p,width=8,height=6,dpi=220)
 p<-DotPlot(o,features=panel)+RotatedAxis()+ggtitle(paste(prefix,"multi-marker evidence"))+labs(caption=caption)
 for(ext in c("png","pdf"))ggsave(paste0("figures/",prefix,"_markers.",ext),p,width=18,height=6,dpi=220)
 write_json(list(status="PASS",stage=paste0(prefix,"_REVIEW_READY"),cells=ncol(o),
                 clusters=as.list(table(Idents(o))),markers=nrow(m),time=as.character(Sys.time())),
            paste0("receipts/",prefix,"_COMPLETE.json"),auto_unbox=TRUE,pretty=TRUE,digits=NA)
 o
}
t_panel<-c("CD3D","CD3E","TRAC","CD247","CD8A","CD8B","CD4","IL7R","LTB","TCF7","CCR7","LEF1","SELL",
           "NKG7","GNLY","KLRD1","KLRF1","FCGR3A","FCER1G","TYROBP","LST1","LYZ","MS4A1",
           "TRDC","TRGC1","TRGC2","TRDV1","TRDV2","FOXP3","IL2RA","CTLA4",
           "GZMK","CCL5","GZMA","GZMB","GZMH","PRF1","CD69","CXCR6","ITGAE","ZNF683",
           "PDCD1","TIGIT","TOX","LAG3","HAVCR2","CXCL13","ENTPD1","MKI67","TOP2A","ISG15","IFIT1","MX1")
cd8_panel<-c("CD3D","CD3E","TRAC","CD8A","CD8B","CD4","TRDC","TRGC1","KLRD1","FCER1G","LST1","LYZ",
             "TCF7","LEF1","CCR7","SELL","MAL","LTB","IL7R","AQP3","GZMK","GZMA","CCL5",
             "NKG7","GZMH","PRF1","GNLY","GZMB","CD69","ITGAE","CXCR6","ZNF683",
             "PDCD1","HAVCR2","LAG3","TIGIT","TOX","CXCL13","ENTPD1",
             "STAT1","ISG15","IFIT1","IFIT3","MX1","OAS1","MKI67","TOP2A","FOS","JUN","HSPA1A")
