# Render existing numerical tables only: opaque background, labels and source captions.
refresh_plots<-function(){
 library(ggplot2);library(patchwork)
 cap<-"GSE222318 AZ-AT3; one donor, unit=cells; Seurat5.5.1/DoubletFinder2.0.6. Descriptive."
 save<-function(p,name,w,h){
   for(ext in c("png","pdf"))ggsave(paste0("figures/",name,".",ext),p,width=w,height=h,dpi=220,bg="white")
 }
 md<-read.csv("tables/QC_PASS_DOUBLET_LABELS.csv",row.names=1)
 q<-do.call(rbind,lapply(c("nFeature_RNA","nCount_RNA","computed_percent_mt"),function(n)
                  data.frame(class=md$DF_primary,metric=n,value=md[[n]])))
 p<-ggplot(q,aes(x=class,y=value,fill=class))+geom_violin(scale="width",trim=TRUE)+
  facet_wrap(~metric,scales="free_y")+theme_classic()+labs(x=NULL,y=NULL,title="RNA QC-pass cells by DoubletFinder label",caption=cap)+guides(fill="none")
 save(p,"01_QC_doublet",12,4.5)
 for(prefix in c("ALLCELL","T_SUBSET","CD8_SUBSET")){
   d<-read.csv(paste0("tables/",prefix,"_PANEL.csv"))
   d$id<-factor(d$id,levels=sort(unique(as.numeric(as.character(d$id)))))
   d$features.plot<-factor(d$features.plot,levels=unique(d$features.plot))
   p<-ggplot(d,aes(x=features.plot,y=id,size=pct.exp,color=avg.exp.scaled))+geom_point()+
    scale_size(range=c(0,5),limits=c(0,100),name="Detected (%)")+
    scale_color_gradient(low="#d3d3d3",high="#313695",name="Scaled mean")+
    theme_classic()+theme(axis.text.x=element_text(angle=60,hjust=1,size=8))+
    labs(x=NULL,y="RNA cluster",title=paste(prefix,"multi-marker evidence"),
         caption=paste(cap,"Color: Seurat DotPlot scaled average; no new expression model."))
   nm<-if(prefix=="ALLCELL")"03_ALLCELL_markers" else paste0(prefix,"_markers")
   save(p,nm,if(prefix=="ALLCELL")16 else 18,7)
   emb<-read.csv(paste0("tables/",prefix,"_UMAP.csv"),row.names=1)
   m<-read.csv(paste0("tables/",prefix,"_METADATA.csv"),row.names=1)
   stopifnot(identical(rownames(emb),rownames(m)))
   xy<-data.frame(x=emb[,1],y=emb[,2],cluster=factor(m$seurat_clusters))
   p<-ggplot(xy,aes(x=x,y=y,color=cluster))+geom_point(size=.6)+coord_equal()+theme_classic()+
     labs(x="UMAP 1",y="UMAP 2",title=paste(prefix,"RNA clusters"),caption=cap)
   nm<-if(prefix=="ALLCELL")"02_ALLCELL_clusters" else paste0(prefix,"_clusters")
   save(p,nm,9,7)
 }
 # Annotated all-cell figure from saved embeddings, without reading raw RNA again.
 m<-read.csv("tables/ALLCELL_ANNOTATED_METADATA.csv",row.names=1)
 emb<-read.csv("tables/ALLCELL_UMAP.csv",row.names=1)
 xy<-data.frame(x=emb[,1],y=emb[,2],type=m$allcell_type[match(rownames(emb),rownames(m))])
 p<-ggplot(xy,aes(x=x,y=y,color=type))+geom_point(size=.65)+coord_equal()+theme_classic()+
   labs(x="UMAP 1",y="UMAP 2",color="Annotation",title="AZ-AT3 all-cell annotation; mixed labels retained",caption=cap)
 save(p,"02b_ALLCELL_annotated",12,7)
}
