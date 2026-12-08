library(ggplot2)
library(slingshot)
library(RColorBrewer)

data_path = "~/Documents/Jerome/Kirby/HCV"
colours_list = c(brewer.pal(9, "Set1"),
                 brewer.pal(12, "Set3"))
setwd(data_path)

meta_df = read.csv("HCV_metadata_August20_2022.csv")
meta_df=meta_df[which(!is.na(meta_df$integrated_snn_res.1)),]
meta_df$integrated_snn_res.1 = factor(meta_df$integrated_snn_res.1)

# Slingshot requires two inputs
# dim_red: dimension reduction (in this case UMAP)
# clusters: cluster assignment

dim_red = meta_df[,c("UMAP_1","UMAP_2")]
clusters = meta_df$integrated_snn_res.1
rownames(dim_red) = meta_df$CellID
names(clusters) = meta_df$CellID

################################
# Run Slingshot
################################

# Infer trajectory specifying starting clusters only (option we are using here)
lin1 <- getLineages(dim_red, clusters, start.clus = c('5'))
crv1 <- getCurves(lin1)
pseudo_time_slingshot = data.frame(slingPseudotime(crv1))
pseudo_time_slingshot[is.na(pseudo_time_slingshot)] <- 0
psuedo_time_sling_temp <- apply(pseudo_time_slingshot, 1, function(x) max(x,na.rm=TRUE))
lineage_sling = rep(1,dim(dim_red)[1])

for (i in 1:dim(pseudo_time_slingshot)[2]){
  lineage_sling[which(pseudo_time_slingshot[,i]>0)]=i
}

# make sure cell ids line up
common_names = intersect(meta_df$CellID,
                         names(psuedo_time_sling_temp))
meta_df= meta_df[match(common_names,
                       meta_df$CellID),]
psuedo_time_sling_temp=psuedo_time_sling_temp[match(common_names,
                                                    names(psuedo_time_sling_temp))]
lineage_sling=lineage_sling[match(common_names,
                                  names(lineage_sling))]

# add slingshot information to meta
meta_df$slingshot_pseudotime = psuedo_time_sling_temp
meta_df$slingshot_trajectory = lineage_sling

################################
# Extract slingshot curves
######################################

curve_list = crv1@metadata$curves
for (ind_curve in 1:length(curve_list)){
  
  curr_curve = curve_list[[ind_curve]]
  
  temp_curve_df = data.frame(curr_curve$s)
  temp_curve_df=temp_curve_df[curr_curve$ord,]
  
  if (ind_curve==1){
    slingshot_curve_df = cbind(temp_curve_df,data.frame(curve=ind_curve))
  } else{
    slingshot_curve_df = rbind(slingshot_curve_df,
                               cbind(temp_curve_df,data.frame(curve=ind_curve)))
    
  }
}

################################
# Plot Slingshot
######################################

colours_list = c(brewer.pal(9, "Set1"),
                 brewer.pal(12, "Set3"))

colours_list_curve = c(brewer.pal(9, "Dark2"),
                       brewer.pal(12, "Accent")) 

p_umap= ggplot(meta_df,aes_string(x="UMAP_1",y="UMAP_2",col="integrated_snn_res.1")) +
  # geom_point( show.legend = TRUE,size=point_size) +
  scale_colour_manual(values = colours_list)+
  geom_point(size=5) + 
  theme_classic() + 
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.title=element_text(size=30),
    # legend.title = element_blank(),
    legend.position="none",
    plot.title = element_text(hjust=0.5, face='bold', size = 24)
    # legend.text = element_text(size=12)
  )

print(p_umap)

p_slingshot=p_umap
curve_list= unique(slingshot_curve_df$curve)
ind_curve=1
for (ind_curve in 1:length(curve_list)){
  
  curr_curve=curve_list[[ind_curve]]
  temp_curve_df = slingshot_curve_df[which(slingshot_curve_df$curve %in% curr_curve),]
  
  p_slingshot=p_slingshot+
    geom_path(data=temp_curve_df,mapping=aes(x=UMAP_1,y=UMAP_2),size=3,
              colour=colours_list_curve[[ind_curve]],show.legend = FALSE)
  
}

print(p_slingshot)
ggsave("SlingShotonUMAP.pdf", p_slingshot, width=15, height=15)