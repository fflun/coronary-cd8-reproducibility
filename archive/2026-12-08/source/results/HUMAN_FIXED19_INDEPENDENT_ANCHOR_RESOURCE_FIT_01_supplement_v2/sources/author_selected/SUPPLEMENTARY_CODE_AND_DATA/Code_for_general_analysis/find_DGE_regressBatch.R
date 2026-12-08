library(dplyr)
library(data.table)
library(Seurat)

# Paths
data_path = "~/Documents/Jerome/Kirby/HCV"
sct_path = file.path(data_path, "sct_combine")

# load metadata and seurat object and combine
metadata_original = read.csv(file.path(data_path, "HCV_metadata_August20_2022.csv"))
seurat_object_original = readRDS(file.path(sct_path, "final_SCT_nointegration.rds"))
rownames(metadata_original) = metadata_original$CellID
metadata_original = metadata_original[rownames(seurat_object_original@meta.data),] # to preserve ordering

split_trajectories_by_pseudotime = T

# CHOOSE A COLUMN TO USE FOR CLUSTERING
for(cluster_to_use in c(
  # "ATACseq"
  # "New_mcrl_gpr_PAGA_Clusters",
# "MemLike"
# "New_Ch_PAGA__NOINT_Clusters",
  # "New_CL_PAGA__NOINT_Clusters",
# "mcrl_gpr_trajectories",
# "ELISPOT_cat",
# "ch_trajectories",
"cl_trajectories"
# "mcrl_MemLike"
  # "Disease_Stage"
# "ch_MemLike"
# "integrated_snn_res.1"
)) {
  title_addition = ''
  if (cluster_to_use == "mcrl_gpr_trajectories") {
    # This needs to be done this way incase there are cells within multiple trajectories
    mcrl_trajectories = c("New_gpr_T1a","New_gpr_T2a")
    # Add mcrl gpr trajectory identity column
    tmp = do.call(rbind, lapply(mcrl_trajectories, function(x) {
      data.frame(CellID=metadata_original[!is.na(metadata_original[[x]]), "CellID"],
                 temporary_pseudotime = metadata_original[!is.na(metadata_original[[x]]), x], 
                 mcrl_gpr_trajectories=x)
    }))
    metadata = merge(tmp, metadata_original, by="CellID", all.x=T, all.y=F)
    if (split_trajectories_by_pseudotime) {
      metadata$mcrl_gpr_trajectories = ifelse(metadata$temporary_pseudotime < 0.5, yes=paste0(metadata$mcrl_gpr_trajectories, "_early"), no=paste0(metadata$mcrl_gpr_trajectories, "_late"))
    }
    title_addition = ifelse(split_trajectories_by_pseudotime, yes="_split_EarlyLate", no="")
  } else if (cluster_to_use == "ch_trajectories") {
    # This needs to be done this way incase there are cells within multiple trajectories
    chronic_trajectories = c("New_CH_T1","New_CH_T2","New_CH_T3")
    # Add chronic trajectory identity column
    tmp = do.call(rbind, lapply(chronic_trajectories, function(x) {
      data.frame(CellID=metadata_original[!is.na(metadata_original[[x]]), "CellID"],
                 temporary_pseudotime = metadata_original[!is.na(metadata_original[[x]]), x],
                 ch_trajectories=x)
    }))
    metadata = merge(tmp, metadata_original, by="CellID", all.x=T, all.y=F)
    if (split_trajectories_by_pseudotime) {
      metadata$ch_trajectories = ifelse(metadata$temporary_pseudotime < 0.5, yes=paste0(metadata$ch_trajectories, "_early"), no=paste0(metadata$ch_trajectories, "_late"))
    }
    title_addition = ifelse(split_trajectories_by_pseudotime, yes="_split_EarlyLate", no="")
  } else if (cluster_to_use == "cl_trajectories") {
    # This needs to be done this way incase there are cells within multiple trajectories
    clearer_trajectories = c("CL_T1b", "CL_T2a")
    # Add clearer trajectory identity column
    tmp = do.call(rbind, lapply(clearer_trajectories, function(x) {
      data.frame(CellID=metadata_original[!is.na(metadata_original[[x]]), "CellID"],
                 temporary_pseudotime = metadata_original[!is.na(metadata_original[[x]]), x],
                 cl_trajectories=x)
    }))
    metadata = merge(tmp, metadata_original, by="CellID", all.x=T, all.y=F)
    if (split_trajectories_by_pseudotime) {
      metadata$cl_trajectories = ifelse(metadata$temporary_pseudotime < 0.5, yes=paste0(metadata$cl_trajectories, "_early"), no=paste0(metadata$cl_trajectories, "_late"))
    }
    title_addition = ifelse(split_trajectories_by_pseudotime, yes="_split_EarlyLate", no="")
  } else if (cluster_to_use == "mcrl_MemLike") {
    cluster_to_use = "MemLike"
    title_addition = "_MCRL"
    metadata = metadata_original[which(!is.na(metadata_original[cluster_to_use])),]
    metadata = metadata[metadata[cluster_to_use] != "Ex",]
    metadata = metadata[!is.na(metadata$New_mcrl_gpr_PAGA_Clusters),]
  } else if (cluster_to_use == "ch_MemLike") {
    cluster_to_use = "MemLike"
    title_addition = "_CH"
    metadata = metadata_original[which(!is.na(metadata_original[cluster_to_use])),]
    metadata = metadata[!is.na(metadata$New_Ch_PAGA__NOINT_Clusters),]
  } else if (cluster_to_use == "ATACseq") {
    cluster_to_use = "sub_epi"
    metadata = metadata_original %>% 
      filter((Subject == "THDS" | Subject == "HOKD" | (Subject == "3023" & Epitope == "CIN") | (Subject == "MCRL" & Epitope == "GPR") ) & Disease_Stage == "Early")
  } else {
    metadata = metadata_original[which(!is.na(metadata_original[cluster_to_use])),]
  }
  
  # Need to do this every time because of random unfixed bug (https://github.com/satijalab/seurat/issues/3964)
  unloadNamespace("Seurat")
  library(Seurat)
  remove(seurat_object)
  # Update seurat object with new metadata and filter out cells which arent in desired clusters
  seurat_object = CreateSeuratObject(seurat_object_original@assays$SCT@data)
  seurat_object = RenameAssays(seurat_object, RNA = 'SCT')
  seurat_object = subset(seurat_object, cells = metadata[['CellID']])
  seurat_object@meta.data = metadata
  stopifnot(all.equal(colnames(seurat_object@assays$SCT@data), seurat_object@meta.data[["CellID"]]))
  
  # # Change column names because seurat doesnt like duplicate column names
  seurat_object = RenameCells(seurat_object, new.names = make.names(metadata$CellID, unique = T))
  
  # Set active ident and run mast
  seurat_object = SetIdent(seurat_object, value = seurat_object@meta.data[cluster_to_use])
  markers_table = FindAllMarkers(seurat_object,
                                 assay ="SCT",
                                 # min.pct = 0.2,
                                 logfc.threshold = 0.3,
                                 verbose=TRUE,
                                 test.use="MAST",
                                 latent.vars="batch.sequence")
  
  sorted_markers_table = markers_table[
    with(markers_table, order(cluster,-avg_logFC)),
  ]
  write.csv(sorted_markers_table, file.path(data_path, paste0("DGE_",cluster_to_use,title_addition,".csv")), row.names = F)
}
