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


use_tcr_genes = TRUE

# Load data
data_path = "~/Documents/Jerome/Kirby/HCV/"
cleaned_path = "2_cleaned_morecells/"
output_path = "~/Documents/Jerome/Kirby/HCV/UMAP_and_barcharts/"
seurat_object_file = "seurat_vst_with_tcr.rds"
dir.create(output_path, showWarnings = FALSE)


sample_info = read.csv(paste0(data_path, "HCV_metadata_August20_2022.csv"), stringsAsFactors = FALSE)
sample_info2 = read.delim(paste0(cleaned_path, "sample_info.tsv"), quote="")
rownames(sample_info) = sample_info$CellID
rownames(sample_info2) = gsub("[.]", "-", sample_info2$CellID)
sample_info = sample_info[rownames(sample_info2),]
remove(sample_info2)

# load and configure GE matrix
clean_scaled_tpm = readMM(file.path(cleaned_path, "scaled_tpm.mtx"))
norm_scaled_tpm = readMM(file.path(cleaned_path, "norm_scaled_tpm.mtx"))
gene_annotation = read.delim(file.path(cleaned_path, "gene_annotation.tsv"), quote="")
colnames(clean_scaled_tpm) = colnames(norm_scaled_tpm) = rownames(sample_info)
rownames(clean_scaled_tpm) = rownames(norm_scaled_tpm) = rownames(gene_annotation)

# FURTHER PROCESSING

if (! use_tcr_genes) {
  clean_scaled_tpm = clean_scaled_tpm[! rownames(clean_scaled_tpm) %like% "^TR[ABDG][VDJC]",]
}

# Remove -ve DPI
index_pos_DPI = which(sample_info$DPI>0)
sample_info= sample_info[index_pos_DPI,]
clean_scaled_tpm = clean_scaled_tpm[,index_pos_DPI]


# add batch
sample_info_old = read.csv(paste0(data_path, "HCV_metadata_August20_2022.csv"), stringsAsFactors = FALSE)
common_names = intersect(sample_info$Cell,
                         sample_info_old$Cell)
sample_info$batch.sequence[match(common_names,
                                 sample_info$Cell)] = sample_info_old$batch.sequence[match(common_names,
                                                                                           sample_info_old$Cell)]

sample_info$batch.flow[match(common_names,
                             sample_info$Cell)] = sample_info_old$batch.flow[match(common_names,
                                                                                   sample_info_old$Cell)]


# define sample
sample_info$sample = paste0(sample_info$batch.sequence)
unique_samples = unique(sample_info$sample)

# Apply SCTransform to each sample
list_seurat = list()
for (i in 1:length(unique_samples)){
  curr_sample = unique_samples[[i]]
  curr_index = which(sample_info$sample %in% curr_sample)
  curr_scaled_tpm = clean_scaled_tpm[,curr_index]
  curr_meta = sample_info[curr_index,]
  
  print(curr_sample)
  print(dim(curr_scaled_tpm))
  
  # there is one sample with 3 cells which causes errors, this is removed
  # the number of cells is relevant later on when performing integration (nearest neighbours)
  min_cells=20
  if (dim(curr_scaled_tpm)[2]>min_cells){ 
    
    seurat_obj = CreateSeuratObject(counts=as.matrix(round(curr_scaled_tpm)))
    seurat_obj = AddMetaData(seurat_obj, curr_meta)
    seurat_obj <- SCTransform(seurat_obj,verbose = FALSE, vst.flavor = "v2")
    seurat_obj = RunPCA(seurat_obj,npcs=min_cells)
    print(dim(seurat_obj))
    list_seurat[[curr_sample]] = seurat_obj
  }
}

# Integrate samples
features <- SelectIntegrationFeatures(object.list = list_seurat, nfeatures = 3000)
list_seurat <- PrepSCTIntegration(object.list = list_seurat, anchor.features = features)

dim_num = round(min_cells/3)
# dim_num=min_cells
immune.anchors <- FindIntegrationAnchors(object.list = list_seurat, normalization.method = "SCT",
                                         anchor.features = features,
                                         dims=1:dim_num,
                                         k.filter = dim_num,
                                         # k.filter = NA,
                                         # k.score=NA
                                         k.score=dim_num
)


immune.combined.sct <- IntegrateData(anchorset = immune.anchors, normalization.method = "SCT",
                                     dims=1:dim_num,
                                     # k.weight=NA
                                     k.weight = dim_num
)

# further processing
immune.combined.sct$log_clone_size = log2(immune.combined.sct$clone_size)

# Save RDATA for UMAP creation
save(immune.combined.sct,list_seurat,
     file ="1_batchseq_SCtransform_integration.RData")