options(warn=1)
Sys.setenv(OMP_NUM_THREADS='4',OPENBLAS_NUM_THREADS='4',MKL_NUM_THREADS='4')
set.seed(20260907)
cat('R:',R.version.string,'\n')
for(p in c('Seurat','SeuratObject','UCell','Matrix','ggplot2','digest')){
 cat(p,requireNamespace(p,quietly=TRUE),if(requireNamespace(p,quietly=TRUE))as.character(packageVersion(p)) else 'MISSING','\n')
}
if(requireNamespace('UCell',quietly=TRUE)){
 print(formals(UCell::ScoreSignatures_UCell));print(UCell::ScoreSignatures_UCell)
}
if(requireNamespace('SeuratObject',quietly=TRUE)){
 o<-readRDS('/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1/results/A1_TR1_IR2_v2_run03/objects/IR2_v2_CD8.rds')
 cat('VALID',methods::validObject(o),'CELLS',ncol(o),'\n');print(names(o@assays));print(SeuratObject::Layers(o[['native_RNA']]));print(names(o@meta.data));print(table(SeuratObject::Idents(o)));print(names(o@reductions))
 for(l in SeuratObject::Layers(o[['native_RNA']])){
  if(startsWith(l,'counts')){
   m<-SeuratObject::LayerData(o[['native_RNA']],layer=l);cat('LAYER',l,dim(m),'DUP_SYMBOL',anyDuplicated(rownames(m)),'\n');print(head(rownames(m)));print(table(o@meta.data[colnames(m),'dataset']))
  }
 }
}
sessionInfo()
