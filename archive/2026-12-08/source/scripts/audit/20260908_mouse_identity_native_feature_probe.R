# Read-only minimal probe: names plus three gdT gene row detection counts.
# No new scores, thresholds, membership decisions, ADT values or object writes.
options(stringsAsFactors=FALSE)
Sys.setenv(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
root <- '/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1'
.libPaths(c(file.path(root,'results/MA_S1_v1/run01/report/task_library'),.libPaths()))
suppressPackageStartupMessages(library(SeuratObject))
o <- readRDS(file.path(root,'results/A1_TR1_IR2_v2_run03/objects/IR2_v2_CD8.rds'))
flags <- read.csv(file.path(root,'results/MA_S1_v1/run01/tables/thresholds_and_working_flags.csv'))
joint <- flags$cell_key[flags$joint_flag %in% TRUE]
cat('SCOPE: frozen CD8 native feature names and three gdT RNA rows only; no rescoring or ADT values\n')
for (layer in Layers(o[['native_RNA']],search='counts')) {
  m <- LayerData(o[['native_RNA']],layer=layer)
  genes <- rownames(m)
  selected <- genes[grepl('^(Trdc|Trgc[1-4]|Tcrg[.-]C[1-4]|Tcrd[.-]C)([.][0-9]+)?$',genes)]
  cat('LAYER',layer,'CELLS',ncol(m),'FEATURES',nrow(m),'NAMES',paste(selected,collapse=';'),'\n')
  for (g in intersect(c('Trdc','Tcrg-C1','Tcrg-C2'),genes)) {
    v <- as.numeric(m[g,]); names(v) <- colnames(m)
    cat('ROW',layer,g,'POSITIVE_CD8',sum(v>0),'POSITIVE_JOINT',sum(v[intersect(joint,names(v))]>0),'\n')
  }
}
