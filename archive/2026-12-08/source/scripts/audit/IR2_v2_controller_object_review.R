# Controller read-only object/sidecar checks; no analysis or object writes.
suppressPackageStartupMessages(library(SeuratObject))
base <- 'results/A1_TR1_IR2_v2_run03'
md <- read.csv(file.path(base,'tables/all_cell_membership.csv'), check.names=FALSE)
old <- read.csv('results/A1_TR1_IR1_v4/tables/cell_lineage_evidence_and_reviewed_decisions_ir1.csv')
checks <- list()
add <- function(id, pass, detail) checks[[length(checks)+1L]] <<- data.frame(check=id,pass=pass,detail=detail)
add('universe',nrow(md)==15593 && !anyDuplicated(md$cell_key) && setequal(md$cell_key,old$cell_key),'exact IR1 versus IR2 key set')
add('nesting',all(md$T_status[md$CD8_status=='KEEP']=='KEEP'),'CD8 subset T')
set70 <- old$cell_key[old$CD8_entry_reviewed_ir1=='KEEP' & !is.na(old$author_annotation_ir1) & old$author_annotation_ir1=='NKT/CD8 Tcm']
set9 <- old$cell_key[old$CD8_entry_reviewed_ir1=='KEEP' & !old$parent_cluster_CD8_support_ir1 & !old$author_CD8_support_ir1]
target <- read.csv(file.path(base,'tables/targeted_boundary_decisions.csv'))
add('target70_keys',length(set70)==70 && setequal(set70,target$cell_key[target$audit_set=='70_NKT_CD8_Tcm']),'independent IR1 extraction')
add('target9_keys',length(set9)==9 && setequal(set9,target$cell_key[target$audit_set=='9_context_dependent']),'independent IR1 extraction')
add('target_overlap',length(intersect(set70,set9))==0,'no overlap')
for(scope in c('T','CD8')) {
  obj <- readRDS(file.path(base,'objects',paste0('IR2_v2_',scope,'.rds')))
  keys <- md$cell_key[md[[paste0(scope,'_status')]]=='KEEP']
  add(paste0(scope,'_validObject'),isTRUE(validObject(obj,test=TRUE)),paste(ncol(obj),'cells'))
  add(paste0(scope,'_exact_keys'),ncol(obj)==length(keys) && !anyDuplicated(colnames(obj)) && setequal(colnames(obj),keys),'bidirectional equality')
  ix <- match(rownames(obj[[]]),md$cell_key)
  add(paste0(scope,'_metadata'),all(obj[[]]$T_status==md$T_status[ix]) && all(obj[[]]$CD8_status==md$CD8_status[ix]),'both final status fields')
  cluster_col <- paste0(scope,'_IR2_post_cluster')
  add(paste0(scope,'_cluster'),!anyNA(obj[[]][[cluster_col]]) && length(unique(obj[[]][[cluster_col]]))==if(scope=='T')12 else 8,cluster_col)
  layers <- Layers(obj[['native_RNA']])
  add(paste0(scope,'_native_layers'),length(layers)==5 && all(startsWith(layers,'counts.')),'five counts layers; no data invariance claim')
  for(ly in layers) {
    mat <- LayerData(obj,assay='native_RNA',layer=ly)
    cohort <- sub('^counts\\.','',ly)
    expkeys <- md$cell_key[md$dataset==cohort & md[[paste0(scope,'_status')]]=='KEEP']
    add(paste(scope,ly,'keys',sep='_'),setequal(colnames(mat),expkeys) && ncol(mat)==length(expkeys),paste(nrow(mat),'native genes'))
    add(paste(scope,ly,'counts',sep='_'),all(is.finite(mat@x)) && all(mat@x>=0) && all(abs(mat@x-round(mat@x))<1e-8),'finite nonnegative integer counts')
  }
  rm(obj)
}
h <- read.csv(file.path(base,'tables/heldout_confusion_metrics.csv'))
add('heldout_math',all(abs(h$sensitivity-h$TP/(h$TP+h$FN))<1e-10) && all(abs(h$PPV-h$TP/(h$TP+h$FP))<1e-10) && all(abs(h$binary_balanced_accuracy-(h$TP/(h$TP+h$FN)+h$TN/(h$TN+h$FP))/2)<1e-10),'recomputed from counts')
add('heldout_gate',sum(h$CD8>=20 & h$nonCD8_T>=20 & h$sensitivity>=.6 & h$PPV>=.6)>=4,'unchanged gate')
u <- read.csv(file.path(base,'delivery_review/unit_denominators.csv'))
add('denominators',nrow(u)==29 && sum(u$n_QC)==15593 && sum(u$n_T_KEEP)==5059 && sum(u$n_CD8_KEEP)==1757,'29 registered units')
out <- do.call(rbind,checks)
write.csv(out,'results/tables/mouse_aorta_IR2_v2_controller_readonly_checks.csv',row.names=FALSE)
print(out)
if(any(!out$pass)) quit(status=2)
