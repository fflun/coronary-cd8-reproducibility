# REVIEW-ONLY: no top-level fitting or GSEA. Functions only.
# fit_base/qlfit are the existing unmodified paired_core.R functions.
# Output adapter follows existing g314596_ab_rna01.R full-test then definition exclusion.
# Rebuild must be explicitly approved; this preparation task never invokes it.
full_table_adapter <- function(tt, definition_ids, symbol_map) {
  stopifnot(!anyDuplicated(rownames(tt)), all(is.finite(tt$PValue)),
            all(tt$PValue >= 0 & tt$PValue <= 1), all(is.finite(tt$logFC)))
  tt$feature_id <- rownames(tt)
  tt$definition25 <- tt$feature_id %in% definition_ids
  tt$q_BH_full_nondefinition <- NA_real_
  ix <- !tt$definition25
  tt$q_BH_full_nondefinition[ix] <- p.adjust(tt$PValue[ix], 'BH')
  rank <- tt[ix,,drop=FALSE]
  rank$symbol <- unname(symbol_map[rank$feature_id])
  # Verified primary frozen inputs have unique mappings. Stop if this changes.
  stopifnot(!anyNA(rank$symbol), all(nzchar(rank$symbol)), !anyDuplicated(rank$symbol))
  rank <- rank[order(-rank$logFC, rank$feature_id, method='radix'),,drop=FALSE]
  list(all_fit_features=tt, full_nondefinition_rank=rank)
}
rebuild_primary_review_only <- function(project_root, cohort, outdir,
                                         explicitly_approved=FALSE) {
  if (!isTRUE(explicitly_approved)) stop('REVIEW_ONLY: original-model rebuild is not authorized by PREP-01')
  stopifnot(cohort %in% c('GSE246315','GSE314596'), !dir.exists(outdir))
  for (p in c('edgeR','limma','statmod')) library(p, character.only=TRUE)
  ver <- c(edgeR='4.8.2',limma='3.66.0',statmod='1.5.2')
  stopifnot(all(vapply(names(ver),function(p)as.character(packageVersion(p)),character(1))==ver))
  stopifnot(all(Sys.getenv(c('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'))=='1'))
  code <- file.path(project_root,'reports/planning/HUMAN_CD8_FULLBACKGROUND_AND_GSE234077_PREP_20261019/code')
  source(file.path(code,'paired_core.R'),local=environment())
  if (cohort=='GSE246315') {
    root <- file.path(project_root,'results/HUMAN_GSE246315_PATIENT_PAIRED_REPLICATION_01_v1/run01')
    analysis <- file.path(root,'remote_final/analysis');branch <- 'P8'
    pbpath <- file.path(root,'input/all_counts.csv.gz')
    ds <- read.csv(file.path(root,'input/library_design.csv'),check.names=FALSE)
    def <- read.csv(file.path(root,'input/definition.csv'))$feature_ids
    feat <- read.delim(file.path(project_root,'results/HUMAN_GSE246315_FROZEN_RULE_TRANSFER_01_v1/run01/patients/GSM8393425/features.tsv'),header=FALSE)
    symbols <- setNames(feat[[2]],feat[[1]])
  } else {
    root <- file.path(project_root,'results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/analysis01')
    analysis <- file.path(root,'remote/de');branch <- 'P16'
    pbpath <- file.path(root,'remote/pseudobulk/P16_full_counts.csv.gz')
    ds <- read.csv(file.path(root,'remote/pseudobulk/P16_design.csv'),check.names=FALSE)
    def <- read.csv(file.path(root,'inputs/definition.csv'))$feature_ids
  }
  con <- gzfile(pbpath,'rt');tab <- read.csv(con,check.names=FALSE);close(con)
  pb <- as.matrix(tab[,-1]);rownames(pb) <- tab[[1]]
  if (cohort=='GSE246315') ds <- ds[ds$model==branch,,drop=FALSE]
  pb <- pb[,ds$library,drop=FALSE]
  stopifnot(nrow(pb)==33538,all(colSums(pb)==ds$total_UMI),all(pb>=0 & pb==round(pb)))
  ledger <- read.csv(file.path(analysis,'primary_filter_ledger.csv'))
  stopifnot(identical(rownames(pb),ledger$feature_id),length(def)==25)
  keep <- ledger$keep
  # Retain exact original mask and include expressed definition genes in TMM/QL context.
  z <- fit_base(pb,ds,keep)
  expected <- if(cohort=='GSE246315')3460L else 1170L
  stopifnot(nrow(z$y)==expected)
  if (cohort=='GSE314596') symbols <- setNames(rownames(pb),rownames(pb))
  dir.create(outdir,recursive=TRUE)
  saveRDS(list(counts=pb,design=ds,mask=keep,definition_ids=def,versions=ver),file.path(outdir,'input_before_fit.rds'))
  f <- qlfit(z)
  test <- glmQLFTest(f,coef='candidate_statuscandidate')
  # Full fit and full test are saved before any output subset.
  saveRDS(list(fit=f,test=test,y=z$y,design=z$design,library_design=z$ds,mask=keep,top_proportion=z$tp,versions=ver),file.path(outdir,'full_model.rds'))
  old <- read.csv(file.path(analysis,branch,'fixed853_effects.csv'))
  old <- old[old$estimable,,drop=FALSE]
  matched <- test$table[old$target_feature_ids,,drop=FALSE]
  stopifnot(isTRUE(all.equal(unname(as.matrix(matched[,c('logFC','PValue')])),unname(as.matrix(old[,c('logFC','PValue')])),tolerance=1e-8)))
  result <- full_table_adapter(test$table,def,symbols)
  write.csv(result$all_fit_features,file.path(outdir,'all_fit_features.csv'),row.names=FALSE)
  write.csv(result$full_nondefinition_rank,file.path(outdir,'full_nondefinition_rank.csv'),row.names=FALSE)
  lc <- cpm(z$y,log=TRUE,prior.count=2)
  write.csv(data.frame(feature_id=rownames(lc),lc,check.names=FALSE),file.path(outdir,'full_fit_logCPM.csv'),row.names=FALSE)
  pts <- unique(z$ds$patient_unit)
  delta <- sapply(pts,function(pt) lc[,z$ds$patient_unit==pt & z$ds$arm=='candidate']-lc[,z$ds$patient_unit==pt & z$ds$arm=='reference'])
  write.csv(data.frame(feature_id=rownames(delta),definition25=rownames(delta)%in%def,delta,check.names=FALSE),file.path(outdir,'patient_deltas_all_fit_genes.csv'),row.names=FALSE)
  # GSEA deliberately separate: freeze family before calling copied Cai interface.
  invisible(result)
}
