sha_file <- function(p) { con<-file(p,'rb'); on.exit(close(con)); digest::digest(readBin(con,'raw',n=file.info(p)$size),algo='sha256',serialize=FALSE) }
# REVIEW ONLY: sourcing this file defines functions; it performs no analysis.
# Reuses existing project run_sets/family_BH and Cai-adapted runGSEA unchanged.
# Sole functional changes: explicit four-cohort catalog and chosen BH family,
# input hashes, new output isolation, and mandatory future environment receipt.
validate_review <- function(cfg) {
  stopifnot(isTRUE(cfg$approved), identical(cfg$status,'REVIEWED_FOR_EXECUTION'),
            isTRUE(cfg$new_GSEA_authorized), identical(cfg$new_DE_allowed,FALSE),
            length(cfg$selected_family)==1,
            cfg$selected_family %in% c('WITHIN_COHORT6','GLOBAL24'),
            length(cfg$analysis_ids)==4, !anyDuplicated(cfg$analysis_ids))
  expected <- list(seed=25390341,nperm=10000,minSize=5,maxSize=500,
                   scoreType='std',gseaParam=1,workers=1)
  for(k in names(expected))stopifnot(isTRUE(all.equal(cfg$parameters[[k]],expected[[k]])))
  invisible(TRUE)
}

run_reviewed_sixsets <- function(project, task_dir, reviewed_config, environment_receipt, destination) {
  # No invocation is included in this draft. A reviewed config cannot be inferred
  # from elapsed time, existing old authorization, or the presence of inputs.
  stopifnot(requireNamespace('jsonlite',quietly=TRUE),requireNamespace('digest',quietly=TRUE))
  cfg <- jsonlite::read_json(reviewed_config,simplifyVector=TRUE)
  validate_review(cfg)
  pre <- jsonlite::read_json(environment_receipt,simplifyVector=TRUE)
  stopifnot(identical(pre$status,'PASS'), identical(pre$real_research_reads,0L),
            identical(pre$config_sha256,sha_file(reviewed_config)))
  vers<-c(fgsea='1.36.2',BiocParallel='1.44.0')
  stopifnot(all(vapply(names(vers),function(p)as.character(packageVersion(p)),character(1))==vers))
  Sys.setenv(OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,MKL_NUM_THREADS=1)
  project<-normalizePath(project,mustWork=TRUE)
  task_dir<-normalizePath(task_dir,mustWork=TRUE)
  dest_parent<-normalizePath(dirname(destination),mustWork=TRUE)
  stopifnot(identical(dest_parent,task_dir),!dir.exists(destination),!file.exists(destination))
  manifest<-read.csv(file.path(task_dir,'tables/SOURCE_MANIFEST.csv'),check.names=FALSE)
  check_hash<-function(relative) {
    ix<-match(relative,manifest$path);stopifnot(!is.na(ix))
    path<-file.path(project,relative)
    stopifnot(identical(sha_file(path),manifest$sha256_before[ix]))
    path
  }
  catalog<-jsonlite::read_json(file.path(task_dir,'inputs/ANALYSIS_CATALOG.json'),simplifyVector=TRUE)
  cat<-catalog[match(cfg$analysis_ids,catalog$analysis_id),,drop=FALSE]
  stopifnot(nrow(cat)==4,all(cat$role=='PRIMARY'),all(cat$contrast=='AB_minus_CU'))
  set_path<-check_hash(cfg$sets_source)
  sets<-jsonlite::read_json(set_path,simplifyVector=TRUE)
  stopifnot(length(sets)==6,identical(as.integer(lengths(sets)),c(200L,97L,73L,127L,24L,196L)))
  source(check_hash('results/HUMAN_CD8_IFN_FOLLOWUP_01_v1/code/scripts/cai_runGSEA_adapted.R'),local=TRUE)
  src<-check_hash('results/HUMAN_CD8_IFN_FOLLOWUP_01_v1/code/scripts/ifn_sensitivity.R')
  # Extract only these existing functions; never run the original script entry.
  wanted<-c('run_sets','family_BH');found<-character()
  for(e in parse(src)) {
    if(is.call(e)&&identical(e[[1]],as.name('<-'))&&as.character(e[[2]]) %in% wanted) {
      eval(e,envir=environment());found<-c(found,as.character(e[[2]]))
    }
  }
  stopifnot(setequal(found,wanted))
  # Validate every rank before making the first GSEA call.
  ranks<-lapply(seq_len(nrow(cat)),function(i) {
    d<-read.csv(check_hash(cat$rank_path[i]),check.names=FALSE)
    v<-setNames(d$logFC,d[[cat$symbol_column[i]]])
    stopifnot(length(v)>0,all(is.finite(v)),!anyNA(names(v)),all(nzchar(names(v))),!anyDuplicated(names(v)))
    v
  })
  stopifnot(identical(cfg$selected_family,'WITHIN_COHORT6'),cfg$BH_planned_n_per_cohort==6,
            identical(as.integer(lengths(ranks)),as.integer(cfg$expected_rank_n)))
  dir.create(destination)
  ans<-do.call(rbind,lapply(seq_len(nrow(cat)),function(i) {
    id<-cat$analysis_id[i]
    jsonlite::write_json(list(status='STARTED',analysis_id=id,time=as.character(Sys.time()),pid=Sys.getpid(),
      input_genes=length(ranks[[i]]),planned_sets=6,config_sha256=sha_file(reviewed_config)),
      file.path(destination,paste0(id,'_STARTED.json')),auto_unbox=TRUE,pretty=TRUE)
    cat('GSEA START ',id,' ',as.character(Sys.time()),'\n',sep='');flush.console()
    d<-run_sets(ranks[[i]],sets,id)
    stopifnot(nrow(d)==6)
    write.csv(d,file.path(destination,paste0(id,'_raw_six.csv')),row.names=FALSE,na='NA')
    jsonlite::write_json(list(status='COMPLETE',analysis_id=id,time=as.character(Sys.time()),
      planned_sets=6,tested_sets=sum(d$eligible)),file.path(destination,paste0(id,'_COMPLETE.json')),auto_unbox=TRUE,pretty=TRUE)
    cat('GSEA COMPLETE ',id,'\n',sep='');flush.console()
    d
  }))
  if(cfg$selected_family=='GLOBAL24')ans<-family_BH(ans)
  else ans<-do.call(rbind,lapply(split(ans,ans$analysis_id),family_BH))
  ans$selected_family<-cfg$selected_family
  write.csv(ans,file.path(destination,'six_set_results.csv'),row.names=FALSE,na='NA')
  writeLines(capture.output(sessionInfo()),file.path(destination,'sessionInfo.txt'))
  invisible(ans)
}
