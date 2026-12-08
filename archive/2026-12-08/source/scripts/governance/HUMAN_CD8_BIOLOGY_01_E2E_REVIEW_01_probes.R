# Controller audit only: synthetic values + existing metadata; never source main(),
# deserialize an RDS, launch a server task, score human expression, or edit STATUS.
library(data.table)
library(jsonlite)
setDTthreads(1L)
out <- 'results/HUMAN_CD8_BIOLOGY_01_v1/e2e_review01'
if (dir.exists(out)) stop('Audit directory already exists; do not overwrite')
dir.create(out, recursive=TRUE)
src <- 'scripts/atlas/HUMAN_CD8_BIOLOGY_01_executor_run04_v1.R'
ast <- parse(src, encoding='UTF-8')
literal_function <- function(name) {
  e <- Filter(function(x) is.call(x) && identical(x[[1]],as.name('<-')) && identical(x[[2]],as.name(name)),as.list(ast))
  stopifnot(length(e)==1L, identical(e[[1]][[3]][[1]],as.name('function')))
  eval(e[[1]][[3]], envir=globalenv())
}
median_na <- literal_function('median_na')
mean_na <- literal_function('mean_na')
collapse <- literal_function('collapse')
main_ast <- Filter(function(x)is.call(x)&&identical(x[[1]],as.name('<-'))&&identical(x[[2]],as.name('main')),as.list(ast))[[1]][[3]][[3]]
extract_assignment <- function(name) {
  e <- Filter(function(x)is.call(x)&&identical(x[[1]],as.name('<-'))&&identical(x[[2]],as.name(name)),as.list(main_ast)[-1])
  e
}
rows <- list()
record <- function(id, observed, expected, status) {
  rows[[length(rows)+1L]] <<- data.table(id,observed,expected,status)
}
# Probe the exact frozen code's aggregation expressions on made-up effects.
matched <- data.table(effect=c(.2,NA_real_,.4),n_candidate=c(3L,3L,3L),n_reference=c(5L,5L,5L),
 view='primary',contrast='B1_fixed_1to5',dataset='SYNTHETIC',unit_id='u1',unit_level='working_unit',feature='SYNTHETIC_AXIS')
matched_unit <- eval(extract_assignment('matched_unit')[[1]][[3]])
record('aggregation_same_name_alias',as.character(matched_unit$n_evaluable_strata),'2',
       if(matched_unit$n_evaluable_strata==2L)'SUSPECTED_DEFECT_NOT_CONFIRMED' else 'DEFECT_CONFIRMED')
donorfx <- copy(matched)
donorfx[,`:=`(unit_id=c('s1','s2','s3'),donor_id='d1',condition_analysis='reference')]
donorfx <- eval(extract_assignment('donorfx')[[2]][[3]])
record('donor_evaluable_missing',paste(donorfx$samples_evaluable,donorfx$samples_missing,donorfx$n_evaluable_samples,sep='|'),'s1;s3|s2|2',
       if(identical(donorfx$samples_evaluable,'s1;s3')&&identical(donorfx$samples_missing,'s2')&&donorfx$n_evaluable_samples==2L)'SUSPECTED_DEFECT_NOT_CONFIRMED' else 'DEFECT_CONFIRMED')
# Same-cluster coverage: only cluster 0 is paired; all-cluster counts must not
# masquerade as the number of cells contributing to the paired effect.
sem <- data.table(cluster=c('0','1','2'),effect=c(.2,NA_real_,NA_real_),
 n_candidate=c(1L,2L,0L),n_reference=c(1L,0L,4L),dataset='SYNTHETIC',unit_id='u1',
 unit_level='working_unit',contrast='N',feature='SYNTHETIC_AXIS')
within <- eval(extract_assignment('within')[[1]][[3]])
record('same_cluster_effect_denominator',paste(within$n_candidate,within$n_reference,within$n_evaluable_clusters,sep='|'),'contributing=1|1; nominal=3|5; evaluable_clusters=1',
       if(within$n_candidate==3L&&within$n_reference==5L)'DENOMINATOR_SEMANTICS_GAP_CONFIRMED' else 'CHECK_OBSERVED')
summarize <- eval(extract_assignment('summarize')[[1]][[3]])
q <- summarize(within)
record('same_cluster_qualified_count',as.character(q$n_qualified),'0 effect-supported qualified units (paired contributing cells 1/1)',
       if(q$n_qualified==1L)'QUALIFICATION_INFLATION_CONFIRMED' else 'NOT_CONFIRMED')
# Existing metadata only: exact original analysis unit vs registered sample keys.
inp <- 'results/HUMAN_CD8_BIOLOGY_01_v1/run02/inputs/results/tables'
mem <- fread(file.path(inp,'atlas_CD8_B1_function01_candidate_reference_membership.csv'),na.strings=c('','NA'))
md <- fread(file.path(inp,'atlas_CD8_metadata_gate01_reviewed_v1_cell_metadata.csv'),na.strings=c('','NA'))
sp <- fread(file.path(inp,'atlas_CD8_metadata_gate01_reviewed_v1_sample_manifest.csv'),na.strings=c('','NA'))
key <- unique(mem[,.(barcode,dataset,unit_id,unit_level)])
bridge <- merge(key,md[,.(barcode,sample_id,donor_id,donor_status,condition_analysis)],by='barcode')
stopifnot(nrow(bridge)==16323L,uniqueN(bridge$barcode)==16323L)
b <- unique(bridge[dataset=='GSE314596',.(dataset,unit_id,sample_id)])
fwrite(b,file.path(out,'unit_sample_bridge.csv'))
for (nm in c('sample20','sample22')) {
 original <- bridge[dataset=='GSE314596'&sample_id==nm,barcode]
 selected <- bridge[dataset=='GSE314596'&unit_id==nm,barcode]
 record(paste0(nm,'_sensitivity_key'),paste(length(original),length(selected),setequal(original,selected),sep='|'),'same cell sets via exact frozen sample key and B1 unit key',
        if(setequal(original,selected)&&length(original)>0)'PASS' else 'KEY_CONFLICT')
}
fwrite(unique(bridge[,.(dataset,donor_id,donor_status,unit_level,condition_analysis)]),file.path(out,'unit_donor_semantics.csv'))
poolrows <- sp[dataset=='GSE184073'&!is.na(donor_id)]
record('pool_enters_donor_named_aggregate',paste(nrow(poolrows),paste(poolrows$donor_id,collapse=';'),sep='|'),'pool must retain pool-level type and no individual donor inference',
       if(nrow(poolrows)>0)'SEMANTIC_LABEL_GAP_CONFIRMED' else 'NOT_CONFIRMED')
# The registered code applies a dataset-specific mask to every dataset.
cells <- data.table(dataset=c('GSE314596','GSE198750'),scrublet_score=c(.1,NA_real_),unit_id=c('sample20','patient1'),stratum_id=c('a','b'))
failview <- c(FALSE,FALSE)
views <- eval(extract_assignment('views')[[1]][[3]])
record('non314596_scrublet_view',paste(views$GSE314596_scrublet_le_0_2,collapse=';'),'TRUE;NOT_APPLICABLE (not NO_TARGET / robustness coverage loss)',
       if(identical(views$GSE314596_scrublet_le_0_2,c(TRUE,FALSE)))'SCOPE_NA_GAP_CONFIRMED' else 'NOT_CONFIRMED')
fwrite(rbindlist(rows),file.path(out,'synthetic_and_metadata_probes.csv'),na='NA')
writeLines(capture.output(sessionInfo()),file.path(out,'local_R_sessionInfo.txt'))
write_json(list(scientific_script_sourced=FALSE,RDS_reads=0,expression_reads=0,new_human_scores=0,rows=length(rows),parse_expressions=length(ast)),file.path(out,'audit_boundary.json'),pretty=TRUE,auto_unbox=TRUE)
print(rbindlist(rows))
