options(stringsAsFactors=FALSE)
Sys.setlocale('LC_ALL','English_United States.utf8')
root <- 'results/HUMAN_GSE328800_METADATA_EXTRACT_01'
sink(file.path(root,'logs','metadata_review.log'),split=TRUE)
cat('START',format(Sys.time()),'; metadata CSV only; no RDS/assay read\n')
d <- read.csv(gzfile(file.path(root,'tables','author_metadata.csv.gz')),check.names=FALSE)
stopifnot(nrow(d)==126804L,!anyDuplicated(d$barcode),length(unique(d$sample))==44L)
clinical <- c('age','sex','race','HF','stent')
one <- function(x) { z <- unique(x[!is.na(x)]); if(length(z)==1) as.character(z) else NA_character_ }
by_sample <- lapply(split(d,d$sample),function(z) {
  out <- data.frame(sample=z$sample[1],source_key=sub('^.*?_(TW.+)$','\\1',z$sample[1],perl=TRUE),n_all=nrow(z),author_TNK_n=sum(z$cell.type.l1=='TNKCell'),author_CD8_n=NA_integer_,memory_CD8_n=NA_integer_,cytotoxic_CD8_n=NA_integer_,independent_patient_id=NA_character_,clinical_group=NA_character_,reason='CD8_substates_not_annotated;HF_code_dictionary_not_verified;sample_not_certified_patient')
  for(nm in clinical) { out[[paste0('author_',nm)]] <- one(z[[nm]]); out[[paste0(nm,'_n_unique')]] <- length(unique(z[[nm]])) }
  out
})
s <- do.call(rbind,by_sample); rownames(s)<-NULL
stopifnot(sum(s$n_all)==nrow(d),sum(s$author_TNK_n)==1666L,all(s[,paste0(clinical,'_n_unique')]==1L))
write.csv(s,file.path(root,'tables','sample_clinical_and_coverage.csv'),row.names=FALSE,na='NA')
xt <- as.data.frame(table(d$sample,d$cell.type.l1),stringsAsFactors=FALSE)
names(xt)<-c('sample','author_cell_type_l1','n')
write.csv(xt,file.path(root,'tables','sample_author_cell_type_counts.csv'),row.names=FALSE)
hf <- aggregate(cbind(n_all,author_TNK_n)~author_HF,s,sum)
hf$n_source_samples <- as.integer(table(s$author_HF)[hf$author_HF])
hf$clinical_meaning <- NA_character_
write.csv(hf,file.path(root,'tables','HF_raw_code_coverage.csv'),row.names=FALSE,na='NA')
old <- read.csv('results/tables/GSE328800_metadata_independence_review_20261015_id_collisions.csv',check.names=FALSE)
col <- merge(old,s,by.x='GSE328800_sample',by.y='source_key',all.x=TRUE,sort=FALSE)
stopifnot(nrow(col)==3L,!anyNA(col$sample))
col$disposition <- 'QUARANTINE_FROM_INDEPENDENT_VALIDATION_PENDING_CROSS_STUDY_IDENTITY'
oldclinical <- read.csv('results/HUMAN_CLINICAL_CROSSWALK_02_v1/run01/sources/NIHMS2195233-supplement-Supplemental_Table_1.csv',skip=1,check.names=FALSE)
ix <- match(col$author_internal_id,oldclinical$Label)
stopifnot(!anyNA(ix))
col$prior_age <- oldclinical$Age[ix]
col$prior_sex <- oldclinical$Sex[ix]
col$prior_race <- oldclinical$Race[ix]
col$prior_stent <- oldclinical$Stent[ix]
col$age_agrees <- as.numeric(col$author_age)==col$prior_age
col$sex_agrees <- col$author_sex==col$prior_sex
col$race_agrees_W_White <- col$author_race=='W' & col$prior_race=='White'
col$stent_agrees <- as.numeric(col$author_stent)==col$prior_stent
col$HF_code_meaning <- '2 aligns with ICM in these three old records; not a verified complete code dictionary'
write.csv(col,file.path(root,'tables','three_id_collision_metadata.csv'),row.names=FALSE,na='NA')
geo <- read.csv('results/tables/GSE328800_metadata_only_sample_pending_20261015.csv')
allkeys <- union(s$source_key,geo$RNA_sample)
bridge <- data.frame(source_key=allkeys,in_RDS=allkeys %in% s$source_key,in_GEO_RNA=allkeys %in% geo$RNA_sample)
bridge$interpretation <- ifelse(bridge$in_RDS & bridge$in_GEO_RNA,'EXACT_SOURCE_KEY_MATCH','VERSION_OR_MODALITY_BRIDGE_UNRESOLVED')
write.csv(bridge,file.path(root,'tables','GEO_RNA_RDS_source_key_bridge.csv'),row.names=FALSE)
# Potential within-study aliases: diagnostic strings, never treated as patient IDs.
s$diagnostic_short_id <- sub('^.*?([TD][0-9]+)[LR]?$','\\1',s$source_key,perl=TRUE)
dupkeys <- unique(s$diagnostic_short_id[duplicated(s$diagnostic_short_id)])
aliases <- s[s$diagnostic_short_id %in% dupkeys,]
aliases$diagnosis <- 'POTENTIAL_ALIAS_OR_NAMESPACE_COLLISION_NOT_MERGED'
write.csv(aliases,file.path(root,'tables','within_study_identifier_review.csv'),row.names=FALSE,na='NA')
q <- data.frame(check=c('metadata_rows','unique_barcodes','source_sample_keys','clinical_fields_constant_within_sample','TNK_total','three_collisions_present','HF_dictionary','CD8_and_state_labels','independent_patient_bridge'),value=c(nrow(d),length(unique(d$barcode)),nrow(s),TRUE,sum(s$author_TNK_n),nrow(col),'NA','NA','NA'),status=c(rep('PASS',6),rep('UNRESOLVED',3)))
write.csv(q,file.path(root,'tables','quality_checks.csv'),row.names=FALSE)
print(hf);print(col[,c('GSE328800_sample','n_all','author_TNK_n','author_age','author_sex','author_race','author_HF')])
cat('TNK source samples >0:',sum(s$author_TNK_n>0),'range:',range(s$author_TNK_n),'\n')
cat('GEO/RDS key reconciliation\n'); print(table(bridge$in_RDS,bridge$in_GEO_RNA));print(bridge[!bridge$in_RDS | !bridge$in_GEO_RNA,])
cat('COMPLETE; no expression analysis; no clinical recoding; no cell annotation\n')
sink()
