# Phase A evidence only. No normalization, PCA, neighbors, clustering or state calls.
args<-commandArgs(trailingOnly=TRUE);root<-normalizePath(args[1]);out<-getwd()
Sys.setenv(OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,MKL_NUM_THREADS=1)
suppressPackageStartupMessages({library(Seurat);library(Matrix);library(jsonlite);library(digest)})
cfg<-fromJSON(file.path(root,'inputs.json'));stopifnot(fromJSON(file.path(root,'M0','receipt.json'))$status=='M0_ENVIRONMENT_AND_SOURCE_PASS')
checks<-list();check<-function(n,v){checks[[length(checks)+1]]<<-data.frame(check=n,pass=isTRUE(v));if(!isTRUE(v))stop(n)}
write_table<-function(x,name){p<-file.path(out,name);stopifnot(!file.exists(p));if(grepl('gz$',name)){con<-gzfile(p,'wt');write.csv(x,con,row.names=FALSE,na='NA');close(con)}else write.csv(x,p,row.names=FALSE,na='NA')}
cat('READ_ONLY_SOURCE_BEGIN',format(Sys.time(),tz='UTC'), '\n');flush.console()
source_pre<-digest(file=cfg$source$path,algo='sha256');check('source_pre_SHA256',source_pre==cfg$source$sha256)
s<-readRDS(cfg$source$path);check('valid_object',isTRUE(validObject(s)));md<-s@meta.data
up<-read.csv(file.path(cfg$parent,'coarse','barcode_coarse_annotation.csv'),check.names=FALSE,stringsAsFactors=FALSE)
check('source_52728',ncol(s)==52728L);check('ordered_metadata_key',identical(rownames(md),colnames(s)) && identical(up$cell_key,colnames(s)))
check('metadata_P_and_U_closure',identical(up$provisional_CD8,md$provisional_CD8) && identical(up$singlet_eligible,md$singlet_eligible))
as_bool<-function(x){if(is.logical(x))return(x);v<-toupper(as.character(x));stopifnot(all(is.na(v)|v %in% c('TRUE','FALSE')));ifelse(is.na(v),NA,v=='TRUE')}
for(n in c('mt_gt20_flag','log_depth_3mad_flag','log_feature_3mad_flag'))md[[n]]<-as_bool(md[[n]])
check('keys_unique',!anyDuplicated(md$cell_key));check('12_sources',length(unique(md$gsm))==12L)
check('frozen_P_4179',sum(md$provisional_CD8)==4179L);check('frozen_U_52201',sum(md$singlet_eligible)==52201L);check('frozen_T_14367',sum(md$provisional_T)==14367L)
check('frozen_P_flags',sum(md$provisional_CD8 & md$gamma_delta_low_signal)==1108 && sum(md$provisional_CD8 & md$NK_associated_flag)==129 && sum(md$provisional_CD8 & !md$T_enriched_cluster)==35 && sum(md$provisional_CD8 & md$t_genes_detected==1)==88)
counts<-LayerData(object=s,assay='RNA',layer='counts');data<-LayerData(object=s,assay='RNA',layer='data')
check('counts_finite_nonnegative_integer',all(is.finite(counts@x)) && all(counts@x>=0) && all(counts@x==floor(counts@x)))
check('assay_cell_order',identical(colnames(counts),md$cell_key) && identical(colnames(data),md$cell_key))
check('counts_depth_closure',max(abs(Matrix::colSums(counts)-md$nCount))==0)
groups<-list(T=c('CD3D','CD3E','CD3G','TRAC','TRBC1','TRBC2'),CD8_CD4=c('CD8A','CD8B','CD4'),gamma_core=c('TRDC','TRGC1','TRGC2'),gamma_additional=c('TRDV1','TRDV2','TRDV3','TRGV9'),NK=c('KLRD1','KLRC1','KLRF1','FCGR3A','XCL1','XCL2','NCAM1','FCER1G','TYROBP'),cytotoxic=c('NKG7','GNLY','PRF1','GZMB','GZMH'),myeloid=c('LST1','LYZ','S100A8','S100A9','CSF1R'),B=c('MS4A1','CD79A','CD79B','CD74'),stromal=c('COL1A1','COL1A2','DCN','LUM'),endothelial=c('VWF','PECAM1','EMCN','KDR'),innate_regulatory=c('SLC4A10','KLRB1','TRAV1-2','FOXP3','IL2RA'))
genes<-unique(unlist(groups));samples<-sort(unique(md$gsm));maps<-lapply(samples,function(g)read.csv(file.path(cfg$parent,'qc',g,'feature_mapping.csv'),stringsAsFactors=FALSE))
resolution<-do.call(rbind,lapply(seq_along(samples),function(i) do.call(rbind,lapply(genes,function(g){f<-maps[[i]];rows<-which(f$submitted_symbol==g);ids<-f$feature_id[rows];eligible<-ids[ids %in% rownames(counts)];status<-if(length(rows)==0)'NOT_MEASURED' else if(length(rows)>1)'AMBIGUOUS_FEATURE' else if(length(eligible)!=1)'FEATURE_NOT_IN_OBJECT' else 'EXACT_UNIQUE';data.frame(gsm=samples[i],gene=g,feature_id=if(length(eligible)==1)eligible else NA_character_,submitted_symbol=if(length(rows)==1)f$submitted_symbol[rows] else NA_character_,n_exact_rows=length(rows),status=status)}))))
write_table(resolution,'marker_feature_resolution.csv')
c<-matrix(NA_real_,nrow=nrow(md),ncol=length(genes),dimnames=list(md$cell_key,genes));z<-c
for(i in seq_along(samples)){at<-which(md$gsm==samples[i]);r<-resolution[resolution$gsm==samples[i] & resolution$status=='EXACT_UNIQUE',];ix<-match(r$feature_id,rownames(counts));c[at,r$gene]<-t(as.matrix(counts[ix,at,drop=FALSE]));z[at,r$gene]<-t(as.matrix(data[ix,at,drop=FALSE]))}
old_genes<-sub('^count_','',grep('^count_',names(md),value=TRUE))
check('prior_34_marker_values_identical',all(!is.na(c[,old_genes])) && max(abs(c[,old_genes]-as.matrix(md[,paste0('count_',old_genes)])))==0)
check('T_CD8_gamma_mandatory_features',all(resolution$status[resolution$gene %in% c(groups$T,groups$CD8_CD4,groups$gamma_core)]=='EXACT_UNIQUE'))
# Verify the existing normalized values we actually use, without recomputation/saving data.
expected<-log1p(sweep(c,1,md$nCount,'/')*10000)
check('existing_panel_data_from_counts',max(abs(z-expected),na.rm=TRUE)<1e-6);rm(expected)
nn_available<-'feas_nn' %in% names(s@graphs);nn_report<-list(available=nn_available,graph_name='feas_nn',recomputed=FALSE)
if(nn_available){g<-s@graphs[['feas_nn']];check('NN_graph_key_order',identical(rownames(g),md$cell_key)&&identical(colnames(g),md$cell_key));nn_report$binary_weights<-all(g@x==1);nn_report$n_edges<-length(g@x);trip<-as.data.frame(summary(as(g,'CsparseMatrix')));check('saved_NN_binary',nn_report$binary_weights);nn_split<-split(trip$j,trip$i);rm(trip,g)}else nn_split<-NULL
rm(s,counts,data,up,maps);gc()
n_detected<-function(gs)rowSums(c[,gs,drop=FALSE]>0,na.rm=TRUE)
md$review_origin<-ifelse(md$provisional_CD8,'P_PROVISIONAL_CD8',ifelse(md$singlet_eligible & md$t_genes_detected>=1 & (c[,'CD8A']>0 | c[,'CD8B']>0),'O_OUTSIDE_INITIAL_ENTRY','CONTEXT_ONLY'))
review<-which(md$review_origin!='CONTEXT_ONLY');P<-which(md$provisional_CD8);U<-which(md$singlet_eligible)
check('O_scope_exact',all(md$singlet_eligible[review]) && all(md$provisional_CD8[review] | (!md$provisional_CD8[review] & md$t_genes_detected[review]>=1 & (c[review,'CD8A']>0 | c[review,'CD8B']>0))))
md$single_gamma_gene_detected<-md$gamma_delta_low_signal
md$n_gamma_core_detected<-n_detected(groups$gamma_core);md$n_gamma_extra_detected<-n_detected(groups$gamma_additional)
md$n_gamma_extra_measured<-rowSums(!is.na(c[,groups$gamma_additional,drop=FALSE]))
md$n_NK_panel_detected<-n_detected(groups$NK);md$n_cytotoxic_panel_detected<-n_detected(groups$cytotoxic)
md$n_alpha_beta_constant_detected<-n_detected(c('TRAC','TRBC1','TRBC2'))
md$n_innate_panel_detected<-n_detected(c('SLC4A10','KLRB1','TRAV1-2'))
md$n_regulatory_panel_detected<-n_detected(c('FOXP3','IL2RA'))
md$gamma_core_max_UMI<-apply(c[,groups$gamma_core,drop=FALSE],1,max)
md$single_gamma_stratum<-ifelse(md$n_gamma_core_detected==0,'NO_CORE_GAMMA_DETECTED',ifelse(md$n_gamma_core_detected==1 & md$gamma_core_max_UMI==1,'SINGLE_CORE_GENE_1_UMI',ifelse(md$n_gamma_core_detected==1,'SINGLE_CORE_GENE_GE2_UMI','MULTIPLE_CORE_GENES')))
md$context_role<-ifelse(md$coarse_identity=='NK_like_no_T_evidence','nonT_NK_myeloid_boundary_context',md$coarse_identity)
md$source_unit_semantics<-'GSM_SOURCE_SAMPLE_NOT_LINKED_CLINICAL_PATIENT';md$clinical_patient_id<-'NA_NOT_LINKED'
nb<-data.frame(cell_key=md$cell_key[review],nn_n_after_filter=NA_integer_,nn_same_source_n=NA_integer_,nn_T_evidence_fraction=NA_real_,nn_P_fraction=NA_real_,nn_gamma_boundary_fraction=NA_real_,nn_crosslineage_fraction=NA_real_,nn_same_source_P_fraction=NA_real_,nn_filter='REMOVE_SELF_AND_NON_SINGLET',nn_status=if(nn_available)'EVALUATED_SAVED_NN_CONTEXT_ONLY' else 'NOT_EVALUATED_NO_SAVED_NN')
if(nn_available)for(a in seq_along(review)){i<-review[a];j<-nn_split[[as.character(i)]];j<-j[j!=i & md$singlet_eligible[j]];same<-j[md$gsm[j]==md$gsm[i]];nb$nn_n_after_filter[a]<-length(j);nb$nn_same_source_n[a]<-length(same);if(length(j)){nb$nn_T_evidence_fraction[a]<-mean(md$T_evidence[j]);nb$nn_P_fraction[a]<-mean(md$provisional_CD8[j]);nb$nn_gamma_boundary_fraction[a]<-mean(md$gamma_delta_boundary[j]);nb$nn_crosslineage_fraction[a]<-mean(md$cross_lineage_flag[j])};if(length(same))nb$nn_same_source_P_fraction[a]<-mean(md$provisional_CD8[same])}
rm(nn_split);gc()
ev<-md[review,,drop=FALSE];ev<-cbind(ev,setNames(as.data.frame(c[review,,drop=FALSE]),paste0('observed_count_',genes)),setNames(as.data.frame(z[review,,drop=FALSE]),paste0('existing_logdata_',genes)),nb[,-1,drop=FALSE])
# Recommendations are conservative evidence routing, not reviewed identities or changed membership.
# Co-detection below triggers REVIEW HOLD only; no lineage identity, contamination or doublet is asserted.
ev$additional_gamma_codetection_review<-(ev$n_gamma_extra_detected>=1 & ev$n_gamma_core_detected>=1) | ev$n_gamma_extra_detected>=2
ev$innate_codetection_review<-ev$n_innate_panel_detected>=2
ev$regulatory_codetection_review<-ev$n_regulatory_panel_detected>=2
ev$any_quality_flag<-ev$mt_gt20_flag | ev$log_depth_3mad_flag | ev$log_feature_3mad_flag
ev$any_entry_boundary_flag<-ev$single_gamma_gene_detected | ev$NK_associated_flag | !ev$T_enriched_cluster | ev$t_genes_detected==1 | ev$any_quality_flag
ev$proposed_entry_action<-'HOLD_LINEAGE_OR_QUALITY';ev$proposed_recovery<-FALSE
ev$reason_code<-'O_ORIGINAL_BOUNDARY_NOT_RESOLVED';ev$competing_explanation<-'Original lineage/co-receptor/quality ambiguity not overturned by this evidence package'
p<-ev$review_origin=='P_PROVISIONAL_CD8';ev$proposed_entry_action[p]<-'KEEP';ev$reason_code[p]<-'P_MULTIGENE_CD8_SUPPORT_NO_NEW_CONFLICT';ev$competing_explanation[p]<-'RNA-compatible CD8; paired alpha-beta receptor not established'
flag<-p & ev$any_entry_boundary_flag;ev$proposed_entry_action[flag]<-'KEEP_WITH_BOUNDARY_FLAG';ev$reason_code[flag]<-'P_ORIGINAL_BOUNDARY_RETAINED_NOT_SINGLE_MARKER_EXCLUDED';ev$competing_explanation[flag]<-'Conventional CD8-compatible with residual gamma/NK/depth/coarse-context uncertainty'
newreview<-p & (ev$additional_gamma_codetection_review | ev$innate_codetection_review | ev$regulatory_codetection_review)
ev$proposed_entry_action[newreview]<-'HOLD_LINEAGE_OR_QUALITY';ev$reason_code[newreview]<-'P_ADDITIONAL_RECEPTOR_OR_INNATE_REGULATORY_CODTECTION_REVIEW';ev$competing_explanation[newreview]<-'Additional co-detected markers warrant Controller review; not a gamma-delta/MAIT/Treg diagnosis'
ev$final_entry_frozen<-FALSE;ev$evidence_columns<-'T/CD8 raw and existing logdata; gamma core/extra; NK/myeloid/B/stromal/endothelial; quality; same-source saved NN context';ev$proposal_not_final_annotation<-TRUE
write_table(ev,'entry_cell_evidence.csv.gz')
write_table(ev[ev$review_origin=='O_OUTSIDE_INITIAL_ENTRY' | !ev$T_enriched_cluster,,drop=FALSE],'outside_cluster_and_recovery_review.csv')
write_table(ev[ev$review_origin=='P_PROVISIONAL_CD8' & !ev$T_enriched_cluster,,drop=FALSE],'P_35_outside_cluster_evidence.csv')
write_table(nb,'saved_neighbor_context.csv')
writeLines(md$cell_key[P],file.path(out,'P_4179_ordered_cell_keys.txt'));writeLines(sort(md$cell_key[P],method='radix'),file.path(out,'P_4179_sorted_cell_keys.txt'))
writeLines(md$cell_key[md$review_origin=='O_OUTSIDE_INITIAL_ENTRY'],file.path(out,'O_ordered_cell_keys.txt'))
membership<-md[,c('cell_key','gsm','provisional_CD8','singlet_eligible','review_origin','context_role')];write_table(membership,'universe_membership.csv.gz')
flags<-c('single_gamma_gene_detected','NK_associated_flag','T_enriched_cluster','any_quality_flag','additional_gamma_codetection_review','innate_codetection_review','regulatory_codetection_review')
flagmat<-ev[p,flags,drop=FALSE];flagmat$T_enriched_cluster<-!flagmat$T_enriched_cluster;names(flagmat)[names(flagmat)=='T_enriched_cluster']<-'outside_T_enriched_cluster';flagmat$one_T_marker<-ev$t_genes_detected[p]==1
combination<-apply(flagmat,1,function(x){f<-names(flagmat)[as.logical(x)];if(length(f))paste(f,collapse=';') else 'NO_REVIEW_FLAG'})
write_table(as.data.frame(table(flag_combination=combination)), 'flag_overlap.csv')
write_table(as.data.frame(table(gsm=ev$gsm,origin=ev$review_origin,proposed_action=ev$proposed_entry_action)), 'entry_transition_by_sample.csv')
context_def<-list(P_all=md$provisional_CD8,P_single_gamma=md$provisional_CD8 & md$single_gamma_gene_detected,P_no_gamma_flag=md$provisional_CD8 & !md$single_gamma_gene_detected,P_NK_flag=md$provisional_CD8 & md$NK_associated_flag,P_outside_T_cluster=md$provisional_CD8 & !md$T_enriched_cluster,P_one_T_marker=md$provisional_CD8 & md$t_genes_detected==1,O_outside_entry=md$review_origin=='O_OUTSIDE_INITIAL_ENTRY',gamma_boundary_context=md$singlet_eligible & md$coarse_identity=='gamma_delta_T_boundary',crosslineage_context=md$singlet_eligible & md$coarse_identity=='T_cross_lineage_uncertain',CD4_CD8_dual_context=md$singlet_eligible & md$coarse_identity=='CD4_CD8_dual_uncertain',nonT_NK_myeloid_context=md$singlet_eligible & md$coarse_identity=='NK_like_no_T_evidence',other_T_context=md$singlet_eligible & md$coarse_identity=='other_T_CD8_unresolved')
cat('PARALLEL_SAMPLE_SUMMARIES workers=4 numerical_threads=1\n');flush.console()
summaries<-parallel::mclapply(samples,function(g){rows<-list();qrows<-list();ii<-which(md$gsm==g)
 for(role in names(context_def)){at<-ii[context_def[[role]][ii]];n<-length(at);qrows[[length(qrows)+1]]<-data.frame(gsm=g,role=role,n=n,median_nFeature=if(n)median(md$nFeature[at]) else NA,median_nCount=if(n)median(md$nCount[at]) else NA,median_mt=if(n)median(md$percent_mt[at]) else NA,median_scrublet=if(n)median(md$scrublet_score[at]) else NA)
 for(gene in genes){v<-c[at,gene];l<-z[at,gene];measured<-sum(!is.na(v));rows[[length(rows)+1]]<-data.frame(gsm=g,role=role,gene=gene,n_cells=n,n_measured=measured,n_detected=sum(v>0,na.rm=TRUE),pct_detected=if(measured)100*mean(v[!is.na(v)]>0) else NA,mean_count=if(measured)mean(v,na.rm=TRUE) else NA,mean_existing_logdata=if(measured)mean(l,na.rm=TRUE) else NA,status=if(n==0)'NO_CELLS' else if(measured==0)'NOT_MEASURED' else 'EVALUATED')}
 };list(markers=do.call(rbind,rows),quality=do.call(rbind,qrows),pid=Sys.getpid(),peak_memory=readLines('/proc/self/status')[grep('VmHWM',readLines('/proc/self/status'))])},mc.cores=4L,mc.preschedule=TRUE,mc.set.seed=FALSE)
check('parallel_12_sample_outputs',length(summaries)==12 && all(vapply(summaries,function(x)is.list(x)&&is.data.frame(x$markers),logical(1))))
write_table(do.call(rbind,lapply(summaries,'[[','markers')),'boundary_marker_by_sample.csv');write_table(do.call(rbind,lapply(summaries,'[[','quality')),'boundary_quality_by_sample.csv')
check('P_and_O_disjoint',length(intersect(ev$cell_key[p],ev$cell_key[!p]))==0)
check('entry_proposals_unique_and_complete',nrow(ev)==length(review) && !anyDuplicated(ev$cell_key) && sum(p)==4179)
check('no_predicted_doublet_in_review',all(ev$singlet_eligible & !ev$doublet_prediction))
check('35_outside_P_preserved',sum(p & !ev$T_enriched_cluster)==35)
check('no_automatic_O_recovery',!any(ev$proposed_recovery))
check('old_gamma_flag_preserved',identical(ev$gamma_delta_low_signal,ev$single_gamma_gene_detected))
check('single_gamma_not_automatic_exclusion',!any(ev$proposed_entry_action=='EXCLUDE_FROM_MAIN_CD8'))
check('no_final_membership_written',!any(ev$final_entry_frozen))
source_post<-digest(file=cfg$source$path,algo='sha256');check('source_post_unchanged',source_pre==source_post)
write_table(do.call(rbind,checks),'qc_checks.csv');writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
write_json(list(status='PHASE_A_EVIDENCE_EXTRACTION_AND_PROPOSALS_COMPLETE',source_sha256_pre=source_pre,source_sha256_post=source_post,real_RDS_reads=1,source_n_cells=nrow(md),singlets=length(U),P=length(P),O=sum(!p),review_cells=nrow(ev),markers=length(genes),sample_workers=4,worker_receipts=lapply(summaries,function(x)x[c('pid','peak_memory')]),neighbor=nn_report,proposed_P=as.list(table(ev$proposed_entry_action[p])),proposed_O=as.list(table(ev$proposed_entry_action[!p])),proposed_recovery=0,entry_not_frozen=TRUE,phase_b_started=FALSE,no_renormalization=TRUE,no_clustering=TRUE),file.path(out,'receipt.json'),auto_unbox=TRUE,pretty=TRUE,na='null')
cat('PHASE_A_COMPLETE; recommendations await Controller; PHASE_B_NOT_STARTED\n')
