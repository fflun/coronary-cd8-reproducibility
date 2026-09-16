if(!identical(Sys.getenv('HUMAN_BIOLOGY_REAL_RUN_AUTHORIZED'),'CONTROLLER_AUTHORIZED'))stop('REAL_ANALYSIS_NOT_AUTHORIZED; parse-only candidate during E2E-IR1')
# Frozen HUMAN-CD8-BIOLOGY-01 v1, with Controller-approved run02 paths.
# No staging, new matching, differential-expression testing, or identity changes.
Sys.setenv(OMP_NUM_THREADS=1, OPENBLAS_NUM_THREADS=1, MKL_NUM_THREADS=1)
suppressPackageStartupMessages({library(data.table);library(jsonlite);library(digest);library(SeuratObject)})
setDTthreads(1L)
root <- '__MACHINE_ROOT_TO_CONFIGURE__/coronary_Tcell/atlas'
input_run <- file.path(root,'results/HUMAN_CD8_BIOLOGY_01_v1/run02')
run <- Sys.getenv('HUMAN_BIOLOGY_AUTHORIZED_OUTPUT_ROOT',unset='')
source(file.path(root,'scripts/atlas/HUMAN_CD8_BIOLOGY_01_run05_ir1_core_v1.R'),encoding='UTF-8')
source(file.path(root,'scripts/atlas/HUMAN_CD8_BIOLOGY_01_run05_ir1_parallel_v2.R'),encoding='UTF-8')
inp <- file.path(input_run,'inputs'); tab <- file.path(run,'tables'); logs <- file.path(run,'logs')
QC <- list()
check <- function(value,label) {QC[[length(QC)+1L]] <<- data.table(check=label,passed=isTRUE(value));if(!isTRUE(value))stop(label)}
hash <- function(p) digest(file=p,algo='sha256',serialize=FALSE)
read <- function(n) fread(file.path(inp,'results/tables',n),na.strings=c('','NA'),encoding='UTF-8')
write <- function(x,n) {p<-file.path(tab,paste0(n,'.csv'));check(!file.exists(p),paste('no overwrite',n));fwrite(x,p,na='NA')}
say <- function(s) {cat(format(Sys.time(),tz='UTC',usetz=TRUE),s,'\n');flush.console()}
mean_na <- function(x) if(!length(x)||all(is.na(x))) NA_real_ else mean(x,na.rm=TRUE)
median_na <- function(x) if(!length(x)||all(is.na(x))) NA_real_ else median(x,na.rm=TRUE)
bool <- function(x) {y<-toupper(as.character(x));ifelse(y %in% c('TRUE','1'),TRUE,ifelse(y %in% c('FALSE','0'),FALSE,NA))}
isin <- function(x,v) ifelse(is.na(x),NA,x %in% v)
collapse <- function(x) paste(sort(unique(x[!is.na(x)])),collapse=';')

# PKEY-IR1: original columns and functional units are never mutated.
p_join <- function(cells,md,sample) {
  keys<-c('dataset','sample_id')
  require_ok<-function(x,label)if(!isTRUE(x))stop(paste('PKEY',label))
  validkeys<-function(x)all(vapply(x[,..keys],function(v)all(!is.na(v)&nzchar(as.character(v))),TRUE))
  require_ok(validkeys(sample)&&validkeys(cells)&&validkeys(md),'nonempty exact keys')
  require_ok(uniqueN(sample,by=keys)==nrow(sample),'registered keys unique')
  require_ok(nrow(md)==nrow(cells)&&identical(as.character(md$barcode),as.character(cells$barcode)),'metadata exact cell order')
  require_ok(identical(as.character(md$dataset),as.character(cells$dataset))&&identical(as.character(md$sample_id),as.character(cells$sample_id)),'metadata cell keys exact')
  registered<-sample[,..keys];registered[,registered_row:=.I]
  bridge<-merge(unique(cells[,.(dataset,sample_id,cell_sample_batch=sample_batch)]),registered,by=keys,all.x=TRUE,sort=FALSE)
  require_ok(!anyNA(bridge$registered_row),'all cell keys registered')
  require_ok(uniqueN(bridge,by=keys)==nrow(bridge),'one cell batch per sample key')
  indexed<-merge(md[,c(keys,'barcode','donor_id','donor_status','condition_analysis','biological_sample_id','working_unit_id'),with=FALSE],registered,by=keys,all.x=TRUE,sort=FALSE)
  require_ok(!anyNA(indexed$registered_row),'metadata registered')
  for(n in c('donor_id','donor_status','condition_analysis','biological_sample_id','working_unit_id')) {
    a<-as.character(indexed[[n]]);b<-as.character(sample[[n]][indexed$registered_row])
    require_ok(all((is.na(a)&is.na(b))|(!is.na(a)&!is.na(b)&a==b)),paste('semantic equality',n))
  }
  require_ok(!anyNA(cells$candidate_full127)&&!anyNA(cells$supporting473),'known membership')
  counts<-cells[,.(observed_cd8=.N,observed_candidate=sum(candidate_full127),supporting_n=sum(supporting473)),by=keys]
  result<-merge(copy(sample),counts,by=keys,all.x=TRUE,sort=FALSE)
  require_ok(nrow(result)==nrow(sample),'one-to-one count join')
  absent<-which(is.na(result$observed_cd8))
  require_ok(!anyNA(result$n_cd8)&&!anyNA(result$n_candidate127),'reviewed counts known')
  require_ok(all(result$n_cd8[absent]==0&result$n_candidate127[absent]==0),'unmatched registered keys are true reviewed zeros')
  for(n in c('observed_cd8','observed_candidate','supporting_n'))set(result,absent,n,0L)
  require_ok(all(result$n_cd8==result$observed_cd8)&all(result$n_candidate127==result$observed_candidate),'reviewed sample closure')
  bridge<-merge(sample[,.(dataset,sample_id,manifest_sample_batch=sample_batch)],bridge,by=keys,all.x=TRUE,sort=FALSE)
  bridge[,registered_row:=NULL]
  bridge<-merge(bridge,counts,by=keys,all.x=TRUE,sort=FALSE)
  bridge[,cell_key_present:=!is.na(observed_cd8)]
  list(sample=result,bridge=bridge)
}

main <- function() {
  check(nzchar(run)&&startsWith(run,paste0(root,'/results/HUMAN_CD8_BIOLOGY_01_v1/')),'future explicit output authorization required')
  check(!dir.exists(tab)&&!dir.exists(file.path(run,'figures')),'science directories absent')
  check(dir.exists(logs),'launcher logs exist')
  check(dir.create(tab),'exclusive tables create');check(dir.create(file.path(run,'figures')),'exclusive figures create')
  write_json(list(stage='M0_ENTERED',RDS_READ=FALSE,ANALYSIS_COMPLETE=FALSE),file.path(logs,'stage_M0.json'),auto_unbox=TRUE)
  say('M0 started. 4 workers x 1 internal thread; serial extraction and summaries; no input staging.')
  snapshots<-as.data.table(fromJSON(file.path(input_run,'local_pre.json')))
  snapshots[,resolved:=file.path(inp,gsub('\\','/',path,fixed=TRUE))]
  snapshots[,observed_sha256:=vapply(resolved,hash,'')]
  check(nrow(snapshots)==49L&&all(snapshots$sha256==snapshots$observed_sha256),'49 frozen snapshot integrity')
  check(hash(file.path(inp,'reports/tasks/HUMAN-CD8-BIOLOGY-01_executor_task_v1.md'))=='2a3b4e9d650c4824bd546b8f495157a786df25bdd9c5996d6519b654cc4f8962','scientific taskbook hash')
  write(snapshots,'input_pre')
  rds<-file.path(root,'objects/atlas_CD8_only_provisional_v1.rds');rds_pre<-hash(rds)
  check(file.info(rds)$size==212601105&&rds_pre=='52cf5371482f82c5d12d9af7dd782252395f3ef00e100611893b40808a134634','RDS raw file integrity')
  mem<-read('atlas_CD8_B1_function01_candidate_reference_membership.csv')
  fields<-c('barcode','dataset','unit_id','unit_level','cluster','entry','proposed_status','working_class','state_reviewed','candidate_full127','supporting473','cd8_keep','nFeature_RNA','nCount_RNA')
  cells<-unique(mem[,..fields]);check(nrow(cells)==16323L&&uniqueN(cells$barcode)==16323L,'unique B1 cell fields 16323')
  cells[,cluster:=as.character(cluster)]
  for(n in c('candidate_full127','supporting473','cd8_keep'))set(cells,j=n,value=bool(cells[[n]]))
  check(!anyNA(cells[,.(candidate_full127,supporting473,cd8_keep)]),'frozen core membership explicit')
  check(sum(cells$candidate_full127)==127L&&sum(cells$supporting473)==473L&&!any(cells$candidate_full127&cells$supporting473),'127/473 closure')
  check(setequal(cells$cluster,as.character(0:10)),'11 frozen clusters')
  primary<-unique(mem[population_role=='candidate_primary_126',barcode]);unmatched<-unique(mem[population_role=='candidate_full127_unmatched',barcode])
  pairs<-mem[population_role=='primary_reference'&reference_ratio=='primary_1to5']
  eligible<-unique(mem[population_role=='all_eligible_reference',barcode])
  check(length(primary)==126L&&identical(unmatched,'atlas_GSE314596_GTCATTTTCATTACTC-1_2'),'126 primary 1 specified unmatched')
  check(nrow(pairs)==630L&&uniqueN(pairs$barcode)==630L&&all(table(pairs$pairing_candidate_barcode)==5L)&&setequal(pairs$pairing_candidate_barcode,primary),'exact frozen 126x5 pairs')
  check(setequal(eligible,cells[cd8_keep&!candidate_full127&!supporting473,barcode]),'15723 eligible reference universe exact')
  cells[,stratum_id:=paste(dataset,unit_id,cluster,sep='||')]
  ci<-match(pairs$pairing_candidate_barcode,cells$barcode);ri<-match(pairs$barcode,cells$barcode)
  check(!anyNA(ci)&&!anyNA(ri)&&all(cells$stratum_id[ci]==cells$stratum_id[ri])&&uniqueN(cells[barcode %in% primary,stratum_id])==60L,'exact same dataset unit cluster 60 strata')
  md<-read('atlas_CD8_metadata_gate01_reviewed_v1_cell_metadata.csv');pt<-read('atlas_CD8_only_reviewed_partition_v1.csv');ts<-read('atlas_CD8_target01_cell_proposed_status.csv')
  for(x in list(md,pt,ts))check(nrow(x)==16323L&&uniqueN(x$barcode)==16323L&&setequal(x$barcode,cells$barcode),'metadata partition target key closure')
  md<-md[match(cells$barcode,barcode)];pt<-pt[match(cells$barcode,barcode)];ts<-ts[match(cells$barcode,barcode)]
  check(all(md$dataset==cells$dataset)&all(pt$dataset==cells$dataset)&all(as.character(pt$cd8_partition_reviewed_v1)==cells$cluster),'dataset cluster metadata closure')
  check(all(bool(md$in_candidate127)==cells$candidate_full127)&all(bool(md$in_supporting473)==cells$supporting473)&identical(as.character(ts$proposed_status),as.character(cells$proposed_status))&identical(as.character(ts$working_class),as.character(cells$working_class)),'reviewed membership and roles unchanged')
  for(n in c('sample_id','sample_batch','donor_id','donor_status','donor_evidence','condition_analysis','condition_raw','scrublet_score','scrublet_score_available','scrublet_high_gt_0_2'))set(cells,j=n,value=md[[n]])
  check(all(pt$sample_batch==cells$sample_batch)&all(pt$cd8_state_reviewed_v1==cells$state_reviewed),'reviewed state and sample closure')
  cells[,`:=`(primary=barcode %in% primary,eligible=barcode %in% eligible,
    N=proposed_status=='ordinary_naive_Tcm_compatible',M=proposed_status=='GZMK_transition_boundary',
    A=isin(working_class,c('activation_stress_confounded','activated_CD8_overlap'))|proposed_status=='activated_non_target_or_unresolved'|isin(state_reviewed,c('activation_like','HLAII_rich','immediate_early_activation','activation_stress_response','activation_metabolic_like')))]
  write(cells,'reference_role_prelock');write(pairs,'frozen_matching_trace')
  defs<-read('atlas_CD8_B1_function01_program_definitions.csv');S<-sort(unique(defs$marker));oldprograms<-sort(unique(defs$program))
  pg<-fromJSON(file.path(inp,'results/tables/HUMAN-CD8-BIOLOGY-01_program_freeze_v1.json'),simplifyVector=FALSE)
  check(length(oldprograms)==12L&&setequal(S,unlist(pg$definition_gene_union)),'definition S matches all12 markers')
  provenance<-list()
  for(name in c('08_cd8_state01.R','09_cd8_identity01.R','10_cd8_target01.R')) {
    code<-parse(file.path(inp,'scripts/atlas',name),encoding='UTF-8')
    expr<-Filter(function(e)is.call(e)&&as.character(e[[1]])=='<-'&&identical(e[[2]],as.name('programs')),as.list(code))
    check(length(expr)==1L,'one literal program definition')
    # Evaluate only the frozen literal list of string vectors, never source the script.
    rhs<-expr[[1]][[3]];check(is.call(rhs)&&identical(rhs[[1]],as.name('list')),'literal program list')
    declared<-eval(rhs,envir=baseenv());outside<-setdiff(unique(unlist(declared)),S)
    provenance[[name]]<-data.table(source=name,outside_S=collapse(outside),n_outside=length(outside),full_script_run=FALSE)
    check(length(outside)==0L,'no S-external definition program markers')
  }
  write(rbindlist(provenance),'definition_source_audit')
  axes<-setNames(lapply(pg$axes,function(a)unlist(a$primary_requested_genes)),vapply(pg$axes,function(a)a$name,''))
  originals<-setNames(lapply(pg$axes,function(a)unlist(a$original_genes)),names(axes))
  for(n in names(axes)[grepl('definition_depleted',names(axes))])check(setequal(axes[[n]],setdiff(originals[[n]],S)),paste('depletion',n))
  genes<-c('CCR7','SELL','KLF2','S1PR1','ITGA1','ITGAE','CXCR6')
  requested<-sort(unique(c(unlist(originals),genes)))
  dep<-rbindlist(lapply(names(axes),function(n)data.table(axis=n,gene=originals[[n]],in_definition_S=originals[[n]] %in% S,in_primary_set=originals[[n]] %in% axes[[n]],source=pg$resource_source)))
  write(dep,'program_source_and_definition_depletion')
  contrast_names<-c('B1_fixed_1to5','N','M','A')
  ledger<-rbindlist(lapply(contrast_names,function(con)rbindlist(lapply(c(names(axes),genes,oldprograms),function(n){
    gs<-if(n %in% names(axes))axes[[n]] else if(n %in% genes)n else defs[program==n,marker]
    shared<-intersect(gs,S)
    data.table(contrast=con,feature=n,evidence=if(length(shared))'DEFINITION_ASSOCIATED' else 'SAME_RNA_SUPPLEMENTARY',value_source=if(n %in% oldprograms)'REUSED_B1_RESULT' else 'NEW_FROZEN_RANK_DESCRIPTION',target_dependency=collapse(S),reference_dependency=collapse(S),shared_genes=collapse(shared),independent_evidence=FALSE)
  }))))
  write(ledger,'contrast_definition_dependency')
  write(data.table(item=c('matched','semantic_unit','semantic_cluster','proportion_donor','function_donor','rank'),rule=c('mean candidate minus mean frozen reference per stratum; median stratum effects per unit','mean candidate minus mean reference','median of available same-cluster mean differences; no adjacent cluster rescue','sum numerator/sum denominator','median available sample effects per verified donor and condition','(average rank within frozen cohort -0.5)/cohortN; fixed for all views')),'estimand_prelock')
  balance<-read('atlas_CD8_B1_function01_matching_balance.csv')
  failing<-unique(balance[reference_ratio=='primary_1to5'&scope=='stratum'&balance_pass==FALSE,stratum_id]);check(length(failing)==6L,'original six failed strata')
  write(data.table(stratum_id=failing),'balance_failure_prelock')
  sample<-read('atlas_CD8_metadata_gate01_reviewed_v1_sample_manifest.csv')
  pj<-p_join(cells,md,sample);sp<-pj$sample
  check(nrow(sp)==54L&&sum(sp$n_cd8)==16323L&&sum(sp$n_candidate127)==127L&&sum(sp$supporting_n)==473L&&sum(sp$n_cd8==0)==5L,'PKEY 54 sample and frozen totals pre-RDS')
  write(pj$bridge,'P_join_key_bridge')
  write(pj$bridge[,.(dataset,sample_id,cell_key_present)],'P_registered_cell_key_coverage')
  write(sp[,.(dataset,sample_id,n_cd8,observed_cd8,n_candidate127,observed_candidate,supporting_n)],'P_sample_count_closure')
  b0pre<-read('atlas_CD8_B0_distribution01_dataset_coverage.csv')
  cp<-sp[,.(n_CD8=sum(n_cd8),n_candidate127=sum(n_candidate127),n_supporting473=sum(supporting_n)),by=dataset]
  ix<-match(cp$dataset,b0pre$dataset)
  check(!anyNA(ix)&&all(cp$n_CD8==b0pre$n_CD8[ix])&&all(cp$n_candidate127==b0pre$n_candidate127[ix])&&all(cp$n_supporting473==b0pre$n_supporting473[ix]),'PKEY B0 cohort closure pre-RDS')
  for(n in c('reference_role_prelock','frozen_matching_trace','definition_source_audit','program_source_and_definition_depletion','contrast_definition_dependency','estimand_prelock','balance_failure_prelock'))check(hash(file.path(tab,paste0(n,'.csv')))==hash(file.path(input_run,'tables',paste0(n,'.csv'))),paste('run02 prelock unchanged',n))
  say('Role, pair, definition and estimand prelock complete. Reading authoritative RDS once.')
  atlas<-readRDS(rds);write_json(list(stage='RDS_READ',RDS_READ=TRUE,ANALYSIS_COMPLETE=FALSE),file.path(logs,'stage_RDS.json'),auto_unbox=TRUE);check(validObject(atlas),'valid Seurat object');check(ncol(atlas)==16323L&&setequal(colnames(atlas),cells$barcode)&&!anyDuplicated(colnames(atlas)),'RDS barcode closure')
  data<-GetAssayData(atlas,assay='RNA',layer='data');check(identical(dim(data),c(13777L,16323L)),'RNA data13777x16323')
  write(data.table(assay='RNA',layer='data',features=nrow(data),cells=ncol(data),RDS_reads=1L,RDS_saved=FALSE),'object_layer_barcode_closure')
  found<-intersect(requested,rownames(data));small<-as.matrix(data[found,cells$barcode,drop=FALSE]);rm(data,atlas);gc()
  check(all(is.finite(small))&&all(small>=0),'selected existing data finite nonnegative')
  coverage<-rbindlist(lapply(sort(unique(cells$dataset)),function(ds){ix<-which(cells$dataset==ds);rbindlist(lapply(requested,function(g){v<-if(g %in% found)small[g,ix] else NULL;data.table(dataset=ds,gene=g,measured=g %in% found,n_cells=length(ix),n_detected=if(is.null(v))NA_integer_ else sum(v>0),detection_fraction=if(is.null(v))NA_real_ else mean(v>0),constant=if(is.null(v))NA else length(unique(v))==1L)}))}))
  write(coverage,'feature_coverage')
  axiscoverage<-rbindlist(lapply(sort(unique(cells$dataset)),function(ds)rbindlist(lapply(seq_along(axes),function(i){a<-pg$axes[[i]];gs<-axes[[i]];avail<-intersect(gs,found);data.table(dataset=ds,axis=names(axes)[i],requested=length(gs),measured=length(avail),fraction=length(avail)/length(gs),original_n=length(originals[[i]]),original_measured=sum(originals[[i]] %in% found),n_S_excluded=sum(originals[[i]] %in% S),coverage_pass=length(avail)>=a$minimum_measured_genes&&length(avail)/length(gs)>=a$minimum_fraction_of_depleted_requested)}))))
  write(axiscoverage,'axis_coverage_prelock')
  prepaths<-list.files(tab,full.names=TRUE);write(data.table(path=prepaths,sha256=vapply(prepaths,hash,'')),'M0_prelock_manifest')
  say('Scientific M0 and coverage prelock passed; starting fixed limited numerical description.')
  # P: retain every registered sample, including absent CD8 denominators.
  # sp was joined and closed by PKEY preflight before the single RDS read.
  sp[,`:=`(candidate_CD8_proportion=ifelse(n_cd8>0,n_candidate127/n_cd8,NA_real_),candidate_positive=n_candidate127>0,donor_condition_estimable=FALSE)]
  sp[,unit_type:=ifelse(dataset=='GSE314596','working_unit',ifelse(dataset=='GSE184073','pool','library_with_donor_mapping'))]
  sp[,condition_display:=ifelse(condition_analysis=='UNKNOWN',NA_character_,condition_analysis)]
  write(sp,'candidate_proportion_by_sample')
  dp<-sp[!is.na(donor_id),.(candidate_n=sum(n_candidate127),CD8_n=sum(n_cd8),supporting_n=sum(supporting_n),sample_batches=collapse(sample_batch),n_libraries=.N,donor_evidence=collapse(donor_evidence)),by=.(dataset,donor_id,condition_analysis)]
  dp[,proportion:=ifelse(CD8_n>0,candidate_n/CD8_n,NA_real_)];write(dp,'candidate_proportion_by_donor_condition')
  cohort<-sp[,.(CD8_n=sum(n_cd8),candidate_n=sum(n_candidate127),supporting_n=sum(supporting_n),registered_samples=.N,CD8_positive_samples=sum(n_cd8>0),candidate_positive_samples=sum(n_candidate127>0)),by=dataset]
  b0<-read('atlas_CD8_B0_distribution01_dataset_coverage.csv');bc<-match(cohort$dataset,b0$dataset)
  check(all(cohort$CD8_n==b0$n_CD8[bc])&&all(cohort$candidate_n==b0$n_candidate127[bc])&&all(cohort$supporting_n==b0$n_supporting473[bc]),'B0 cohort closure')
  cohort[,`:=`(proportion=candidate_n/CD8_n,disease_inference=FALSE)];write(cohort,'cohort_coverage')
  elig<-read('atlas_CD8_metadata_gate01_reviewed_v1_analysis_eligibility.csv');elig[,this_task_disease_status:='NOT_ESTIMABLE_UNDER_FROZEN_METADATA'];write(elig,'disease_eligibility')
  # Historical tables reused verbatim in value, with explicit source ledger.
  reuse<-c('atlas_CD8_B0_distribution01_sample_coverage.csv','atlas_CD8_B0_distribution01_donor_pool_coverage.csv','atlas_CD8_B0_distribution01_technical_covariates.csv','atlas_CD8_B0_distribution01_scrublet_sensitivity.csv','atlas_CD8_B0_distribution01_concentration_metrics.csv','atlas_CD8_B1_function01_program_unit_effects.csv','atlas_CD8_B1_function01_program_effect_summary.csv','atlas_CD8_B1_function01_robustness_sensitivity.csv','atlas_CD8_B1_function01_pseudobulk_eligibility.csv','atlas_CD8_B1_function01_matching_balance.csv')
  for(n in reuse)write(read(n),paste0('reused_',sub('.csv$','',n)))
  write(data.table(source=reuse,operation='REUSED_NO_RECOMPUTATION',new_discovery=FALSE),'reuse_vs_new_analysis_ledger')
  # New ranks only use each cohort's complete frozen CD8 baseline.
  newnames<-c(names(axes),genes);newscore<-matrix(NA_real_,nrow(cells),length(newnames),dimnames=list(cells$barcode,newnames))
  ranked<-parallel_rank(small,cells$dataset,workers=4L)
  for(ds in sort(unique(cells$dataset))) {
    ix<-which(cells$dataset==ds);ranks<-ranked[[ds]]
    for(n in names(axes))if(axiscoverage[dataset==ds&axis==n,coverage_pass])newscore[ix,n]<-colMeans(ranks[intersect(axes[[n]],found),,drop=FALSE])
    for(g in intersect(genes,found))newscore[ix,g]<-ranks[g,]
  }
  rm(ranked);gc()
  write(cbind(cells[,.(barcode,dataset,unit_id,primary,candidate_full127,supporting473)],as.data.table(newscore)),'new_axis_cell_scores')
  old<-read('atlas_CD8_state01_cell_program_scores.csv');check(setequal(old$barcode,cells$barcode),'old score keys')
  old<-old[match(cells$barcode,barcode)];oldmat<-as.matrix(old[,paste0('score_',oldprograms),with=FALSE]);colnames(oldmat)<-oldprograms
  values<-cbind(newscore,oldmat,depth_nCount=cells$nCount_RNA,depth_nFeature=cells$nFeature_RNA)
  newfeatures<-c(newnames,'depth_nCount','depth_nFeature');allfeatures<-colnames(values)
  units<-unique(cells[,.(dataset,unit_id,unit_level)])
  applicability<-make_applicability(cells,failing);write(applicability,'sensitivity_applicability_prelock')
  information<-rbindlist(lapply(unique(cells$dataset),function(ds)rbindlist(lapply(allfeatures,function(f){v<-values[cells$dataset==ds,f];data.table(dataset=ds,feature=f,feature_all_missing=all(is.na(v)),feature_constant=!all(is.na(v))&&uniqueN(v[!is.na(v)])==1L,feature_measured_cells=sum(!is.na(v)),feature_kind=if(grepl('^depth_',f))'technical' else if(f %in% names(axes))'new_axis' else if(f %in% genes)'gene' else 'reused_axis')}))))
  write(information,'feature_information')
  effect_rows<-function(target_idx,ref_idx,features,base)effect_table(values,target_idx,ref_idx,features,base)
  failview<-cells$stratum_id %in% failing
  views<-list(primary=rep(TRUE,nrow(cells)),exclude_6_balance_strata=!failview,
    GSE314596_scrublet_le_0_2=cells$dataset=='GSE314596'&!is.na(cells$scrublet_score)&cells$scrublet_score<=.2,
    exclude_sample20=!(cells$dataset=='GSE314596'&cells$unit_id=='sample20'),exclude_sample22=!(cells$dataset=='GSE314596'&cells$unit_id=='sample22'))
  strata<-unique(cells[primary==TRUE,.(dataset,unit_id,unit_level,cluster,stratum_id)])
  matched<-rbindlist(lapply(names(views),function(view)rbindlist(trace_apply(seq_len(nrow(strata)),function(i){s<-strata[i];ti<-which(cells$primary&cells$stratum_id==s$stratum_id&views[[view]]);rr<-which(cells$barcode %in% pairs$barcode&cells$stratum_id==s$stratum_id&views[[view]]);effect_rows(ti,rr,newfeatures,cbind(s,data.table(view=view,contrast='B1_fixed_1to5')))},stage=paste0('F0_',view),keys=strata$stratum_id))))
  write(apply_scope(matched,applicability),'stratum_function_effects')
  matched_unit<-matched[,paired_summary(.SD,'stratum_id'),by=.(view,contrast,dataset,unit_id,unit_level,feature)]
  matched_unit<-apply_scope(matched_unit,applicability)
  matched_unit[,estimand:='median_of_stratum_mean_differences'];write(matched_unit,'unit_function_effects')
  unit_jobs<-trace_apply(seq_len(nrow(units)),function(i) {
    availability<-list();overlap<-list();semantic<-list();kk<-0L
    u<-units[i];inunit<-cells$dataset==u$dataset&cells$unit_id==u$unit_id
    for(a in c('N','M','A'))for(b in c('N','M','A'))if(a<b)overlap[[length(overlap)+1L]]<-data.table(u,views=paste(a,b,sep='&'),n_overlap=sum(inunit&cells$eligible&cells[[a]]&cells[[b]],na.rm=TRUE),n_unknown=sum(inunit&cells$eligible&is.na(cells[[a]]&cells[[b]])))
    for(con in c('N','M','A'))for(cl in c('ALL',as.character(0:10))) {
      ix<-inunit&(cl=='ALL'|cells$cluster==cl);ti<-which(ix&cells$primary);rr<-which(ix&cells$eligible&!is.na(cells[[con]])&cells[[con]])
      base<-data.table(u,contrast=con,cluster=cl,view='primary')
      kk<-kk+1L;availability[[kk]]<-data.table(base,n_candidate=length(ti),n_reference=length(rr),candidate_clusters=collapse(cells$cluster[ti]),reference_clusters=collapse(cells$cluster[rr]),target_cluster_counts=toJSON(as.list(table(cells$cluster[ti])),auto_unbox=TRUE),reference_cluster_counts=toJSON(as.list(table(cells$cluster[rr])),auto_unbox=TRUE))
      semantic[[kk]]<-effect_rows(ti,rr,allfeatures,base)
    }
    list(availability=rbindlist(availability),overlap=rbindlist(overlap),semantic=rbindlist(semantic))
  },stage='F1_primary_same_cluster',keys=paste(units$dataset,units$unit_id,sep='::'))
  av<-rbindlist(lapply(unit_jobs,`[[`,'availability'));sem<-rbindlist(lapply(unit_jobs,`[[`,'semantic'));write(av,'reference_overlap_availability');write(rbindlist(lapply(unit_jobs,`[[`,'overlap')),'reference_view_intersections');write(sem,'semantic_comparator_effects')
  within<-sem[cluster!='ALL',paired_summary(.SD,'cluster'),by=.(dataset,unit_id,unit_level,contrast,feature)]
  within[,`:=`(view='same_cluster',estimand='equal_cluster_median_not_unstratified_mean')];within<-apply_scope(within,applicability);write(within,'same_cluster_sensitivity')
  semunit<-copy(sem[cluster=='ALL']);semunit[,cluster:=NULL]
  semunit[,estimand:='unit_mean_difference']
  allunit<-rbindlist(list(matched_unit,semunit,within),fill=TRUE)
  # Fixed additional views for new semantic axes, without re-ranking or re-selection.
  extra_jobs<-CJ(view=setdiff(names(views),c('primary','exclude_6_balance_strata')),i=seq_len(nrow(units)),con=c('N','M','A'),sorted=FALSE)
  extra<-trace_apply(seq_len(nrow(extra_jobs)),function(j){
    view<-extra_jobs$view[j];i<-extra_jobs$i[j];con<-extra_jobs$con[j]
    u<-units[i];ix<-cells$dataset==u$dataset&cells$unit_id==u$unit_id&views[[view]]
    ti<-which(ix&cells$primary);rr<-which(ix&cells$eligible&!is.na(cells[[con]])&cells[[con]])
    effect_rows(ti,rr,newfeatures,data.table(u,contrast=con,view=view))
  },stage='F1_fixed_sensitivity',keys=paste(extra_jobs$view,extra_jobs$i,extra_jobs$con,sep='::'))
  extra<-rbindlist(extra);extra[,estimand:='unit_mean_difference_fixed_rank'];allunit<-rbindlist(list(allunit,extra),fill=TRUE)
  allunit<-apply_scope(allunit,applicability)
  write(allunit,'all_unit_effects')
  summarize<-direction_summary
  summary<-allunit[,summarize(.SD),by=.(view,contrast,dataset,feature)]
  write(summary,'cohort_direction_summary')
  lou<-allunit[view=='primary'&feature %in% newfeatures&!is.na(effect),{
    rbindlist(lapply(unit_id,function(drop_unit){z<-.SD[unit_id!=drop_unit];data.table(excluded_unit=drop_unit,n_remaining=nrow(z),median_effect=median_na(z$effect))}))
  },by=.(contrast,dataset,feature)]
  write(lou,'leave_one_unit_out')
  write(summary[view!='primary'],'fixed_robustness')
  donor_map<-unique(cells[,.(dataset,unit_id,donor_id,donor_status,condition_analysis)])
  check(all(donor_map[,max(.N),by=.(dataset,unit_id)]$V1==1L),'one donor/condition metadata row per analysis unit')
  donorfx<-merge(allunit,donor_map,by=c('dataset','unit_id'),all.x=TRUE,allow.cartesian=FALSE)
  donorfx<-donorfx[!is.na(donor_id),.(effect=median_na(effect),samples_all=collapse(unit_id),samples_evaluable=collapse(unit_id[!is.na(effect)]),samples_missing=collapse(unit_id[is.na(effect)]),n_evaluable_samples=sum(!is.na(effect))),by=.(view,contrast,feature,dataset,donor_id,condition_analysis)]
  write(donorfx,'donor_condition_function_description')
  claims<-make_claims(summary,lou,ledger,cells,information,newfeatures)
  write(claims,'claim_evidence_table')
  write(allunit[grepl('^depth_',feature)],'depth_and_concentration_context')
  check(all(is.na(sem[n_candidate==0|n_reference==0,effect])),'empty comparator NA')
  check(!any(pairs$barcode %in% cells[candidate_full127|supporting473,barcode]),'no target/support in primary references')
  check(sum(sp$n_candidate127)==127&&sum(sp$supporting_n)==473,'proportion totals')
  snapshots[,post_sha256:=vapply(resolved,hash,'')];check(all(snapshots$sha256==snapshots$post_sha256),'input pre/post integrity');write(snapshots,'input_pre_post')
  check(hash(rds)==rds_pre,'RDS pre/post unchanged');write(data.table(path=rds,pre_sha256=rds_pre,post_sha256=hash(rds),RDS_saved=FALSE),'RDS_pre_post')
  write(parallel_trace(),'actual_worker_trace');check(parallel_overlap(),'actual distinct worker nonempty job overlap');
  write(rbindlist(QC),'execution_QC');capture.output(sessionInfo(),file=file.path(logs,'sessionInfo.txt'))
  say('NUMERICAL ANALYSIS COMPLETE; evidence package is not complete until delivery QA/seal.')
  write_json(list(status='NUMERICAL_COMPLETE / EVIDENCE_PACKAGE_PENDING',evidence_package_complete=FALSE,scientific_M0='PASS_EXECUTOR_CHECK_ONLY',formal_controller_acceptance=FALSE,n_cells=16323,candidate=127,supporting=473,primary=126,reference=630,strata=60),file.path(logs,'completion.json'),pretty=TRUE,auto_unbox=TRUE)
}
if(!identical(Sys.getenv('HUMAN_BIOLOGY_REAL_RUN_AUTHORIZED'), 'CONTROLLER_AUTHORIZED'))stop('REAL_ANALYSIS_NOT_AUTHORIZED')
tryCatch(main(),error=function(e){
  cat('RETURN / INPUT OR IMPLEMENTATION CONFLICT:',conditionMessage(e),'\n',file=stderr())
  if(dir.exists(tab))fwrite(rbindlist(QC,fill=TRUE),file.path(tab,'failure_QC.csv'),na='NA')
  if(dir.exists(logs))write_json(list(status='RETURN / INPUT OR IMPLEMENTATION CONFLICT',error=conditionMessage(e),science_completed=FALSE),file.path(logs,'completion.json'),pretty=TRUE,auto_unbox=TRUE)
  quit(status=1L)
})
