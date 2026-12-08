#!/usr/bin/env Rscript
options(stringsAsFactors=FALSE, width=180)
if ('--parse-only' %in% commandArgs(TRUE)) {invisible(parse(file=commandArgs(FALSE)[grepl('^--file=',commandArgs(FALSE))] |> sub('^--file=','',x=_))); cat('PARSE_OK\n');quit(status=0)}
suppressPackageStartupMessages({library(Seurat);library(Matrix);library(harmony);library(ggplot2)})
B <- '/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1'
O <- file.path(B,'results/A1_TR1_IR2_v2_run01')
A <- file.path(B,'staging/IR2_v2_authority')
P <- file.path(B,'results/A1_TR1_IR1_v4')
TBL <- file.path(O,'tables'); FIG_DIR <- file.path(O,'figures')
rd <- function(p) read.csv(p,check.names=FALSE)
wt <- function(x,n) write.csv(x,file.path(TBL,paste0(n,'.csv')),row.names=FALSE,na='')
hash <- function(p) sub(' .*','',system2('sha256sum',shQuote(p),stdout=TRUE))
log <- function(...) {s<-paste(format(Sys.time(),'%FT%T%z'),paste(...,collapse=' '));cat(s,'\n');cat(s,'\n',file=file.path(O,'logs/active.log'),append=TRUE)}
save_plot <- function(p,n,width=11,height=7,dpi=180) ggsave(file.path(FIG_DIR,n),p,width=width,height=height,dpi=dpi,bg='white',limitsize=FALSE)
terminal <- 'EXECUTOR RETURN / IMPLEMENTATION OR INPUT CONFLICT'
error <- ''
stopifnot(file.exists(file.path(O,'logs/preflight_sealed.log')), !file.exists(file.path(O,'logs/active.log')))
tryCatch({
log('IR2 v2 start; fixed rules; no tuning')
inputs <- rd(file.path(TBL,'input_manifest.csv'))
stopifnot(all(inputs$status=='PASS'),hash(file.path(A,'MOUSE-AORTA-META-ATLAS-01-A1-TR1-IR2_executor_task_v2.md'))=='05c39159c74797d55810e544e13213d6ff052830a19ad5248a177ce21a97a1ce')
# Freeze semantic changes before membership recomputation or object reads.
rules <- data.frame(rule_id=c('T_KEEP','T_HOLD','CONTEXT','AUTHOR_CD8','CD8_KEEP','CD8_HOLD','NO_EFFECT_FLAGS','MISSING','TARGETED','HELDOUT','LAYERS'),
 specification=c('strong T AND reliable context AND NOT coherent B/myeloid/stromal; CD4/Treg/gdT/coherent NK alone do not block broad T',
 'T evidence with nonT conflict or insufficient reliable context stays HOLD; other insufficient evidence retains DROP',
 'parent reviewed cluster OR genuine native cluster OR unambiguous author combined with strong RNA; whole sample background insufficient; no new context thresholds',
 'exact CD8 Naive/CD8 Tcm/CD8 Tem only; NKT/CD8 Tcm stored as ambiguous compound label',
 'T KEEP AND >=1 CD8 marker AND reliable CD8 context AND no CD4/Treg/gdT/coherent NK/B/myeloid/stromal conflict',
 'T HOLD or competing lineage or insufficient CD8 context; strong T >=3 markers with CD8 dropout and supported CD8 context stays HOLD',
 'shared cytotoxic only, ambient only, IFN, IEG, cycling flags never enter lineage decision',
 'missing native features remain NOT_EVALUABLE, not negative; no zero filling in lineage evidence',
 '70/9 sets fixed from IR1; evaluate existing RNA and parent/native cluster support; insufficient contextual support stays HOLD',
 'inherited centroid architecture; >=20 CD8 and >=20 nonCD8 T per cohort; sensitivity>=.60 and PPV>=.60 in >=4/5; no invalid centered correlation',
 'integration RNA shared genes retained as embedding layer; native_RNA dataset layers retain all source counts/data exactly'),
 source_section=c('v2 section3','v2 section3','v2 sections2-4','v2 section4A','v2 section3','v2 sections3-4','v2 sections3,6','v2 section3','v2 section4','v2 section7','v2 section5'))
wt(rules,'rules_freeze');wt(rules,'rule_implementation_trace')
params<-data.frame(parameter=c('seed','T_HVG','T_PCs','T_dims','CD8_HVG','CD8_PCs','CD8_dims','resolution','Harmony_max_iter','Normalize_scale','FindVariableFeatures','RunPCA_seed','FindClusters_seed','RunUMAP_seed','context_min_n','context_T_fraction','context_T_mean','context_CD8_fraction','context_CD8_mean'),value=c(20260903,2000,30,20,1500,20,15,.5,20,10000,'vst',42,0,42,10,.5,.1,.25,.05),source='IR1 frozen implementation; numeric values unchanged')
wt(params,'parameter_seed_freeze')
inherited<-rd(file.path(P,'tables/IR1_rule_freeze.csv'));wt(inherited,'inherited_numeric_rules')
lockpaths<-file.path(TBL,paste0(c('rules_freeze','parameter_seed_freeze','cell_universe_freeze','unit_registry_freeze','targeted_70_keys','targeted_9_keys'),'.csv'))
wt(data.frame(path=lockpaths,sha256=vapply(lockpaths,hash,''),written_before_recompute=TRUE),'precomputation_lock')
log('Rules, parameters, universe, targeted sets locked before recomputation')
d<-rd(file.path(P,'tables/cell_lineage_evidence_and_reviewed_decisions_ir1.csv'))
reg<-rd(file.path(TBL,'unit_registry_freeze.csv'))
s70<-rd(file.path(TBL,'targeted_70_keys.csv'))$cell_key;s9<-rd(file.path(TBL,'targeted_9_keys.csv'))$cell_key
ctx<-rd(file.path(P,'tables/native_context_cluster_level_evidence.csv'))
ann<-ifelse(is.na(d$author_annotation_ir1),'',d$author_annotation_ir1)
d$ambiguous_author_compound_ir2<-ann=='NKT/CD8 Tcm'
d$unambiguous_author_CD8_ir2<-ann %in% c('CD8 Naive','CD8 Tcm','CD8 Tem')
d$unambiguous_author_T_ir2<-ann %in% c('CD4 Naive','CD4 Tcm','CD4 Tem','CD8 Naive','CD8 Tcm','CD8 Tem','cTreg','eTreg','gdT')
ci<-match(d$native_context_ir1,ctx$native_context_ir1)
# A native cluster is explicitly marked by the source key, never by a whole unit.
native_cluster<-grepl('::cluster::',d$native_context_ir1,fixed=TRUE)
nativeT<-native_cluster & ctx$context_t_marker_support_ir1[ci]
native8<-native_cluster & ctx$context_cd8_marker_support_ir1[ci]
nativeT[is.na(nativeT)]<-FALSE;native8[is.na(native8)]<-FALSE
d$T_context_source_ir2<-ifelse(d$parent_cluster_T_support_ir1,'parent_cluster',ifelse(nativeT,'reviewed_cluster',ifelse(d$unambiguous_author_T_ir2,'unambiguous_author',ifelse(d$context_t_support_ir1,'sample_background','unresolved'))))
d$CD8_context_source_ir2<-ifelse(d$parent_cluster_CD8_support_ir1,'parent_cluster',ifelse(native8,'reviewed_cluster',ifelse(d$unambiguous_author_CD8_ir2,'unambiguous_author',ifelse(d$context_cd8_support_ir1,'sample_background','unresolved'))))
d$reliable_T_context_ir2<-d$T_context_source_ir2 %in% c('parent_cluster','reviewed_cluster','unambiguous_author')
d$reliable_CD8_context_ir2<-d$CD8_context_source_ir2 %in% c('parent_cluster','reviewed_cluster','unambiguous_author')
decide<-function(z){
 nonT<-z$b_strong_ir1 | z$myeloid_coherent_cell_ir1 | z$stromal_strong_ir1
 strong<-z$strong_t_evidence_ir1
 t<-rep('DROP',nrow(z)); t[(strong|z$borderline_t_evidence_ir1)&(nonT|!z$reliable_T_context_ir2)]<-'HOLD'
 t[strong & z$reliable_T_context_ir2 & !nonT]<-'KEEP'
 competing<-z$cd4_flag_ir1|z$treg_strong_ir1|z$gdt_flag_ir1|z$nk_coherent_cell_ir1|nonT
 c8<-rep('DROP',nrow(z));c8[t=='HOLD']<-'HOLD'
 c8[t=='KEEP' & (competing|!z$reliable_CD8_context_ir2)]<-'HOLD'
 c8[t=='KEEP' & !competing & z$reliable_CD8_context_ir2 & z$cd8_detect_n>=1]<-'KEEP'
 c8[t=='KEEP' & !competing & z$reliable_CD8_context_ir2 & z$cd8_detect_n==0 & z$t_lineage_detect_n>=3]<-'HOLD'
 data.frame(T_status=t,CD8_status=c8)
}
ans<-decide(d);d$T_status<-ans$T_status;d$CD8_status<-ans$CD8_status
d$reason<-ifelse(d$b_strong_ir1,'coherent_B_conflict',ifelse(d$myeloid_coherent_cell_ir1,'coherent_myeloid_or_mixed',ifelse(d$stromal_strong_ir1,'coherent_stromal_conflict',ifelse(!d$strong_t_evidence_ir1,'insufficient_T_evidence',ifelse(!d$reliable_T_context_ir2,'insufficient_T_context','coherent_T_context')))))
d$CD8_reason<-ifelse(d$T_status!='KEEP',paste0('T_',d$T_status,':',d$reason),ifelse(d$nk_coherent_cell_ir1,'innate_boundary',ifelse(d$gdt_flag_ir1,'gdT_boundary',ifelse(d$treg_strong_ir1,'Treg_boundary',ifelse(d$cd4_flag_ir1,'CD4_boundary',ifelse(!d$reliable_CD8_context_ir2,'insufficient_CD8_cluster_context',ifelse(d$cd8_detect_n<1,'CD8_dropout_or_insufficient_evidence','coherent_T_CD8_cluster_evidence')))))))
d$working_lineage<-ifelse(d$T_status!='KEEP','unresolved_or_nonT','Other_T')
for (pair in list(c('cd4_flag_ir1','CD4_boundary'),c('treg_strong_ir1','Treg'),c('gdt_flag_ir1','gdT_boundary'),c('nk_coherent_cell_ir1','NK_like_T_boundary'))) d$working_lineage[d$T_status=='KEEP' & d[[pair[1]]]]<-pair[2]
d$working_lineage[d$CD8_status=='KEEP']<-'Conventional_CD8'
wt(d,'all_cell_membership')
target<-d[d$cell_key %in% c(s70,s9),];target$audit_set<-ifelse(target$cell_key %in% s70,'70_NKT_CD8_Tcm','9_context_dependent')
target$boundary_decision<-ifelse(target$CD8_status=='KEEP','conventional_CD8_KEEP',ifelse(target$T_status=='KEEP' & target$nk_coherent_cell_ir1,'T_lineage_innate_like_boundary','unresolved_HOLD'))
target$ADT_status<-'NOT_EVALUABLE; REQUIRES FOLLOW-UP TEST';target$gamma_delta_availability<-ifelse(target$gdt_available_n>0,'AVAILABLE','NOT_EVALUABLE')
target$ambiguous_author_was_sole_support<-target$ambiguous_author_compound_ir2 & !target$parent_cluster_CD8_support_ir1 & !native8[match(target$cell_key,d$cell_key)]
wt(target,'targeted_boundary_decisions')
v6<-rd(file.path(B,'results/A1_TR1_v6/tables/cell_lineage_evidence_and_reviewed_decisions.csv'))
tr<-d[,c('cell_key','dataset','biological_unit','T_entry_reviewed_ir1','CD8_entry_reviewed_ir1','T_status','CD8_status','reason','CD8_reason')]
tr$v6_T<-v6$T_entry_reviewed_v1[match(tr$cell_key,v6$cell_key)];tr$v6_CD8<-v6$CD8_entry_reviewed_v1[match(tr$cell_key,v6$cell_key)]
wt(tr,'v6_IR1_IR2_transitions')
wt(as.data.frame(table(d$dataset,d$T_status,d$CD8_status,d$reason)),'lineage_exclusion_reason_audit')
nk<-v6[v6$T_entry_reviewed_v1=='KEEP' & v6$CD8_entry_reviewed_v1=='HOLD' & v6$broad_lineage_class=='NK_like_T_boundary',]
nkcounts<-as.data.frame(table(nk$CD8_entry_reason_v1));names(nkcounts)<-c('primary_reason','n');nkcounts$inclusive_denominator<-nrow(nk);wt(nkcounts,'NK_1076_1181_reconciliation')
# Real predicate validation, explicit failure keys and synthetic negative control.
q<-list(); addq<-function(id,pop,formula,keys){q[[length(q)+1]]<<-data.frame(check=id,population=pop,formula=formula,n_failures=length(keys),status=ifelse(length(keys)==0,'PASS','FAIL'));wt(data.frame(cell_key=keys),paste0('qc_failures_',id))}
addq('set_closure','15593 QC keys','unique exact keys, no missing statuses',c(setdiff(rd(file.path(TBL,'cell_universe_freeze.csv'))$cell_key,d$cell_key),d$cell_key[duplicated(d$cell_key)|is.na(d$T_status)|is.na(d$CD8_status)|!d$T_status %in% c('KEEP','HOLD','DROP')|!d$CD8_status %in% c('KEEP','HOLD','DROP')]))
viol<-function(z) z$cell_key[z$CD8_status=='KEEP' & z$T_status!='KEEP']
addq('nesting','all CD8 KEEP','setdiff(CD8_KEEP,T_KEEP)',viol(d))
fixture<-data.frame(cell_key='synthetic_not_biological',T_status='HOLD',CD8_status='KEEP');stopifnot(identical(viol(fixture),'synthetic_not_biological'));wt(data.frame(fixture='one_row_nonnested',expected=1,detected=length(viol(fixture))),'nesting_detector_fixture')
nonT<-d$b_strong_ir1|d$myeloid_coherent_cell_ir1|d$stromal_strong_ir1
validT<-d$strong_t_evidence_ir1 & d$reliable_T_context_ir2 & !nonT
addq('T_inclusion','reliable multi-marker T without nonT conflict','validT must be KEEP regardless of nonCD8 lineage',d$cell_key[validT & d$T_status!='KEEP'])
addq('nonT_exclusion','T KEEP','coherent B/myeloid/stromal or insufficient multi-marker T prohibited',d$cell_key[d$T_status=='KEEP' & (nonT|!d$strong_t_evidence_ir1)])
addq('CD8_boundary','CD8 KEEP','reliable context, T KEEP, CD8 marker, no competing lineage',d$cell_key[d$CD8_status=='KEEP' & (!d$reliable_CD8_context_ir2|d$T_status!='KEEP'|d$cd8_detect_n<1|d$nk_coherent_cell_ir1|d$cd4_flag_ir1|d$treg_strong_ir1|d$gdt_flag_ir1|nonT)])
for(flag in c('cytotoxic_overlap_only_ir1','ambient_myeloid_flag_ir1','ifn_overlay_ir1','ieg_stress_overlay_ir1','cycling_overlay_ir1')){z<-d;z[[flag]]<-!z[[flag]];a<-decide(z);addq(paste0('causality_',flag),'all 15593 fixed-context rows',paste('toggle only',flag,'must not change either decision'),d$cell_key[a$T_status!=d$T_status|a$CD8_status!=d$CD8_status])}
log('Membership computed once:',sum(d$T_status=='KEEP'),'T;',sum(d$CD8_status=='KEEP'),'CD8; targeted decisions complete')
# Internal label robustness; native program sidecars, inherited centroid procedure.
programcols<-c('t_lineage_score','cd8_score','cd4_score','treg_score','gdt_score','nk_innate_score','b_score','myeloid_score','stromal_score','cycling_score','ifn_response_score','ieg_stress_score','cytotoxic_score')
classorder<-c('Conventional_CD8','CD4_boundary','Treg','gdT_boundary','NK_like_T_boundary','Other_T')
heldrows<-list();predrows<-list();classrows<-list(); ratio<-function(a,b)if(b==0)NA_real_ else a/b
for(ds in unique(d$dataset)){
 train<-d[d$T_status=='KEEP' & d$dataset!=ds,];test<-d[d$T_status=='KEEP' & d$dataset==ds,]
 use<-programcols[vapply(programcols,function(p)all(is.finite(train[[p]])) && any(is.finite(test[[p]])),TRUE)]
 tm<-as.matrix(train[,use]);vm<-as.matrix(test[,use]);for(j in seq_along(use)){med<-median(tm[,j]);vm[!is.finite(vm[,j]),j]<-med}
 mu<-colMeans(tm);ss<-apply(tm,2,sd);ss[!is.finite(ss)|ss==0]<-1
 tz<-sweep(sweep(tm,2,mu,'-'),2,ss,'/');vz<-sweep(sweep(vm,2,mu,'-'),2,ss,'/')
 cls<-intersect(classorder,unique(train$working_lineage));cent<-do.call(rbind,lapply(cls,function(k)colMeans(tz[train$working_lineage==k,,drop=FALSE])))
 pred<-apply(vz,1,function(v)cls[which.min(rowSums((cent-matrix(v,nrow=nrow(cent),ncol=length(v),byrow=TRUE))^2))])
 truth<-test$working_lineage;pos<-truth=='Conventional_CD8';pr<-pred=='Conventional_CD8'
 tp<-sum(pos&pr);fn<-sum(pos&!pr);fp<-sum(!pos&pr);tn<-sum(!pos&!pr)
 se<-ratio(tp,tp+fn);sp<-ratio(tn,tn+fp);pp<-ratio(tp,tp+fp)
 alltest<-intersect(classorder,unique(truth));rec<-vapply(alltest,function(k)mean(pred[truth==k]==k),0)
 evaluable<-sum(pos)>=20 & sum(!pos)>=20
 hs<-if(!evaluable || !is.finite(se)||!is.finite(pp))'NOT_EVALUABLE' else if(se>=.6 && pp>=.6)'PASS' else 'FAIL'
 heldrows[[ds]]<-data.frame(cohort=ds,TP=tp,FN=fn,FP=fp,TN=tn,CD8=sum(pos),nonCD8_T=sum(!pos),sensitivity=se,specificity=sp,PPV=pp,binary_balanced_accuracy=(se+sp)/2,multiclass_macro_recall=mean(rec),macro_class_set=paste(alltest,collapse='|'),missing_training_class_policy='no centroid; missing class recall zero; included in test macro',gate=hs,evidence='internal label robustness; not independent validation')
 predrows[[ds]]<-data.frame(cell_key=test$cell_key,cohort=ds,truth=truth,prediction=pred)
 classrows[[ds]]<-data.frame(cohort=ds,class=alltest,recall=rec)
}
held<-do.call(rbind,heldrows);wt(held,'heldout_confusion_metrics');wt(do.call(rbind,predrows),'heldout_cell_predictions');wt(do.call(rbind,classrows),'heldout_class_recall')
hist<-rd(file.path(P,'tables/cohort_held_out_conventional_CD8_gate_ir1.csv'));hist$interpretation<-'INVALID_DIAGNOSTIC; archived only; excluded from validation';wt(hist[,c('held_out_dataset','program_vector_correlation','interpretation')],'historical_invalid_diagnostic')
log('Held-out internal label gate:',sum(held$gate=='PASS'),'/5; no threshold changes')
# Frozen parent functions are parsed without running the parent program.
ast<-parse(file.path(B,'scripts/atlas/mouse_aorta_meta_atlas_A1_TR1_IR1_execute_v1.R'))
finddef<-function(e,n){if(is.call(e)&&identical(e[[1]],as.name('<-'))&&identical(e[[2]],as.name(n))&&is.call(e[[3]])&&identical(e[[3]][[1]],as.name('function')))return(e);if(is.call(e)&&identical(e[[1]],as.name('function')))return(NULL);if(is.call(e)||is.expression(e)){for(x in as.list(e)){r<-finddef(x,n);if(!is.null(r))return(r)}};NULL}
def<-NULL;for(e in ast){def<-finddef(e,'run_integrated');if(!is.null(def))break};stopifnot(!is.null(def));eval(def)
set.seed(20260903)
cohorts<-c('Wang2023','Lavillegrand2024','Slenders2022','Cochain2018','Winkels2018')
files<-c('wang2023','lavillegrand2024','slenders2022','cochain2018','winkels2018')
objs<-setNames(lapply(files,function(f)readRDS(file.path(B,'results/objects',paste0('cohort_',f,'_qc.rds')))),cohorts)
stopifnot(identical(as.integer(vapply(objs,ncol,0L)),c(2240L,5443L,2418L,2535L,2957L)))
shared<-Reduce(intersect,lapply(objs,rownames));log('Authorized checkpoint objects read; source cells verified')
prop<-list();outobjs<-list();runs<-list();nativecheck<-list()
for(scope in c('T','CD8')){
 col<-paste0(scope,'_status');oldcol<-paste0(scope,'_entry_reviewed_ir1');keys<-d$cell_key[d[[col]]=='KEEP'];oldkeys<-d$cell_key[d[[oldcol]]=='KEEP']
 oldfile<-file.path(P,'objects',paste0('mouse_aorta_meta_atlas_A1_TR1_IR1_reviewed_',scope,'_cells_v1.rds'))
 changed<-!setequal(keys,oldkeys)
 if(!changed){so<-readRDS(oldfile);pref<-paste0(scope,'_IR1');r<-list(post_col=paste0(pref,'_post_cluster'),object=so);reuse<-hash(oldfile)} else {
 pieces<-list();nativecounts<-list();nativedata<-list()
 for(ds in cohorts){m<-d[d$dataset==ds & d[[col]]=='KEEP',];if(!nrow(m))next;src<-objs[[ds]];raw<-LayerData(src,assay='RNA',layer='counts')[,m$source_barcode,drop=FALSE];colnames(raw)<-m$cell_key;nativecounts[[ds]]<-raw;pieces[[ds]]<-raw[shared,,drop=FALSE]
 if('data' %in% Layers(src,assay='RNA')){dat<-LayerData(src,assay='RNA',layer='data')[,m$source_barcode,drop=FALSE];colnames(dat)<-m$cell_key;nativedata[[ds]]<-dat}
 }
 raw<-do.call(cbind,pieces);md<-d[match(colnames(raw),d$cell_key),];rownames(md)<-md$cell_key
 so<-CreateSeuratObject(raw,meta.data=md,min.cells=0,min.features=0,project=paste0('IR2_',scope))
 r<-run_integrated(so,paste0(scope,'_IR2'),hvg_n=if(scope=='T')2000 else 1500,npcs=if(scope=='T')30 else 20,dims_use=seq_len(if(scope=='T')20 else 15),resolution=.5);so<-r$object
 # Native per-cohort layers preserve all features and original normalization denominator.
 so[['native_RNA']]<-CreateAssay5Object(counts=nativecounts,data=if(length(nativedata))nativedata else NULL,min.cells=0,min.features=0)
 for(ds in names(nativecounts)){for(ly in c('counts',if(ds %in% names(nativedata))'data')){expected<-if(ly=='counts')nativecounts[[ds]] else nativedata[[ds]];actual<-LayerData(so,assay='native_RNA',layer=paste0(ly,'.',ds));actual<-actual[rownames(expected),colnames(expected),drop=FALSE];nativecheck[[length(nativecheck)+1]]<-data.frame(scope=scope,cohort=ds,layer=ly,n_cells=ncol(expected),n_genes=nrow(expected),max_abs_difference=if(length(expected@x))max(abs(actual-expected)) else 0,keys_identical=identical(colnames(actual),colnames(expected)),feature_keys_identical=identical(rownames(actual),rownames(expected)))}}
 reuse<-NA_character_
 }
 so@misc$IR2_layer_roles<-list(RNA='shared-gene integration only; not native inference',native_RNA='source per-cohort counts/data; missing features not zero; no biological inference authorized')
 path<-file.path(O,'objects',paste0('IR2_v2_',scope,'.rds'));saveRDS(so,path);outobjs[[scope]]<-so;runs[[scope]]<-r
 prop[[scope]]<-data.frame(scope=scope,membership_changed=changed,old_n=length(oldkeys),new_n=length(keys),lost=sum(!oldkeys%in%keys),gained=sum(!keys%in%oldkeys),reuse_hash=reuse,output_path=path,sha256=hash(path),key_closure=setequal(colnames(so),keys))
 log('Object propagation',scope,ncol(so),'cells; changed=',changed)
}
wt(do.call(rbind,prop),'object_propagation');wt(do.call(rbind,nativecheck),'native_expression_invariance')
addq('propagation','T/CD8 object keys','exact equality to metadata KEEP keys',unlist(lapply(c('T','CD8'),function(s)setdiff(colnames(outobjs[[s]]),d$cell_key[d[[paste0(s,'_status')]]=='KEEP']))))
addq('native_layers','all retained native dataset-layer entries','source vs output max_abs_difference=0',vapply(Filter(function(x)x$max_abs_difference!=0,nativecheck),function(x)paste(x$scope,x$cohort,x$layer),''))
# Inherited audit islands: exact versioned cell sets, no new identity hunt.
islands<-list();isumm<-list()
for(spec in list(c('v6','CD8','3'),c('v6','CD8','5'),c('IR1','T','3'),c('IR1','CD8','2'),c('IR1','CD8','6'))){ver<-spec[1];sc<-spec[2];cl<-spec[3];p<-if(ver=='v6')file.path(B,'results/A1_TR1_v6/objects',paste0('mouse_aorta_meta_atlas_A1_TR1_reviewed_',sc,'_cells_v1.rds')) else file.path(P,'objects',paste0('mouse_aorta_meta_atlas_A1_TR1_IR1_reviewed_',sc,'_cells_v1.rds'));old<-readRDS(p);cc<-paste0(sc,if(ver=='IR1')'_IR1' else '', '_post_cluster');keys<-rownames(old@meta.data)[as.character(old@meta.data[[cc]])==cl];z<-d[match(keys,d$cell_key),];z$parent_version<-ver;z$parent_scope<-sc;z$parent_cluster<-cl;islands[[length(islands)+1]]<-z[,c('cell_key','dataset','biological_unit','parent_version','parent_scope','parent_cluster','T_status','CD8_status','reason','CD8_reason')];isumm[[length(isumm)+1]]<-data.frame(version=ver,scope=sc,cluster=cl,n=length(keys),T_KEEP=sum(z$T_status=='KEEP'),CD8_KEEP=sum(z$CD8_status=='KEEP'),CD8_HOLD=sum(z$CD8_status=='HOLD'),CD8_DROP=sum(z$CD8_status=='DROP'),decision='cell-level lineage/context decisions; concentration alone not exclusion')}
wt(do.call(rbind,islands),'inherited_island_decisions');wt(do.call(rbind,isumm),'inherited_island_summary')
# Denominators and metadata preparation; source labels do not establish mouse independence.
unitrows<-list();for(i in seq_len(nrow(reg))){r<-reg[i,];z<-d[d$dataset==r$dataset & d$biological_unit==r$biological_unit,];unitrows[[i]]<-data.frame(cohort_id=r$dataset,unit_id=r$biological_unit,accession=r$accession,condition_raw=r$condition_strata,platform=r$platform,n_QC=nrow(z),n_T_KEEP=sum(z$T_status=='KEEP'),n_CD8_KEEP=sum(z$CD8_status=='KEEP'),denominator_status='PROVISIONAL',denominator_version='IR2_v2_run01',denominator_hash=hash(file.path(TBL,'all_cell_membership.csv')),denominator_population='frozen QC universe, then provisional T/CD8 KEEP',zero_vs_missing='counts are measured, including true zero; unknown source fields remain missing')}
u<-do.call(rbind,unitrows);wt(u,'unit_denominators')
fields<-c('source_library_ids','technical_lane_ids','fraction','HTO_key','enrichment_selection','source_collection_id','biological_unit_type','mouse_id','pool_id','pool_size','pool_independence','membership_evidence','paired_tissue_id','technical_replicate_group','tissue_raw','tissue_harmonized','anatomic_site','plaque_ATLO_other','lesion_context','lesion_severity_measure','lesion_severity_value','lesion_severity_unit','lesion_severity_source','condition_analysis_candidate','genotype','sex','age_at_start','age_at_collection','age_unit','diet','intervention','feeding_duration','duration_unit','duration_reference','n_loaded','count_layer_available','raw_count_provenance','independent_unit_id','independence_status','paired_structure','estimable_contrast_ids','nonestimable_reason','allowed_role','field_completeness','source_record')
for(f in fields)u[[f]]<-NA_character_
u$biological_unit_type<-'UNKNOWN';u$pool_independence<-'UNKNOWN';u$independence_status<-'UNKNOWN';u$allowed_role<-'atlas reference; metadata preparation only';u$count_layer_available<-'native counts available; integer raw-count provenance requires source record';u$nonestimable_reason<-'unit-level biological mapping/pairing/condition provenance not certified';u$source_record<-'A1_biological_unit_summary.csv; IR1 all-cell source metadata; M0_reconciled_core_cohorts_v1.csv'
core<-rd(file.path(A,'mouse_aorta_meta_atlas_M0_reconciled_core_cohorts_v1.csv'))
for(i in seq_len(nrow(u))){zz<-d[d$dataset==u$cohort_id[i] & d$biological_unit==u$unit_id[i],];u$enrichment_selection[i]<-paste(unique(zz$enrichment),collapse='|');u$membership_evidence[i]<-core$unit_semantics[match(if(u$cohort_id[i]=='Wang2023')'Wang_2023_Figshare_21900735' else u$accession[i],core$dataset)]}
u$field_completeness<-rowMeans(!is.na(u)&as.matrix(u)!='')
wt(u,'comparability_units')
wt(data.frame(cohort_id=u$cohort_id,unit_id=u$unit_id,source_library_id=NA,technical_lane=NA,HTO=NA,status='UNKNOWN; registry is not a physical source mapping'),'source_mapping')
wt(data.frame(cohort_id=u$cohort_id,unit_id=u$unit_id,mouse_id=NA,pool_id=NA,pairing_id=NA,evidence=u$membership_evidence,status='cohort-level evidence preserved; unit-level mapping not certified'),'biological_membership')
contr<-do.call(rbind,lapply(cohorts,function(ds){z<-u[u$cohort_id==ds,];data.frame(contrast_id=paste0(ds,'_metadata_pending'),cohort_id=ds,scientific_question='within-cohort comparison feasibility only',groups=paste(unique(z$condition_raw),collapse='|'),independent_units_per_group=NA,denominator='PROVISIONAL CD8/T',disposition='UNKNOWN_PENDING_SOURCE',reason='registry labels do not certify pairing, independence, compatibility or identifiable design',allowed_claim='metadata preparation only',forbidden_claim='condition/stage effects; cells as biological replicates')}));wt(contr,'comparability_contrasts')
prov<-do.call(rbind,lapply(seq_len(nrow(u)),function(i)data.frame(unit_id=u$unit_id[i],cohort_id=u$cohort_id[i],field=names(u),derived_value=as.character(u[i,]),source_path=ifelse(names(u)%in%names(reg),file.path(B,'results/tables/mouse_aorta_meta_atlas_A1_biological_unit_summary.csv'),file.path(TBL,'all_cell_membership.csv')),verified_status=ifelse(is.na(as.character(u[i,])),'UNKNOWN','SOURCE_OR_DERIVED; not biological certification'))));wt(prov,'comparability_provenance')
adt<-rd(file.path(P,'tables/adt_orthogonal_evidence_audit_ir1.csv'));adt$followup_status<-'REQUIRES FOLLOW-UP TEST';adt$authorized_action<-'existing inventory only';adt$signal_read<-FALSE;adt$required_addendum<-'manifest-listed feature/barcode/source alignment plus exact numeric ADT path/bytes/hash before signal read';wt(adt,'ADT_inventory_and_followup_request')
ov<-do.call(rbind,lapply(c('ifn_overlay_ir1','ieg_stress_overlay_ir1','cycling_overlay_ir1'),function(f)do.call(rbind,lapply(cohorts,function(ds){z<-d[d$dataset==ds,];data.frame(cohort=ds,overlay=f,n_QC=nrow(z),n_positive=sum(z[[f]]),T_KEEP_positive=sum(z[[f]] & z$T_status=='KEEP'),CD8_KEEP_positive=sum(z[[f]] & z$CD8_status=='KEEP'))}))));wt(ov,'overlay_summary')
log('Metadata preparation completed; unknown independent mappings remain explicit')
# Minimal figures, sourced from native per-cohort expression for canonical lineage summaries.
markers<-c('Cd3d','Cd3e','Trac','Cd8a','Cd8b1','Cd4','Foxp3','Trdc','Trgc1','Ncr1','Klrb1c','Nkg7','Ccl5','Lyz2','Cd68','Csf1r','Mki67','Isg15','Fos')
dot<-list();for(ds in cohorts){obj<-objs[[ds]];dat<-LayerData(obj,assay='RNA',layer='data');z<-d[d$dataset==ds & d$T_status=='KEEP',];for(cl in unique(z$working_lineage)){bc<-z$source_barcode[z$working_lineage==cl];for(g in markers){v<-if(g%in%rownames(dat))as.numeric(dat[g,bc]) else numeric();dot[[length(dot)+1]]<-data.frame(cohort=ds,lineage=cl,gene=g,n=length(bc),mean=if(length(v))mean(v) else NA,pct=if(length(v))mean(v>0) else NA,status=if(length(v))'AVAILABLE' else 'NOT_EVALUABLE')}}}
dt<-do.call(rbind,dot);wt(dt,'native_lineage_marker_summary')
save_plot(ggplot(dt,aes(gene,lineage,size=pct,color=mean))+geom_point(na.rm=TRUE)+facet_wrap(~cohort,ncol=2)+scale_color_viridis_c()+theme_bw()+theme(axis.text.x=element_text(angle=60,hjust=1))+labs(title='IR2 v2: native RNA lineage evidence',subtitle='Five frozen cohorts; provisional T KEEP; unavailable genes omitted',x=NULL,y=NULL), 'lineage_dotplot.png',14,11)
save_plot(ggplot(target,aes(nk_innate_score,cd8_score,color=boundary_decision))+geom_point()+facet_wrap(~audit_set)+theme_bw()+labs(title='IR2 v2: frozen 70 / 9 boundary audits',subtitle='IR1 native RNA program summaries; candidate dispositions'), 'boundary_evidence.png',12,6)
for(sc in c('T','CD8')){obj<-outobjs[[sc]];rr<-runs[[sc]];red<-grep('_umap_post$',names(obj@reductions),value=TRUE)[1];save_plot(DimPlot(obj,reduction=red,group.by='dataset')+ggtitle(paste('IR2 v2 provisional',sc,'| dataset')),'TEMP.png');file.rename(file.path(FIG_DIR,'TEMP.png'),file.path(FIG_DIR,paste0(sc,'_UMAP.png')))}
save_plot(ggplot(u,aes(unit_id,n_CD8_KEEP,fill=cohort_id))+geom_col()+coord_flip()+theme_bw()+labs(title='IR2 v2 provisional CD8 by registered unit',subtitle='29 heterogeneous units; not 29 independent mice',x=NULL,y='CD8 KEEP cells'),'unit_distribution.png',12,10)
scientific<-do.call(rbind,q);wt(scientific,'scientific_qc')
post<-inputs;post$post_sha256<-vapply(post$path,hash,'');post$post_bytes<-file.info(post$path)$size;post$post_status<-ifelse(post$post_sha256==post$sha256 & post$post_bytes==post$bytes,'PASS','FAIL');wt(post,'input_pre_post_hashes')
tech<-data.frame(check=c('input_pre_post','29_registry_closure','targeted_keys','native_layers'),status=c(ifelse(all(post$post_status=='PASS'),'PASS','FAIL'),ifelse(nrow(u)==29 && sum(u$n_QC)==15593 && !anyDuplicated(paste(u$cohort_id,u$unit_id)),'PASS','FAIL'),ifelse(nrow(target)==79 && length(s70)==70 && length(s9)==9,'PASS','FAIL'),ifelse(all(vapply(nativecheck,function(z)z$max_abs_difference==0,TRUE)),'PASS','FAIL')));wt(tech,'technical_integrity_qc')
terminal<-if(any(tech$status!='PASS'))'EXECUTOR RETURN / IMPLEMENTATION OR INPUT CONFLICT' else if(any(scientific$status!='PASS')||sum(held$gate=='PASS')<4)'EXECUTOR HOLD / LINEAGE OR CROSS-COHORT ROBUSTNESS UNRESOLVED' else 'EXECUTOR PASS PROPOSED / AWAITING ORCHESTRATOR REVIEW'
report<-c('# IR2 v2 executor evidence',paste('Status:',terminal),'',paste('Input: 15,593 QC cells; 29 heterogeneous registered units. T KEEP=',sum(d$T_status=='KEEP'),'; CD8 KEEP=',sum(d$CD8_status=='KEEP')),paste('Held-out internal label robustness gate:',sum(held$gate=='PASS'),'/5. Not independent biological validation.'),'Rules, numeric parameters, 70/9 audit lists and keys locked before recomputation. No parameter tuning. Existing IR1 program evidence reused. Native RNA layers preserved separately from shared-gene embedding RNA.','70/9 boundary decisions and inherited island keys are in tables. Original NK inclusive 1,181 and reason-specific 1,076 definitions retained.','ADT: REQUIRES FOLLOW-UP TEST; no new signal read or protein calling. Metadata matrix is preparation only; exact individual/pool mappings not certified. Unknown fields are explicitly missing. No condition effects or target analysis.','Unresolved context cells remain HOLD. RNA-only proposal does not certify missing ADT or absent gamma-delta markers. Frozen parents unchanged. STATUS not edited.','All detailed formulas, failure keys, synthetic detector checks, rule ablations and object propagation evidence are in tables.','Generated objects and labels are executor proposals; Controller freeze and later-stage authorization required. STOP after handoff.')
writeLines(report,file.path(O,'report/IR2_v2_executor_evidence.md'))
log(terminal)
},error=function(e){error<<-conditionMessage(e);log('ERROR:',error);writeLines(c(error,capture.output(traceback())),file.path(O,'logs/error.log'))})
writeLines(c(terminal,paste('error=',error)),file.path(O,'TERMINAL_STATUS.txt'))
log('Sealing execution log');file.copy(file.path(O,'logs/active.log'),file.path(O,'logs/sealed.log'),overwrite=FALSE)
paths<-list.files(O,recursive=TRUE,full.names=TRUE);paths<-paths[!file.info(paths)$isdir & basename(paths)!='output_manifest.csv']
paths<-c(paths,file.path(B,'scripts/atlas/ir2_v2_execute.R'),file.path(B,'scripts/atlas/ir2_v2_preflight.py'))
write.csv(data.frame(relative_path=substring(paths,nchar(B)+2),bytes=file.info(paths)$size,sha256=vapply(paths,hash,'')),file.path(O,'output_manifest.csv'),row.names=FALSE)
if(nzchar(error))quit(status=1)
