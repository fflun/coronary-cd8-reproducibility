# MA-S1 frozen target-blind mouse CD8 characterization. No object writes.
options(warn=1,stringsAsFactors=FALSE)
Sys.setenv(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
root<-'/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1'
out<-file.path(root,'results/MA_S1_v1/run01');ctl<-file.path(out,'report/control')
.libPaths(c(file.path(out,'report/task_library'),.libPaths()))
suppressPackageStartupMessages({library(SeuratObject);library(Matrix);library(UCell);library(ggplot2);library(digest)})
if(requireNamespace('RhpcBLASctl',quietly=TRUE)){RhpcBLASctl::blas_set_num_threads(1);RhpcBLASctl::omp_set_num_threads(1)}
data.table::setDTthreads(1) # four UCell workers, one inner numerical thread each
set.seed(20260907)
tab<-function(n)file.path(out,'tables',paste0(n,'.csv'))
put<-function(x,n){write.csv(x,tab(n),row.names=FALSE,na='NA')}
logfile<-file.path(out,'logs/active.log')
if(file.exists(logfile))stop('RETURN: analysis log already exists; no duplicate start')
log<-function(x){cat(format(Sys.time(),'%Y-%m-%dT%H:%M:%S%z'),x,'\n',file=logfile,append=TRUE);message(x)}
checks<-data.frame(check=character(),passed=logical(),detail=character())
ck<-function(k,b,d=''){checks<<-rbind(checks,data.frame(check=k,passed=isTRUE(b),detail=as.character(d)));if(!isTRUE(b))stop(paste(k,d))}
sha<-function(p)digest::digest(file=p,algo='sha256')
getcsv<-function(p)read.csv(p,check.names=FALSE)
cp<-function(r)file.path(ctl,r)
Q<-function(x,p=.75)if(all(is.na(x)))NA_real_ else as.numeric(quantile(x,p,na.rm=TRUE,type=7))
med<-function(x)if(all(is.na(x)))NA_real_ else median(x,na.rm=TRUE)
rho<-function(x,y){ok<-is.finite(x)&is.finite(y);if(sum(ok)<3||length(unique(x[ok]))<2||length(unique(y[ok]))<2)NA_real_ else suppressWarnings(cor(x[ok],y[ok],method='spearman'))}
staging<-getcsv(tab('staging_manifest'))
inputrows<-data.frame()
failed<-FALSE
tryCatch({
 log('M0 start; seed20260907, threads<=4; frozen task only')
 for(i in seq_len(nrow(staging))){r<-staging[i,];h<-sha(r$staged_path);sz<-file.info(r$staged_path)$size;inputrows<-rbind(inputrows,data.frame(path=r$staged_path,original_path=r$path,pre_bytes=sz,pre_sha256=h,expected_sha256=r$sha256));ck(paste('input',r$relative_path),h==r$sha256&&sz==r$bytes)}
 form<-formals(UCell::ScoreSignatures_UCell)
 ck('official UCell parameters',all(c('matrix','features','maxRank','ties.method','ncores')%in%names(form)))
 capture.output(form,file=file.path(out,'report/UCell_formals.txt'))
 capture.output(UCell::ScoreSignatures_UCell,file=file.path(out,'report/UCell_function.txt'))
 capture.output(formals(SeuratObject::LayerData),formals(SeuratObject::Embeddings),file=file.path(out,'report/SeuratObject_formals.txt'))
 lock<-data.frame(parameter=c('R','Seurat','SeuratObject','UCell','UCell_function_sha256','seed','threads','maxRank','ties.method','smoothing','negative_weights','normalization_display','quantile_type','primary_Q','sensitivity_Q'),value=c(R.version.string,as.character(packageVersion('Seurat')),as.character(packageVersion('SeuratObject')),as.character(packageVersion('UCell')),sha(file.path(out,'report/UCell_function.txt')),'20260907','4','1500','average','NONE','NONE','log1p(10000*count/full_native_cell_total)','7','0.75','0.67;0.80'))
 put(lock,'implementation_lock')
 put(data.frame(parameter=c('UCell_ncores','inner_BLAS_OpenMP_data_table_threads','chunk.size','missing_genes','precalc.ranks','BPPARAM','w_neg','negative_signature_count','force.gc'),value=c('4','1','100','skip; prefilter present features','NULL','NULL; official ncores handling','1 default, unused because all signatures positive','0','TRUE')),'implementation_additional_parameters')
 pr<-read.delim(cp('results/tables/MA-S1_mouse_programs_v1.tsv'),check.names=FALSE)
 panels<-setNames(strsplit(pr$genes,';',fixed=TRUE),pr$program);pn<-names(panels);genes<-unique(unlist(panels))
 ck('18 frozen panels',length(panels)==18)
 o<-readRDS(file.path(root,'results/A1_TR1_IR2_v2_run03/objects/IR2_v2_CD8.rds'))
 ck('validObject',isTRUE(methods::validObject(o)));ck('1757 cells',ncol(o)==1757)
 keys<-colnames(o);ck('unique keys',!anyDuplicated(keys)&&!anyNA(keys))
 md<-o@meta.data;ck('metadata order',identical(rownames(md),keys))
 membership<-getcsv(cp('results/A1_TR1_IR2_v2_run03/tables/all_cell_membership.csv'))
 keep<-membership$cell_key[membership$CD8_status=='KEEP'];ck('1757 zero loss/gain',setequal(keys,keep)&&length(keep)==1757)
 k70<-getcsv(cp('results/A1_TR1_IR2_v2_run03/tables/targeted_70_keys.csv'))$cell_key
 k9<-getcsv(cp('results/A1_TR1_IR2_v2_run03/tables/targeted_9_keys.csv'))$cell_key
 ck('70 included',length(unique(k70))==70&&all(k70%in%keys));ck('9 excluded',length(unique(k9))==9&&!any(k9%in%keys))
 a<-match(keys,membership$cell_key)
 ck('metadata cohort/unit closure',identical(as.character(md$dataset),membership$dataset[a])&&identical(as.character(md$biological_unit),membership$biological_unit[a]))
 units<-getcsv(cp('results/MA_U1_v1/run01/MA_U1_v1_comparability_units.csv'));ck('29 unique units',nrow(units)==29&&!anyDuplicated(units$unit_id))
 ui<-match(md$biological_unit,units$unit_id);ck('unit join no loss',!anyNA(ui))
 cluster<-as.character(Idents(o));names(cluster)<-keys
 ck('original 8 clusters',setequal(unique(cluster),as.character(0:7)))
 ck('original Idents match post cluster',identical(cluster, setNames(as.character(md$CD8_IR2_post_cluster),keys)))
 emb<-Embeddings(o[['CD8_IR2_umap_post']]);ck('UMAP keys',identical(rownames(emb),keys)&&ncol(emb)==2&&all(is.finite(emb)))
 partition_hash<-digest(list(keys,cluster,emb),algo='sha256')
 put(data.frame(cell_key=keys,cluster=cluster,cohort=md$dataset,registered_unit=md$biological_unit,UMAP1=emb[,1],UMAP2=emb[,2]),'original_partition_embedding')
 put(data.frame(check=c('cells','KEEP_set','70included','9excluded','clusters','UMAP'),n=c(1757,length(keep),sum(keys%in%k70),sum(keys%in%k9),length(unique(cluster)),nrow(emb)),status='PASS'),'cell_key_closure')
 s<-data.frame(cell_key=keys,cluster=cluster,cohort=as.character(md$dataset),registered_unit=as.character(md$biological_unit),tissue=units$plaque_ATLO_other[ui],source_barcode=md$source_barcode,original_ambient=as.logical(md$ambient_myeloid_flag_ir1),original_mixed=as.logical(md$mixed_lineage_flag_ir1),Wang70=keys%in%k70,UMAP1=emb[,1],UMAP2=emb[,2],nCount_native=NA_real_,nFeature_native=NA_real_,stringsAsFactors=FALSE)
 ck('original boundary flags known',!anyNA(s$original_mixed)&&!anyNA(s$original_ambient))
 overlay<-getcsv(cp('results/tables/MA-U1_source_identifier_overlay_v1.csv'))
 s$canonical_official_sample_id<-NA_character_;s$source_library_label<-NA_character_
 ii<-match(s$registered_unit,overlay$registered_unit_id);ok<-!is.na(ii);s$canonical_official_sample_id[ok]<-overlay$canonical_official_sample_id[ii[ok]];s$source_library_label[ok]<-overlay$library_label[ii[ok]]
 for(p in pn){s[[paste0(p,'_score')]]<-NA_real_;s[[paste0(p,'_detect_n')]]<-NA_integer_}
 s$memory_without_Tcf7_score<-NA_real_
 raw<-matrix(NA_real_,length(keys),length(genes),dimnames=list(keys,genes));display<-raw
 coverage<-list();panelcov<-list();schema<-list();seen<-character();mats<-list()
 layers<-Layers(o[['native_RNA']]);ck('5 native count layers',length(layers)==5&&all(startsWith(layers,'counts.')))
 cohort_expected<-c('Wang2023','Lavillegrand2024','Slenders2022','Cochain2018','Winkels2018')
 for(l in layers){
  m<-LayerData(o[['native_RNA']],layer=l);co<-unique(as.character(md[colnames(m),'dataset']));ck(paste('layer single cohort',l),length(co)==1&&co%in%cohort_expected)
  ck(paste('native symbol unique',co),!anyDuplicated(rownames(m)))
  ck(paste('native integer counts',co),all(is.finite(m@x))&&all(m@x>=0)&&all(m@x==floor(m@x)))
  ck(paste('native no overlapping keys',co),!any(colnames(m)%in%seen));seen<-c(seen,colnames(m));mats[[co]]<-m
  schema[[co]]<-data.frame(cohort=co,assay='native_RNA',layer=l,n_features=nrow(m),n_cells=ncol(m),symbol_duplicates=0,expression_role='FULL_NATIVE_COUNTS',matrix_class=class(m)[1])
 }
 ck('native keys partition',setequal(seen,keys)&&length(seen)==1757)
 put(do.call(rbind,schema),'object_schema');log('M0 native layers and frozen keys/Idents/UMAP closed; implementation lock saved before scoring')
 # Official UCell only. Features absent from native universe removed before call.
 scorefun<-function(m,features){
  args<-list(matrix=m,features=features,maxRank=min(1500L,nrow(m)),ties.method='average',ncores=4)
  if('name'%in%names(form))args$name<-'_UCell'
  if('missing_genes'%in%names(form))args$missing_genes<-'skip'
  if('force.gc'%in%names(form))args$force.gc<-TRUE
  if('storeRanks'%in%names(form))args$storeRanks<-FALSE
  z<-do.call(UCell::ScoreSignatures_UCell,args)
  ck('UCell output cells',setequal(rownames(z),colnames(m)));z<-as.data.frame(z[colnames(m),,drop=FALSE])
  expected<-paste0(names(features),'_UCell')
  ck('UCell output panels',setequal(names(z),expected));z<-z[,expected,drop=FALSE];names(z)<-names(features);z
 }
 for(co in cohort_expected){
  log(paste('SCORING',co,'full native counts; no shared RNA input'))
  m<-mats[[co]];idx<-match(colnames(m),keys);tot<-Matrix::colSums(m);nf<-Matrix::colSums(m>0)
  ck(paste('positive native totals',co),all(tot>0));s$nCount_native[idx]<-tot;s$nFeature_native[idx]<-nf
  present<-intersect(genes,rownames(m));rr<-t(as.matrix(m[present,,drop=FALSE]));raw[idx,present]<-rr;display[idx,present]<-log1p(sweep(rr,1,tot,'/')*10000)
  usable<-list()
  for(p in pn){
   g<-panels[[p]];pres<-g%in%rownames(m);np<-sum(pres);minimum<-pr$min_features[match(p,pr$program)];valid<-np>=minimum
   det<-if(np)rowSums(raw[idx,g[pres],drop=FALSE]>0) else rep(0,length(idx));s[idx,paste0(p,'_detect_n')]<-det
   reason<-if(!valid)'INSUFFICIENT_NATIVE_FEATURE_COVERAGE' else if(!any(det>0))'NO_DETECTED_SIGNAL' else 'INTERPRETABLE'
   panelcov[[paste(co,p)]]<-data.frame(cohort=co,program=p,N_frozen=length(g),n_present=np,min_features=minimum,interpretable=valid,status=reason,maxRank=min(1500,nrow(m)),feature_background=nrow(m))
   for(gene in g)coverage[[length(coverage)+1]]<-data.frame(cohort=co,program=p,gene=gene,feature_present=gene%in%rownames(m),n_detected=if(gene%in%rownames(m))sum(raw[idx,gene]>0) else NA_integer_,n_cells=length(idx),feature_status=if(gene%in%rownames(m))'MEASURED_NATIVE_FEATURE' else 'NOT_MEASURED',alias_action='NONE',program_status=reason)
   if(valid)usable[[p]]<-g[pres]
  }
  # Additional sensitivity score does not replace memory program or primary route.
  gm<-setdiff(panels$memory_preservation,'Tcf7');gm<-intersect(gm,rownames(m))
  if(length(gm)>=max(3,ceiling(.6*5)))usable[['memory_without_Tcf7']]<-gm
  z<-scorefun(m,usable)
  for(p in names(z))s[idx,paste0(p,'_score')]<-z[[p]]
 }
 pc<-do.call(rbind,panelcov);put(pc,'panel_interpretability');put(do.call(rbind,coverage),'native_feature_program_coverage')
 put(s,'cell_program_scores')
 # Gene evidence preserves measured zeros and NA absent features explicitly.
 marker_long<-do.call(rbind,lapply(seq_along(genes),function(j)data.frame(cell_key=keys,cohort=s$cohort,cluster=s$cluster,registered_unit=s$registered_unit,gene=genes[j],raw_count=raw[,j],display_log1p=display[,j],measured=!is.na(raw[,j]))))
 put(marker_long,'cell_marker_evidence')
 # Three-valued high/routing; unknown boundaries cannot silently become cleaner.
 threshold_rows<-list()
 highset<-function(q){
  h<-matrix(NA,length(keys),length(pn),dimnames=list(keys,pn))
  for(co in cohort_expected)for(p in pn){ix<-which(s$cohort==co);v<-s[[paste0(p,'_score')]][ix];t<-Q(v,q);d<-s[[paste0(p,'_detect_n')]][ix]
   h[ix,p]<-if(is.na(t))NA else v>0 & v>=t & d>=2
   threshold_rows[[length(threshold_rows)+1]]<<-data.frame(cohort=co,program=p,Q=q,threshold=t,n_CD8=length(ix),n_high=sum(h[ix,p],na.rm=TRUE),n_unknown=sum(is.na(h[ix,p])),n_at_threshold=if(is.na(t))NA_integer_ else sum(v==t),rule='score>0 & score>=type7Q & detected_distinct_genes>=2')
  };h
 }
 geneor<-function(gs){v<-raw[,gs,drop=FALSE];apply(v,1,function(x)if(any(x>0,na.rm=TRUE))TRUE else if(anyNA(x))NA else FALSE)}
 anc1<-geneor(c('Tcf7','Lef1'));anc2<-geneor(c('Slamf6','Id3','Bcl6','Myb'));anc3<-geneor(c('Pdcd1','Tox'))
 boundary_panels<-c('NK_boundary','myeloid_boundary','gdT_boundary','innate_like_boundary','CD4_Treg_boundary','IFN_response','IEG_stress','cycling')
 route<-function(h){
  joint<-h[,'memory_preservation'] & anc1 & anc2 & h[,'checkpoint_context'] & anc3 & !h[,'terminal_exhaustion'] & !h[,'cytotoxic']
  # Insufficient core coverage is UNRESOLVED, even when another condition is false.
  coreunknown<-apply(is.na(h[,c('memory_preservation','checkpoint_context','terminal_exhaustion','cytotoxic'),drop=FALSE]),1,any)
  joint[coreunknown]<-NA
  b<-apply(h[,boundary_panels,drop=FALSE],1,function(x)if(any(x,na.rm=TRUE))TRUE else if(anyNA(x))NA else FALSE)
  b<-b | s$original_mixed | s$Wang70
  cls<-rep('NO_JOINT_WORKING_FLAG',length(keys));cls[is.na(joint)]<-'UNRESOLVED'
  cls[which(joint & !b)]<-'cleaner_joint_evidence';cls[which(joint & b)]<-'joint_evidence_with_boundary';cls[which(joint & is.na(b))]<-'UNRESOLVED'
  data.frame(cell_key=keys,joint_flag=joint,joint_class=cls,memory_anchor=anc1,memory_additional_anchor=anc2,context_anchor=anc3,boundary_high=b)
 }
 highs<-list(Q75=highset(.75),Q67=highset(.67),Q80=highset(.80));flags<-lapply(highs,route);f<-flags$Q75;h<-highs$Q75
 wf<-cbind(s[,c('cell_key','cohort','cluster','registered_unit','tissue','Wang70','original_mixed','original_ambient')],f[,-1,drop=FALSE],as.data.frame(h));names(wf)[(ncol(wf)-length(pn)+1):ncol(wf)]<-paste0(pn,'_high')
 wf$TCF_associated_naive_memory_working<-h[,'memory_preservation'] & !h[,'checkpoint_context']
 wf$working_candidate_name<-ifelse(f$joint_flag%in%TRUE,'memory_context_coexpressing_CD8_working_candidate',ifelse(is.na(f$joint_flag),'UNRESOLVED','NOT_JOINT_WORKING_CANDIDATE'))
 put(do.call(rbind,threshold_rows),'cohort_thresholds');put(wf,'thresholds_and_working_flags')
 # Descriptive groups; cells/registered units are never biological inferential n.
 group_summary<-function(fields){
  token<-do.call(paste,c(s[fields],sep='|'));ans<-list()
  for(g in unique(token)){ix<-which(token==g);base<-s[ix[1],fields,drop=FALSE]
   for(p in pn)ans[[length(ans)+1]]<-cbind(base,data.frame(program=p,n_CD8=length(ix),n_units=length(unique(s$registered_unit[ix])),joint_n=sum(f$joint_flag[ix],na.rm=TRUE),joint_unknown_n=sum(is.na(f$joint_flag[ix])),cleaner_n=sum(f$joint_class[ix]=='cleaner_joint_evidence'),boundary_joint_n=sum(f$joint_class[ix]=='joint_evidence_with_boundary'),median=med(s[[paste0(p,'_score')]][ix]),q25=Q(s[[paste0(p,'_score')]][ix],.25),q75=Q(s[[paste0(p,'_score')]][ix],.75),detect_ge2_fraction=mean(s[[paste0(p,'_detect_n')]][ix]>=2),high_n=sum(h[ix,p],na.rm=TRUE),high_unknown_n=sum(is.na(h[ix,p]))))
  };do.call(rbind,ans)
 }
 cs<-group_summary(c('cohort','cluster'));us<-group_summary(c('cohort','registered_unit','tissue'));put(cs,'cluster_program_summary');put(us,'unit_state_description');put(group_summary('cohort'),'cohort_program_summary')
 ms<-list()
 for(co in cohort_expected)for(cl in unique(s$cluster[s$cohort==co])){ix<-which(s$cohort==co&s$cluster==cl)
  for(g in genes){v<-raw[ix,g];measured<-sum(!is.na(v));ms[[length(ms)+1]]<-data.frame(cohort=co,cluster=cl,gene=g,n_CD8=length(ix),n_measured=measured,detected_n=if(measured)sum(v>0,na.rm=TRUE) else NA_integer_,detection_fraction=if(measured)mean(v>0,na.rm=TRUE) else NA_real_,mean_display_expression=if(measured)mean(display[ix,g],na.rm=TRUE) else NA_real_,median_display_expression=med(display[ix,g]))}
 };mark<-do.call(rbind,ms);put(mark,'marker_detection_expression')
 refs<-list(naive_Tcm_context_not_high=h[,'naive_Tcm'] & !h[,'checkpoint_context'],GZMK_high=h[,'GZMK_associated'],cytotoxic_high=h[,'cytotoxic'],checkpoint_terminal_high=h[,'checkpoint_context'] & h[,'terminal_exhaustion'],activation_high=h[,'activation_context'],IEG_high=h[,'IEG_stress'],IFN_high=h[,'IFN_response'],cycling_high=h[,'cycling'])
 refsummary<-list();overlap<-list()
 for(ref in names(refs))for(u in unique(s$registered_unit)){ix<-which(s$registered_unit==u);v<-refs[[ref]][ix];refsummary[[length(refsummary)+1]]<-data.frame(cohort=s$cohort[ix[1]],registered_unit=u,reference=ref,n_CD8=length(ix),reference_n=sum(v,na.rm=TRUE),unknown_n=sum(is.na(v)),joint_overlap_n=sum(v & f$joint_flag[ix],na.rm=TRUE),status=if(all(is.na(v)))'NOT_EVALUABLE' else 'PROGRAM_DEFINED_NOT_GOLD_STANDARD')}
 for(a in names(refs))for(b in c(names(refs),'joint')){v<-if(b=='joint')f$joint_flag else refs[[b]];overlap[[length(overlap)+1]]<-data.frame(reference_a=a,reference_b=b,n_both=sum(refs[[a]] & v,na.rm=TRUE),n_unknown=sum(is.na(refs[[a]])|is.na(v)))}
 put(do.call(rbind,refsummary),'reference_population_summary');put(do.call(rbind,overlap),'reference_overlap')
 concentration<-list();representation<-list()
 for(cl in as.character(0:7)){ix<-which(s$cluster==cl);coct<-sort(table(s$cohort[ix]),decreasing=TRUE);uct<-sort(table(s$registered_unit[ix]),decreasing=TRUE)
  concentration[[length(concentration)+1]]<-data.frame(cluster=cl,n_CD8=length(ix),max_cohort=names(coct)[1],max_cohort_fraction=as.numeric(coct[1])/length(ix),max_unit=names(uct)[1],max_unit_fraction=as.numeric(uct[1])/length(ix),Wang_ATLO_n=sum(s$cohort[ix]=='Wang2023'&s$tissue[ix]=='ATLO'),Wang_plaque_n=sum(s$cohort[ix]=='Wang2023'&s$tissue[ix]=='PLAQUE'),flag=if(cl=='2')'SOURCE_DOMINANT_PREDECLARED' else 'DESCRIPTIVE_CONCENTRATION_NO_NEW_THRESHOLD')}
 for(co in c('ALL',cohort_expected))for(kind in c('joint','cleaner_joint_evidence','joint_evidence_with_boundary')){ix<-if(co=='ALL')seq_len(nrow(s)) else which(s$cohort==co);j<-if(kind=='joint')f$joint_flag[ix]%in%TRUE else f$joint_class[ix]==kind;ct<-table(s$registered_unit[ix][j]);n<-sum(j);nu<-sum(ct>=3);representation[[length(representation)+1]]<-data.frame(cohort=co,pattern=kind,n=n,units_ge3=nu,status=if(n>=10&&nu>=2)'DESCRIPTIVELY_REPRESENTED_NOT_INDEPENDENT_REPLICATION' else 'SPARSE/INSUFFICIENT_REPRESENTATION')}
 put(do.call(rbind,concentration),'concentration_and_tissue');put(do.call(rbind,representation),'pattern_representation');put(group_summary(c('cohort','tissue')),'tissue_program_summary')
 depth<-list();dq<-list();s$depth_quartile<-NA_integer_
 for(co in cohort_expected){ix<-which(s$cohort==co);x<-log1p(s$nCount_native[ix]);cuts<-quantile(x,c(0,.25,.5,.75,1),type=7);s$depth_quartile[ix]<-pmin(4,findInterval(x,cuts,all.inside=TRUE))
  for(p in pn){v<-s[[paste0(p,'_score')]][ix];depth[[length(depth)+1]]<-data.frame(cohort=co,program=p,n=length(ix),spearman_log1p_nCount=rho(v,x),spearman_nFeature=rho(v,s$nFeature_native[ix]),status=if(all(is.na(v)))'NOT_EVALUABLE' else 'DESCRIPTIVE_NO_PVALUES')
   for(q in 1:4){jj<-ix[s$depth_quartile[ix]==q];dq[[length(dq)+1]]<-data.frame(cohort=co,program=p,depth_quartile=q,n=length(jj),median_score=if(length(jj))med(s[[paste0(p,'_score')]][jj]) else NA_real_,joint_n=sum(f$joint_flag[jj],na.rm=TRUE),joint_unknown_n=sum(is.na(f$joint_flag[jj])),median_nCount=if(length(jj))median(s$nCount_native[jj]) else NA_real_)}
  }
 };dep<-do.call(rbind,depth);put(dep,'depth_diagnostics');put(do.call(rbind,dq),'depth_quartile_description')
 sens<-list();change<-list();loo<-list();tc<-list()
 view<-function(name,ix,note=''){data.frame(view=name,n_CD8=length(ix),joint_n=sum(f$joint_flag[ix],na.rm=TRUE),joint_unknown_n=sum(is.na(f$joint_flag[ix])),cleaner_n=sum(f$joint_class[ix]=='cleaner_joint_evidence'),boundary_n=sum(f$joint_class[ix]=='joint_evidence_with_boundary'),median_memory=med(s$memory_preservation_score[ix]),median_context=med(s$checkpoint_context_score[ix]),note=note)}
 sens[[1]]<-view('PRIMARY1757',seq_len(nrow(s)));sens[[2]]<-view('EXCLUDE70_FIXED_Q75',which(!s$Wang70),'Primary membership/threshold unchanged');sens[[3]]<-view('NON_WANG_FIXED_Q75',which(s$cohort!='Wang2023'))
 sens[[4]]<-view('Wang_ATLO_FIXED_Q75',which(s$cohort=='Wang2023'&s$tissue=='ATLO'));sens[[5]]<-view('Wang_PLAQUE_FIXED_Q75',which(s$cohort=='Wang2023'&s$tissue=='PLAQUE'))
 for(q in names(flags)){v<-flags[[q]];change[[q]]<-data.frame(cell_key=keys,cohort=s$cohort,sensitivity=q,primary_joint=f$joint_flag,view_joint=v$joint_flag,primary_class=f$joint_class,view_class=v$joint_class,primary_unchanged=TRUE)
  sens[[length(sens)+1]]<-data.frame(view=q,n_CD8=nrow(s),joint_n=sum(v$joint_flag,na.rm=TRUE),joint_unknown_n=sum(is.na(v$joint_flag)),cleaner_n=sum(v$joint_class=='cleaner_joint_evidence'),boundary_n=sum(v$joint_class=='joint_evidence_with_boundary'),median_memory=med(s$memory_preservation_score),median_context=med(s$checkpoint_context_score),note=paste('intersection_primary',sum(v$joint_flag & f$joint_flag,na.rm=TRUE),'label_changes',sum(v$joint_class!=f$joint_class)))}
 for(co in cohort_expected){ix<-which(s$cohort==co);ct<-table(s$registered_unit[ix][f$joint_flag[ix]%in%TRUE]);if(length(ct)){top<-sort(names(ct)[ct==max(ct)])[1];jj<-ix[s$registered_unit[ix]!=top];loo[[co]]<-cbind(data.frame(cohort=co,removed_unit=top,tie_n=sum(ct==max(ct)),status='DESCRIPTIVE_FIXED_THRESHOLD'),view('LEAVE_TOP_JOINT_UNIT',jj))}else{loo[[co]]<-cbind(data.frame(cohort=co,removed_unit='NOT_APPLICABLE',tie_n=0,status='NOT_APPLICABLE_NO_JOINT_FLAG'),view('LEAVE_TOP_JOINT_UNIT',ix))}
  tc[[co]]<-data.frame(cohort=co,n=length(ix),spearman_memory_vs_without_Tcf7=rho(s$memory_preservation_score[ix],s$memory_without_Tcf7_score[ix]),median_primary=med(s$memory_preservation_score[ix]),median_without_Tcf7=med(s$memory_without_Tcf7_score[ix]),median_score_difference=med(s$memory_without_Tcf7_score[ix]-s$memory_preservation_score[ix]),primary_membership_unchanged=TRUE)
 }
 put(do.call(rbind,sens),'prespecified_sensitivity');put(do.call(rbind,change),'sensitivity_cell_changes');put(do.call(rbind,loo),'leave_one_unit_out');put(do.call(rbind,tc),'remove_Tcf7_summary')
 put(data.frame(cell_key=keys,cohort=s$cohort,memory=s$memory_preservation_score,memory_without_Tcf7=s$memory_without_Tcf7_score,primary_joint=f$joint_flag),'remove_Tcf7_cell_scores')
 decisions<-list()
 for(cl in as.character(0:7)){ix<-which(s$cluster==cl);freq<-colSums(h[ix,,drop=FALSE],na.rm=TRUE)/length(ix);best<-names(sort(freq,decreasing=TRUE))[1:3]
  decisions[[cl]]<-data.frame(cluster=cl,n_CD8=length(ix),working_annotation=paste('overlapping_axes',paste(best,collapse=';')),joint_n=sum(f$joint_flag[ix],na.rm=TRUE),cleaner_n=sum(f$joint_class[ix]=='cleaner_joint_evidence'),rationale='Top3 relative-high fractions are descriptive axis labels, not classifier/identity; see full cohort-stratified table',heterogeneity='All cells retain multi-label/continuous scores; whole cluster is not target',limitations=if(cl=='2')'SOURCE_DOMINANT; no independent replication' else 'Native feature/depth and registered-unit limitations',controller_decision='AWAITING; no final identity frozen')}
 put(do.call(rbind,decisions),'working_annotation_decisions')
 log('All fixed Q75/Q67/Q80,70,tissue,LOUO,removeTcf7 descriptions computed; figures next')
 # Seven figure groups, no new embedding or significance tests.
 savefig<-function(g,name,w=12,h=7)ggsave(file.path(out,'figures',paste0(name,'.png')),g,width=w,height=h,dpi=300,limitsize=FALSE)
 theme_set(theme_bw(base_size=10))
 for(v in c('cluster','cohort','tissue'))savefig(ggplot(s,aes(UMAP1,UMAP2,color=.data[[v]]))+geom_point(size=.65,alpha=.7)+labs(title=paste('MA-S1 | inherited UMAP |',v),subtitle='Frozen1757 CD8; original coordinates; descriptive only'),paste0('01_UMAP_',v))
 scatter<-cbind(s,f[,c('joint_class','joint_flag')])
 savefig(ggplot(scatter,aes(memory_preservation_score,checkpoint_context_score,color=joint_class))+geom_point(size=1,alpha=.6)+facet_wrap(~cohort,scales='free')+labs(title='Memory x context | cohort-native UCell',subtitle='Relative within-cohort axes; no cross-cohort effect comparison; NA axes omitted'),'02_memory_context',13,8)
 for(co in cohort_expected){mm<-mark[mark$cohort==co,];mm$gene<-factor(mm$gene,levels=genes)
  savefig(ggplot(mm,aes(gene,cluster,size=detection_fraction,color=mean_display_expression))+geom_point()+scale_color_viridis_c(na.value='grey70')+scale_size(range=c(0,5),limits=c(0,1))+theme(axis.text.x=element_text(angle=90,hjust=1,vjust=.5,size=8))+labs(title=paste('MA-S1 native marker DotPlot |',co),subtitle='Frozen clusters; size=detected fraction; color=mean log1p(10000*count/full native total); NA not zero'),paste0('03_DotPlot_',co),20,5)}
 savefig(ggplot(cs,aes(program,cluster,fill=median))+geom_tile()+facet_wrap(~cohort,ncol=2)+scale_fill_viridis_c(na.value='grey80')+theme(axis.text.x=element_text(angle=90,hjust=1,vjust=.5,size=8))+labs(title='MA-S1 program medians by inherited cluster/cohort',subtitle='Not cross-cohort effect comparison; grey=NA;18separate axes, not independent evidence'),'04_program_heatmap',15,12)
 ur<-us[us$program=='memory_preservation',];savefig(ggplot(ur,aes(reorder(registered_unit,joint_n),joint_n,fill=cohort))+geom_col()+geom_text(aes(label=paste0('joint=',joint_n,'; unresolved=',joint_unknown_n,'; CD8=',n_CD8)),hjust=0,size=2.6)+scale_y_continuous(expand=expansion(mult=c(0,.9)))+coord_flip()+labs(title='Q75 joint working flags by registered unit',subtitle='Labels are not independent mice; unresolved is not a verified negative',x='Registered unit',y='Joint flag n'),'05_registered_unit',14,11)
 savefig(ggplot(dep,aes(program,cohort,fill=spearman_log1p_nCount))+geom_tile()+scale_fill_gradient2(limits=c(-1,1),na.value='grey80')+theme(axis.text.x=element_text(angle=90,hjust=1,vjust=.5))+labs(title='Native depth-score Spearman correlation',subtitle='Descriptive only, no p values; NA means not evaluable'),'06_depth_diagnostics',13,6)
 ss<-do.call(rbind,sens);savefig(ggplot(ss,aes(view,joint_n))+geom_col()+geom_text(aes(label=paste0('unknown=',joint_unknown_n,' / n=',n_CD8)),vjust=-.5,size=3)+scale_y_continuous(expand=expansion(mult=c(0,.2)))+theme(axis.text.x=element_text(angle=40,hjust=1))+labs(title='Predeclared sensitivity views | joint working flag counts',subtitle='Views have different denominators; primary1757 membership unchanged',x=NULL,y='Joint flag n'),'07_sensitivity',13,7)
 ll<-do.call(rbind,loo);savefig(ggplot(ll,aes(cohort,joint_n))+geom_col()+geom_text(aes(label=ifelse(status=='NOT_APPLICABLE_NO_JOINT_FLAG','N/A: no primary joint',paste0('remaining n=',n_CD8,';unknown=',joint_unknown_n))),vjust=-.5,size=3)+scale_y_continuous(expand=expansion(mult=c(0,.25)))+labs(title='Leave-top-joint-unit-out descriptive view',subtitle='No refit or new threshold; N/A is not evidence of biological absence',y='Remaining joint flags',x=NULL),'07_leave_one_unit_out',13,6)
 ck('in-memory partition/embedding unchanged',identical(partition_hash,digest(list(colnames(o),setNames(as.character(Idents(o)),colnames(o)),Embeddings(o[['CD8_IR2_umap_post']])),algo='sha256')))
 ck('cell scores1757unique',nrow(s)==1757&&!anyDuplicated(s$cell_key));ck('primary flags1757',nrow(wf)==1757)
 ck('candidate names safe',!any(grepl('Tpex|progenitor',wf$working_candidate_name)))
 capture.output(sessionInfo(),file=file.path(out,'report/sessionInfo.txt'))
 put(data.frame(failure_count=0,cause='NONE'),'failures')
 log('ANALYSIS EXECUTION COMPLETE; awaiting artifact QA and Controller review; no downstream')
},error=function(e){failed<<-TRUE;log(paste('RETURN / INPUT OR IMPLEMENTATION CONFLICT',conditionMessage(e)));put(data.frame(failure_count=1,cause=conditionMessage(e)),'failures')})
inputrows$post_bytes<-vapply(inputrows$path,function(p)file.info(p)$size,numeric(1));inputrows$post_sha256<-vapply(inputrows$path,sha,character(1));inputrows$unchanged<-inputrows$pre_sha256==inputrows$post_sha256
put(inputrows,'input_pre_post');put(checks,'qc_checks')
if(!all(inputrows$unchanged)){failed<-TRUE;log('RETURN: frozen input changed')}
file.copy(logfile,file.path(out,'logs/sealed_analysis.log'),overwrite=FALSE)
quit(status=if(failed)1 else 0)
