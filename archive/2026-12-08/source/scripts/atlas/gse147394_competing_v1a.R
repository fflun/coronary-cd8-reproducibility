args <- commandArgs(TRUE)
mode <- args[1]; root <- normalizePath(args[2], winslash='/'); run <- normalizePath(args[3], winslash='/')
.libPaths(c(file.path(run,'R_library'), 'C:/Users/CYZ20/AppData/Local/R/win-library/4.6', .libPaths()))
suppressPackageStartupMessages(library(edgeR))
suppressPackageStartupMessages(library(jsonlite))
options(stringsAsFactors=FALSE, warn=1)
stamp <- function() format(Sys.time(), tz='UTC', usetz=TRUE)
js <- function(x,p) write_json(x,file.path(run,p),pretty=TRUE,auto_unbox=TRUE,na='null',digits=16)
rd <- function(p) read.csv(file.path(root,p),check.names=FALSE,fileEncoding='UTF-8')
td <- file.path(run,'tables'); dir.create(td,showWarnings=FALSE)
wr <- function(x,n) {write.csv(x,file.path(td,paste0(n,'.csv')),row.names=FALSE,na='NA',fileEncoding='UTF-8'); invisible(x)}
bind <- function(x) do.call(rbind,x)
rho <- function(x,y) {k<-is.finite(x)&is.finite(y); if(sum(k)<3 || sd(x[k])==0 || sd(y[k])==0) return(NA_real_); cor(x[k],y[k],method='spearman')}
statsvec <- function(x,y) {k<-is.finite(x)&is.finite(y); nz<-k&x!=0&y!=0; data.frame(n=sum(k),rho=rho(x,y),direction_n=sum(nz),direction_agreement=if(sum(nz))mean(sign(x[nz])==sign(y[nz])) else NA_real_)}
mag <- function(x) data.frame(median_abs=median(abs(x)),q25_abs=unname(quantile(abs(x),.25)),q75_abs=unname(quantile(abs(x),.75)),iqr_signed=IQR(x),zero_fraction=mean(x==0))
if(mode=='preflight') {
 set.seed(147394); z<-matrix(rpois(100*6,20),100,6); y<-calcNormFactors(DGEList(z),method='TMM')
 l<-cpm(y,log=TRUE,prior.count=2); c<-cpm(y,log=FALSE)
 stopifnot(all(dim(l)==c(100,6)),all(is.finite(l)),all(c>=0),abs(prod(y$samples$norm.factors)-1)<1e-10,abs(rho(1:10,10:1)+1)<1e-12)
 stopifnot(max(abs((l[,1]-l[,2])-(l[,3]-l[,2])-(l[,1]-l[,3])))<1e-12)
 js(list(status='PASS',utc=stamp(),real_expression_read=FALSE,R=R.version.string,platform=R.version$platform,locale=Sys.getlocale(),packages=lapply(c('edgeR','limma','locfit','statmod','jsonlite'),function(p)list(package=p,version=as.character(packageVersion(p)),path=find.package(p))),libraries=.libPaths(),threads=Sys.getenv(c('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS')),tests=c('DGEList','TMM','CPM','logCPM_prior2','rank_correlation','contrast_algebra','UTF8_path_write')), 'M0_environment_receipt.json')
 writeLines(capture.output(sessionInfo()),file.path(run,'sessionInfo.txt')); cat('M0 SYNTHETIC PASS\n'); quit(status=0)
}
stopifnot(mode=='analysis',read_json(file.path(run,'M0_environment_receipt.json'))$status=='PASS',!file.exists(file.path(run,'numeric_complete.json')))
prefix <- 'results/tables/HUMAN-GSE253903-GSE147394-COMPETING-REFERENCE-INPUT-DESIGN-01_'
u <- rd(paste0(prefix,'nondefinition_feature_universe_v1.csv'))
labels <- rd(paste0(prefix,'library_count_label_audit_v1.csv'))
stopifnot(nrow(u)==844,!anyDuplicated(u$feature_id),nrow(labels)==18,!anyDuplicated(labels$library),!anyDuplicated(labels$GSM))
src <- file.path(root,'results/HUMAN_GSE253903_GSE147394_COMPETING_REFERENCE_INPUT_DESIGN_01_v1/sources/GSE147394_datamatrix_rawcounts_dataset1.txt.gz')
raw <- read.delim(gzfile(src),check.names=FALSE)
stopifnot(nrow(raw)==58721,ncol(raw)==19,names(raw)[1]=='gene_id')
sourceid <- raw[[1]]; stable <- sub('\\.[0-9]+(?=_|$)','',sourceid,perl=TRUE)
counts <- as.matrix(raw[,-1]); storage.mode(counts)<-'double'; rownames(counts)<-sourceid
stopifnot(all(is.finite(counts)),all(counts>=0),all(counts==floor(counts)),setequal(colnames(counts),labels$library),!anyDuplicated(sourceid),!anyDuplicated(stable))
labels<-labels[match(colnames(counts),labels$library),]
stopifnot(all(labels$donor_id==sub('_.*','',labels$library)),all(labels$author_label==sub('HD[0-9]+_','',labels$library)))
ix<-match(u$reference_source_gene_id,sourceid); stopifnot(!anyNA(ix),all(stable[ix]==u$feature_id))
nonzero<-rowSums(counts)>0
y<-calcNormFactors(DGEList(counts[nonzero,,drop=FALSE]),method='TMM')
lc<-cpm(y,log=TRUE,prior.count=2); cp<-cpm(y,log=FALSE)
cov<-u; cov$total_counts<-rowSums(counts[ix,,drop=FALSE]); cov$nonzero_libraries<-rowSums(counts[ix,,drop=FALSE]>0)
cov$n_libraries_CPM_ge1<-0L
jj<-match(u$reference_source_gene_id,rownames(cp)); nz<-!is.na(jj)
cov$n_libraries_CPM_ge1[nz]<-rowSums(cp[jj[nz],,drop=FALSE]>=1)
cov$eligible<-cov$n_libraries_CPM_ge1>=3
cov$filter_reason<-ifelse(cov$total_counts==0,'SOURCE_ID_ALL_ZERO_NOT_BIOLOGICAL_NEGATIVE',ifelse(cov$eligible,'PASS','CPM_LT1_IN_TOO_MANY_LIBRARIES'))
cov$ribosomal_or_MT<-grepl('^RPL|^RPS|^MT-',cov$submitted_symbol)
wr(cov,'feature_coverage')
stopifnot(sum(cov$eligible)>=100)
qc<-labels; qc$library_size<-y$samples$lib.size; qc$TMM_factor<-y$samples$norm.factors; qc$effective_size<-qc$library_size*qc$TMM_factor; qc$nonzero_features<-colSums(counts>0)
wr(qc,'library_QC')
wr(data.frame(feature_id=u$feature_id,counts[ix,,drop=FALSE],check.names=FALSE),'reference_fixed844_counts')
g<-cov$feature_id[cov$eligible]; sy<-cov$submitted_symbol[cov$eligible]
L<-lc[match(cov$reference_source_gene_id[cov$eligible],rownames(lc)),,drop=FALSE]; rownames(L)<-g
wr(data.frame(feature_id=g,L,check.names=FALSE),'reference_eligible_logCPM')
gs<-list(FULL=seq_along(g),NO_RPL_RPS_MT=which(!grepl('^RPL|^RPS|^MT-',sy)))
defs<-list(TPEX_minus_TCM=c('TPEX','TCM'),TPEX_minus_TSCM=c('TPEX','TSCM'),TSCM_minus_TCM=c('TSCM','TCM'),TEM_minus_TCM=c('TEM','TCM'))
D<-list(); long<-list()
for(a in names(defs)) {
 ds<-if(a=='TEM_minus_TCM')c('HD2','HD3','HD5') else paste0('HD',1:5)
 D[[a]]<-sapply(ds,function(d)L[,paste(d,defs[[a]][1],sep='_')]-L[,paste(d,defs[[a]][2],sep='_')]); rownames(D[[a]])<-g
 for(d in ds) long[[length(long)+1]]<-data.frame(feature_id=g,submitted_symbol=sy,axis=a,donor=d,delta_logCPM=D[[a]][,d])
}
common<-c('HD2','HD3','HD5')
D$TPEX_minus_TEM<-D$TPEX_minus_TCM[,common]-D$TEM_minus_TCM[,common]
err<-sapply(common,function(d)max(abs(D$TPEX_minus_TEM[,d]-(L[,paste0(d,'_TPEX')]-L[,paste0(d,'_TEM')]))))
wr(data.frame(donor=common,max_algebra_error=err,pass=err<1e-12),'TPEX_minus_TEM_algebra')
for(d in common)long[[length(long)+1]]<-data.frame(feature_id=g,submitted_symbol=sy,axis='TPEX_minus_TEM',donor=d,delta_logCPM=D$TPEX_minus_TEM[,d])
wr(bind(long),'reference_gene_contrasts')
coh<-mags<-dirg<-list()
for(s in names(gs))for(a in names(D)) {
 X<-D[[a]][gs[[s]],,drop=FALSE]
 for(d in colnames(X)) {
  others<-rowMeans(X[,colnames(X)!=d,drop=FALSE]); coh[[length(coh)+1]]<-cbind(data.frame(gene_set=s,axis=a,donor=d),statsvec(X[,d],others))
  mags[[length(mags)+1]]<-cbind(data.frame(gene_set=s,axis=a,unit=d),mag(X[,d]))
 }
 mu<-rowMeans(X); mags[[length(mags)+1]]<-cbind(data.frame(gene_set=s,axis=a,unit='EQUAL_DONOR_MEAN'),mag(mu))
 dirg[[length(dirg)+1]]<-data.frame(gene_set=s,axis=a,feature_id=rownames(X),mean_delta=mu,n_positive=rowSums(X>0),n_negative=rowSums(X<0),n_zero=rowSums(X==0),n_donors=ncol(X),fraction_matches_mean=rowMeans(sign(X)==sign(mu)))
}
wr(bind(coh),'reference_axis_coherence');wr(bind(mags),'reference_axis_magnitude');wr(bind(dirg),'reference_gene_direction')
rf<-list.files(td,full.names=TRUE);js(list(utc=stamp(),query_effect_read=FALSE,files=as.list(tools::md5sum(rf)),reference_only_complete=TRUE,normalization_runs=1),'reference_only_seal.json')
cat('REFERENCE DIAGNOSTICS SEALED BEFORE QUERY READ\n')
# All query effects below are existing frozen results. No fit, score or membership operation.
qp<-'results/tables/HUMAN-GSE253903-C1-REFERENCE-COMPOSITION-SENSITIVITY-01_U_primary_'
op<-'results/HUMAN_GSE253903_PATIENT_STATE_FUNCTION_01_v1/run01/remote/analysis/workers/LOO_5/'
qe<-list(U=rd(paste0(qp,'all_gene_effects_v1.csv')),CplusU=rd(paste0(op,'all_gene_effects.csv')))
qd<-list(U=rd(paste0(qp,'patient_paired_logCPM_delta_v1.csv')),CplusU=rd(paste0(op,'patient_paired_logCPM_delta.csv')))
expected<-paste0('GSE253903::carotid_',c(9,13,15,16,18,19))
Q<-P<-list()
for(q in names(qe)) {
 stopifnot(!anyDuplicated(qe[[q]]$feature_id),!anyDuplicated(qd[[q]]$feature_id),all(u$feature_id %in% qe[[q]]$feature_id),all(u$feature_id %in% qd[[q]]$feature_id),setequal(names(qd[[q]])[-1],expected))
 Q[[q]]<-qe[[q]]$logFC[match(g,qe[[q]]$feature_id)]
 P[[q]]<-as.matrix(qd[[q]][match(g,qd[[q]]$feature_id),expected]);rownames(P[[q]])<-g
 stopifnot(all(is.finite(Q[[q]])),all(is.finite(P[[q]])),all(qe[[q]]$estimable[match(g,qe[[q]]$feature_id)]))
 wr(data.frame(feature_id=g,submitted_symbol=sy,frozen_logFC=Q[[q]],P[[q]],check.names=FALSE),paste0('query_vectors_',q))
}
summary<-pair<-individual<-loo<-qmag<-comp<-direct<-list()
addcomp<-function(q,s,kind,id,V,X,Z){
 r1<-rho(V,X);r2<-rho(V,Z)
 comp[[length(comp)+1]]<<-data.frame(query=q,gene_set=s,unit_type=kind,unit=id,n=length(V),rho_TPEX3=r1,rho_TEM3=r2,Delta_rho=r1-r2,rho_TPEX_minus_TEM=rho(V,X-Z))
}
for(q in names(Q))for(s in names(gs)) {
 k<-gs[[s]]; v<-Q[[q]][k]; p<-P[[q]][k,,drop=FALSE]
 qmag[[length(qmag)+1]]<-cbind(data.frame(query=q,gene_set=s,unit='FROZEN_FITTED_LOGFC'),mag(v))
 for(a in names(D)) {
  X<-D[[a]][k,,drop=FALSE]; m<-rowMeans(X)
  z<-cbind(data.frame(query=q,gene_set=s,axis=a),statsvec(v,m)); summary[[length(summary)+1]]<-z
  stopifnot(is.finite(z$rho))
  for(d in colnames(X)) {
   individual[[length(individual)+1]]<-cbind(data.frame(query=q,gene_set=s,axis=a,unit_type='REFERENCE_DONOR_VS_FITTED_QUERY',unit=d),statsvec(v,X[,d]))
   loo[[length(loo)+1]]<-cbind(data.frame(query=q,gene_set=s,axis=a,type='REFERENCE_DONOR_LOO',omitted=d),statsvec(v,rowMeans(X[,colnames(X)!=d,drop=FALSE])))
   for(h in colnames(p))pair[[length(pair)+1]]<-cbind(data.frame(query=q,gene_set=s,axis=a,patient=h,donor=d,independence='CROSSED_DEPENDENT_GRID_NOT_REPLICATES'),statsvec(p[,h],X[,d]))
  }
  for(h in colnames(p)) {
   individual[[length(individual)+1]]<-cbind(data.frame(query=q,gene_set=s,axis=a,unit_type='QUERY_PATIENT_VS_REFERENCE_MEAN',unit=h),statsvec(p[,h],m))
   loo[[length(loo)+1]]<-cbind(data.frame(query=q,gene_set=s,axis=a,type='QUERY_PATIENT_LOO_ARITHMETIC_NOT_REFIT',omitted=h),statsvec(rowMeans(p[,colnames(p)!=h,drop=FALSE]),m))
  }
 }
 X<-D$TPEX_minus_TCM[k,common,drop=FALSE]; Z<-D$TEM_minus_TCM[k,common,drop=FALSE]
 addcomp(q,s,'FROZEN_FITTED_QUERY','ALL',v,rowMeans(X),rowMeans(Z))
 for(d in common)addcomp(q,s,'REFERENCE_DONOR',d,v,X[,d],Z[,d])
 for(h in colnames(p))addcomp(q,s,'QUERY_PATIENT',h,p[,h],rowMeans(X),rowMeans(Z))
 for(h in colnames(p))for(d in common)addcomp(q,s,'CROSSED_DEPENDENT_GRID',paste(h,d,sep='|'),p[,h],X[,d],Z[,d])
}
S<-bind(summary);I<-bind(individual);B<-bind(loo);C<-bind(comp)
wr(S,'query_axis_summary');wr(bind(pair),'patient_by_donor');wr(I,'individual_direction');wr(B,'leave_one_out_descriptive');wr(bind(qmag),'query_magnitude');wr(C,'common3_axis_competition')
wr(S[S$axis=='TPEX_minus_TEM',],'TPEX_minus_TEM_derived_check')
sens<-merge(S[S$gene_set=='FULL',],S[S$gene_set=='NO_RPL_RPS_MT',],by=c('query','axis'),suffixes=c('_full','_removed'))
sens$rho_change<-sens$rho_removed-sens$rho_full;sens$direction_agreement_change<-sens$direction_agreement_removed-sens$direction_agreement_full
wr(sens,'gene_class_sensitivity')
cs<-merge(S[S$query=='U',],S[S$query=='CplusU',],by=c('gene_set','axis'),suffixes=c('_U','_CplusU'));cs$rho_change<-cs$rho_U-cs$rho_CplusU
wr(cs,'reference_composition_sensitivity')
orig<-rd('results/tables/HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01_primary_all_gene_effects_v1.csv')
r19<-orig[orig$report_flag %in% TRUE,c('feature_id','submitted_symbol','logFC','FDR')];stopifnot(nrow(r19)==19,all(r19$feature_id %in% u$feature_id))
r19$eligible<-cov$eligible[match(r19$feature_id,cov$feature_id)]
for(q in names(qe))r19[[paste0(q,'_frozen_logFC')]]<-qe[[q]]$logFC[match(r19$feature_id,qe[[q]]$feature_id)]
for(a in names(D))r19[[a]]<-rowMeans(D[[a]])[match(r19$feature_id,g)]
wr(r19,'report19_annotations_only')
check<-list()
for(a in c('TPEX_minus_TCM','TPEX_minus_TSCM')) {
 getr<-function(q,s)S$rho[S$query==q&S$gene_set==s&S$axis==a]
 ir<-I[I$query=='U'&I$gene_set=='FULL'&I$axis==a,]
 dr<-ir$rho[ir$unit_type=='REFERENCE_DONOR_VS_FITTED_QUERY'];pr<-ir$rho[ir$unit_type=='QUERY_PATIENT_VS_REFERENCE_MEAN']
 lr<-B$rho[B$query=='U'&B$gene_set=='FULL'&B$axis==a&B$type=='REFERENCE_DONOR_LOO']
 sg<-sign(getr('U','FULL'))
 check[[length(check)+1]]<-data.frame(axis=a,rho_U=getr('U','FULL'),donors_positive=sum(dr>0),donors_negative=sum(dr<0),patients_positive=sum(pr>0),patients_negative=sum(pr<0),reference_LOO_same_sign=all(sign(lr)==sg),noRPL_RPS_MT_same_sign=sign(getr('U','NO_RPL_RPS_MT'))==sg,old_CplusU_same_sign=sign(getr('CplusU','FULL'))==sg,positive_consistency=getr('U','FULL')>0&&sum(dr>0)>=4&&sum(pr>0)>=5&&all(lr>0)&&getr('U','NO_RPL_RPS_MT')>0&&getr('CplusU','FULL')>=0,negative_consistency=getr('U','FULL')<0&&sum(dr<0)>=4&&sum(pr<0)>=5&&all(lr<0)&&getr('U','NO_RPL_RPS_MT')<0&&getr('CplusU','FULL')<=0)
}
K<-bind(check);wr(K,'preregistered_directional_checks')
grade<-if(all(K$positive_consistency))'REFERENCE_AXIS_COMPATIBILITY_ONLY' else if(all(K$negative_consistency))'OPPOSITE_TO_AUTHOR_TPEX_CONTRAST / EARLY_MEMORY_SIDE_COMPATIBLE' else if(any(!K$noRPL_RPS_MT_same_sign)|any(!K$old_CplusU_same_sign)|any(K$donors_positive>0&K$donors_negative>0)|any(K$patients_positive>0&K$patients_negative>0))'CONTEXT_OR_COMPOSITION_DEPENDENT' else 'NO_ADDITIONAL_DISCRIMINATION'
js(list(status='NUMERIC_STAGES_COMPLETE',utc=stamp(),eligible_genes=length(g),noRPL_RPS_MT_genes=length(gs$NO_RPL_RPS_MT),grade=grade,query_model_refit=FALSE,mapping=FALSE,candidate_selection=FALSE,reference_normalization_runs=1,reference_donors=5,TEM_donors=3,query_patients=6,scientific_interpretation='AWAITING_CONTROLLER_REVIEW'),'numeric_complete.json')
cat('NUMERIC COMPLETE',grade,'\n')
