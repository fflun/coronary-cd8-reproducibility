args<-commandArgs(TRUE); phase<-args[1]; out<-normalizePath(args[2]); setwd(out)
options(warn=1); Sys.setenv(OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,MKL_NUM_THREADS=1)
oldlib<-'/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1/results/MA_S1_v1/run01/report/task_library'
lib<-file.path(out,'task_library');dir.create(lib,showWarnings=FALSE)
.libPaths(c(lib,oldlib,.libPaths()))
if(phase=='preflight' && !dir.exists(file.path(lib,'UCell'))){
 cache<-file.path(dirname(oldlib),'UCell_2.14.0.tar.gz')
 stopifnot(file.exists(cache));install.packages(cache,repos=NULL,type='source',lib=lib)
}
suppressPackageStartupMessages({library(UCell);library(Matrix);library(SeuratObject);library(data.table);library(jsonlite);library(digest)})
data.table::setDTthreads(1);set.seed(20261021)
cfg<-fromJSON('config.json',simplifyVector=TRUE)
features<-lapply(cfg$programs,as.character)
score<-function(m,ncores=2L)UCell::ScoreSignatures_UCell(matrix=m,features=features,maxRank=1500L,w_neg=1,name='_UCell',assay='counts',chunk.size=100L,missing_genes='skip',BPPARAM=NULL,ncores=ncores,ties.method='average',force.gc=FALSE)
check<-function(ok,label){if(!isTRUE(ok))stop(paste('CHECK_FAIL',label));cat('PASS',label,'\n')}
if(phase=='preflight'){
 check(as.character(packageVersion('UCell'))=='2.14.0','official_version')
 m<-matrix(0,nrow=2000,ncol=8,dimnames=list(c(unique(unlist(features)),paste0('synthetic_',seq_len(2000-length(unique(unlist(features)))))),paste0('cell',1:8)))
 m[features$stem_related,c(1,3)]<-20;m[features$cytotoxic,c(2,4)]<-20
 a<-score(Matrix(m,sparse=TRUE),1L);b<-score(Matrix(m,sparse=TRUE),2L)
 check(identical(rownames(a),colnames(m)),'cell_order');check(isTRUE(all.equal(a,b)),'serial_parallel_identical')
 check(all(is.finite(as.matrix(a)))&&all(a>=0)&all(a<=1),'bounded_finite')
 check(a[1,'stem_related_UCell']>a[2,'stem_related_UCell'],'known_direction')
 check(a[1,'stem_related_UCell']==a[3,'stem_related_UCell'],'tie_cells')
 manual<-function(x,gg){rr<-rank(-x,ties.method='average');names(rr)<-rownames(m);n<-length(gg);1-(sum(pmin(rr[gg],1500))-n*(n+1)/2)/(n*1500-n*(n+1)/2)}
 check(abs(manual(m[,1],features$stem_related)-a[1,'stem_related_UCell'])<1e-10,'independent_formula')
 check(length(features$proliferation)==23&&length(features$stem_related)==4&&length(features$cytotoxic)==6&&length(features$exhaustion)==7,'source_sets')
 capture.output(formals(UCell::ScoreSignatures_UCell),file='UCell_formals.txt')
 capture.output(get('u_stat',asNamespace('UCell')),file='UCell_stat_source.txt')
 capture.output(sessionInfo(),file='sessionInfo.txt')
 write_json(list(status='PREFLIGHT_PASS',science_input_read=FALSE,UCell=as.character(packageVersion('UCell')),UCell_path=find.package('UCell'),cache_sha256=digest(file=file.path(dirname(oldlib),'UCell_2.14.0.tar.gz'),algo='sha256'),tests=c('version','order','parallel','range','direction','ties','gene_sets')), 'preflight.json',auto_unbox=TRUE,pretty=TRUE)
 quit(status=0)
}
check(phase=='compute'&&file.exists('preflight.json'),'preflight_required')
check(!file.exists('numeric_complete.json')&&!file.exists('science_started.json'),'no_duplicate_run')
source<-cfg$expression_path
pre<-digest(file=source,algo='sha256');check(pre==cfg$expression_sha256,'expression_hash')
write_json(list(start=as.character(Sys.time()),pid=Sys.getpid(),source_sha256=pre),'science_started.json',auto_unbox=TRUE)
o<-readRDS(source); check(validObject(o),'valid_object')
c<-LayerData(o,assay='RNA',layer='counts');d<-LayerData(o,assay='RNA',layer='data')
meta<-fread('metadata.csv'); check(nrow(c)==13777&&ncol(c)==16323,'matrix_shape')
check(!anyDuplicated(meta$barcode)&&setequal(meta$barcode,colnames(c)),'barcode_closure')
check(identical(dimnames(c),dimnames(d)),'layers_keys')
meta<-meta[match(colnames(c),barcode)];check(identical(meta$barcode,colnames(c)),'metadata_order')
meta[,nCount_RNA:=as.numeric(o[[]][barcode,'nCount_RNA'])];meta[,nFeature_RNA:=as.numeric(o[[]][barcode,'nFeature_RNA'])]
check(length(unique(meta$working_cluster))==15,'fifteen_groups')
check(sum(meta$in_candidate127)==127&&sum(meta$in_supporting473)==473&&!any(meta$in_candidate127&meta$in_supporting473),'historical_membership')
genes<-unique(c(cfg$panel,unlist(features)))
cover<-rbindlist(lapply(names(features),function(p)data.table(program=p,gene=features[[p]],present=features[[p]]%in%rownames(c))))
fwrite(cover,'program_coverage.csv');fwrite(data.table(gene=genes,present=genes%in%rownames(c)), 'marker_coverage.csv')
z<-score(c,2L);check(identical(rownames(z),meta$barcode),'score_keys');check(all(is.finite(as.matrix(z)))&&all(z>=0)&all(z<=1),'score_finite')
sc<-cbind(meta,as.data.table(z));fwrite(sc,'cell_scores.csv')
present<-genes[genes%in%rownames(c)]
v<-rbindlist(lapply(present,function(g)data.table(barcode=meta$barcode,gene=g,count=as.numeric(c[g,]),data=as.numeric(d[g,]))))
fwrite(v,'cell_marker_values.csv.gz')
v<-merge(v,meta[,.(barcode,working_cluster,dataset,sample_id,nCount_RNA,nFeature_RNA)],by='barcode',sort=FALSE)
summarize<-function(dt,keys)dt[,.(n=.N,n_detected=sum(count>0),fraction_detected=mean(count>0),mean_log=mean(data),median_log=median(data),mean_count=mean(count),median_count=median(count)),by=keys]
fwrite(summarize(v,c('working_cluster','gene')),'group_markers.csv')
fwrite(summarize(v,c('dataset','working_cluster','gene')),'source_group_markers.csv')
fwrite(summarize(v,c('dataset','sample_id','working_cluster','gene')),'sample_group_markers.csv')
long<-melt(sc,id.vars=c('barcode','working_cluster','dataset','sample_id'),measure.vars=colnames(z),variable.name='program',value.name='score')
ss<-function(keys)long[,.(n=.N,median=median(score),mean=mean(score),q25=quantile(score,.25),q75=quantile(score,.75)),by=keys]
fwrite(ss(c('working_cluster','program')),'group_scores.csv');fwrite(ss(c('dataset','working_cluster','program')),'source_group_scores.csv');fwrite(ss(c('dataset','sample_id','working_cluster','program')),'sample_group_scores.csv')
fwrite(meta[,.(n=.N,nCount_median=median(nCount_RNA),nFeature_median=median(nFeature_RNA)),by=.(dataset,sample_id,working_cluster)],'source_sample_coverage.csv')
# Check selected scores against the exposed official statistic, not a second score call.
selected<-unique(c(1L,seq(100L,ncol(c),length.out=14L)));selected<-as.integer(selected)
checks<-rbindlist(lapply(selected,function(j){r<-rank(-as.numeric(c[,j]),ties.method='average');names(r)<-rownames(c);r[r>1500]<-1501
 rbindlist(lapply(names(features),function(p){gg<-intersect(features[[p]],names(r));n<-length(gg);u<-1-(sum(pmin(r[gg],1500))-n*(n+1)/2)/(n*1500-n*(n+1)/2);data.table(barcode=colnames(c)[j],program=p,official=as.numeric(z[j,paste0(p,'_UCell')]),recomputed=as.numeric(u))}))}))
fwrite(checks,'spotcheck_scores.csv');check(max(abs(checks$official-checks$recomputed))<1e-10,'rank_stat_spotcheck')
post<-digest(file=source,algo='sha256');check(pre==post,'source_unchanged')
write_json(list(status='NUMERIC_COMPLETE',cells=nrow(meta),groups=15,source_pre=pre,source_post=post,UCell='2.14.0',workers=2,inner_threads=1,rank_background=nrow(c),sample37_retained=sum(meta$sample_id=='sample37'),candidate127=sum(meta$in_candidate127),supporting473=sum(meta$in_supporting473),cell_order_unchanged=TRUE),'numeric_complete.json',auto_unbox=TRUE,pretty=TRUE)
