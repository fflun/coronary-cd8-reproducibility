args<-commandArgs(TRUE);run<-args[1];lib<-file.path(run,'environment/R-library');dir.create(lib,recursive=TRUE,showWarnings=FALSE);.libPaths(c(lib,.libPaths()))
options(warn=1,repos=c(CRAN='https://cloud.r-project.org'),Ncpus=1)
Sys.setenv(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',MAKEFLAGS='-j1')
savej<-function(x,n)jsonlite::write_json(x,file.path(run,if(startsWith(n,'logs/'))paste0('env_ir2/resume01/version01/',n) else n),auto_unbox=TRUE,pretty=TRUE,na='null',null='null')
csv<-function(x,n)write.csv(x,file.path(run,n),row.names=FALSE,na='NA')
phase<-'environment'
tryCatch({
 stopifnot(file.exists(file.path(run,'env_ir2/resume01/version01/preflight/environment_load_pass.json')))
 suppressPackageStartupMessages(library(ProjecTILs));suppressPackageStartupMessages(library(Seurat));suppressPackageStartupMessages(library(Matrix))
 stopifnot(as.character(packageVersion('ProjecTILs'))=='3.7.0',startsWith(find.package('ProjecTILs'),lib))
 phase<-'toy'
 original<-ProjecTILs::cellstate.predict
 capture.env<-new.env(parent=emptyenv());hookenv<-new.env(parent=environment(original));hookenv$.capture_sink<-capture.env
 hooked<-original;environment(hooked)<-hookenv
 parts<-as.list(body(original));whichpart<-which(vapply(parts,function(x)identical(x,quote(rownames(comb.nn) <- row.names(ext.nn))),TRUE));stopifnot(length(whichpart)==1)
 insertion<-quote(.capture_sink$last <- list(comb.nn=comb.nn,nn.toref=nn.toref,nn.self=nn.self,labels=labels,levs=levs,query_order=row.names(query.space)))
 body(hooked)<-as.call(append(parts,list(insertion),after=whichpart))
 writeLines(deparse(original),file.path(run,'preflight/author_cellstate_predict.R'));writeLines(deparse(hooked),file.path(run,'preflight/hooked_cellstate_predict.R'))
 # Assert installed body equals same-commit source, not just version number.
 expr<-parse(file.path(run,'sources/pinned_main.R'));sourceexpr<-Filter(function(x)is.call(x)&&as.character(x[[1]])=='<-'&&identical(x[[2]],as.name('cellstate.predict')),as.list(expr));stopifnot(length(sourceexpr)==1)
 officialenv<-new.env(parent=environment(original));eval(sourceexpr[[1]],officialenv)
 stopifnot(identical(body(original),body(officialenv$cellstate.predict)),identical(formals(original),formals(officialenv$cellstate.predict)))
 toyobj<-function(coords,prefix){rownames(coords)<-paste0(prefix,seq_len(nrow(coords)));colnames(coords)<-paste0('PC_',seq_len(ncol(coords)));m<-matrix(1,nrow=3,ncol=nrow(coords),dimnames=list(c('G1','G2','G3'),rownames(coords)));o<-CreateSeuratObject(counts=m);o[['pca']]<-CreateDimReducObject(embeddings=coords,key='PC_',assay='RNA');o}
 set.seed(20260911);rc<-matrix(rnorm(60),ncol=2);qc<-matrix(rnorm(16),ncol=2)
 cases<-list(general=list(r=rc,q=qc,k=5,conf=.2,labs=rep(c('A','B','C'),10)),tie=list(r=matrix(c(-1,1,0,0),ncol=2),q=matrix(0,8,2),k=2,conf=.2,labs=c('A','B')),low_support=list(r=rc,q=qc,k=5,conf=.95,labs=rep(c('A','B','C'),10)),small_query=list(r=rc,q=matrix(c(0,0),nrow=1),k=5,conf=.2,labs=rep(c('A','B','C'),10)))
 toys<-list()
 for(n in names(cases)){
  z<-cases[[n]];r<-toyobj(z$r,'R');q<-toyobj(z$q,'Q');r$functional.cluster<-factor(z$labs)
  set.seed(20260911);a<-tryCatch(original(r,q,ndim=2,k=z$k,min.confidence=z$conf),error=function(e)conditionMessage(e));sa<-.Random.seed
  set.seed(20260911);b<-tryCatch(hooked(r,q,ndim=2,k=z$k,min.confidence=z$conf),error=function(e)conditionMessage(e));sb<-.Random.seed
  err<-is.character(a);eq<-if(err)identical(a,b) else identical(a$functional.cluster,b$functional.cluster)&&identical(a$functional.cluster.conf,b$functional.cluster.conf)
  if(n!='small_query' && (err || is.character(b)))stop(paste('REQUIRED_TOY_CALL_FAILED',n,if(err)a else b));stopifnot(eq,identical(sa,sb))
  supportok<-if(err)NA else all(abs(colSums(capture.env$last$comb.nn)-1)<1e-12)
  if(!err)stopifnot(supportok)
  toys[[n]]<-data.frame(case=n,author_and_hook_equal=eq,RNG_equal=identical(sa,sb),same_error=err,author_error=if(err)a else NA,support_sums_one=supportok,NA_n=if(err)NA else sum(is.na(a$functional.cluster)),top_tie_n=if(err)NA else sum(apply(capture.env$last$comb.nn,2,function(x)sum(abs(x-max(x))<=1e-12)>1)))
 }
 csv(do.call(rbind,toys),'preflight/toy_equivalence.csv')
 # Long-field/NA/exception-export smoke test; no real cell content.
 toytable<-data.frame(id=c('a','b'),value=c(NA,0),long=c(paste(rep('x',150000),collapse=''),'none'))
 csv(toytable,'preflight/toy_csv.csv');back<-read.csv(file.path(run,'preflight/toy_csv.csv'));stopifnot(is.na(back$value[1]),back$value[2]==0,nchar(back$long[1])==150000)
 savej(list(status='PASS',class_hook_equal=TRUE,CSV_longfield_and_NA=TRUE,project_reads=0,reference_reads=0),'preflight/toy_pass.json')

 phase<-'projection_toy'
 data('Hs2Mm.convert.table',package='ProjecTILs')
 tg<-head(setdiff(unique(na.omit(Hs2Mm.convert.table$Gene.HS)),Hs2Mm.convert.table$Gene.MM),200)
 set.seed(20260911);tc<-matrix(rpois(length(tg)*240,4),nrow=length(tg),dimnames=list(tg,paste0('TOY',seq_len(240))))
 tr<-CreateSeuratObject(counts=tc[,1:120]);tr<-NormalizeData(tr,verbose=FALSE);tr[['integrated']]<-CreateAssayObject(data=GetAssayData(tr,assay='RNA',layer='data'))
 DefaultAssay(tr)<-'integrated';VariableFeatures(tr)<-tg;tr<-ProjecTILs:::prcomp_seurat(tr,assay='integrated',ndim=50)
 tr@misc$umap_object<-ProjecTILs:::run.umap.2(tr@misc$pca_object,ndim=50,seed=20260911)
 tr[['umap']]<-CreateDimReducObject(embeddings=tr@misc$umap_object$layout,key='UMAP_',assay='integrated');tr$functional.cluster<-factor(rep(c('A','B','C'),40))
 tq<-CreateSeuratObject(counts=tc[,121:240]);tq<-NormalizeData(tq,verbose=FALSE)
 set.seed(20260911)
 tp<-ProjecTILs::make.projection(tq,ref=tr,query.assay='RNA',filter.cells=FALSE,direct.projection=FALSE,STACAS.anchor.coverage=.7,STACAS.correction.scale=100,STACAS.k.anchor=5,STACAS.k.weight='max',skip.normalize=TRUE,fast.umap.predict=FALSE,ncores=1)
 stopifnot(!is.null(tp),identical(colnames(tp),colnames(tq)),all(is.finite(Embeddings(tp,'pca'))),all(is.finite(Embeddings(tp,'umap'))))
 set.seed(20260911);tp<-original(tr,tp,ndim=50,k=5,min.confidence=.2,nn.decay=.1)
 stopifnot(length(tp$functional.cluster)==120)
 savej(list(status='PASS',synthetic_only=TRUE,query_n=120,reference_n=120,ndim=50,real_RDS_reads=0),'env_ir2/resume01/version01/preflight/environment_preflight_pass.json')
 rm(tc,tr,tq,tp);gc()

 phase<-'input'
 qpath<-'__MACHINE_ROOT_TO_CONFIGURE__/coronary_Tcell/atlas/objects/atlas_CD8_only_provisional_v1.rds';rpath<-'__MACHINE_ROOT_TO_CONFIGURE__/coronary_Tcell/atlas/data/references/HUMAN_CD8_STATE_REFERENCE_01_v1/R1/CD8T_human_ref_v1.rds'
 hq<-digest::digest(file=qpath,algo='sha256');hr<-digest::digest(file=rpath,algo='sha256')
 stopifnot(hq=='52cf5371482f82c5d12d9af7dd782252395f3ef00e100611893b40808a134634',hr=='03516ffdb30b6a217cae28e7988be433169731b2e1169f610bbe12b8384aee99')
 savej(list(query_sha256=hq,reference_sha256=hr,read_count_before=0,cache_basis='Linked prior manifests contain93gene values only, no verified complete13777x16323 counts/data cache; canonical source required'),'input/source_pre.json')
 qorig<-readRDS(qpath);savej(list(query_reads=1,reference_reads=0,pid=Sys.getpid()),'input/query_read_receipt.json');ref<-readRDS(rpath)
 savej(list(query_reads=1,reference_reads=1,pid=Sys.getpid()),'input/read_receipt.json')
 counts<-LayerData(qorig[['RNA']],layer='counts');dat<-LayerData(qorig[['RNA']],layer='data');barcodes<-colnames(qorig)
 stopifnot(identical(dim(counts),c(13777L,16323L)),identical(dim(dat),dim(counts)),identical(dimnames(counts),dimnames(dat)),all(is.finite(dat@x)),all(is.finite(counts@x)),!anyDuplicated(barcodes))
 side<-read.csv(file.path(run,'input/descriptive_anchor.csv'),check.names=FALSE,stringsAsFactors=FALSE);mem<-read.csv(file.path(run,'input/legacy_membership_crosswalk.csv'),stringsAsFactors=FALSE)
 stopifnot(setequal(barcodes,side$barcode),setequal(barcodes,mem$barcode),nrow(side)==16323,nrow(mem)==16323,length(unique(side$cluster))==11,sum(mem$legacy_membership=='candidate127')==127,sum(mem$legacy_membership=='supporting473')==473)
 side<-side[match(barcodes,side$barcode),];rownames(side)<-barcodes
 nameslock<-read.csv(file.path(run,'preflight/full_feature_names_lock.csv'),stringsAsFactors=FALSE);stopifnot(identical(rownames(dat),nameslock$original_feature))
 matrix_hash<-function(m)digest::digest(list(dim=dim(m),i=m@i,p=m@p,x=m@x),algo='sha256')
 before<-list(counts=matrix_hash(counts),data=matrix_hash(dat));rs1<-Matrix::rowSums(counts);rs2<-Matrix::rowSums(dat)
 rownames(counts)<-nameslock$adapted_feature;rownames(dat)<-nameslock$adapted_feature
 after<-list(counts=matrix_hash(counts),data=matrix_hash(dat));stopifnot(identical(before,after),identical(unname(rs1),unname(Matrix::rowSums(counts))),identical(unname(rs2),unname(Matrix::rowSums(dat))),!anyDuplicated(rownames(dat)))
 query<-CreateSeuratObject(counts=counts,meta.data=side);query<-SetAssayData(query,layer='data',new.data=dat);rm(qorig,counts,dat);gc()
 stopifnot(identical(colnames(query),barcodes),ncol(ref)==10045,ncol(ref@misc$umap_object$data)==50)
 data('Hs2Mm.convert.table',package='ProjecTILs');spq<-ProjecTILs:::get.species(rownames(query),Hs2Mm.convert.table);spr<-ProjecTILs:::get.species(rownames(ref),Hs2Mm.convert.table);stopifnot(spq$species=='human',spr$species=='human')
 csv(data.frame(barcode=barcodes),'input/query_barcode_order_lock.csv');csv(data.frame(feature=rownames(query)),'input/adapted_features.csv')
 shared<-intersect(VariableFeatures(ref),rownames(query));csv(data.frame(feature=shared),'input/genes4integration.csv')
 savej(list(before=before,after=after,row_totals_unchanged=TRUE,feature_n=13777,cells=16323,shared_reference_features=length(shared),reference_feature_denominator=length(VariableFeatures(ref)),species_query=spq,species_reference=spr),'input/adaptation_integrity.json')
 params<-list(seed=20260911,query_cells=16323,query_joint=TRUE,ndim=50,filter.cells=FALSE,query.assay='RNA',direct.projection=FALSE,STACAS.anchor.coverage=.7,STACAS.correction.scale=100,STACAS.k.anchor=5,STACAS.k.weight='max',skip.normalize=TRUE,fast.umap.predict=FALSE,ncores=1,k=5,min.confidence=.2,nn.decay=.1,labels.col='functional.cluster')
 savej(list(status='M0_LOCKED_BEFORE_PREDICTION',resume_implementation_sha256=digest::digest(file=file.path(run,'env_ir2/resume01/version01/scripts/science.R'),algo='sha256'),environment_preflight_pass=TRUE,utc=as.character(Sys.time()),params=params,query_sha256=hq,reference_sha256=hr,gene_name_lock_sha256=digest::digest(file=file.path(run,'preflight/gene_name_adaptation_lock.json'),algo='sha256'),author_function_sha256=digest::digest(deparse(original),algo='sha256'),hook_function_sha256=digest::digest(deparse(hooked),algo='sha256'),toy_pass=TRUE,query_values_unchanged=TRUE,ProjecTILs_pin='1159e1778820180fd0233bbfc0d7f296e35bd25f'),'implementation_and_input_lock.json')
 saveRDS(list(query=query,ref=ref),file.path(run,'env_ir2/resume01/version01/input_checkpoint.rds'),compress=FALSE)
 phase<-'projection';savej(list(phase=phase,pid=Sys.getpid()),'mapping/start.json')
 set.seed(20260911)
 projected<-ProjecTILs::make.projection(query,ref=ref,query.assay='RNA',filter.cells=FALSE,direct.projection=FALSE,STACAS.anchor.coverage=.7,STACAS.correction.scale=100,STACAS.k.anchor=5,STACAS.k.weight='max',skip.normalize=TRUE,fast.umap.predict=FALSE,ncores=1)
 stopifnot(!is.null(projected),ncol(projected)==16323,identical(colnames(projected),barcodes))
 saveRDS(list(projected=projected,ref=ref),file.path(run,'env_ir2/resume01/version01/projected_checkpoint.rds'),compress=FALSE)
 # Small numerical checkpoint, not an unnecessary copy of expression objects.
 csv(data.frame(barcode=barcodes,Embeddings(projected,'pca'),check.names=FALSE),'mapping/query_pca.csv')
 csv(data.frame(barcode=barcodes,Embeddings(projected,'umap'),check.names=FALSE),'mapping/query_umap.csv')
 csv(data.frame(reference_barcode=colnames(ref),label=ref$functional.cluster,Embeddings(ref,'umap'),check.names=FALSE),'mapping/reference_umap.csv')
 savej(as.list(ref@misc$atlas.palette),'mapping/reference_palette.json')
 phase<-'classification';set.seed(20260911)
 predicted<-hooked(ref,projected,reduction='pca',ndim=50,k=5,min.confidence=.2,nn.decay=.1,labels.col='functional.cluster')
 cap<-capture.env$last;stopifnot(identical(cap$query_order,barcodes),all(abs(colSums(cap$comb.nn)-1)<1e-12))
 mat<-t(cap$comb.nn);ord<-t(apply(mat,1,function(x)order(-x,seq_along(x))));top1<-ord[,1];top2<-ord[,2];i<-seq_len(nrow(mat));v1<-mat[cbind(i,top1)];v2<-mat[cbind(i,top2)];ties<-apply(mat,1,function(x)paste(colnames(mat)[abs(x-max(x))<=1e-12],collapse=';'))
 rawlabel<-colnames(mat)[top1];stopifnot(identical(is.na(predicted$functional.cluster),v1<.2),all(as.character(predicted$functional.cluster)[v1>=.2]==rawlabel[v1>=.2]),all(abs(predicted$functional.cluster.conf[v1>=.2]-v1[v1>=.2])<1e-12))
 predictions<-data.frame(barcode=barcodes,author_label=as.character(predicted$functional.cluster),author_confidence=predicted$functional.cluster.conf,raw_top1=rawlabel,top1_support=v1,top2=colnames(mat)[top2],top2_support=v2,margin=v1-v2,top_tie=grepl(';',ties,fixed=TRUE),tie_labels=ties,reference_distance_min=apply(cap$nn.toref$distance,1,min),reference_distance_mean=rowMeans(cap$nn.toref$distance),reference_distance_median=apply(cap$nn.toref$distance,1,median),OOD_status='NOT_CALIBRATED',check.names=FALSE)
 csv(predictions,'mapping/author_predictions.csv');csv(data.frame(barcode=barcodes,mat,check.names=FALSE),'mapping/class_support.csv')
 csv(data.frame(barcode=barcodes,cap$nn.toref$index,check.names=FALSE),'mapping/nn_toref_indices.csv');csv(data.frame(barcode=barcodes,cap$nn.toref$distance,check.names=FALSE),'mapping/nn_toref_distances.csv');csv(data.frame(barcode=barcodes,cap$nn.self$index,check.names=FALSE),'mapping/nn_self_indices.csv');csv(data.frame(barcode=barcodes,cap$nn.self$distance,check.names=FALSE),'mapping/nn_self_distances.csv');csv(data.frame(index=seq_len(ncol(ref)),barcode=colnames(ref),label=ref$functional.cluster),'mapping/reference_index_labels.csv')
 savej(list(label_order=cap$levs,query_joint_n=16323,seed=20260911,RNG=RNGkind(),raw_support_is_probability=FALSE),'mapping/support_semantics.json')
 postq<-digest::digest(file=qpath,algo='sha256');postr<-digest::digest(file=rpath,algo='sha256');stopifnot(postq==hq,postr==hr)
 savej(list(query_sha256=postq,reference_sha256=postr,unchanged=TRUE),'input/source_post.json')
 savej(list(status='M1_COMPLETE',pid=Sys.getpid(),query_n=16323,query_reads=1,reference_reads=1,source_unchanged=TRUE,no_membership_changes=TRUE,utc=as.character(Sys.time())),'mapping/sealed.json')
},error=function(e){savej(list(phase=phase,error=conditionMessage(e),calls=capture.output(sys.calls()),utc=as.character(Sys.time())),'logs/pipeline_error.json');quit(status=1)})
