args<-commandArgs(TRUE);run<-args[1]
old<-'/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01'
.libPaths(c(file.path(old,'environment/R-library'),.libPaths()))
options(warn=1);Sys.setenv(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
sj<-function(x,n)jsonlite::write_json(x,file.path(run,'preflight',n),auto_unbox=TRUE,pretty=TRUE,na='null',null='null')
csv<-function(x,n)write.csv(x,file.path(run,'preflight',n),row.names=FALSE,na='NA')
source(file.path(run,'code/mask.R'))
phase<-'package_load'
tryCatch({
 stopifnot(requireNamespace('jsonlite',quietly=TRUE),requireNamespace('digest',quietly=TRUE))
 expected<-c(Seurat='5.5.1',SeuratObject='5.4.0',ProjecTILs='3.7.0',STACAS='2.4.1',scGate='1.7.3',UCell='2.17.1',BiocNeighbors='2.4.0',BiocParallel='1.44.0',uwot='0.2.4',Matrix='1.7-4',umap='0.2.10.0')
 version_ok<-function(description,numeric,locked)identical(description,locked)&&compareVersion(numeric,locked)==0
 fixture<-data.frame(description=c('2.1-3','2.1-4','2.1.3','2.1-3'),numeric=c('2.1.3','2.1.4','2.1.3','2.2.0'),locked='2.1-3',expected=c(TRUE,FALSE,FALSE,FALSE))
 fixture$actual<-mapply(version_ok,fixture$description,fixture$numeric,fixture$locked);csv(fixture,'version_fixture.csv');stopifnot(identical(fixture$expected,fixture$actual))
 tab<-do.call(rbind,lapply(c(names(expected),'jsonlite','digest'),function(p){
  loaded<-requireNamespace(p,quietly=TRUE);d<-if(loaded)packageDescription(p)else NULL;locked<-if(p%in%names(expected))expected[[p]]else NA_character_
  data.frame(package=p,loaded=loaded,DESCRIPTION_Package=if(loaded)d$Package else NA_character_,DESCRIPTION_Version=if(loaded)d$Version else NA_character_,packageVersion=if(loaded)as.character(packageVersion(p))else NA_character_,locked=locked,path=if(loaded)find.package(p)else NA_character_,pass=if(is.na(locked))loaded else loaded&&identical(d$Package,p)&&version_ok(d$Version,as.character(packageVersion(p)),locked))
 }))
 csv(tab,'package_versions.csv');writeLines(capture.output(sessionInfo()),file.path(run,'preflight/sessionInfo.txt'));writeLines(.libPaths(),file.path(run,'preflight/library_paths.txt'))
 stopifnot(as.character(getRversion())=='4.5.3',all(tab$pass))
 suppressPackageStartupMessages(library(Seurat));suppressPackageStartupMessages(library(ProjecTILs))
 phase<-'source_interface';src<-file.path(run,'sources/main.R');stopifnot(digest::digest(file=src,algo='sha256')=='fec5a767354c91ab2ef209b0aa63af734d82ba44cb13e6ff80c96517352ec139')
 expr<-as.list(parse(src));checks<-list()
 for(n in c('make.projection','cellstate.predict')){
  ex<-Filter(function(x)is.call(x)&&identical(x[[1]],as.name('<-'))&&identical(x[[2]],as.name(n)),expr);stopifnot(length(ex)==1)
  f<-getExportedValue('ProjecTILs',n);e<-new.env(parent=environment(f));eval(ex[[1]],e);sf<-e[[n]]
  stopifnot(identical(body(f),body(sf)),identical(formals(f),formals(sf)))
  export_name<-if(n=='cellstate.predict')'author_cellstate_predict.R' else paste0('author_',n,'.R')
  writeLines(deparse(f),file.path(run,'preflight',export_name))
  checks[[n]]<-list(body_equal=TRUE,formals_equal=TRUE,formals=names(formals(f)))
 }
 stopifnot(identical(names(formals(ProjecTILs::make.projection)),c('query','ref','filter.cells','query.assay','direct.projection','STACAS.anchor.coverage','STACAS.correction.scale','STACAS.k.anchor','STACAS.k.weight','skip.normalize','fast.umap.predict','ortholog_table','scGate_model','ncores','progressbar')))
 stopifnot(identical(names(formals(ProjecTILs::cellstate.predict)),c('ref','query','reduction','ndim','k','min.confidence','nn.decay','labels.col')))
 original<-ProjecTILs::cellstate.predict;cap<-new.env(parent=emptyenv());e<-new.env(parent=environment(original));e$.capture_sink<-cap;hook<-original;environment(hook)<-e
 parts<-as.list(body(original));where<-which(vapply(parts,function(x)identical(x,quote(rownames(comb.nn) <- row.names(ext.nn))),TRUE));stopifnot(length(where)==1)
 ins<-quote(.capture_sink$last<-list(nn.toref=nn.toref,nn.self=nn.self,nn.w=nn.w,ext.nn=ext.nn,comb.nn=comb.nn,labels=labels,levs=levs,query_order=row.names(query.space)))
 body(hook)<-as.call(append(parts,list(ins),after=where));stopifnot(identical(as.list(body(hook))[-(where+1L)],parts))
 writeLines(deparse(hook),file.path(run,'preflight/capture_cellstate_predict.R'));sj(checks,'source_interface_receipt.json')
 phase<-'toy'
 toy<-function(coords,prefix){rownames(coords)<-paste0(prefix,seq_len(nrow(coords)));colnames(coords)<-paste0('PC_',seq_len(ncol(coords)));m<-matrix(1,3,nrow(coords),dimnames=list(c('g1','g2','g3'),rownames(coords)));o<-CreateSeuratObject(m);o[['pca']]<-CreateDimReducObject(embeddings=coords,key='PC_',assay='RNA');o}
 set.seed(20260911);rc<-matrix(rnorm(60),ncol=2);qc<-matrix(rnorm(16),ncol=2)
 cases<-list(general=list(r=rc,q=qc,k=5,conf=.2,labs=rep(c('A','B','C'),10)),tie=list(r=matrix(0,6,2),q=matrix(0,8,2),k=6,conf=.2,labs=rep(c('A','B'),3)),low_support=list(r=rc,q=qc,k=5,conf=.95,labs=rep(c('A','B','C'),10)),small_query=list(r=rc,q=qc[1:2,,drop=FALSE],k=5,conf=.2,labs=rep(c('A','B','C'),10)))
 result<-list()
 for(n in names(cases)){
  z<-cases[[n]];r<-toy(z$r,'R');q<-toy(z$q,'Q');r$functional.cluster<-factor(z$labs)
  sj(z,paste0('toy_',n,'_input.json'))
  set.seed(20260911);a<-original(r,q,ndim=2,k=z$k,min.confidence=z$conf);sa<-.Random.seed
  set.seed(20260911);b<-hook(r,q,ndim=2,k=z$k,min.confidence=z$conf);sb<-.Random.seed;c<-cap$last
  ext<-sapply(seq_len(ncol(q)),function(i)as.numeric(table(factor(c$labels[c$nn.toref$index[i,]],levels=c$levs)))/z$k)
  comb<-sapply(seq_len(ncol(q)),function(i)as.vector(ext[,c$nn.self$index[i,],drop=FALSE]%*%c$nn.w/sum(c$nn.w)))
  eq<-identical(a$functional.cluster,b$functional.cluster)&&identical(a$functional.cluster.conf,b$functional.cluster.conf)
  orderok<-identical(colnames(a),colnames(q))&&identical(colnames(b),colnames(q))&&identical(c$query_order,colnames(q))
  err<-max(abs(ext-c$ext.nn),abs(comb-c$comb.nn));na_n<-sum(is.na(a$functional.cluster));tie_n<-sum(apply(c$comb.nn,2,function(v)sum(abs(v-max(v))<1e-12)>1))
  sj(list(author=a[[]],capture_return=b[[]],capture=c,RNG_author=sa,RNG_capture=sb),paste0('toy_',n,'_output.json'))
  stopifnot(eq,orderok,identical(sa,sb),err<=1e-12,all(abs(colSums(c$comb.nn)-1)<1e-12))
  if(n=='tie')stopifnot(tie_n>=1)
  if(n=='low_support'){
   actual_mask<-is.na(a$functional.cluster);expected_mask<-as.vector(apply(c$comb.nn,2,max)<z$conf)
   mask_evidence(actual_mask,expected_mask,colnames(a),c$query_order,colnames(q),levels(r$functional.cluster),c$levs,file.path(run,'preflight/low_support_mask.dput'))
   stopifnot(na_n>=1,mask_equal(actual_mask,expected_mask,colnames(a),c$query_order,colnames(q)))
  }
  result[[n]]<-data.frame(case=n,ref_n=ncol(r),query_n=ncol(q),k=z$k,seed=20260911,min_confidence=z$conf,equal=eq,order_equal=orderok,RNG_equal=identical(sa,sb),max_reconstruction_error=err,NA_n=na_n,tie_n=tie_n,status='PASS')
 }
 csv(do.call(rbind,result),'toy_gate_checks.csv')
 phase<-'serializer';schema<-c(cell_key='character',label='character',value='numeric',path='character',long='character')
 x<-data.frame(cell_key=c('cell_1','cell_2','cell_3'),label=c('',NA,'小鼠'),value=c(NA_real_,0,1),path=c('C:\\test\\x','/a/b',''),long=c(strrep('x',150001),'','z'))
 csv(x,'serializer.csv');y<-read.csv(file.path(run,'preflight/serializer.csv'),check.names=FALSE,stringsAsFactors=FALSE,na.strings='NA',colClasses=schema)
 same<-function(a,b)identical(a,b)&&identical(names(a),names(b))&&!anyDuplicated(b$cell_key)&&identical(a$cell_key,b$cell_key)
 tests<-c(positive=same(x,y));z<-y;z$value[1]<-0;tests<-c(tests,NA_to_zero_rejected=!same(x,z));z<-y;z$value[2]<-NA_real_;tests<-c(tests,zero_to_NA_rejected=!same(x,z));z<-y;z$label[3]<-'altered';tests<-c(tests,label_change_rejected=!same(x,z));z<-y;z$cell_key[1]<-'changed';tests<-c(tests,key_change_rejected=!same(x,z),order_change_rejected=!same(x,y[3:1,]))
 csv(data.frame(test=names(tests),pass=unname(tests)),'serializer_checks.csv');sj(as.list(schema),'serializer_schema.json');stopifnot(all(tests))
 d<-read.dcf(textConnection('Package: toy\nVersion: 1.2.3\n'));stopifnot(d[1,'Version']=='1.2.3')
 data('Hs2Mm.convert.table',package='ProjecTILs');sj(list(rows=nrow(Hs2Mm.convert.table),columns=names(Hs2Mm.convert.table),hash=digest::digest(Hs2Mm.convert.table,algo='sha256')),'ortholog_table_receipt.json')
 writeLines(capture.output(sessionInfo()),file.path(run,'preflight/sessionInfo_final.txt'))
 sj(list(status='PASS',pid=Sys.getpid(),RDS_reads=0,query_reads=0,reference_reads=0,source_sha256=digest::digest(file=src,algo='sha256'),threads=1,version_checks=TRUE,toy_checks=TRUE,serializer_checks=TRUE),'environment_receipt.json')
},error=function(e){sj(list(status='RETURN',phase=phase,error=conditionMessage(e),pid=Sys.getpid(),RDS_reads=0),'environment_error.json');quit(status=1)})
