args<-commandArgs(TRUE);run<-args[1]
old<-'/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01'
.libPaths(c(file.path(old,'environment/R-library'),.libPaths()))
options(warn=1);Sys.setenv(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
dir.create(file.path(run,'preflight'),recursive=TRUE,showWarnings=FALSE)
sj<-function(x,n)jsonlite::write_json(x,file.path(run,'preflight',n),auto_unbox=TRUE,pretty=TRUE,na='null')
csv<-function(x,n)write.csv(x,file.path(run,'preflight',n),row.names=FALSE,na='NA')
tryCatch({
 expected<-c(Seurat='5.5.1',SeuratObject='5.4.0',ProjecTILs='3.7.0',STACAS='2.4.1',scGate='1.7.3',UCell='2.17.1',BiocNeighbors='2.4.0',BiocParallel='1.44.0',uwot='0.2.4',Matrix='1.7-4',umap='0.2.10.0')
 stopifnot(as.character(getRversion())=='4.5.3')
 rows<-lapply(names(expected),function(p){stopifnot(requireNamespace(p,quietly=TRUE));data.frame(package=p,expected=expected[[p]],actual=as.character(packageVersion(p)),path=find.package(p))})
 tab<-do.call(rbind,rows);csv(tab,'package_versions.csv');stopifnot(all(tab$actual==tab$expected))
 suppressPackageStartupMessages(library(Seurat));suppressPackageStartupMessages(library(ProjecTILs))
 writeLines(capture.output(sessionInfo()),file.path(run,'preflight/sessionInfo.txt'));writeLines(.libPaths(),file.path(run,'preflight/library_paths.txt'))
 src<-file.path(old,'sources/pinned_main.R');expr<-as.list(parse(src));checks<-list()
 for(n in c('make.projection','cellstate.predict')){
  ex<-Filter(function(x)is.call(x)&&identical(x[[1]],as.name('<-'))&&identical(x[[2]],as.name(n)),expr)
  stopifnot(length(ex)==1);f<-getExportedValue('ProjecTILs',n);e<-new.env(parent=environment(f));eval(ex[[1]],e);sf<-e[[n]]
  stopifnot(identical(body(f),body(sf)),identical(formals(f),formals(sf)))
  writeLines(deparse(f),file.path(run,'preflight',paste0('author_',n,'.R')))
  checks[[n]]<-list(body_equal=TRUE,formals_equal=TRUE,formals=names(formals(f)))
 }
 stopifnot(identical(names(formals(ProjecTILs::make.projection)),c('query','ref','filter.cells','query.assay','direct.projection','STACAS.anchor.coverage','STACAS.correction.scale','STACAS.k.anchor','STACAS.k.weight','skip.normalize','fast.umap.predict','ortholog_table','scGate_model','ncores','progressbar')))
 original<-ProjecTILs::cellstate.predict;cap<-new.env(parent=emptyenv());e<-new.env(parent=environment(original));e$.capture_sink<-cap;hook<-original;environment(hook)<-e
 parts<-as.list(body(original));where<-which(vapply(parts,function(x)identical(x,quote(rownames(comb.nn) <- row.names(ext.nn))),TRUE));stopifnot(length(where)==1)
 ins<-quote(.capture_sink$last<-list(nn.toref=nn.toref,nn.self=nn.self,nn.w=nn.w,ext.nn=ext.nn,comb.nn=comb.nn,labels=labels,levs=levs,query_order=row.names(query.space)))
 body(hook)<-as.call(append(parts,list(ins),after=where));writeLines(deparse(hook),file.path(run,'preflight/capture_cellstate_predict.R'))
 toy<-function(coords,prefix){rownames(coords)<-paste0(prefix,seq_len(nrow(coords)));colnames(coords)<-paste0('PC_',seq_len(ncol(coords)));m<-matrix(1,3,nrow(coords),dimnames=list(c('g1','g2','g3'),rownames(coords)));o<-CreateSeuratObject(m);o[['pca']]<-CreateDimReducObject(embeddings=coords,key='PC_',assay='RNA');o}
 set.seed(20260911);rc<-matrix(rnorm(60),ncol=2);qc<-matrix(rnorm(16),ncol=2)
 cases<-list(general=list(r=rc,q=qc,k=5,conf=.2,labs=rep(c('A','B','C'),10)),tie=list(r=matrix(0,10,2),q=matrix(0,8,2),k=6,conf=.2,labs=rep(c('A','B'),5)),low_support=list(r=rc,q=qc,k=5,conf=.95,labs=rep(c('A','B','C'),10)),small_query=list(r=rc,q=qc[1:5,,drop=FALSE],k=5,conf=.2,labs=rep(c('A','B','C'),10)))
 result<-list()
 for(n in names(cases)){
  z<-cases[[n]];r<-toy(z$r,'R');q<-toy(z$q,'Q');r$functional.cluster<-factor(z$labs)
  set.seed(20260911);a<-original(r,q,ndim=2,k=z$k,min.confidence=z$conf);sa<-.Random.seed
  set.seed(20260911);b<-hook(r,q,ndim=2,k=z$k,min.confidence=z$conf);sb<-.Random.seed;c<-cap$last
  ext<-sapply(seq_len(ncol(q)),function(i)as.numeric(table(factor(c$labels[c$nn.toref$index[i,]],levels=c$levs)))/z$k)
  comb<-sapply(seq_len(ncol(q)),function(i)as.vector(ext[,c$nn.self$index[i,],drop=FALSE]%*%c$nn.w/sum(c$nn.w)))
  eq<-identical(a$functional.cluster,b$functional.cluster)&&identical(a$functional.cluster.conf,b$functional.cluster.conf)&&identical(colnames(a),colnames(b))
  err<-max(abs(ext-c$ext.nn),abs(comb-c$comb.nn));stopifnot(eq,identical(sa,sb),err<=1e-12,all(abs(colSums(c$comb.nn)-1)<1e-12))
  result[[n]]<-data.frame(case=n,equal=eq,RNG_equal=identical(sa,sb),max_reconstruction_error=err,NA_n=sum(is.na(a$functional.cluster)),tie_n=sum(apply(c$comb.nn,2,function(v)sum(abs(v-max(v))<1e-12)>1)),status='PASS')
 }
 csv(do.call(rbind,result),'toy_gate_checks.csv')
 x<-data.frame(cell_key=c('cell_1','cell_2','cell_3'),label=c('',NA,'小鼠'),value=c(NA,0,1),path=c('C:\\test\\x','/a/b',''),long=c(strrep('x',150001),'','z'))
 csv(x,'serializer.csv');y<-read.csv(file.path(run,'preflight/serializer.csv'),check.names=FALSE,stringsAsFactors=FALSE,na.strings='NA');stopifnot(identical(x,y),identical(names(x),names(y)),identical(x$cell_key,y$cell_key))
 d<-read.dcf(textConnection('Package: toy\nVersion: 1.2.3\n'));stopifnot(d[1,'Version']=='1.2.3')
 data('Hs2Mm.convert.table',package='ProjecTILs');sj(list(rows=nrow(Hs2Mm.convert.table),columns=names(Hs2Mm.convert.table),hash=digest::digest(Hs2Mm.convert.table,algo='sha256')),'ortholog_table_receipt.json')
 sj(list(status='PASS',pid=Sys.getpid(),RDS_reads=0,query_reads=0,reference_reads=0,source=src,source_sha256=digest::digest(file=src,algo='sha256'),checks=checks,serializer=TRUE,threads=1),'environment_receipt.json')
},error=function(e){sj(list(status='RETURN',error=conditionMessage(e),calls=capture.output(sys.calls()),pid=Sys.getpid(),RDS_reads=0),'environment_error.json');quit(status=1)})
