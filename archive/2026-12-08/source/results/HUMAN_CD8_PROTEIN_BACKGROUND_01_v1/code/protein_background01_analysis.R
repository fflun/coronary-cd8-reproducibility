Sys.setlocale('LC_CTYPE','English_United States.utf8')
args<-commandArgs(TRUE);root<-normalizePath(args[1]);phase<-args[2]
Sys.setenv(OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,MKL_NUM_THREADS=1)
.libPaths(c(file.path(dirname(root),'HUMAN_CD8_MYC_VALIDATION_01_v1/R-library'),'C:/Users/CYZ20/AppData/Local/R/win-library/4.6',.libPaths()))
suppressPackageStartupMessages({library(Matrix);library(edgeR);library(limma);library(statmod);library(fgsea);library(BiocParallel);library(jsonlite);library(digest)})
versions<-c(edgeR='4.8.2',limma='3.66.0',statmod='1.5.2',fgsea='1.36.2',BiocParallel='1.44.0')
stopifnot(all(vapply(names(versions),function(p)as.character(packageVersion(p)),character(1))==versions))
rd<-function(p)read.csv(p,check.names=FALSE);out<-file.path(root,'tables');rc<-file.path(root,'receipts')
shafile<-function(p){con<-file(p,'rb');on.exit(close(con));digest(readBin(con,'raw',n=file.info(p)$size),algo='sha256',serialize=FALSE)}
wc<-function(x,n)write.csv(x,file.path(out,n),row.names=FALSE,na='NA');wj<-function(x,n)write_json(x,file.path(rc,n),auto_unbox=TRUE,pretty=TRUE,digits=16,na='null')
load_functions<-function(path,names){found<-character();for(e in parse(path))if(is.call(e)&&as.character(e[[1]])%in%c('<-','=')&&is.symbol(e[[2]])&&as.character(e[[2]])%in%names&&is.call(e[[3]])&&identical(e[[3]][[1]],as.name('function'))){eval(e,envir=.GlobalEnv);found<-c(found,as.character(e[[2]]))};stopifnot(setequal(found,names))}
load_functions(file.path(root,'code/original_edgeR.R'),c('fit_base','qlfit'))
capture.output(sessionInfo(),file=file.path(root,'logs',paste0('RNA_',phase,'_sessionInfo.txt')))
gsea<-function(res,sets,label){
 v<-res$logFC;names(v)<-res$feature_id;v<-v[order(-v,names(v),method='radix')]
 set.seed(25390341);g<-as.data.frame(fgseaSimple(sets,v,nperm=10000,minSize=5,maxSize=500,scoreType='std',gseaParam=1,BPPARAM=SerialParam()))
 pg<-data.frame(pathway=names(sets),defined_size=vapply(sets,length,integer(1)),size=vapply(sets,function(s)length(intersect(s,names(v))),integer(1)))
 pg$eligible<-pg$size>=5&pg$size<=500;stopifnot(setequal(g$pathway,pg$pathway[pg$eligible]))
 for(k in c('ES','NES','pval','nMoreExtreme'))pg[[k]]<-g[[k]][match(pg$pathway,g$pathway)]
 pg$q_BH_all<-NA_real_;pg$q_BH_all[pg$eligible]<-p.adjust(pg$pval[pg$eligible],'BH');pg$BH_family_n<-sum(pg$eligible)
 pg$coverage<-ifelse(pg$size<5,'INSUFFICIENT_LT5',ifelse(pg$size<10,'LOW_COVERAGE_5_9','GE10'))
 pg$leading_edge<-vapply(pg$pathway,function(p){i<-match(p,g$pathway);if(is.na(i))NA_character_ else paste(g$leadingEdge[[i]],collapse=';')},character(1))
 wc(pg,paste0(label,'_all41.csv'));wc(data.frame(rank=seq_along(v),feature_id=names(v),logFC=unname(v)),paste0(label,'_full_rank.csv'))
 members<-do.call(rbind,lapply(names(sets),function(p)data.frame(pathway=p,feature_id=sets[[p]],in_rank=sets[[p]]%in%names(v),logFC=unname(v[sets[[p]]]))));wc(members,paste0(label,'_all41_members.csv'));pg
}
if(phase=='preflight'){
 set.seed(20261017);ds<-data.frame(patient_unit=rep(paste0('P',1:8),each=2),arm=rep(c('reference','candidate'),8),library=paste0('L',1:16))
 x<-matrix(rnbinom(1000*16,mu=100,size=20),1000,16,dimnames=list(paste0('g',1:1000),ds$library));x[1:20,ds$arm=='candidate']<-x[1:20,ds$arm=='candidate']*5;x[21:40,ds$arm=='reference']<-x[21:40,ds$arm=='reference']*5;x[999:1000,]<-0
 keep<-filterByExpr(DGEList(x),group=ds$arm,min.count=10,min.total.count=15,large.n=10,min.prop=.7);z<-fit_base(x,ds,keep);tt<-glmQLFTest(qlfit(z),coef='candidate_statuscandidate')$table
 stopifnot(qr(z$design)$rank==9,nrow(z$design)-ncol(z$design)==7,all(tt[1:20,'logFC']>0),all(tt[21:40,'logFC']<0),sum(keep)==998)
 z$design<-cbind(z$design,depth=rep(seq(-.2,.2,length.out=8),each=2)*rep(c(-1,1),8));z$tp<-chooseLowessSpan(nrow(z$y)*sqrt(6),small.n=20,min.span=.02);stopifnot(qr(z$design)$rank==10,all(is.finite(as.matrix(glmQLFTest(qlfit(z),coef='candidate_statuscandidate')$table))))
 v<-tt$logFC;names(v)<-rownames(tt);set.seed(25390341);g<-fgseaSimple(list(up=paste0('g',1:20),down=paste0('g',21:40)),v,nperm=10000,minSize=5,maxSize=500,BPPARAM=SerialParam());stopifnot(g[pathway=='up',NES]>0,g[pathway=='down',NES]<0)
 wj(list(status='PASS',real_research_read=FALSE,versions=as.list(versions),R=R.version.string,Matrix=as.character(packageVersion('Matrix')),checks=c('paired direction','expression filter','full rank','single depth covariate','fgsea direction'),workers=1,threads=1,budget_GiB=8),'RNA_preflight.json');quit(status=0)
}
stopifnot(phase=='main',fromJSON(file.path(rc,'RNA_preflight.json'))$status=='PASS',file.exists(file.path(rc,'gates_locked.json')),!file.exists(file.path(rc,'RNA_started.json')))
wj(list(pid=Sys.getpid(),time=as.character(Sys.time()),gates_sha=shafile(file.path(root,'tables/cell_backgrounds.csv.gz'))),'RNA_started.json')
cp<-file.path(root,'inputs/raw_RNA_counts.rds');stopifnot(shafile(cp)=='71ada4d6337d1cf3a6a776e3df36c33808754fe282eb33606a7b8da03b07746f')
x<-readRDS(cp);f<-rd(file.path(root,'inputs/cells.csv'));gates<-rd(gzfile(file.path(out,'cell_backgrounds.csv.gz')));defs<-rd(file.path(root,'inputs/definition.csv'))$feature_ids;sets<-fromJSON(file.path(root,'inputs/gene_sets41.json'))
stopifnot(identical(dim(x),c(33538L,13330L)),all(x@x>=0&x@x==round(x@x)),length(defs)==25,length(sets)==41,!anyDuplicated(colnames(x)),setequal(f$cell_key,colnames(x)),setequal(gates$cell_key,f$cell_key),all(Matrix::colSums(x)==f$full_gene_UMI[match(colnames(x),f$cell_key)]))
ids<-rownames(x);branches<-c('TR_Tcm','TR_naive','TR_CCR7','Vallejo_Tcm');summ<-list()
runfit<-function(z,ds,keep,tested,label,sel){
 fit<-qlfit(z);tt<-glmQLFTest(fit,coef='candidate_statuscandidate')$table[ids[tested],,drop=FALSE]
 stopifnot(all(is.finite(as.matrix(tt))))
 res<-data.frame(feature_id=rownames(tt),tt,q_BH_all=p.adjust(tt$PValue,'BH'));res$direction<-'AB minus nonAB';res$BH_family_n<-nrow(res)
 lc<-cpm(z$y,log=TRUE,prior.count=2);pts<-unique(ds$patient_unit);delta<-sapply(pts,function(p)lc[ids[tested],ds$patient_unit==p&ds$arm=='candidate']-lc[ids[tested],ds$patient_unit==p&ds$arm=='reference'])
 res$n_patients_positive<-rowSums(delta>0);res$n_patients_negative<-rowSums(delta<0);res$median_patient_delta_logCPM<-apply(delta,1,median)
 wc(res,paste0(label,'_all_genes.csv'));wc(data.frame(feature_id=ids[tested],delta,check.names=FALSE),paste0(label,'_patient_deltas.csv'));wc(data.frame(library=ds$library,z$design,check.names=FALSE),paste0(label,'_design.csv'))
 wc(cbind(ds,z$y$samples[,c('lib.size','norm.factors')]),paste0(label,'_library_QC.csv'))
 pg<-gsea(res,sets,label);saveRDS(list(design=z$design,dge=z$y,fit=fit,tests=res),file.path(root,paste0(label,'_model.rds')))
 data.frame(branch=label,status='COMPLETE',patients=length(pts),AB=sum(sel$arm=='candidate'),nonAB=sum(sel$arm=='reference'),rank=qr(z$design)$rank,df=nrow(z$design)-ncol(z$design),fit_genes=sum(keep),tested_genes=sum(tested),genes_q05=sum(res$q_BH_all<.05),programs_tested=sum(pg$eligible),programs_q05=sum(pg$q_BH_all<.05,na.rm=TRUE))
}
for(b in branches){
 cov<-rd(file.path(out,'patient_group_counts.csv'));cov<-cov[cov$branch==b,];pts<-cov$patient_unit[tolower(as.character(cov$eligible))=='true'];np<-length(pts)
 if(np<6){summ[[b]]<-data.frame(branch=b,status='INSUFFICIENT_PAIRED_COVERAGE_DF_LT5',patients=np,AB=sum(cov$AB[cov$patient_unit%in%pts]),nonAB=sum(cov$nonAB[cov$patient_unit%in%pts]),rank=if(np>0)np+1 else NA,df=if(np>0)np-1 else NA,fit_genes=NA,tested_genes=NA,genes_q05=NA,programs_tested=NA,programs_q05=NA);next}
 ck<-gates$cell_key[tolower(as.character(gates[[b]]))=='true'&gates$patient_unit%in%pts];sel<-f[match(ck,f$cell_key),];stopifnot(!anyNA(sel$cell_key));sel$arm<-ifelse(sel$layer%in%c('A','B'),'candidate','reference');sel$library<-paste(sel$patient_unit,sel$arm,sep='::')
 ds<-data.frame(patient_unit=rep(sort(pts),each=2),arm=rep(c('reference','candidate'),np));ds$library<-paste(ds$patient_unit,ds$arm,sep='::');ds$n_cells<-as.integer(table(factor(sel$library,levels=ds$library)))
 ds$full_gene_UMI<-sapply(ds$library,function(l)sum(sel$full_gene_UMI[sel$library==l]));ds$median_cell_UMI<-sapply(ds$library,function(l)median(sel$full_gene_UMI[sel$library==l]));stopifnot(all(ds$n_cells>=5))
 indicator<-sparseMatrix(i=match(sel$cell_key,colnames(x)),j=match(sel$library,ds$library),x=1,dims=c(ncol(x),nrow(ds)));pb<-as.matrix(x%*%indicator);colnames(pb)<-ds$library;stopifnot(all(colSums(pb)==ds$full_gene_UMI))
 for(j in seq_len(ncol(pb)))stopifnot(all(pb[,j]==Matrix::rowSums(x[,match(sel$cell_key[sel$library==ds$library[j]],colnames(x)),drop=FALSE])))
 saveRDS(list(counts=pb,design=ds),file.path(root,paste0(b,'_pseudobulk.rds')))
 con<-gzfile(file.path(out,paste0(b,'_all33538_pseudobulk.csv.gz')),'wt');write.csv(data.frame(feature_id=ids,pb,check.names=FALSE),con,row.names=FALSE);close(con)
 keep<-filterByExpr(DGEList(pb),group=ds$arm,min.count=10,min.total.count=15,large.n=10,min.prop=.7);tested<-keep&!ids%in%defs
 need<-if(np>10)10+(np-10)*.7 else np;cut<-10/median(colSums(pb))*1e6;nc<-rowSums(cpm(pb)>=cut);stopifnot(identical(as.logical(keep),as.logical(nc>=need-1e-14&rowSums(pb)>=15-1e-14)))
 wc(data.frame(feature_id=ids,filter_pass=keep,definition25=ids%in%defs,tested=tested,total_counts=rowSums(pb),libraries_above_CPM=nc,CPM_cutoff=cut,required_libraries=need),paste0(b,'_all33538_ledger.csv'))
 z<-fit_base(pb,ds,keep);summ[[b]]<-runfit(z,ds,keep,tested,b,sel)
 if(b=='TR_Tcm'){
  v<-log2(ds$median_cell_UMI);z$design<-cbind(z$design,depth_log2_medianUMI=v-ave(v,ds$patient_unit,FUN=mean));df<-nrow(z$design)-ncol(z$design)
  if(qr(z$design)$rank==ncol(z$design)&&df>=5){z$tp<-chooseLowessSpan(nrow(z$y)*sqrt(df),small.n=20,min.span=.02);summ[['TR_Tcm_depth']]<-runfit(z,ds,keep,tested,'TR_Tcm_depth',sel)}else{q<-summ[[b]];q$branch<-'TR_Tcm_depth';q$status<-'INSUFFICIENT_RANK_OR_DF';q$rank<-qr(z$design)$rank;q$df<-df;q[,c('genes_q05','programs_q05')]<-NA;summ[['TR_Tcm_depth']]<-q}
 }
 wc(do.call(rbind,summ),'branch_summary.csv');cat('COMPLETE',b,'\n');flush.console()
}
wc(do.call(rbind,summ),'branch_summary.csv');stopifnot(shafile(cp)=='71ada4d6337d1cf3a6a776e3df36c33808754fe282eb33606a7b8da03b07746f')
wj(list(status='COMPLETE',raw_reads=1,versions=as.list(versions),raw_counts_unchanged=TRUE,scientific_models=sum(vapply(summ,function(d)d$status=='COMPLETE',logical(1))),branches=do.call(rbind,summ)),'RNA_complete.json')
