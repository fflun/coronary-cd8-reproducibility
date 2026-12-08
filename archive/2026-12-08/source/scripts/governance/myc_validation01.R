args<-commandArgs(TRUE);root<-normalizePath(args[1]);phase<-args[2]
options(warn=1,stringsAsFactors=FALSE)
.libPaths(c(file.path(root,'R-library'),'C:/Users/CYZ20/AppData/Local/R/win-library/4.6',.libPaths()))
suppressPackageStartupMessages({library(Matrix);library(edgeR);library(limma);library(statmod);library(fgsea);library(BiocParallel);library(jsonlite)})
versions<-c(edgeR='4.8.2',limma='3.66.0',statmod='1.5.2',fgsea='1.36.2',BiocParallel='1.44.0')
stopifnot(all(vapply(names(versions),function(p)as.character(packageVersion(p)),character(1))==versions))
stopifnot(all(Sys.getenv(c('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'))=='1'))
base<-file.path(dirname(root),'HUMAN_GSE314596_A_VS_B_RNA_01_v1');out<-file.path(root,'tables');rc<-file.path(root,'receipts')
rd<-function(p)read.csv(p,check.names=FALSE);wc<-function(d,n)write.csv(d,file.path(out,n),row.names=FALSE,na='NA');wj<-function(x,n)write_json(x,file.path(rc,n),auto_unbox=TRUE,pretty=TRUE,digits=16,na='null')
load_functions<-function(path,names){found<-character();for(e in parse(path))if(is.call(e)&&as.character(e[[1]])%in%c('<-','=')&&is.symbol(e[[2]])&&as.character(e[[2]])%in%names&&is.call(e[[3]])&&identical(e[[3]][[1]],as.name('function'))){eval(e,envir=.GlobalEnv);found<-c(found,as.character(e[[2]]))};stopifnot(setequal(found,names))}
load_functions(file.path(base,'code/original_edgeR.R'),c('fit_base','qlfit'))
sets<-fromJSON(file.path(root,'inputs/gene_sets41.json'));rib<-fromJSON(file.path(root,'inputs/MYC_structural_genes.json'))
capture.output(sessionInfo(),file=file.path(root,'logs',paste0(phase,'_sessionInfo.txt')))
gsea<-function(v,ss,label){
 stopifnot(!anyDuplicated(names(v)),all(is.finite(v)));v<-v[order(-v,names(v),method='radix')]
 set.seed(25390341);g<-as.data.frame(fgseaSimple(ss,v,nperm=10000,minSize=5,maxSize=500,scoreType='std',gseaParam=1,BPPARAM=SerialParam()))
 p<-data.frame(pathway=names(ss),defined_size=vapply(ss,length,integer(1)),size=vapply(ss,function(s)length(intersect(s,names(v))),integer(1)))
 for(k in c('ES','NES','pval'))p[[k]]<-g[[k]][match(p$pathway,g$pathway)]
 p$q_BH<-NA_real_;ok<-is.finite(p$pval);p$q_BH[ok]<-p.adjust(p$pval[ok],'BH');p$BH_family_n<-sum(ok)
 p$leading_edge<-vapply(p$pathway,function(n){i<-match(n,g$pathway);if(is.na(i))NA_character_ else paste(g$leadingEdge[[i]],collapse=';')},character(1))
 p$analysis<-label;wc(p,paste0(label,'_programs.csv'));wc(data.frame(gene=names(v),logFC=unname(v)),paste0(label,'_rank.csv'));p
}
if(phase=='preflight'){
 stopifnot(!file.exists(file.path(rc,'local_preflight.json')));set.seed(20261017)
 ds<-data.frame(patient_unit=rep(paste0('P',1:11),each=2),arm=rep(c('reference','candidate'),11),library=paste0('L',1:22))
 x<-matrix(rnbinom(1000*22,mu=150,size=20),1000,22,dimnames=list(paste0('g',1:1000),ds$library));x[1:20,ds$arm=='candidate']<-x[1:20,ds$arm=='candidate']*5;x[21:40,ds$arm=='reference']<-x[21:40,ds$arm=='reference']*5
 z<-fit_base(x,ds,rep(TRUE,1000));f<-qlfit(z);tt<-glmQLFTest(f,coef='candidate_statuscandidate')$table
 stopifnot(qr(z$design)$rank==12,all(tt[1:20,'logFC']>0),all(tt[21:40,'logFC']<0))
 depth<-rep(seq(-.2,.2,length.out=11),each=2)*rep(c(-1,1),11);z$design<-cbind(z$design,depth=depth);z$tp<-chooseLowessSpan(nrow(z$y)*sqrt(9),small.n=20,min.span=.02);f2<-qlfit(z);t2<-glmQLFTest(f2,coef='candidate_statuscandidate')$table;stopifnot(qr(z$design)$rank==13,all(is.finite(as.matrix(t2))))
 v<-tt$logFC;names(v)<-rownames(tt);set.seed(25390341);g<-fgseaSimple(list(up=paste0('g',1:20),down=paste0('g',21:40)),v,nperm=10000,minSize=5,maxSize=500,BPPARAM=SerialParam());stopifnot(g[pathway=='up',NES]>0,g[pathway=='down',NES]<0)
 wj(list(status='PASS',real_research_object_read=FALSE,R=R.version.string,packages=as.list(versions),Matrix=as.character(packageVersion('Matrix')),synthetic_models=2,full_rank_and_direction=TRUE,resources=list(workers=1,threads=1,budget_GiB=8),locale=Sys.getlocale()),'local_preflight.json');quit(status=0)
}
stopifnot(fromJSON(file.path(rc,'local_preflight.json'))$status=='PASS')
if(phase=='depth'){
 stopifnot(!file.exists(file.path(rc,'depth_started.json')));wj(list(time=as.character(Sys.time()),pid=Sys.getpid()),'depth_started.json')
 a<-readRDS(file.path(base,'model_artifact.rds'));lib<-rd(file.path(base,'tables/library_QC.csv'));stopifnot(identical(rownames(a$design),as.character(seq_len(32)))||nrow(a$design)==32)
 stopifnot(identical(colnames(a$dge),lib$library),nrow(a$dge)==539,nrow(a$tests)==530)
 v<-log2(lib$median_cell_full_gene_UMI);depth<-v-ave(v,lib$patient_unit,FUN=mean);design<-cbind(a$design,depth_log2_medianUMI=depth)
 stopifnot(qr(design)$rank==18,nrow(design)-ncol(design)==14)
 z<-list(y=a$dge,design=design,tp=chooseLowessSpan(nrow(a$dge)*sqrt(14),small.n=20,min.span=.02))
 stopifnot(max(abs(a$dge$samples$lib.size*a$dge$samples$norm.factors-lib$effective_library))<1e-7)
 wc(data.frame(library=lib$library,design,check.names=FALSE),'depth_model_design.csv')
 f<-qlfit(z);tt<-glmQLFTest(f,coef='candidate_statuscandidate')$table[a$tests$feature_id,,drop=FALSE]
 d<-data.frame(feature_id=rownames(tt),tt,q_BH_all=p.adjust(tt$PValue,'BH'));wc(d,'depth_all530_gene_effects.csv');stopifnot(all(is.finite(as.matrix(tt))))
 vv<-d$logFC;names(vv)<-d$feature_id;g<-gsea(vv,sets,'depth_fixed41')
 ss<-list(MYC_full=sets$HALLMARK_MYC_TARGETS_V1,MYC_nonstructural=setdiff(sets$HALLMARK_MYC_TARGETS_V1,rib));vb<-a$tests$logFC;names(vb)<-a$tests$feature_id
 s1<-gsea(vb,ss,'baseline_MYC_sensitivity');s2<-gsea(vv,ss,'depth_MYC_sensitivity');s<-rbind(s1,s2);s$q_BH_four_sensitivity_tests<-p.adjust(s$pval,'BH');wc(s,'MYC_four_sensitivity_tests.csv')
 saveRDS(list(design=design,fit=f,tests=d),file.path(root,'depth_model_artifact.rds'))
 wj(list(status='COMPLETE',fits=1,patients=16,rank=18,df=14,fit_genes=539,test_genes=530,TMM_offset_unchanged=TRUE,raw_count_objects_read=0,genes_q05=sum(d$q_BH_all<.05),programs_q05=sum(g$q_BH<.05,na.rm=TRUE)),'depth_complete.json')
} else if(phase=='external'){
 stopifnot(!file.exists(file.path(rc,'external_started.json')));wj(list(time=as.character(Sys.time()),pid=Sys.getpid()),'external_started.json')
 q<-file.path(root,'inputs');x<-rd(gzfile(file.path(q,'GSE246315_pseudobulk.csv.gz')));ids<-x$feature_id;pb<-as.matrix(x[,-1]);rownames(pb)<-ids;ds<-rd(file.path(q,'GSE246315_library_design.csv'));mapping<-rd(file.path(q,'GSE246315_feature_mapping.csv'));defs<-rd(file.path(q,'definition.csv'))$gene
 stopifnot(identical(colnames(pb),ds$library),nrow(pb)==33538,ncol(pb)==22,length(unique(ds$patient_unit))==11,all(ds$n_cells>=5),sum(ds$n_cells[ds$group=='A'])==792,sum(ds$n_cells[ds$group=='B'])==839,all(colSums(pb)==ds$full_gene_UMI))
 keep<-filterByExpr(DGEList(pb),group=ds$arm,min.count=10,min.total.count=15,large.n=10,min.prop=.7)
 defmask<-mapping$symbol%in%defs;tested<-keep&!defmask;wc(data.frame(mapping,filter_pass=keep,definition=defmask,tested=tested),'GSE246315_all33538_filter_ledger.csv')
 z<-fit_base(pb,ds,keep);stopifnot(qr(z$design)$rank==12,nrow(z$design)-ncol(z$design)==10);f<-qlfit(z);tt<-glmQLFTest(f,coef='candidate_statuscandidate')$table[ids[tested],,drop=FALSE]
 d<-data.frame(feature_id=rownames(tt),symbol=mapping$symbol[match(rownames(tt),mapping$feature_id)],tt,q_BH_all=p.adjust(tt$PValue,'BH'))
 lc<-cpm(z$y,log=TRUE,prior.count=2);pts<-unique(ds$patient_unit);delta<-sapply(pts,function(p)lc[ids[tested],ds$patient_unit==p&ds$group=='A']-lc[ids[tested],ds$patient_unit==p&ds$group=='B']);d$n_patients_positive<-rowSums(delta>0);d$n_patients_negative<-rowSums(delta<0)
 wc(d,'GSE246315_all_tested_gene_effects.csv');wc(data.frame(feature_id=rownames(delta),symbol=d$symbol,delta,check.names=FALSE),'GSE246315_patient_deltas.csv');wc(data.frame(library=ds$library,z$design,check.names=FALSE),'GSE246315_design_matrix.csv');wc(cbind(ds,z$y$samples[,c('lib.size','norm.factors')]),'GSE246315_library_QC.csv')
 # Unique symbol mapping defined across all full features, never chosen by expression or effect.
 unique_symbol<-mapping$symbol_unique[match(d$feature_id,mapping$feature_id)];ok<-tolower(as.character(unique_symbol))=='true' & !is.na(d$symbol) & d$symbol!='';v<-d$logFC[ok];names(v)<-d$symbol[ok]
 g<-gsea(v,sets,'GSE246315_fixed41');saveRDS(list(design=z$design,dge=z$y,fit=f,tests=d),file.path(root,'GSE246315_model_artifact.rds'))
 wj(list(status='COMPLETE',fits=1,patients=11,A=792,B=839,rank=12,df=10,fit_genes=sum(keep),tested_genes=nrow(d),rank_genes=length(v),nonunique_symbol_rank_exclusions=sum(!ok),genes_q05=sum(d$q_BH_all<.05),programs_q05=sum(g$q_BH<.05,na.rm=TRUE)),'external_complete.json')
} else if(phase=='perturbation'){
 stopifnot(!file.exists(file.path(rc,'perturbation_gsea_complete.json')))
 d<-rd(file.path(out,'Marchingo_humanRNA_matched_background.csv'));v<-d$human_logFC;names(v)<-d$human_gene
 ss<-list(Myc_dependent_WT_higher=d$human_gene[tolower(as.character(d$WT_higher_original_threshold))=='true'],Myc_repressed_KO_higher=d$human_gene[tolower(as.character(d$KO_higher_original_threshold))=='true'])
 stopifnot(length(v)==273,length(ss[[1]])==162,length(ss[[2]])==4,!anyNA(unlist(ss)))
 g<-gsea(v,ss,'Marchingo_response_in_human_AB')
 wj(list(status='COMPLETE',rank_genes=length(v),sets=2,interpretation='Cross-species protein perturbation signature association in observational human RNA; not human MYC causality'),'perturbation_gsea_complete.json')
} else stop('Unknown phase')
