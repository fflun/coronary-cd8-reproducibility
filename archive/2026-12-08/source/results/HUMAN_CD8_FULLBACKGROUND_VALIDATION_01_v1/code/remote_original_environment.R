args<-commandArgs(TRUE)
Sys.setlocale('LC_CTYPE','en_US.UTF-8')
root<-normalizePath(args[1]);stage<-args[2]
options(warn=1,stringsAsFactors=FALSE)
.libPaths(c('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE253903_CAI41_PROGRAM_ANALYSIS_01_v1/Rlib','/home/data/t130627/R_libs',.libPaths()))
suppressPackageStartupMessages({library(edgeR);library(limma);library(statmod);library(fgsea);library(BiocParallel);library(jsonlite);library(digest)})
rd<-function(p)read.csv(p,check.names=FALSE)
wc<-function(x,p)write.csv(x,p,row.names=FALSE,na='NA')
wj<-function(x,p)write_json(x,p,pretty=TRUE,auto_unbox=TRUE,na='null',digits=16)
cfg<-fromJSON(file.path(root,'inputs/CONFIG.json'))
versions<-sapply(names(cfg$versions),function(p)as.character(packageVersion(p)))
stopifnot(all(versions==unlist(cfg$versions)),all(Sys.getenv(c('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'))=='1'))
source(file.path(root,'code/paired_core.R'));source(file.path(root,'code/cai_runGSEA_adapted.R'))
sha<-function(p){con<-file(p,'rb');on.exit(close(con));digest(readBin(con,'raw',n=file.info(p)$size),algo='sha256',serialize=FALSE)}
verify<-function(){for(i in seq_len(nrow(cfg$staged))){v<-cfg$staged[i,];p<-file.path(root,v$path);stopifnot(file.info(p)$size==v$bytes,sha(p)==v$sha256)};TRUE}
bh<-function(p,eligible){z<-rep(NA_real_,length(p));ix<-which(eligible&is.finite(p));z[ix]<-p.adjust(p[ix],'BH');z}
if(stage=='preflight'){
 stopifnot(!file.exists(file.path(root,'preflight/PASS.json')))
 set.seed(20261011);ds<-data.frame(library=paste0('L',1:16),patient_unit=rep(paste0('P',1:8),each=2),arm=rep(c('reference','candidate'),8))
 x<-matrix(rnbinom(3000*16,mu=100,size=10),3000,16,dimnames=list(paste0('g',1:3000),ds$library));x[1,ds$arm=='candidate']<-x[1,ds$arm=='candidate']*8;x[2,]<-0;x[3,]<-0;x[3,1]<-1
 keep<-filterByExpr(DGEList(x),group=ds$arm,min.count=10,min.total.count=15,large.n=10,min.prop=.7)
 stopifnot(identical(as.logical(keep),as.logical(rowSums(cpm(x)>=10/median(colSums(x))*1e6)>=8&rowSums(x)>=15)))
 z<-fit_base(x,ds,keep);f<-qlfit(z);tt<-glmQLFTest(f,coef='candidate_statuscandidate')$table
 stopifnot(tt['g1','logFC']>0,ncol(z$design)==9,nrow(z$design)-ncol(z$design)==7)
 ex<-function(p){x<-parse(p);x[vapply(x,function(e)is.call(e)&&identical(e[[1]],as.name('<-'))&&is.symbol(e[[2]])&&as.character(e[[2]])%in%c('fit_base','qlfit'),logical(1))]}
 stopifnot(identical(ex(file.path(root,'code/paired_core.R')),ex(file.path(root,'code/original_paired_v1b.R'))))
 st<-setNames(seq(3,-3,length.out=100),paste0('s',1:100));sets<-list(up=names(st)[1:10],down=names(st)[91:100],small=names(st)[1:4]);set.seed(cfg$seed)
 g<-runGSEA(st,sets,NULL,FALSE);stopifnot(nrow(g)==2,g[pathway=='up',NES]>0,g[pathway=='down',NES]<0)
 stopifnot(isTRUE(all.equal(bh(c(.01,.04,.2,NA),c(TRUE,TRUE,FALSE,FALSE)),c(.02,.04,NA,NA))))
 capture.output(sessionInfo(),file=file.path(root,'preflight/sessionInfo.txt'))
 wj(list(status='PASS',versions=as.list(versions),package_paths=lapply(names(versions),find.package),R=R.version.string,real_research_reads=0,synthetic_DE=1,synthetic_GSEA=1,checks=c('unaltered_function_AST','filter_manual_equivalence','paired_design_direction_df','original_QL_interface','Cai_fgsea_interface_direction_coverage','eligible_only_BH'),workers=2,threads_per_worker=1,total_budget_GiB=4),file.path(root,'preflight/PASS.json'))
 cat('PREFLIGHT_PASS\n');quit(status=0)
}
stopifnot(fromJSON(file.path(root,'preflight/PASS.json'))$status=='PASS',verify())
cohort<-args[3];stopifnot(cohort%in%cfg$cohorts);branch<-cfg$branches[[cohort]]
inp<-file.path(root,'inputs',cohort);out<-file.path(root,cohort)
if(stage=='de'){
 stopifnot(!dir.exists(out));dir.create(out)
 capture.output(sessionInfo(),file=file.path(out,'sessionInfo_DE.txt'))
 ds<-rd(file.path(inp,'library_design.csv'));if(cohort=='GSE246315')ds<-ds[ds$model==branch,,drop=FALSE]
 con<-gzfile(file.path(inp,'counts.csv.gz'),'rt');tab<-read.csv(con,check.names=FALSE);close(con)
 pb<-as.matrix(tab[,-1]);rownames(pb)<-tab[[1]];pb<-pb[,ds$library,drop=FALSE]
 ledger<-rd(file.path(inp,'filter_ledger.csv'));defs<-rd(file.path(inp,'definition.csv'))$feature_ids
 stopifnot(nrow(pb)==33538,!anyDuplicated(rownames(pb)),identical(ledger$feature_id,rownames(pb)),length(defs)==25,all(pb>=0&pb==round(pb)),all(colSums(pb)==ds$total_UMI))
 expected<-if(cohort=='GSE246315')c(patients=8,candidate=1578,reference=636,fit=3460,test=3447) else c(patients=16,candidate=903,reference=399,fit=1170,test=1159)
 stopifnot(length(unique(ds$patient_unit))==expected['patients'],sum(ds$n_cells[ds$arm=='candidate'])==expected['candidate'],sum(ds$n_cells[ds$arm=='reference'])==expected['reference'],all(table(ds$patient_unit)==2),all(ds$n_cells[ds$arm=='candidate']>=5),all(ds$n_cells[ds$arm=='reference']>=10))
 checkkeep<-filterByExpr(DGEList(pb),group=ds$arm,min.count=10,min.total.count=15,large.n=10,min.prop=.7)
 stopifnot(identical(as.logical(checkkeep),as.logical(ledger$keep)))
 z<-fit_base(pb,ds,ledger$keep);oldparam<-fromJSON(file.path(inp,'old_parameters.json'));olddesign<-rd(file.path(inp,'old_design_matrix.csv'))
 stopifnot(nrow(z$y)==expected['fit'],isTRUE(all.equal(z$tp,oldparam$top_proportion,tolerance=1e-12)),identical(colnames(z$design),names(olddesign)[-1]),identical(ds$library,olddesign$library),all(z$design==as.matrix(olddesign[,-1])))
 oldqc<-rd(file.path(inp,'old_library_QC.csv'));oldqc<-oldqc[match(ds$library,oldqc$library),]
 stopifnot(isTRUE(all.equal(as.numeric(z$y$samples$norm.factors),oldqc$norm.factors,tolerance=1e-10)),all(z$y$samples$lib.size==oldqc$lib.size))
 saveRDS(list(counts=pb,mask=ledger$keep,library_design=ds,definition_ids=defs,design=z$design,y=z$y,top_proportion=z$tp),file.path(out,'INPUT_BEFORE_FIT.rds'))
 wj(list(status='FITTING',pid=Sys.getpid(),cohort=cohort,branch=branch,fit_features=nrow(z$y),expected_test_features=expected['test'],design_rank=ncol(z$design),residual_df=nrow(z$design)-ncol(z$design),mask_matches_original=TRUE,TMM_matches_original=TRUE,original_cells_unchanged=TRUE,QL=list(dispersion='NULL',legacy=FALSE,robust=TRUE,abundance_trend=TRUE,winsor_tail_p=c(.05,.10),top_proportion=z$tp)),file.path(out,'FIT_STARTED.json'))
 f<-qlfit(z);test<-glmQLFTest(f,coef='candidate_statuscandidate')
 saveRDS(list(fit=f,test=test,y=z$y,mask=ledger$keep,library_design=ds,design=z$design,definition_ids=defs,top_proportion=z$tp,versions=versions,source_manifest=cfg$staged),file.path(out,'FULL_MODEL.rds'))
 tt<-test$table;old<-rd(file.path(inp,'old853.csv'));old<-old[old$estimable,,drop=FALSE];ix<-match(old$target_feature_ids,rownames(tt));stopifnot(!anyNA(ix))
 checks<-do.call(rbind,lapply(c('logFC','logCPM','F','PValue'),function(k){v<-tt[[k]][ix];u<-old[[k]];data.frame(statistic=k,n=length(u),max_abs_difference=max(abs(v-u)),max_scaled_difference=max(abs(v-u)/pmax(1,abs(u))),pass=all(abs(v-u)<=1e-8*pmax(1,abs(u))))}))
 wc(checks,file.path(out,'old853_statistic_consistency.csv'))
 detail<-data.frame(feature_id=old$target_feature_ids);for(k in c('logFC','logCPM','F','PValue')){detail[[paste0('old_',k)]]<-old[[k]];detail[[paste0('new_',k)]]<-tt[[k]][ix]};wc(detail,file.path(out,'old853_statistic_pairs.csv'))
 if(!all(checks$pass))stop('OLD853_STATISTIC_MISMATCH: saved model retained; do not refit or launch GSEA before diagnosis')
 tt$feature_id<-rownames(tt);tt$definition25<-tt$feature_id%in%defs;tt$q_BH_full_nondefinition<-NA_real_;j<-!tt$definition25;tt$q_BH_full_nondefinition[j]<-p.adjust(tt$PValue[j],'BH')
 if(cohort=='GSE246315'){feat<-read.delim(file.path(inp,'feature_map.tsv'),header=FALSE);tt$symbol<-feat[[2]][match(tt$feature_id,feat[[1]])]}else tt$symbol<-tt$feature_id
 stopifnot(sum(j)==expected['test'],all(is.finite(tt$logFC)),all(is.finite(tt$PValue)),!anyNA(tt$symbol[j]),!anyDuplicated(tt$symbol[j]))
 ranks<-tt[j,];ranks<-ranks[order(-ranks$logFC,ranks$feature_id,method='radix'),]
 wc(tt,file.path(out,'all_fit_features.csv'));wc(ranks,file.path(out,'full_nondefinition_rank.csv'));wc(data.frame(library=ds$library,z$design,check.names=FALSE),file.path(out,'design_matrix.csv'))
 wc(cbind(ds,z$y$samples[,c('lib.size','norm.factors')]),file.path(out,'library_QC.csv'))
 lc<-cpm(z$y,log=TRUE,prior.count=2);wc(data.frame(feature_id=rownames(lc),lc,check.names=FALSE),file.path(out,'full_fit_logCPM.csv'))
 delta<-sapply(unique(ds$patient_unit),function(pt)lc[,ds$patient_unit==pt&ds$arm=='candidate']-lc[,ds$patient_unit==pt&ds$arm=='reference'])
 wc(data.frame(feature_id=rownames(delta),definition25=rownames(delta)%in%defs,delta,check.names=FALSE),file.path(out,'patient_deltas.csv'))
 stopifnot(verify());wj(list(status='PASS',cohort=cohort,branch=branch,fit_features=nrow(tt),test_features=nrow(ranks),old853_compared=nrow(old),old853_all_statistics_pass=TRUE,scientific_DE_fits=1,counts_reads=1,positive='A+B greater than C+U',up_gene_BH05=sum(ranks$q_BH_full_nondefinition<.05&ranks$logFC>0),down_gene_BH05=sum(ranks$q_BH_full_nondefinition<.05&ranks$logFC<0)),file.path(out,'DE_COMPLETE.json'));cat('DE_PASS',cohort,'\n');quit(status=0)
}
stopifnot(stage=='gsea',fromJSON(file.path(out,'DE_COMPLETE.json'))$status=='PASS',!file.exists(file.path(out,'GSEA_COMPLETE.json')))
sets<-fromJSON(file.path(root,'inputs/gene_sets41.json'));core<-rd(file.path(root,'inputs/core17.csv'));rank<-rd(file.path(out,'full_nondefinition_rank.csv'));stopifnot(length(sets)==41,nrow(core)==17)
v<-setNames(rank$logFC,rank$symbol);stopifnot(!anyDuplicated(names(v)),all(is.finite(v)))
coverage<-vapply(sets,function(s)sum(s%in%names(v)),integer(1));eligible<-coverage>=cfg$minSize&coverage<=cfg$maxSize
set.seed(cfg$seed);g<-as.data.frame(runGSEA(v,sets,NULL,FALSE));stopifnot(setequal(g$pathway,names(sets)[eligible]))
ans<-data.frame(cohort=cohort,branch=branch,pathway=names(sets),input_genes=length(v),whole_set_n=lengths(sets),size=coverage,eligible=eligible,coverage=ifelse(coverage<5,'INSUFFICIENT_COVERAGE',ifelse(coverage<10,'LOW_COVERAGE_5_9','GE10')),core17=names(sets)%in%core$pathway)
m<-match(ans$pathway,g$pathway);for(k in c('ES','NES','pval','nMoreExtreme'))ans[[k]]<-g[[k]][m]
le<-do.call(rbind,lapply(seq_len(nrow(g)),function(i)data.frame(cohort=cohort,pathway=g$pathway[i],symbol=g$leadingEdge[[i]],logFC=unname(v[g$leadingEdge[[i]]]))));wc(le,file.path(out,'leading_edge.csv'))
ans$leading_edge<-vapply(ans$pathway,function(p)paste(le$symbol[le$pathway==p],collapse=';'),character(1))
ans$q_BH_all41<-bh(ans$pval,ans$eligible);ans$q_BH_core17<-bh(ans$pval,ans$eligible&ans$core17)
ans$family_all41<-paste(cohort,branch,'FULLBACKGROUND_ALL41',sep='_');ans$family_core17<-paste(cohort,branch,'FULLBACKGROUND_CORE17',sep='_')
ans$planned_all_n<-41;ans$tested_all_n<-sum(ans$eligible);ans$planned_core_n<-17;ans$tested_core_n<-sum(ans$eligible&ans$core17)
old<-rd(file.path(inp,'old_programs.csv'));j<-match(ans$pathway,old$pathway);stopifnot(!anyNA(j))
for(k in c('input_genes','size','NES','pval','padj_all','padj_discovery17','leadingEdge'))ans[[paste0('old_restricted853_',k)]]<-old[[k]][j]
wc(ans,file.path(out,'full41_with_old_comparison.csv'))
members<-do.call(rbind,lapply(names(sets),function(p){s<-sets[[p]];data.frame(cohort=cohort,pathway=p,symbol=s,in_full_rank=s%in%names(v),logFC=unname(v[s]),leading_edge=s%in%le$symbol[le$pathway==p])}));wc(members,file.path(out,'all41_member_coverage.csv'))
capture.output(sessionInfo(),file=file.path(out,'sessionInfo_GSEA.txt'));stopifnot(verify())
wj(list(status='PASS',scientific_GSEA_calls=1,seed=cfg$seed,nperm=10000,minSize=5,maxSize=500,scoreType='std',gseaParam=1,planned_all41=41,tested_all41=sum(eligible),planned_core17=17,tested_core17=sum(eligible&ans$core17),core_significant=sum(ans$q_BH_core17<.05,na.rm=TRUE),all_significant=sum(ans$q_BH_all41<.05,na.rm=TRUE),BH_rule='eligible finite P within preset family; original bh() rule',DE_refit_this_stage=0),file.path(out,'GSEA_COMPLETE.json'));cat('GSEA_PASS',cohort,'\n')
