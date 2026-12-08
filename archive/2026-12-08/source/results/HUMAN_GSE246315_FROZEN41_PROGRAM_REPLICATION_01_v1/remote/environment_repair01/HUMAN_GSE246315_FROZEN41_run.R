options(warn=1,stringsAsFactors=FALSE)
root<-normalizePath(commandArgs(TRUE)[1])
lib<-'/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE253903_CAI41_PROGRAM_ANALYSIS_01_v1/Rlib'
.libPaths(c(lib,.libPaths()))
suppressPackageStartupMessages({library(fgsea);library(BiocParallel);library(jsonlite);library(digest)})
stopifnot(packageVersion('fgsea')==package_version('1.36.2'),startsWith(find.package('fgsea'),lib))
capture.output(sessionInfo(),file='sessionInfo.txt')
wc<-function(x,p)write.csv(x,p,row.names=FALSE,na='NA')
bh<-function(p,eligible){a<-rep(NA_real_,length(p));i<-which(eligible&is.finite(p));a[i]<-p.adjust(p[i],'BH');a}
grade<-function(same,q,p,core,eval){if(!eval)return('NOT_EVALUABLE');if(is.na(same))return('DISCOVERY_NOT_EVALUABLE');if(!same)return('OPPOSITE_DIRECTION');if(q<.05)return(if(core)'PRIMARY_SUPPORT' else 'SUPPLEMENTARY_SUPPORT');if(q<.25||p<.05)return('SAME_DIRECTION_EXPLORATORY');'DIRECTION_ONLY'}
if(startsWith(basename(getwd()),'environment')){
 parse(file.path(root,'code/HUMAN_GSE246315_FROZEN41_run.R'))
 v<-setNames(seq(3,-3,length.out=100),paste0('s',1:100));ss<-list(up=names(v)[1:10],down=names(v)[91:100],small=names(v)[1:4])
 set.seed(25390341);a<-fgseaSimple(ss,v,nperm=10000,minSize=5,maxSize=500,scoreType='std',gseaParam=1,BPPARAM=SerialParam())
 stopifnot(nrow(a)==2,a[pathway=='up',NES]>0,a[pathway=='down',NES]<0,all(is.finite(a$pval)))
 p<-c(.01,.04,.2,NA);core<-c(TRUE,TRUE,FALSE,TRUE)
 stopifnot(isTRUE(all.equal(bh(p,core),c(.02,.04,NA,NA))),isTRUE(all.equal(bh(p,rep(TRUE,4)),c(.03,.06,.2,NA))))
 stopifnot(grade(TRUE,.04,.01,TRUE,TRUE)=='PRIMARY_SUPPORT',grade(FALSE,.01,.001,TRUE,TRUE)=='OPPOSITE_DIRECTION',grade(TRUE,.2,.1,TRUE,TRUE)=='SAME_DIRECTION_EXPLORATORY',grade(TRUE,.4,.2,TRUE,TRUE)=='DIRECTION_ONLY',grade(NA,NA,NA,TRUE,FALSE)=='NOT_EVALUABLE')
 write_json(list(status='PASS',real_expression_read=FALSE,fgsea=as.character(packageVersion('fgsea')),R=R.version.string,library=lib,checks=c('parse','package','direction','size_filter','finite_P','dual_BH','NA','grades'),versions=as.list(sapply(c('fgsea','BiocParallel','jsonlite','digest','data.table','fastmatch'),function(x)as.character(packageVersion(x))))),'receipt.json',auto_unbox=TRUE,pretty=TRUE)
 cat('ENVIRONMENT_PASS\n');quit(status=0)
}
stopifnot(fromJSON(file.path(root,'environment_repair01/receipt.json'))$status=='PASS')
cfg<-fromJSON(file.path(root,'design_freeze.json'));inp<-file.path(root,'inputs')
verify<-function(){for(i in seq_len(nrow(cfg$staged))){x<-cfg$staged[i,];p<-file.path(inp,x$path);stopifnot(file.info(p)$size==x$bytes,digest(file=p,algo='sha256')==x$sha256)};TRUE}
stopifnot(verify());write_json(list(input_integrity='PASS',time=as.character(Sys.time()),expression_read=FALSE),'pre.json',auto_unbox=TRUE)
sets<-fromJSON(file.path(inp,'gene_sets41.json'));core<-read.csv(file.path(inp,'core17.csv'));disc<-read.csv(file.path(inp,'discovery.csv'))
stopifnot(length(sets)==41,nrow(core)==17,digest(file=file.path(inp,'core17.csv'),algo='sha256')==cfg$core17_sha256)
run_branch<-function(branch){
 w<-file.path(getwd(),branch);stopifnot(!dir.exists(w));dir.create(w)
 d<-read.csv(file.path(inp,branch,'fixed853_effects.csv'));r<-d[d$estimable,]
 stopifnot(nrow(d)==853,all(is.finite(r$logFC)),!anyDuplicated(r$source_symbol),all(r$reason=='EVALUABLE'))
 r<-r[order(-r$logFC,r$source_feature_id,method='radix'),];wc(r,file.path(w,'rank_input.csv'))
 v<-setNames(r$logFC,r$source_symbol)
 out<-data.frame(branch=branch,pathway=names(sets),input_genes=nrow(r),whole_set_n=lengths(sets),size=vapply(sets,function(s)sum(s%in%names(v)),integer(1)))
 out$eligible<-out$size>=5&out$size<=500;out$coverage<-ifelse(out$size<5,'INSUFFICIENT_COVERAGE',ifelse(out$size>500,'ABOVE_MAX_SIZE',ifelse(out$size<10,'LOW_COVERAGE_5_9','GE10')))
 out$core17<-out$pathway%in%core$pathway
 set.seed(cfg$seed);a<-as.data.frame(fgseaSimple(sets,v,nperm=cfg$nperm,minSize=cfg$minSize,maxSize=cfg$maxSize,scoreType='std',gseaParam=1,BPPARAM=SerialParam()))
 stopifnot(setequal(a$pathway,out$pathway[out$eligible]),all(is.finite(a$pval)))
 le<-do.call(rbind,lapply(seq_len(nrow(a)),function(i){g<-a$leadingEdge[[i]];data.frame(branch=branch,pathway=a$pathway[i],gene=g,logFC=unname(v[g]))}))
 wc(le,file.path(w,'leading_edge.csv'))
 a$leadingEdge<-vapply(a$leadingEdge,paste,collapse=';',character(1));m<-match(out$pathway,a$pathway)
 for(n in c('ES','NES','pval','nMoreExtreme','leadingEdge'))out[[n]]<-a[[n]][m]
 out$padj_all<-bh(out$pval,out$eligible);out$padj_discovery17<-bh(out$pval,out$core17&out$eligible)
 out$fixed_primary_family_n<-17L;out$tested_primary_family_n<-sum(out$core17&out$eligible);out$tested_all_family_n<-sum(out$eligible)
 dm<-match(out$pathway,disc$pathway);out$discovery_NES<-disc$NES[dm];out$discovery_FDR<-disc$FDR[dm];out$discovery_size<-disc$size[dm]
 out$same_direction<-ifelse(out$eligible&is.finite(out$discovery_NES),sign(out$NES)==sign(out$discovery_NES),NA)
 out$evidence_grade<-vapply(seq_len(nrow(out)),function(i)grade(out$same_direction[i],if(out$core17[i])out$padj_discovery17[i] else out$padj_all[i],out$pval[i],out$core17[i],out$eligible[i]),character(1))
 wc(out,file.path(w,'all41.csv'))
 members<-do.call(rbind,lapply(names(sets),function(p){g<-sets[[p]];j<-match(g,d$source_symbol);data.frame(branch=branch,pathway=p,gene=g,in_fixed853=!is.na(j),estimable=ifelse(is.na(j),FALSE,d$estimable[j]),reason=ifelse(is.na(j),'OUTSIDE_FIXED853',d$reason[j]),logFC=d$logFC[j],leading_edge=g%in%le$gene[le$pathway==p])}))
 wc(members,file.path(w,'member_coverage.csv'))
 write_json(list(status='COMPLETE',branch=branch,input_genes=nrow(r),tested=sum(out$eligible),core_tested=sum(out$core17&out$eligible),seed=cfg$seed,DE_refits=0),file.path(w,'receipt.json'),auto_unbox=TRUE,pretty=TRUE)
 cat('BRANCH_COMPLETE',branch,'\n');out
}
ans<-parallel::mclapply(cfg$branches,run_branch,mc.cores=2,mc.preschedule=FALSE,mc.set.seed=FALSE)
stopifnot(!any(vapply(ans,inherits,logical(1),'try-error')))
all<-do.call(rbind,ans);wc(all,'all_branches_all41.csv')
corr_rows<-list()
for(b in cfg$branches)for(f in c('core17','all41')){
 d<-all[all$branch==b & (f=='all41'|all$core17)&is.finite(all$NES)&is.finite(all$discovery_NES),]
 corr_rows[[length(corr_rows)+1]]<-data.frame(branch=b,family=f,n=nrow(d),same_n=sum(d$same_direction),same_fraction=mean(d$same_direction),pearson=cor(d$NES,d$discovery_NES,method='pearson'),spearman=cor(d$NES,d$discovery_NES,method='spearman'),P_not_computed='dependent_gene_sets_descriptive_only')
}
corr<-do.call(rbind,corr_rows)
wc(corr,'NES_concordance.csv');stopifnot(verify())
write_json(list(status='EXECUTION_COMPLETE_AWAITING_REVIEW',branches=length(ans),rows=nrow(all),inputs_pre_post='PASS',new_DE_fits=0,expression_read=FALSE,workers=2,internal_threads=1),'receipt.json',auto_unbox=TRUE,pretty=TRUE)
cat('ALL_BRANCHES_COMPLETE\n')
