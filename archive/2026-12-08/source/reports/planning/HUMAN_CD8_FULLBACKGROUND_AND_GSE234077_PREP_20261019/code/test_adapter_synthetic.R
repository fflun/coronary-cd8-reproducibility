args<-commandArgs(TRUE)
source(file.path(args[1],'fullbackground_adapter.R'))
tt<-data.frame(logFC=c(2,-1,.5),PValue=c(.001,.2,.05),row.names=c('def','a','b'))
z<-full_table_adapter(tt,'def',c(def='DEF',a='A',b='B'))
stopifnot(nrow(z$all_fit_features)==3,nrow(z$full_nondefinition_rank)==2,
          is.na(z$all_fit_features['def','q_BH_full_nondefinition']),
          identical(z$full_nondefinition_rank$symbol,c('B','A')),
          isTRUE(all.equal(z$all_fit_features[c('a','b'),'q_BH_full_nondefinition'],c(.2,.1))))
stopped<-tryCatch({rebuild_primary_review_only('.','GSE246315','unused');FALSE},error=function(e)grepl('REVIEW_ONLY',conditionMessage(e)))
stopifnot(stopped)
# Compare unchanged function expressions without loading edgeR or evaluating fits.
extract<-function(p,n){x<-parse(p);x[vapply(x,function(e)is.call(e)&&identical(e[[1]],as.name('<-'))&&is.symbol(e[[2]])&&as.character(e[[2]])%in%n,logical(1))]}
f1<-extract(file.path(args[1],'paired_core.R'),c('fit_base','qlfit'))
f2<-extract(file.path(args[1],'original_paired_v1b.R'),c('fit_base','qlfit'))
stopifnot(identical(f1,f2))
cat('PASS: syntax, original function AST equality, definition exclusion after full table, BH scope, full rank without effect/P cutoff, review-only guard. No real data/package/model read.\n')
