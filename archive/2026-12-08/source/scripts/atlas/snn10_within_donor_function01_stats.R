args <- commandArgs(trailingOnly=TRUE)
mode <- args[1]; out <- args[2]
options(digits=17)
summ <- function(x,y) {
 stopifnot(length(x)==length(y),all(is.finite(x)),all(is.finite(y)))
 d<-x-y; z<-d[d!=0]; ranks<-rank(abs(z),ties.method='average')
 p<-if(!length(z)) 1 else wilcox.test(x,y,paired=TRUE,alternative='two.sided',exact=FALSE,correct=TRUE)$p.value
 data.frame(n=length(d),n_nonzero=length(z),positive=sum(d>0),zero=sum(d==0),negative=sum(d<0),
  median_delta=median(d),q25=unname(quantile(d,.25)),q75=unname(quantile(d,.75)),
  V=sum(ranks[z>0]),rank_biserial=if(length(z)) sum(sign(z)*ranks)/sum(ranks) else 0,
  p=p,status=if(length(z)) 'EVALUABLE' else 'ALL_ZERO_DIFFERENCES')
}
capture.output(sessionInfo(),file=file.path(out,'R_sessionInfo.txt'))
if(mode=='preflight') {
 fixtures<-list(c(-3,-2,-1,0,1,2,2,4),c(0,0,0,0),c(1,1,2,3,4),c(-1,-1,-2,-3,-4))
 a<-do.call(rbind,lapply(seq_along(fixtures),function(i)cbind(id=i,summ(fixtures[[i]],rep(0,length(fixtures[[i]]))))))
 write.csv(a,file.path(out,'synthetic_R.csv'),row.names=FALSE)
 p<-c(.001,.03,.2,.04,.7,1,.004,.02,.01)
 write.csv(data.frame(p=p,holm=p.adjust(p,'holm',n=9)),file.path(out,'synthetic_holm.csv'),row.names=FALSE)
 stopifnot(inherits(try(summ(c(1,NA),c(0,0)),silent=TRUE),'try-error'))
 cat('SYNTHETIC_PASS\n')
} else if(mode=='run') {
 d<-read.csv(file.path(out,'paired_program_values.csv'),check.names=FALSE)
 d$eligible5<-toupper(as.character(d$eligible5))=='TRUE'
 keys<-unique(d[,c('program','reference')]);stopifnot(nrow(keys)==9)
 rows<-lapply(seq_len(nrow(keys)),function(i) {
  k<-keys[i,];q<-d[d$program==k$program & d$reference==k$reference & d$eligible5,]
  stopifnot(nrow(q)==14,length(unique(q$patient))==14)
  cbind(k,summ(q$score10,q$score_ref))
 })
 r<-do.call(rbind,rows);r$holm_m9<-p.adjust(r$p,'holm',n=9)
 write.csv(r,file.path(out,'primary_9_comparisons.csv'),row.names=FALSE)
 cat('NINE_PAIRED_TESTS_COMPLETE\n')
} else stop('Unknown mode')
