args <- commandArgs(trailingOnly=TRUE)
mode <- args[1]; out <- args[2]
options(digits=17,warn=1)
capture.output(sessionInfo(),file=file.path(out,'R_sessionInfo.txt'))
# Reuse the accepted clinical rank-sum call, one new endpoint only.
cmp <- function(x,y,id) {
 stopifnot(length(x)>1,length(y)>1,all(is.finite(c(x,y))))
 if(length(unique(c(x,y)))==1) {u<-length(x)*length(y)/2; p<-1} else {
  w<-wilcox.test(x,y,paired=FALSE,alternative='two.sided',exact=FALSE,correct=TRUE)
  u<-unname(w$statistic); p<-w$p.value
 }
 data.frame(endpoint=id,n_ICM=length(x),n_NICM=length(y),median_ICM=median(x),median_NICM=median(y),
  median_difference=median(x)-median(y),U=u,rank_biserial=2*u/(length(x)*length(y))-1,p=p)
}
if(mode=='preflight') {
 a<-cmp(c(1,2,2,4,6),c(2,3,3,5),'ties')
 b<-cmp(c(0,0,1),c(0,0,2),'zero')
 c<-cmp(c(1,1,1),c(1,1,1),'constant')
 d<-cmp(c(3,4,5),c(0,1,2),'positive')
 stopifnot(inherits(try(cmp(c(1,NA),c(1,2),'NA'),silent=TRUE),'try-error'))
 write.csv(rbind(a,b,c,d),file.path(out,'synthetic_R.csv'),row.names=FALSE)
 cat('SYNTHETIC PREFLIGHT PASS\n'); quit(status=0)
}
stopifnot(mode=='run',file.exists(file.path(out,'../receipts/input_ready.json')),
 !file.exists(file.path(out,'primary_comparison.csv')))
d<-read.csv(file.path(out,'donor_gzmk_gap.csv'),check.names=FALSE)
stopifnot(!anyDuplicated(d$patient))
q<-d[toupper(as.character(d$eligible5))=='TRUE' & d$HF %in% c('ICM','NICM'),]
stopifnot(sum(q$HF=='ICM')==6,sum(q$HF=='NICM')==6,'sample37' %in% q$sample)
ans<-cmp(q$delta[q$HF=='ICM'],q$delta[q$HF=='NICM'],'GZMK_D10_minus_6_ICM_minus_NICM_ge5')
write.csv(ans,file.path(out,'primary_comparison.csv'),row.names=FALSE)
cat('ONE PRIMARY TEST COMPLETE; no sensitivity P values\n')
