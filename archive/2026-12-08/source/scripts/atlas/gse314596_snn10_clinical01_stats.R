args <- commandArgs(trailingOnly=TRUE)
mode <- args[1]; out <- args[2]
options(digits=17,warn=1)
savecsv <- function(x,n) write.csv(x,file.path(out,n),row.names=FALSE,na='NA')
capture.output(sessionInfo(),file=file.path(out,'R_sessionInfo.txt'))
# Same frozen R stats implementation as the accepted prior clinical task.
cmp <- function(x,y,id) {
 stopifnot(length(x)>1,length(y)>1,all(is.finite(c(x,y))))
 w<-wilcox.test(x,y,alternative='two.sided',paired=FALSE,exact=FALSE,correct=TRUE)
 data.frame(endpoint=id,n_ICM=length(x),n_NICM=length(y),median_ICM=median(x),
 median_NICM=median(y),median_difference=median(x)-median(y),U=unname(w$statistic),
 rank_biserial=2*unname(w$statistic)/(length(x)*length(y))-1,p=w$p.value)
}
if(mode=='preflight') {
 a<-cmp(c(1,2,2,4,6),c(2,3,3,5),'tied_fixture')
 b<-cmp(c(0,0,1),c(0,0,2),'zero_fixture')
 savecsv(rbind(a,b),'synthetic.csv')
 savecsv(data.frame(p=c(.03,.01),adjusted=p.adjust(c(.03,.01),'holm')),'synthetic_holm.csv')
 stopifnot(median(c(2,4))==3,is.na(median(numeric())))
 cat('PREFLIGHT PASS; synthetic only\n');quit(status=0)
}
stopifnot(mode=='run',file.exists(file.path(out,'../receipts/preflight.json')))
d<-read.csv(file.path(out,'donor_analysis_input.csv'),check.names=FALSE)
# Python CSV writes True/False; preserve the exact frozen eligibility booleans.
stopifnot(all(as.character(d$eligible5_6) %in% c('True','False','TRUE','FALSE')))
d$eligible5_6<-toupper(as.character(d$eligible5_6))=='TRUE'
stopifnot(nrow(d)==26,!anyDuplicated(d$patient),sum(d$HF=='ICM')==12,sum(d$HF=='NICM')==9)
t1<-cmp(d$pct10[d$HF=='ICM'],d$pct10[d$HF=='NICM'],'group10_percent_all_CD8')
q<-d[d$eligible5_6 & d$HF %in% c('ICM','NICM'),]
stopifnot(sum(q$HF=='ICM')==6,sum(q$HF=='NICM')==6)
t2<-cmp(q$D10_6[q$HF=='ICM'],q$D10_6[q$HF=='NICM'],'HLAII_D10_minus_6_ge5')
ans<-rbind(t1,t2);ans$holm_m2<-p.adjust(ans$p,'holm');savecsv(ans,'primary_tests.csv')
cat('TWO PRESPECIFIED TESTS COMPLETE; no sensitivity P values\n')
