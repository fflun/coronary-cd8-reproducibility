args <- commandArgs(trailingOnly=TRUE)
mode <- args[1]; out <- args[2]
options(digits=17, warn=1)
dir.create(out, recursive=TRUE, showWarnings=FALSE)
write.csv2 <- function(x,name) write.csv(x,file.path(out,name),row.names=FALSE,na='NA',fileEncoding='UTF-8')
capture.output(sessionInfo(),file=file.path(out,'R_sessionInfo.txt'))
if(mode=='preflight') {
  x<-c(1,2,2,4,6); y<-c(2,3,3,5); z<-c(0,1,4,7)
  w<-wilcox.test(x,y,alternative='two.sided',paired=FALSE,exact=FALSE,correct=TRUE)
  k<-kruskal.test(list(x,y,z))
  a<-c(1,1,2,3,5,7,8); b<-c(6,3,3,2,8,5,9)
  r<-cor.test(a,b,method='spearman',alternative='two.sided',exact=FALSE,continuity=FALSE)
  write.csv2(data.frame(test=c('wilcoxon','KW','spearman'),stat=c(unname(w$statistic),unname(k$statistic),unname(r$estimate)),p=c(w$p.value,k$p.value,r$p.value)),'synthetic_stats.csv')
  write.csv2(data.frame(p=c(.03,.002,.7,.03),q=p.adjust(c(.03,.002,.7,.03),method='BH')),'synthetic_BH.csv')
  stopifnot(all(is.finite(c(w$p.value,k$p.value,r$p.value))))
  cat('SYNTHETIC_PREFLIGHT_PASS; no real research input read\n'); quit(status=0)
}
stopifnot(mode=='run',file.exists(file.path(out,'../receipts/preflight.json')))
d<-read.csv(file.path(out,'donor_analysis_input.csv'),check.names=FALSE,fileEncoding='UTF-8')
stopifnot(nrow(d)==26,!anyDuplicated(d$patient),all(table(d$HF)[c('ICM','NICM','Donor')]==c(12L,9L,5L)))
props<-c('A_pct','B_pct')
programs<-c('D_memory_progenitor_associated','D_cytotoxic','D_exhaustion_associated','D_MYC','D_central_memory','D_Tpex')
metrics<-c(props,programs); groups<-c('ICM','NICM','Donor')
pairs<-list(c('ICM','NICM'),c('ICM','Donor'),c('NICM','Donor'))
# Verbatim project Welch helper: HUMAN_GSE253903_PATIENT_SYMPTOM_PROGRAM_01_v1.R.
# CI describes mean difference; Wilcoxon P tests distributions, not this CI.
welch<-function(x,y){
  d<-mean(x)-mean(y);a<-var(x)/length(x);b<-var(y)/length(y);se<-sqrt(a+b)
  if(se==0)return(c(delta=d,lo=NA,hi=NA,se=0,df=NA))
  df<-(a+b)^2/(a*a/(length(x)-1)+b*b/(length(y)-1));w<-qt(.975,df)*se
  c(delta=d,lo=d-w,hi=d+w,se=se,df=df)
}
compare<-function(x,y,metric,g1,g2,family) {
  stopifnot(all(is.finite(c(x,y))))
  w<-wilcox.test(x,y,alternative='two.sided',paired=FALSE,exact=FALSE,correct=TRUE)
  ci<-welch(x,y); u<-unname(w$statistic)
  data.frame(metric=metric,group1=g1,group2=g2,n1=length(x),n2=length(y),
    median1=median(x),median2=median(y),median_diff=median(x)-median(y),
    mean1=mean(x),mean2=mean(y),mean_diff=unname(ci['delta']),
    mean_diff_CI_low=unname(ci['lo']),mean_diff_CI_high=unname(ci['hi']),
    W_U=u,rank_biserial=2*u/(length(x)*length(y))-1,
    tied_observations=length(c(x,y))-length(unique(c(x,y))),p=w$p.value,family=family)
}
flag<-function(t) { t$raw_P_lt_0_05<-t$p<.05; t$BH_q_lt_0_05<-t$q<.05; t }
for(kind in c('proportion','program')) {
  mm<-if(kind=='proportion')props else programs
  kw<-do.call(rbind,lapply(mm,function(m){
    r<-kruskal.test(d[[m]],factor(d$HF,levels=groups))
    data.frame(metric=m,n=26,ICM_n=12,NICM_n=9,Donor_n=5,H=unname(r$statistic),df=unname(r$parameter),p=r$p.value,raw_P_lt_0_05=r$p.value<.05)
  }))
  write.csv2(kw,paste0('HF_',kind,'_KW.csv'))
  tt<-do.call(rbind,lapply(mm,function(m)do.call(rbind,lapply(pairs,function(g)
    compare(d[d$HF==g[1],m],d[d$HF==g[2],m],m,g[1],g[2],paste0('HF_',kind,'_pairwise'))))))
  tt$q<-p.adjust(tt$p,'BH');tt$BH_family_n<-nrow(tt)
  write.csv2(flag(tt),paste0('HF_',kind,'_pairwise.csv'))
}
for(scope in c('disease21','all26')) {
  dd<-if(scope=='disease21')d[d$HF!='Donor',] else d
  rr<-do.call(rbind,lapply(metrics,function(m){
    t<-cor.test(dd$EF_percent,dd[[m]],method='spearman',alternative='two.sided',exact=FALSE,continuity=FALSE)
    data.frame(metric=m,scope=scope,n=nrow(dd),rho=unname(t$estimate),S=unname(t$statistic),p=t$p.value,family=paste0('EF_',scope))
  }))
  rr$q<-p.adjust(rr$p,'BH');rr$BH_family_n<-8L
  write.csv2(flag(rr),paste0('EF_',scope,'.csv'))
}
di<-d[d$HF=='ICM',];stopifnot(sum(di$MI==1)==8,sum(di$MI==0)==4)
rr<-do.call(rbind,lapply(metrics,function(m)compare(di[di$MI==1,m],di[di$MI==0,m],m,'MI1','MI0','MI_ICM12')))
rr$q<-p.adjust(rr$p,'BH');rr$BH_family_n<-8L
write.csv2(flag(rr),'MI_ICM12.csv')
ss<-do.call(rbind,lapply(groups,function(g)do.call(rbind,lapply(metrics,function(m){
  x<-d[d$HF==g,m];data.frame(HF=g,metric=m,n=length(x),mean=mean(x),median=median(x),q25=unname(quantile(x,.25,type=7)),q75=unname(quantile(x,.75,type=7)),minimum=min(x),maximum=max(x))
}))))
write.csv2(ss,'HF_group_descriptives.csv')
cat('ALL_FOUR_MODULES_COMPLETE; 26 donors; 8 KW; 48 P/BH comparisons\n')
