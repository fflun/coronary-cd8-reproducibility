# Frozen patient-level comparison. Base R only; no expression/RDS/network.
args <- commandArgs(TRUE); mode<-args[1]; root<-args[2]; run<-args[3]
options(stringsAsFactors=FALSE, digits=17, warn=1)
prefix <- 'HUMAN-GSE253903-PATIENT-SYMPTOM-ASSOCIATION-01_'
q<-data.frame(stage=character(),check=character(),passed=logical(),detail=character())
check<-function(name,ok,detail='') {
  q<<-rbind(q,data.frame(stage=mode,check=name,passed=isTRUE(ok),detail=detail))
  if(!isTRUE(ok))stop(name)
}
write_new<-function(x,file) {stopifnot(!file.exists(file));write.csv(x,file,row.names=FALSE,na='NA',fileEncoding='UTF-8')}
keycheck<-function(x){stopifnot(!anyNA(x),!any(x==''),!anyDuplicated(x));TRUE}
student<-function(x,y) {
  stopifnot(length(x)>=2,length(y)>=2,all(is.finite(c(x,y))),all(c(x,y)>=0 & c(x,y)<=1))
  d<-mean(x)-mean(y);v<-var(x)/length(x)+var(y)/length(y)
  stopifnot(is.finite(v),v>=0)
  if(v==0) {if(d==0)0 else sign(d)*Inf} else d/sqrt(v)
}
welch<-function(x,y) {
  ns<-length(x);na<-length(y);d<-mean(x)-mean(y);a<-var(x)/ns;b<-var(y)/na;se<-sqrt(a+b)
  if(se==0)return(c(delta=d*100,lo=NA,hi=NA,se=0,df=NA))
  df<-(a+b)^2/(a^2/(ns-1)+b^2/(na-1));width<-qt(.975,df)*se
  c(delta=100*d,lo=100*(d-width),hi=100*(d+width),se=se,df=df)
}
permute<-function(p,isS,ids=as.character(seq_along(p))) {
  stopifnot(length(p)==length(isS),!anyNA(isS),keycheck(ids))
  obs<-student(p[isS],p[!isS]);alloc<-combn(length(p),sum(isS))
  vals<-apply(alloc,2,function(i)student(p[i],p[-i]))
  extreme<-if(is.infinite(obs))is.infinite(vals) else abs(vals)>=abs(obs)-1e-12*max(1,abs(obs))
  dist<-data.frame(allocation=seq_along(vals),symptomatic_patient_keys=apply(alloc,2,function(i)paste(ids[i],collapse=';')),T=vals,at_least_as_extreme=extreme)
  list(T=obs,p=mean(extreme),n=ncol(alloc),extreme=sum(extreme),dist=dist)
}
environment<-function() {
  for(pkg in c('base','stats','utils','grDevices','graphics'))library(pkg,character.only=TRUE)
  writeLines(capture.output(sessionInfo()),file.path(run,'sessionInfo.txt'))
  write_new(data.frame(package=c('base','stats','utils','grDevices','graphics'),version=vapply(c('base','stats','utils','grDevices','graphics'),function(x)as.character(packageVersion(x)),'')),file.path(run,'environment_packages.csv'))
  check('actual_R_version_and_directory',as.character(getRversion())=='4.6.1',R.version.string)
  a<-seq(.02,.12,length.out=6);b<-seq(.05,.3,length.out=6);p<-c(a,b);g<-rep(c(TRUE,FALSE),each=6)
  x<-permute(p,g);z<-permute(p,!g)
  check('12_choose_6',x$n==924)
  check('11_choose_5',permute(p[-1],g[-1])$n==462)
  check('swap_sign_and_two_sided_invariance',abs(x$T+z$T)<1e-12 && x$p==z$p && abs(welch(a,b)['delta']+welch(b,a)['delta'])<1e-12)
  check('equal_distribution',permute(rep(a,2),g)$p==1)
  check('zero_SE_equal',student(rep(.2,6),rep(.2,6))==0)
  inf<-permute(c(rep(1,6),rep(0,6)),g)
  check('infinite_T_kept',is.infinite(inf$T) && inf$extreme==2 && inf$p==2/924)
  check('tie_all_zero',permute(rep(0,12),g)$p==1)
  check('zero_valid_NA_rejected',is.finite(student(c(0,.1),c(.1,.2))) && inherits(try(student(c(NA,.1),c(.1,.2)),silent=TRUE),'try-error'))
  check('duplicate_key_rejected',inherits(try(keycheck(c('a','a')),silent=TRUE),'try-error'))
  check('missing_key_rejected',inherits(try(keycheck(c('a',NA)),silent=TRUE),'try-error'))
  check('Welch_base_R',max(abs(welch(a,b)[c('lo','hi')]-as.numeric(t.test(a,b,var.equal=FALSE)$conf.int)*100))<1e-12)
  check('Holm_family2',max(abs(p.adjust(c(.03,.01),method='holm',n=2)-c(.03,.02)))<1e-12)
  con<-gzfile(file.path(run,'toy.csv.gz'),'wt');write.csv(data.frame(key=c('zero','missing'),value=c(0,NA)),con,row.names=FALSE,na='NA');close(con)
  con<-gzfile(file.path(run,'toy.csv.gz'),'rt');toy<-read.csv(con);close(con)
  check('gzCSV_zero_NA',toy$value[1]==0 && is.na(toy$value[2]))
  png(file.path(run,'toy.png'),width=800,height=500);plot(1:2,1:2,main='Synthetic renderer test only');dev.off()
  pdf(file.path(run,'toy.pdf'));plot(1:2,1:2,main='Synthetic renderer test only');dev.off()
  check('PNG_PDF_output',all(file.info(file.path(run,c('toy.png','toy.pdf')))$size>1000))
  write_new(q,file.path(run,'environment_toy_checks.csv'))
  writeLines(paste('ENVIRONMENT PASS',R.version.string,Sys.time()),file.path(run,'M0_environment_PASS.txt'))
  cat('Environment and',nrow(q),'synthetic checks passed\n')
}
if(mode=='environment')environment()
