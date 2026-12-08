args <- commandArgs(trailingOnly=TRUE)
mode <- args[1]; out <- args[2]
options(digits=17)
writecsv <- function(x,n) write.csv(x,file.path(out,n),row.names=FALSE,na='NA')
extract <- function(d, form, id, metric, scale) {
  fit <- lm(form,data=d,na.action=na.fail,model=TRUE,x=TRUE,y=TRUE)
  sm <- summary(fit); ci <- confint(fit,level=.95); co <- as.data.frame(sm$coefficients)
  co$term <- rownames(co); rownames(co)<-NULL
  names(co)[1:4] <- c('beta','se','t','p')
  co$ci_low <- ci[,1]; co$ci_high <- ci[,2]
  co$model_id<-id;co$metric<-metric;co$n<-nobs(fit);co$rank<-fit$rank;co$df_residual<-df.residual(fit)
  h<-hatvalues(fit); ck<-cooks.distance(fit)
  dg<-data.frame(model_id=id,metric=metric,patient=d$patient,sampleID=d$sampleID,HF=d$HF,
    index=seq_len(nrow(d)),EF=d$EF_percent,fitted=fitted(fit),residual=residuals(fit),
    standardized=rstandard(fit),studentized=rstudent(fit),leverage=h,cook=ck)
  dx<-data.frame(model_id=id,metric=metric,n=nobs(fit),rank=fit$rank,df_residual=df.residual(fit),
    sigma=sm$sigma,r_squared=sm$r.squared,adjusted_r_squared=sm$adj.r.squared,
    max_leverage=max(h),leverage_threshold=2*fit$rank/nobs(fit),n_leverage_flag=sum(h>2*fit$rank/nobs(fit)),
    max_cook=max(ck),cook_threshold=4/nobs(fit),n_cook_flag=sum(ck>4/nobs(fit)),
    n_studentized_abs_gt3=sum(abs(rstudent(fit))>3),all_observations_retained=TRUE)
  target<-co[co$term=='cell_metric',];target$increment<-scale
  target$effect<-target$beta*scale;target$effect_ci_low<-target$ci_low*scale;target$effect_ci_high<-target$ci_high*scale
  xx<-as.data.frame(model.matrix(fit));xx$model_id<-id;xx$patient<-d$patient
  list(co=co,dg=dg,dx=dx,target=target,design=xx)
}
if(mode=='preflight') {
  d<-data.frame(patient=paste0('synthetic',1:18),sampleID=paste0('S',1:18),HF=rep(c('ICM','NICM','Donor'),6),
    Age=c(41,49,52,66,39,57,63,44,59,48,62,53,46,67,54,60,43,58),Sex=rep(c('M','F','M'),6),
    cell_metric=c(1,4,2,6,3,8,4,7,2,5,9,6,4,8,1,7,3,9))
  # Ensure both categories occur in each diagnosis, independently of initial pattern.
  d$Sex<-factor(rep(c('M','F'),9),levels=c('M','F'));d$diagnosis<-factor(d$HF,levels=c('NICM','ICM','Donor'))
  d$EF_percent<-23+.4*d$cell_metric+.08*d$Age+2*(d$Sex=='F')+rep(c(-3,2,1,4,-1,0),3)
  z<-extract(d,EF_percent~cell_metric+Age+Sex+diagnosis,'synthetic','synthetic',5)
  stopifnot(z$dx$rank==6,all(is.finite(z$co$p)),all(is.finite(z$dg$cook)))
  writecsv(d,'synthetic_input.csv');writecsv(z$co,'synthetic_coefficients.csv');writecsv(z$design,'synthetic_design.csv');writecsv(z$dg,'synthetic_diagnostics.csv')
  writecsv(data.frame(p=c(.02,.1,.04,.005,.2,.1,.9,.03),q=p.adjust(c(.02,.1,.04,.005,.2,.1,.9,.03),'BH')),'synthetic_BH.csv')
  writeLines(capture.output(sessionInfo()),file.path(out,'R_sessionInfo.txt'))
} else if(mode=='run') {
  d<-read.csv(file.path(out,'../inputs/regression_input.csv'),stringsAsFactors=FALSE,check.names=FALSE)
  metrics<-c('A_pct','B_pct','D_memory_progenitor_associated','D_cytotoxic','D_exhaustion_associated','D_MYC','D_central_memory','D_Tpex')
  scopes<-c('disease21_age_sex','disease21_age_sex_etiology','all26_age_sex_diagnosis')
  cc<-list();dd<-list();ss<-list();tt<-list();ii<-0
  for(scope in scopes) {
    x<-if(grepl('disease21',scope)) d[d$HF!='Donor',] else d
    x$Sex<-factor(x$Sex,levels=c('M','F'))
    x$diagnosis<-factor(x$HF,levels=if(grepl('disease21',scope)) c('NICM','ICM') else c('NICM','ICM','Donor'))
    for(m in metrics) {
      ii<-ii+1;x$cell_metric<-x[[m]];id<-paste(scope,m,sep='__')
      fm<-if(scope=='disease21_age_sex') EF_percent~cell_metric+Age+Sex else EF_percent~cell_metric+Age+Sex+diagnosis
      z<-extract(x,fm,id,m,if(m %in% c('A_pct','B_pct')) 5 else .01)
      z$target$family<-scope;z$target$formula<-paste(deparse(fm),collapse=' ')
      cc[[ii]]<-z$co;dd[[ii]]<-z$dg;ss[[ii]]<-z$dx;tt[[ii]]<-z$target
      write.csv(z$design,file.path(out,'../designs',paste0(id,'.csv')),row.names=FALSE)
    }
  }
  target<-do.call(rbind,tt);target$q<-NA_real_
  for(f in scopes) {j<-target$family==f;target$q[j]<-p.adjust(target$p[j],method='BH')}
  target$raw_P_lt_0_05<-target$p<.05;target$BH_q_lt_0_05<-target$q<.05
  writecsv(do.call(rbind,cc),'all_coefficients.csv');writecsv(do.call(rbind,dd),'observation_diagnostics.csv')
  writecsv(do.call(rbind,ss),'model_diagnostics.csv');writecsv(target,'all_24_indicator_effects.csv')
  writeLines(capture.output(sessionInfo()),file.path(out,'R_sessionInfo.txt'))
  cat('24 fixed lm models completed; no exclusions; no extra models.\n')
} else stop('Unknown mode')
