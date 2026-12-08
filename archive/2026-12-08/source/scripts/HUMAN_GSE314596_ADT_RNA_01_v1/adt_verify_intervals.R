run<-normalizePath(commandArgs(TRUE)[1]);rows<-list();k<-0
for(scope in c('full_cd8','cluster6')){
 td<-file.path(run,'tables',scope);means<-read.csv(file.path(td,'patient_feature_summaries.csv'));res<-read.csv(file.path(td,'patient_paired_t_all_comparisons.csv'));maxerr<-0;checked<-0;nearzero_sign_rows<-0
 # Independently use aggregate lookup and closed-form t statistic/interval, not t.test.
 for(i in seq_len(nrow(res))){r<-res[i,];q<-means[means$scheme==r$scheme&means$grouping==r$grouping&means$feature==r$feature,];a<-q[q$phenotype==r$group1,];b<-q[q$phenotype==r$group2,];v<-a$mean-b$mean[match(a$patient,b$patient)];v<-v[is.finite(v)];nz<-sum(abs(v)<1e-12);stopifnot(length(v)==r$n_evaluable,abs(sum(v>0)-r$n_positive)<=nz,abs(sum(v<0)-r$n_negative)<=nz);if(sum(v>0)!=r$n_positive||sum(v<0)!=r$n_negative)nearzero_sign_rows<-nearzero_sign_rows+1;if(length(v)>=2&&sd(v)>1e-12){se<-sqrt(sum((v-mean(v))^2)/(length(v)-1)/length(v));ci<-mean(v)+c(-1,1)*qt(.975,length(v)-1)*se;p<-2*pt(-abs(mean(v)/se),length(v)-1);err<-max(abs(c(ci-as.numeric(r[c('CI_low','CI_high')]),p-r$p)));maxerr<-max(maxerr,err);checked<-checked+1}}
 k<-k+1;rows[[k]]<-data.frame(scope=scope,method='closed_form_t_and_CI',rows=nrow(res),finite_checked=checked,nearzero_sign_rows=nearzero_sign_rows,max_abs_error=maxerr,PASS=maxerr<1e-10)
}
write.csv(do.call(rbind,rows),file.path(run,'tables/independent_interval_checks.csv'),row.names=FALSE);stopifnot(all(sapply(rows,function(q)q$PASS)))
