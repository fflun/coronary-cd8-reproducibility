options(warn=1)
# Independent base-R preflight, before reading scientific summaries.
stopifnot(abs(t.test(c(2,3,5,8),c(1,2,4,6))$estimate[1]-4.5)<1e-12)
td<-tempfile(fileext='.csv');write.csv(data.frame(a=1:3),td,row.names=FALSE);stopifnot(nrow(read.csv(td))==3);unlink(td)
cat('BASE_R_SYNTHETIC_PREFLIGHT_PASS',R.version.string,'\n')
root<-getwd();tab<-file.path(root,'results/tables/C2_CD127_STATE_SPECIFICITY_20261206_v1')
p<-read.csv(file.path(tab,'T02_patient_comparison_and_eligibility.csv'),check.names=FALSE,fileEncoding='UTF-8-BOM')
p<-p[tolower(as.character(p$primary_eligible))=='true',]
out<-list()
for(nm in c('C2_CD127_mean','GZMK_CD127_mean','D_mean')){
 a<-p[p$HF==1,nm];b<-p[p$HF==0,nm];tt<-t.test(a,b);ww<-wilcox.test(a,b,exact=TRUE)
 out[[nm]]<-data.frame(endpoint=nm,n_HF=length(a),n_Donor=length(b),delta=mean(a)-mean(b),p_welch=tt$p.value,ci_low=tt$conf.int[1],ci_high=tt$conf.int[2],p_mwu=ww$p.value)
}
out<-do.call(rbind,out);py<-read.csv(file.path(tab,'T05_primary_effects_and_direct_interaction.csv'),fileEncoding='UTF-8-BOM')
idx<-match(out$endpoint,py$endpoint)
print(out);print(py[idx,c('endpoint','p_welch','ci_low','p_mwu_exact')]);cat('DIAGNOSTIC_MAX_P_DIFF',max(abs(out$p_welch-py$p_welch[idx])),'\n')
stopifnot(max(abs(out$p_welch-py$p_welch[idx]))<1e-12,max(abs(out$ci_low-py$ci_low[idx]))<1e-12,max(abs(out$p_mwu-py$p_mwu_exact[idx]))<1e-12)
# Exhaustive Welch-statistic label permutation, independent R implementation.
y<-p$D_mean;n<-length(y);k<-sum(p$HF==0);obs<-unname(t.test(y[p$HF==1],y[p$HF==0])$statistic)
comb<-combn(n,k);sumall<-sum(y);ssall<-sum(y*y)
b_sum<-colSums(matrix(y[comb],nrow=k));b_ss<-colSums(matrix(y[comb]^2,nrow=k));a_sum<-sumall-b_sum;a_ss<-ssall-b_ss
na<-n-k;vb<-(b_ss-b_sum*b_sum/k)/(k-1);va<-(a_ss-a_sum*a_sum/na)/(na-1)
ts<-(a_sum/na-b_sum/k)/sqrt(va/na+vb/k)
pp<-min(1,2*min(mean(ts>=obs-1e-12),mean(ts<=obs+1e-12)))
stopifnot(abs(pp-py$p_studentized_permutation[py$endpoint=='D_mean'])<1e-12)
out$R_primary_permutation_p<-ifelse(out$endpoint=='D_mean',pp,NA)
write.csv(out,file.path(tab,'T23_independent_baseR_verification.csv'),row.names=FALSE)
cat('INDEPENDENT_VERIFICATION_PASS',ncol(comb),'permutations; maximum P error',max(abs(out$p_welch-py$p_welch[idx])),'\n')
print(out)
