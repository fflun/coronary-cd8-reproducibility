# Bounded synthetic inspection of initialization arithmetic, NOT a model rerun.
# Never call unbounded qclass/Mclust; never read a research expression matrix.
options(stringsAsFactors=FALSE)
Sys.setlocale('LC_CTYPE','English_United States.utf8')
out <- 'results/HUMAN_GSE253902_RNA_ADT_COMPETING_PHENOTYPE_01_v1/run01/resume01/diagnostics/longrun01/qclass_constant_bounded_check.csv'
stopifnot(!file.exists(out))
x <- rep(0,2000); k <- 2
checks <- do.call(rbind,lapply(3:8,function(n) {
 q <- unique(quantile(x,seq(from=0,to=1,length=n)))
 data.frame(synthetic_only=TRUE,input='2000 literal zeros',requested_groups=k,quantile_points=n,unique_quantiles=length(q),while_condition_still_true=length(q)<(k+1),original_qclass_called=FALSE,model_fitted=FALSE)
}))
write.csv(checks,out,row.names=FALSE)
print(checks)
