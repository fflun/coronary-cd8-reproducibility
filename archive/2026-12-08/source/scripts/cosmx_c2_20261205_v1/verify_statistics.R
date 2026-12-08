suppressPackageStartupMessages(library(jsonlite))
tab<-'results/tables/COSMX_C2_LUO_20261205_v1';run<-'results/COSMX_C2_LUO_20261205_v1/run01'
d<-read.csv(file.path(tab,'T14_region_diagnostic_tests.csv'))
d$R_fisher<-apply(d[,c('a','b','c','d')],1,function(x)fisher.test(matrix(x,nrow=2,byrow=TRUE))$p.value)
stopifnot(max(abs(d$R_fisher-d$fisher_two_sided))<1e-10)
for(s in unique(d$definition)){
 ix<-which(d$definition==s)
 stopifnot(max(abs(p.adjust(d$R_fisher[ix],'BH')-d$BH_q_two_region_tests_per_definition[ix]))<1e-10)
}
nb<-read.csv(file.path(tab,'T16_diagnostic_neighborhood_permutation.csv'))
nb$BH_q_four_diagnostic_tests<-p.adjust(nb$p_centered,'BH')
write.csv(nb,file.path(tab,'T19_diagnostic_neighborhood_BH.csv'),row.names=FALSE)
write.csv(d,file.path(tab,'T20_independent_R_Fisher_verification.csv'),row.names=FALSE)
write_json(list(pass=TRUE,n_exact_tests=nrow(d),max_absolute_error=max(abs(d$R_fisher-d$fisher_two_sided)),
  n_neighborhood_tests=nrow(nb),interpretation='Within-donor diagnostic comparisons; not patient-level C2 evidence'),file.path(run,'independent_statistics_QA.json'),pretty=TRUE,auto_unbox=TRUE)
