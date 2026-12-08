run<-normalizePath(commandArgs(TRUE)[1]);scope<-commandArgs(TRUE)[2]
.libPaths(c('C:/Users/CYZ20/Documents/Codex/2026-10-15/task-2/ADT_CAI_02_runtime/R-library','C:/Users/CYZ20/AppData/Local/R/win-library/4.6',.libPaths()))
suppressPackageStartupMessages({library(jsonlite);library(data.table)})
td<-file.path(run,'tables',scope);cfg<-fromJSON(file.path(run,'config.json'))
cells<-as.data.table(read.csv(gzfile(file.path(td,'cell_values_scores.csv.gz')),check.names=FALSE));labels<-as.data.table(read.csv(gzfile(file.path(td,'cell_labels_all_schemes.csv.gz'))))
tab<-function(d,n)write.csv(d,file.path(td,n),row.names=FALSE,na='NA')
features<-c(paste0('ADT_CLR_',names(cfg$core_ADT)),paste0('RNA_log_',names(cfg$core_ADT)),names(cfg$old_programs),paste0('D_',names(cfg$discovery_programs)),paste0('frozen_',c('memory','terminal','S','effector','cytotoxic')))
long<-melt(cells,id.vars=c('cell_key','patient','layer'),measure.vars=features,variable.name='feature',value.name='value')
ps<-long[,.(n=sum(is.finite(value)),mean=if(any(is.finite(value)))mean(value,na.rm=TRUE)else NA_real_,median=if(any(is.finite(value)))median(value,na.rm=TRUE)else NA_real_,q25=if(any(is.finite(value)))unname(quantile(value,.25,na.rm=TRUE))else NA_real_,q75=if(any(is.finite(value)))unname(quantile(value,.75,na.rm=TRUE))else NA_real_),by=.(patient,layer,feature)]
tab(ps,'ABCU_patient_continuous.csv')
pooled<-long[,.(n=sum(is.finite(value)),mean=if(any(is.finite(value)))mean(value,na.rm=TRUE)else NA_real_,median=if(any(is.finite(value)))median(value,na.rm=TRUE)else NA_real_),by=.(layer,feature)];tab(pooled,'ABCU_pooled_continuous.csv')
cnt<-cells[,.(n=.N),by=.(patient,layer)];cnt[,n_patient:=sum(n),by=patient];cnt[,fraction:=n/n_patient];tab(cnt,'ABCU_patient_counts.csv')
joined<-merge(labels,cells[,.(cell_key,patient,layer)],by=c('cell_key','patient'),all.x=TRUE)
pc<-joined[,.(n=.N),by=.(patient,layer,scheme,grouping,phenotype)];pc[,n_patient_layer:=sum(n),by=.(patient,layer,scheme,grouping)];pc[,proportion_within_patient_layer:=n/n_patient_layer];tab(pc,'ABCU_patient_phenotype_composition.csv')
pc2<-joined[,.(n=.N),by=.(layer,scheme,grouping,phenotype)];pc2[,n_layer:=sum(n),by=.(layer,scheme,grouping)];pc2[,proportion_within_layer:=n/n_layer];tab(pc2,'ABCU_pooled_phenotype_composition.csv')
res<-list();diffs<-list();idx<-0
for(f in paste0('ADT_CLR_',names(cfg$core_ADT)))for(pair in list(c('A','B'),c('A','C'),c('B','C'))){
 q<-ps[feature==f];a<-q[layer==pair[1]];b<-q[layer==pair[2]];j<-match(a$patient,b$patient);v<-a$mean-b$mean[j];ns<-a$n;nb<-b$n[j];ok<-is.finite(v);v<-v[ok];pt<-a$patient[ok];test<-if(length(v)>=2&&sd(v)>0)t.test(v)else NULL;idx<-idx+1
 diffs[[idx]]<-data.frame(feature=f,group1=pair[1],group2=pair[2],patient=pt,n1=ns[ok],n2=nb[ok],diff=v)
 res[[idx]]<-data.frame(feature=f,group1=pair[1],group2=pair[2],n_evaluable=length(v),n_positive=sum(v>0),n_negative=sum(v<0),mean_diff=if(length(v))mean(v)else NA,CI_low=if(!is.null(test))test$conf.int[1]else NA,CI_high=if(!is.null(test))test$conf.int[2]else NA,p=if(!is.null(test))test$p.value else NA,interpretation=if(startsWith(f,'ADT'))'PROTEIN_ASSOCIATION_WITH_FROZEN_RNA_LABEL'else'RNA_DEFINED_LABEL_NONINDEPENDENT_CONTEXT')
}
res<-do.call(rbind,res);res$p_BH<-p.adjust(res$p,'BH');tab(res,'ABCU_patient_paired_contrasts.csv');tab(do.call(rbind,diffs),'ABCU_individual_patient_differences.csv')
cors<-list();idx<-0
for(pt in cfg$patients)for(m in names(cfg$core_ADT)){
 d<-cells[patient==pt];x<-d[[paste0('ADT_CLR_',m)]];y<-d[[paste0('RNA_log_',m)]];idx<-idx+1;cors[[idx]]<-data.frame(patient=pt,marker=m,n=nrow(d),RNA_nonzero=sum(y>0),ADT_nonzero=sum(d[[paste0('ADT_raw_',m)]]>0),spearman=if(length(unique(x))>1&&length(unique(y))>1)cor(x,y,method='spearman')else NA_real_)
};tab(do.call(rbind,cors),'paired_RNA_ADT_patient_correlations.csv')
write_json(list(status='ADDITIONAL_COMPLETE',scope=scope,n=nrow(cells),patients=length(unique(cells$patient)),ABCU=as.list(table(cells$layer))),file.path(td,'additional_complete.json'),pretty=TRUE,auto_unbox=TRUE)
