Sys.setlocale('LC_CTYPE','English_United States.utf8')
root<-'C:/Users/CYZ20/Documents/\u5355\u7ec6\u80de\u6d4b\u5e8f';run<-normalizePath(commandArgs(TRUE)[1]);scope<-commandArgs(TRUE)[2]
.libPaths(c('C:/Users/CYZ20/Documents/Codex/2026-10-15/task-2/ADT_CAI_02_runtime/R-library',file.path(root,'results/HUMAN_GSE253902_RNA_ADT_COMPETING_PHENOTYPE_01_v1/run01/R-library'),'C:/Users/CYZ20/AppData/Local/R/win-library/4.6',.libPaths()))
library(jsonlite);library(data.table)
cfg<-fromJSON(file.path(run,'config.json'));td<-file.path(run,'tables',scope);dir.create(td,recursive=TRUE,showWarnings=FALSE);fd<-file.path(run,'figures')
tab<-function(x,n)write.csv(x,file.path(td,n),row.names=FALSE,na='NA')
readall<-function(n)do.call(rbind,lapply(cfg$patients,function(p)read.csv(file.path(run,'patients',p,n),check.names=FALSE)))
cells<-do.call(rbind,lapply(cfg$patients,function(p)read.csv(gzfile(file.path(run,'patients',p,'cell_values_scores.csv.gz')),check.names=FALSE)))
stopifnot(nrow(cells)==13330,!anyDuplicated(cells$cell_key));if(scope=='cluster6')cells<-cells[tolower(as.character(cells$frozen_naive_Tcm_like_annotation))=='true',];stopifnot(nrow(cells)==if(scope=='cluster6')1435 else 13330);cfg$expected<-as.integer(table(factor(cells$patient,levels=cfg$patients)))
tt<-readall('thresholds.csv');pm<-readall('mixture_parameters.csv');bic<-readall('BIC.csv')
tt$converged<-FALSE;tt$native_intersection_valid<-NA
for(j in seq_len(nrow(tt))){
 r<-tt[j,];key<-if(r$method=='Vallejo')paste0('Vallejo_',r$marker)else paste('TR',r$marker,r$k,sep='_');pp<-pm[pm$patient==r$patient&pm$fit==key,]
 eps<-if(r$method=='Vallejo')1e-8 else .01
 tt$converged[j]<-nrow(pp)==r$k&&all(is.finite(pp$mu))&&all(pp$sd>0)&&abs(sum(pp$lambda)-1)<1e-8&&is.finite(pp$convergence_delta_original[1])&&pp$convergence_delta_original[1]<=eps
 if(r$method=='ThresholdR'&&r$kind%in%c('intersection','upper_intersection')&&nrow(pp)==r$k){
  mm<-sort(pp$mu);ii<-if(r$kind=='intersection')1:2 else 2:3
  valid<-is.finite(r$native_value)&&r$native_value>mm[ii[1]]&&r$native_value<mm[ii[2]]
  tt$native_intersection_valid[j]<-valid
  tt$threshold_CLR_ln[j]<-if(valid)r$native_value else NA_real_
 }
}
tt$usable_model_gate<-tt$converged&tt$within_observed_range&is.finite(tt$threshold_CLR_ln)
tab(tt,'thresholds_qualified.csv');tab(pm,'mixture_parameters.csv');tab(bic,'BIC.csv');tab(readall('program_coverage.csv'),'program_coverage.csv');tab(readall('program_gene_coverage.csv'),'program_gene_coverage.csv');tab(readall('isotype_diagnostics.csv'),'isotype_diagnostics.csv')
getgate<-function(p,m,s){
 q<-tt[tt$patient==p&tt$marker==m,]
 if(s=='TR_primary'){
  q<-q[q$method=='ThresholdR'&q$kind=='3SD'&q$native_BIC_eligible%in%TRUE&q$usable_model_gate,];q<-q[order(q$k),]
 }else if(s=='Vallejo_intersection')q<-q[q$method=='Vallejo'&q$kind=='intersection',] else{
  ss<-strsplit(s,'_',fixed=TRUE)[[1]];q<-q[q$method=='ThresholdR'&q$k==as.integer(sub('k','',ss[2]))&q$kind==ss[3],]
 }
 if(!nrow(q))return(c(value=NA,eligible=0))
 c(value=if(q$usable_model_gate[1])q$threshold_CLR_ln[1]else NA,eligible=as.numeric(q$native_BIC_eligible[1]%in%TRUE))
}
levels3<-c('PD1low_CD127low','PD1low_CD127high','PD1int_CD127low','PD1int_CD127high','PD1high_CD127low','PD1high_CD127high')
levels2<-c('PD1low_CD127low','PD1low_CD127high','PD1expr_CD127low','PD1expr_CD127high')
labs<-list();gates<-list();idx<-0
for(p in cfg$patients){
 d<-cells[cells$patient==p,];x<-d$ADT_CLR_PD1;y<-d$ADT_CLR_CD127;full<-read.csv(gzfile(file.path(run,'patients',p,'cell_values_scores.csv.gz')));fullx<-full$ADT_CLR_PD1;fully<-full$ADT_CLR_CD127
 for(s in cfg$schemes){
  if(s=='relative_quantile'){
   low<-unname(quantile(fullx,1/3,type=7));up<-unname(quantile(fullx,2/3,type=7));yg<-median(fully);el<-NA;status<-'RELATIVE_ALL_TARGET_TERTILES';upperkind<-'ALL_TARGET_TERTILES'
  }else{
   gx<-getgate(p,'PD1',s);gy<-getgate(p,'CD127',s);low<-gx[1];yg<-gy[1];el<-all(c(gx[2],gy[2])==1);up<-NA;upperkind<-'NO_UPPER_GATE'
   uq<-tt[tt$patient==p&tt$marker=='PD1'&tt$kind=='upper_intersection'&tt$usable_model_gate&tt$native_BIC_eligible%in%TRUE,]
   if(is.finite(low)&&nrow(uq)&&is.finite(uq$threshold_CLR_ln[1])&&uq$threshold_CLR_ln[1]>low){up<-uq$threshold_CLR_ln[1];upperkind<-'NATIVE_ELIGIBLE_G3_INTERSECTION'}
   if(is.finite(low)&&!is.finite(up)&&any(fullx>low)){up<-median(fullx[fullx>low]);upperkind<-'EXPRESSION_MEDIAN_OPERATIONAL'}
   status<-if(is.finite(low)&&is.finite(yg))'MODEL_GATE_NOT_BIOLOGICALLY_VALIDATED'else'BACKGROUND_GATE_UNRESOLVED'
  }
  valid<-is.finite(low)&&is.finite(yg)
  a2<-if(valid)paste0(ifelse(x<=low,'PD1low','PD1expr'),ifelse(y<=yg,'_CD127low','_CD127high'))else rep('UNRESOLVED',nrow(d))
  a3<-if(valid&&is.finite(up))paste0(ifelse(x<=low,'PD1low',ifelse(x<=up,'PD1int','PD1high')),ifelse(y<=yg,'_CD127low','_CD127high'))else rep('UNRESOLVED',nrow(d))
  idx<-idx+1;gates[[idx]]<-data.frame(patient=p,scheme=s,PD1_lower=low,PD1_upper=up,CD127_gate=yg,both_native_BIC_eligible=el,upper_rule=upperkind,status=status,n_target=nrow(d),n_binary_resolved=sum(a2!='UNRESOLVED'),n_3level_resolved=sum(a3!='UNRESOLVED'))
  labs[[idx]]<-rbind(data.frame(cell_key=d$cell_key,patient=p,scheme=s,grouping='binary4',phenotype=a2),data.frame(cell_key=d$cell_key,patient=p,scheme=s,grouping='three_level6',phenotype=a3))
 }
}
labels<-do.call(rbind,labs);gates<-do.call(rbind,gates);tab(gates,'patient_gates.csv')
con<-gzfile(file.path(td,'cell_values_scores.csv.gz'),'wt');write.csv(cells,con,row.names=FALSE);close(con)
con<-gzfile(file.path(td,'cell_labels_all_schemes.csv.gz'),'wt');write.csv(labels,con,row.names=FALSE);close(con)
features<-c(paste0('ADT_CLR_',names(cfg$core_ADT)),paste0('RNA_log_',names(cfg$core_ADT)),names(cfg$old_programs),paste0('D_',names(cfg$discovery_programs)),paste0('frozen_',c('memory','terminal','S','effector','cytotoxic')))
joined<-merge(labels,cells,by=c('cell_key','patient'),all.x=TRUE,sort=FALSE)
counts<-as.data.table(labels)[,.(n=.N),by=.(patient,scheme,grouping,phenotype)]
counts$n_target<-cfg$expected[match(counts$patient,cfg$patients)];counts$proportion<-counts$n/counts$n_target;tab(counts,'patient_phenotype_counts.csv')
allcounts<-as.data.table(labels)[,.(n=.N),by=.(scheme,grouping,phenotype)];tab(allcounts,'pooled_phenotype_counts.csv')
stats<-list();ptstats<-list();means<-list();ns<-np<-nm<-0
for(s in cfg$schemes)for(gr in c('binary4','three_level6')){
 d<-joined[joined$scheme==s&joined$grouping==gr,];lev<-if(gr=='binary4')levels2 else levels3
 pairs<-combn(lev,2,simplify=FALSE)
 for(feat in features){
  mat<-matrix(NA_real_,length(cfg$patients),length(lev),dimnames=list(cfg$patients,lev))
  for(p in cfg$patients)for(g in lev){v<-d[d$patient==p&d$phenotype==g,feat];v<-v[is.finite(v)];mat[p,g]<-if(length(v))mean(v)else NA_real_;nm<-nm+1;means[[nm]]<-data.frame(patient=p,scheme=s,grouping=gr,phenotype=g,feature=feat,n=length(v),mean=mat[p,g],median=if(length(v))median(v)else NA)}
  for(pair in pairs){
   v1<-d[d$phenotype==pair[1],feat];v2<-d[d$phenotype==pair[2],feat];v1<-v1[is.finite(v1)];v2<-v2[is.finite(v2)]
   w<-if(length(v1)&&length(v2))tryCatch(suppressWarnings(wilcox.test(v1,v2,paired=FALSE,alternative='two.sided',exact=FALSE,correct=TRUE)),error=function(e)NULL)else NULL
   ns<-ns+1;stats[[ns]]<-data.frame(scheme=s,grouping=gr,feature=feat,group1=pair[1],group2=pair[2],n1=length(v1),n2=length(v2),mean_diff_1_minus_2=if(length(v1)&&length(v2))mean(v1)-mean(v2)else NA,median1=if(length(v1))median(v1)else NA,median2=if(length(v2))median(v2)else NA,W=if(!is.null(w))unname(w$statistic)else NA,p=if(!is.null(w))w$p.value else NA,definition_dependent=feat%in%c('ADT_CLR_PD1','ADT_CLR_CD127'),status=if(!length(v1)||!length(v2))'EMPTY_GROUP'else'CELL_EXPLORATORY_IGNORES_PATIENT_CORRELATION')
   delta<-mat[,pair[1]]-mat[,pair[2]];ok<-is.finite(delta);v<-delta[ok];test<-if(length(v)>=2&&sd(v)>0)t.test(v,mu=0)else NULL
   np<-np+1;ptstats[[np]]<-data.frame(scheme=s,grouping=gr,feature=feat,group1=pair[1],group2=pair[2],n_evaluable=length(v),n_patients_total=length(cfg$patients),n_positive=sum(v>0),n_negative=sum(v<0),n_zero=sum(v==0),paired_mean_diff=if(length(v))mean(v)else NA,CI_low=if(!is.null(test))test$conf.int[1]else NA,CI_high=if(!is.null(test))test$conf.int[2]else NA,t=if(!is.null(test))unname(test$statistic)else NA,p=if(!is.null(test))test$p.value else NA,status=if(length(v)<2)'N_LT_2'else if(sd(v)==0)'ZERO_VARIANCE_NA'else'PAIRED_T_ASSUMES_NORMAL_PATIENT_DIFFERENCES',patients=paste(names(v),collapse=';'))
  }
 }
}
st<-do.call(rbind,stats);ps<-do.call(rbind,ptstats);st$p_BH<-p.adjust(st$p,'BH');ps$p_BH<-p.adjust(ps$p,'BH');tab(st,'cell_Wilcoxon_all_comparisons.csv');tab(ps,'patient_paired_t_all_comparisons.csv');tab(do.call(rbind,means),'patient_feature_summaries.csv')
# Matched-cell scheme disagreement, no choice by significance.
dif<-list();j<-0
for(gr in c('binary4','three_level6'))for(ss in combn(cfg$schemes,2,simplify=FALSE)){
 a<-labels[labels$scheme==ss[1]&labels$grouping==gr,];b<-labels[labels$scheme==ss[2]&labels$grouping==gr,];ix<-match(a$cell_key,b$cell_key);ok<-a$phenotype!='UNRESOLVED'&b$phenotype[ix]!='UNRESOLVED';j<-j+1;dif[[j]]<-data.frame(grouping=gr,scheme1=ss[1],scheme2=ss[2],n_both_resolved=sum(ok),n_unresolved_either=sum(!ok),n_different=sum(a$phenotype[ok]!=b$phenotype[ix][ok]),disagreement_fraction=if(any(ok))mean(a$phenotype[ok]!=b$phenotype[ix][ok])else NA)
}
tab(do.call(rbind,dif),'scheme_disagreement.csv')
# Gene overlap matrix preserves defining PDCD1/IL7R overlap; never presented as independent validation.
programs<-c(cfg$old_programs,setNames(cfg$discovery_programs,paste0('D_',names(cfg$discovery_programs))))
ov<-list();j<-0;for(a in names(programs))for(b in names(programs)){g<-intersect(programs[[a]],programs[[b]]);j<-j+1;ov[[j]]<-data.frame(program1=a,program2=b,n_intersection=length(g),genes=paste(g,collapse=';'),jaccard=length(g)/length(union(programs[[a]],programs[[b]])))};tab(do.call(rbind,ov),'program_overlap.csv')
write_json(list(status='SUMMARY_COMPLETE',n_cells=nrow(cells),n_labels=nrow(labels),n_cell_tests=nrow(st),n_finite_cell_tests=sum(is.finite(st$p)),n_patient_tests=nrow(ps),n_finite_patient_tests=sum(is.finite(ps$p)),n_unconverged_threshold_rows=sum(!tt$converged)),file.path(td,'summary_complete.json'),pretty=TRUE,auto_unbox=TRUE)
cat('SUMMARY_COMPLETE\n')
