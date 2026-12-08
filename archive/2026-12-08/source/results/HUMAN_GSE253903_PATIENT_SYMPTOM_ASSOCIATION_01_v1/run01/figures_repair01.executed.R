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

pathin<-function(suffix)file.path(root,'results/tables',paste0('HUMAN-GSE253903-CD8-ENTRY-STATE-01_',suffix))
readtab<-function(p)read.csv(p,check.names=FALSE,na.strings=c('NA',''),fileEncoding='UTF-8')
outtab<-function(x,name)write_new(x,file.path(run,paste0(prefix,name,'_v1.csv')))
input<-function(){
  pat<-readtab(file.path(root,'results/tables','HUMAN-GSE253903-PATIENT-METADATA-REVIEW-01_patient_mapping_reviewed_v1.csv'))
  core<-readtab(pathin('CD8_core_reviewed_v1.csv'));ext<-readtab(pathin('CD8_extended_reviewed_v1.csv'));bound<-readtab(pathin('CD8_boundary_reviewed_v1.csv'))
  ann<-readtab(pathin('PhaseB_cell_annotations_reviewed_v1.csv'));dec<-readtab(pathin('PhaseB_cluster_decisions_reviewed_v1.csv'))
  con<-gzfile(pathin('PhaseCD_core_cell_scores_and_layers.csv.gz'),'rt');cells<-read.csv(con,check.names=FALSE,na.strings=c('','NA'));close(con)
  prev<-readtab(pathin('PhaseCD_candidate_by_source.csv'))
  check('12_unique_patient_gsm_library_biosample_units',nrow(pat)==12 && all(vapply(pat[c('gsm','patient_unit_id','biosample','technical_unit','library_id')],keycheck,TRUE)))
  check('6_plus_6_symptom',identical(as.integer(table(pat$symptom)),c(6L,6L)) && setequal(pat$symptom,c('Asymptomatic','Symptomatic')))
  check('27_technical_runs_not_patients',sum(pat$n_sequencing_runs)==27 && length(unique(unlist(strsplit(pat$sequencing_runs,';',fixed=TRUE))))==27)
  check('study_declared_patient_basis',all(pat$patient_unit_status=='ACCEPTED_STUDY_DECLARED_INDIVIDUAL_SUBJECT') && all(pat$patient_unit_id==paste0('GSE253903::',pat$author_sample_id)))
  check('pooling_evidence_no_new_conflict',all(pat$pooling_status=='NO_CROSS_PATIENT_POOL_INDICATED_BY_SUBMITTED_DESIGN') && all(pat$explicit_unpooled_field=='NOT_REPORTED'))
  check('no_filled_private_patient_ID',all(pat$clinical_patient_id=='NA_NOT_PUBLICLY_LINKED'))
  check('core_extended_boundary_sizes',nrow(core)==2698 && nrow(ext)==4088 && nrow(bound)==617)
  for(n in c('core','ext','bound','ann','cells'))check(paste0(n,'_unique_nonmissing_key'),keycheck(get(n)$cell_key))
  check('core_subset_extended_boundary_disjoint',all(core$cell_key %in% ext$cell_key) && !any(bound$cell_key %in% ext$cell_key))
  check('cell_annotation_key_closure',setequal(core$cell_key,cells$cell_key) && setequal(core$cell_key,ann$cell_key))
  ai<-match(cells$cell_key,ann$cell_key);ci<-match(cells$cell_key,core$cell_key);pi<-match(cells$gsm,pat$gsm)
  check('exact_key_join_no_expansion',!anyNA(c(ai,ci,pi)) && length(ai)==2698)
  check('gsm_all_inputs_agree',all(cells$gsm==ann$gsm[ai]) && all(cells$gsm==core$gsm[ci]))
  check('frozen_seven_clusters',setequal(cells$cluster,0:6) && all(cells$cluster==ann$cluster[ai]))
  check('frozen_cluster_names',all(cells$base_working_state==ann$base_working_state[ai]) && all(cells$base_working_state==dec$base_working_state[match(cells$cluster,dec$cluster)]))
  layer<-c('A_strong_pattern_candidate','B_intermediate_pattern_candidate','C_effector_like_pattern','U_unresolved_pattern','HOLD_C6_mixed_RNA')
  check('frozen_layer_counts',!anyNA(cells$exploratory_layer) && setequal(unique(cells$exploratory_layer),layer) && identical(as.integer(table(factor(cells$exploratory_layer,levels=layer))),c(90L,222L,1114L,1252L,20L)))
  check('C6_all_HOLD_no_candidate',sum(cells$cluster==6)==20 && all((cells$cluster==6)==(cells$exploratory_layer==layer[5])))
  check('C6_mechanical_B_stays_HOLD',sum(cells$cluster==6 & cells$pre_C6_rule_layer==layer[2])==2)
  check('cluster_counts',all(as.integer(table(factor(cells$cluster,levels=dec$cluster)))==dec$n))
  programs<-paste0('score_',c('memory_progenitor_associated','effector_memory','cytotoxic','exhaustion_associated','cycling'))
  check('depth_scores_no_infinite',all(vapply(cells[c(programs,'nCount','nFeature')],function(v)all(is.na(v)|is.finite(v)),TRUE)))
  pat<-pat[order(pat$gsm),];p<-pat
  for(n in c('N','A','B','Y','C','U','C6','median_nCount','median_nFeature'))p[[n]]<-NA_real_
  for(i in seq_len(nrow(p))){z<-cells[cells$gsm==p$gsm[i],];ct<-table(factor(z$exploratory_layer,levels=layer));p$N[i]<-nrow(z);p[i,c('A','B','C','U','C6')]<-as.list(as.integer(ct));p$Y[i]<-sum(ct[1:2]);p$median_nCount[i]<-median(z$nCount,na.rm=TRUE);p$median_nFeature[i]<-median(z$nFeature,na.rm=TRUE)}
  expected<-c(65,239,120,366,21,194,561,179,433,248,147,125)
  check('taskbook_patient_denominators',identical(p$N,as.numeric(expected)) && all(p$N==p$n_core))
  j<-match(p$gsm,prev$gsm);check('source_table_keys',keycheck(prev$gsm) && !anyNA(j) && nrow(prev)==12)
  check('frozen_source_counts_all_layers',all(as.matrix(p[c('A','B','C','U','C6')])==as.matrix(prev[j,layer])) && all(p$Y==prev$n_A_plus_B[j]) && all(p$N==prev$n_core[j]))
  check('patient_count_closure',all(p$N==p$A+p$B+p$C+p$U+p$C6) && sum(p$Y)==312)
  p$p<-p$Y/p$N;p$p_A<-p$A/p$N;p$p_B<-p$B/p$N;p$S1_eligible<-p$N>=50
  p$race_missing<-is.na(p$race_raw)|tolower(p$race_raw)=='unknown';p$race_reviewed<-ifelse(p$race_missing,NA,p$race_raw)
  p$clinical_adjustment<-'NOT_PERFORMED';p$batch_information<-'NA_NOT_REPORTED';p$numerator_definition<-'Frozen A+B source-relative RNA patterns; C6 excluded';p$denominator_definition<-'Frozen core including C6'
  check('clinical_missingness_preserved',sum(!is.na(p$age_years))==12 && sum(!is.na(p$sex))==12 && sum(!p$race_missing)==9)
  check('zero_and_small_denominators_retained',nrow(p)==12 && p$N[p$gsm=='GSM8029966']==21)
  check('S1_predetermined_exclusion',identical(p$gsm[!p$S1_eligible],'GSM8029966'))
  # New sidecars only. Original clinical_patient_id remains unmodified.
  keep<-c('cell_key','gsm','cluster','base_working_state','overlay','exploratory_layer',programs,'nCount','nFeature')
  cnew<-cells[keep];cnew$patient_unit_id<-pat$patient_unit_id[match(cnew$gsm,pat$gsm)];cnew$symptom<-pat$symptom[match(cnew$gsm,pat$gsm)]
  outtab(p,'patient_endpoint_table');outtab(cnew,'analysis_cell_sidecar');outtab(q,'input_qc_checks')
  writeLines(paste('M0 INPUT PASS',Sys.time(),nrow(q),'checks; frozen layers only'),file.path(run,'M0_input_PASS.txt'))
  cat('Input M0 passed:',nrow(q),'checks\n')
}

analysis<-function(){
  stopifnot(file.exists(file.path(run,'M0_input_PASS.txt')))
  p<-readtab(file.path(run,paste0(prefix,'patient_endpoint_table_v1.csv')))
  cells<-readtab(file.path(run,paste0(prefix,'analysis_cell_sidecar_v1.csv')))
  dec<-readtab(pathin('PhaseB_cluster_decisions_reviewed_v1.csv'))
  result<-function(y,g,endpoint,doP=TRUE,ids=seq_along(y)){
    s<-g=='Symptomatic';x<-y[s];a<-y[!s];w<-welch(x,a)
    z<-if(doP)permute(y,s,as.character(ids))else NULL
    ans<-data.frame(endpoint=endpoint,n_S=sum(s),n_A=sum(!s),mean_S=mean(x),mean_A=mean(a),median_S=median(x),median_A=median(a),min_S=min(x),max_S=max(x),min_A=min(a),max_A=max(a),delta_pp=unname(w['delta']),CI_low_pp=unname(w['lo']),CI_high_pp=unname(w['hi']),SE_proportion=unname(w['se']),Welch_df=unname(w['df']),T=if(doP)z$T else NA,n_permutations=if(doP)z$n else NA,n_extreme=if(doP)z$extreme else NA,p_perm=if(doP)z$p else NA,CI_method='Approximate 95% Welch; not permutation/exact CI',test_method=if(doP)'Fully enumerated patient-label absolute studentized mean-difference; tolerance1e-12; no +1'else'NOT_PERFORMED_PER_FROZEN_DESIGN',CI_reason=if(w['se']==0)'ZERO_SE_INTERVAL_UNAVAILABLE'else'AVAILABLE',interpretation='Unadjusted exploratory association; source-relative candidate; exchangeability not guaranteed')
    if(w['se']>0)check(paste0('Welch_ttest_',endpoint),max(abs(as.numeric(t.test(x,a,var.equal=FALSE)$conf.int)*100-w[c('lo','hi')]))<1e-10)
    list(row=ans,dist=if(doP)z$dist else NULL)
  }
  main<-result(p$p,p$symptom,'A_plus_B',ids=p$patient_unit_id)
  check('924_primary_allocations',main$row$n_permutations==924)
  outtab(main$row,'primary_result');outtab(main$dist,'primary_permutation_distribution')
  sec<-rbind(result(p$p_A,p$symptom,'A',ids=p$patient_unit_id)$row,result(p$p_B,p$symptom,'B',ids=p$patient_unit_id)$row)
  sec$p_Holm<-p.adjust(sec$p_perm,'holm',n=2);sec$family_size<-2;sec$relationship<-'Mutually exclusive primary components; not independent replication'
  outtab(sec,'secondary_A_B_results')
  base<-main$row$delta_pp;sgn<-function(d)ifelse(abs(d)<1e-12,0,sign(d))
  make_sens<-function(id,removed,sub,denom,calc,ci=TRUE,reason=''){
    rr<-calc
    data.frame(sensitivity=id,excluded_patient=removed,n_S=sum(sub$symptom=='Symptomatic'),n_A=sum(sub$symptom=='Asymptomatic'),delta_pp=rr$delta_pp,CI_low_pp=if(ci)rr$CI_low_pp else NA,CI_high_pp=if(ci)rr$CI_high_pp else NA,p_perm=rr$p_perm,n_permutations=rr$n_permutations,primary_delta_pp=base,delta_change_pp=rr$delta_pp-base,direction_reversed=sgn(rr$delta_pp)*sgn(base)<0,direction=sgn(rr$delta_pp),patient_keys=paste(sub$patient_unit_id,collapse=';'),numerators=paste(sub$Y,collapse=';'),denominators=paste(denom,collapse=';'),reason=reason)
  }
  s1<-p[p$S1_eligible,];r1<-result(s1$p,s1$symptom,'S1_Nge50',ids=s1$patient_unit_id)
  check('462_S1_allocations',r1$row$n_permutations==462)
  sens<-make_sens('S1',p$patient_unit_id[!p$S1_eligible],s1,s1$N,r1$row,reason='Original N>=50; sensitivity P only; no rescue claim')
  outtab(r1$dist,'S1_permutation_distribution')
  for(i in seq_len(nrow(p))){sub<-p[-i,];d<-100*(mean(sub$p[sub$symptom=='Symptomatic'])-mean(sub$p[sub$symptom=='Asymptomatic']));rr<-data.frame(delta_pp=d,p_perm=NA,n_permutations=NA);sens<-rbind(sens,make_sens('S2',p$patient_unit_id[i],sub,sub$N,rr,ci=FALSE,reason='Effect only; CI/P not authorized; no patient selection'))}
  d3<-p$N-p$C6
  if(any(d3==0))r3<-data.frame(delta_pp=NA,CI_low_pp=NA,CI_high_pp=NA,p_perm=NA,n_permutations=NA) else r3<-result(p$Y/d3,p$symptom,'S3_C6_denominator',doP=FALSE)$row
  sens<-rbind(sens,make_sens('S3',NA,p,d3,r3,reason=if(any(d3==0))'ZERO_DENOMINATOR_UNEVALUABLE_NO_PATIENT_DROP'else'Analytical denominator only; membership unchanged; no new P'))
  check('exact_sensitivity_scope',nrow(sens)==14 && sum(sens$sensitivity=='S2')==12 && all(is.na(sens$p_perm[sens$sensitivity!='S1'])))
  outtab(sens,'sensitivity')
  groups<-do.call(rbind,lapply(c('Symptomatic','Asymptomatic'),function(g){z<-p[p$symptom==g,];data.frame(symptom=g,patients=nrow(z),mean_patient_proportion=mean(z$p),median_patient_proportion=median(z$p),min_patient_proportion=min(z$p),max_patient_proportion=max(z$p),total_core=sum(z$N),total_candidate=sum(z$Y),pooled_cell_fraction_descriptive_only=sum(z$Y)/sum(z$N),pooled_P=NA)}))
  outtab(groups,'group_descriptive_summary')
  programs<-grep('^score_',names(cells),value=TRUE)
  desc<-list();k<-0L
  add<-function(row){k<<-k+1L;desc[[k]]<<-row}
  for(i in seq_len(nrow(p))){z<-cells[cells$gsm==p$gsm[i],];ab<-z$exploratory_layer %in% c('A_strong_pattern_candidate','B_intermediate_pattern_candidate')
    for(cl in 0:6){dd<-dec[dec$cluster==cl,];n<-sum(z$cluster==cl);add(data.frame(patient_unit_id=p$patient_unit_id[i],gsm=p$gsm[i],symptom=p$symptom[i],grain='patient_cluster',field=paste0('C',cl),population='all_core',n_cells=n,n_evaluable=n,value=n/nrow(z),unit='fraction_core',reason='AVAILABLE',interpretation=paste(dd$base_working_state,dd$overlay,dd$biological_identity_limit,sep=';')))}
    for(l in c('C_effector_like_pattern','U_unresolved_pattern','HOLD_C6_mixed_RNA')){n<-sum(z$exploratory_layer==l);add(data.frame(patient_unit_id=p$patient_unit_id[i],gsm=p$gsm[i],symptom=p$symptom[i],grain='patient_layer',field=l,population='all_core',n_cells=n,n_evaluable=n,value=n/nrow(z),unit='fraction_core',reason='AVAILABLE',interpretation='Not biological target-negative'))}
    for(pop in c('all_core','fixed_A_plus_B'))for(f in programs){v<-z[[f]][if(pop=='all_core')rep(TRUE,nrow(z))else ab];n<-length(v);good<-sum(is.finite(v));reason<-if(pop=='fixed_A_plus_B'&&n<5)'A_PLUS_B_LT5_MEDIAN_SUPPRESSED'else if(good==0)'NO_FINITE_VALUES'else'AVAILABLE';value<-if(reason=='AVAILABLE')median(v,na.rm=TRUE)else NA_real_;add(data.frame(patient_unit_id=p$patient_unit_id[i],gsm=p$gsm[i],symptom=p$symptom[i],grain='patient_program',field=f,population=pop,n_cells=n,n_evaluable=good,value=value,unit='existing_mean_z_median',reason=reason,interpretation='Selection-associated same-RNA description; no new score or functional comparison'))}
  }
  des<-do.call(rbind,desc);outtab(des,'patient_cluster_program_description')
  conf<-list();k<-0L
  for(f in c('age_years','sex','race_reviewed','processing_date','event_subtype','event_date','medication','stenosis_degree')){
    v<-p[[f]];k<-k+1L;conf[[k]]<-data.frame(grain='metadata_missingness',field=f,n_total=12,n_evaluable=sum(!is.na(v)),n_missing=sum(is.na(v)),rho=NA,reason='No clinical adjustment or imputation')
  }
  for(f in c('log1p_median_nCount','median_nFeature','log1p_N')){v<-switch(f,log1p_median_nCount=log1p(p$median_nCount),median_nFeature=p$median_nFeature,log1p_N=log1p(p$N));ok<-is.finite(v)&is.finite(p$p);n<-sum(ok);rho<-if(n>=3 && length(unique(v[ok]))>1 && length(unique(p$p[ok]))>1)cor(p$p[ok],v[ok],method='spearman')else NA_real_;k<-k+1L;conf[[k]]<-data.frame(grain='patient_descriptive_spearman',field=f,n_total=12,n_evaluable=n,n_missing=12-n,rho=rho,reason=if(is.na(rho))'UNAVAILABLE_CONSTANT_OR_INSUFFICIENT'else'No correlation P; not confounder adjustment')}
  outtab(do.call(rbind,conf),'confounder_and_missingness')
  check('description_complete',nrow(des)==240 && all(is.na(des$value[des$reason=='A_PLUS_B_LT5_MEDIAN_SUPPRESSED'])))
  check('secondary_Holm2_order',nrow(sec)==2 && all(sec$p_Holm>=sec$p_perm) && all(sec$p_Holm<=1))
  outtab(q,'analysis_qc_checks')
  writeLines(paste('NUMERIC COMPLETE',Sys.time()),file.path(run,'M3_numeric_COMPLETE.txt'))
  cat('Primary result\n');print(main$row);cat('Sensitivities\n');print(sens[c('sensitivity','excluded_patient','delta_pp','CI_low_pp','CI_high_pp','p_perm','direction_reversed')])
}
if(mode=='input')input()
if(mode=='analysis')analysis()

figures<-function(){
  stopifnot(file.exists(file.path(run,'M3_numeric_COMPLETE.txt')))
  loadout<-function(n)readtab(file.path(run,paste0(prefix,n,'_v1.csv')))
  p<-loadout('patient_endpoint_table');s<-loadout('sensitivity');main<-loadout('primary_result');d<-loadout('patient_cluster_program_description')
  cols<-c(Symptomatic='#315D87',Asymptomatic='#AA781E');p<-p[order(p$symptom,decreasing=TRUE),]
  p$short<-sub('GSE253903::','',p$patient_unit_id)
  drawpair<-function(name,width,height,fun){
    for(ext in c('png','pdf')){f<-file.path(run,paste0(prefix,name,'_v1.',ext))
      if(mode=='figures_repair01' && file.exists(f)){draft<-file.path(run,'visual_drafts');dir.create(draft,showWarnings=FALSE);stopifnot(!file.exists(file.path(draft,basename(f))));stopifnot(file.copy(f,file.path(draft,basename(f))))}else stopifnot(!file.exists(f))
      if(ext=='png')png(f,width=width,height=height,units='in',res=180,type='cairo')else pdf(f,width=width,height=height,useDingbats=FALSE)
      par(family='sans',fg='#222222',col.axis='#333333');fun();dev.off()
    }
  }
  drawpair('figure01_patient_proportions',12,8,function(){
    par(mar=c(7.5,9,5,6));y<-12:1;xx<-100*p$p
    plot(NA,xlim=c(0,30),ylim=c(.4,12.6),xlab='Frozen A+B / core CD8 (%)',ylab='',yaxt='n',bty='l',main='GSE253903: patient-level candidate proportions')
    abline(v=seq(0,30,5),col='#E5E5E5');abline(h=6.5,col='#B0B0B0',lty=3)
    axis(2,at=y,labels=paste0(p$short,ifelse(p$N<50,' *','')),las=1,tick=FALSE)
    points(xx,y,pch=ifelse(p$symptom=='Symptomatic',16,1),cex=1.3,col=cols[p$symptom],lwd=2)
    text(xx+.7,y,labels=paste0(p$Y,'/',p$N),pos=4,cex=.85)
    for(g in names(cols)){ix<-p$symptom==g;segments(100*mean(p$p[ix]),min(y[ix])-.35,100*mean(p$p[ix]),max(y[ix])+.35,col=cols[g],lty=2,lwd=1.5)}
    legend('topright',c('Symptomatic (n=6)','Asymptomatic (n=6)','Dashed: equal-patient mean'),col=c(cols,'#555555'),pch=c(16,1,NA),lty=c(NA,NA,2),bty='n',cex=.85)
    mtext('* Original core N=21, retained in primary. Labels: candidate/core. No cell-level error bars.',side=1,line=4.5,cex=.8)
    mtext('12 study-declared patients; equal patient weight. Both groups are carotid plaque.',side=1,line=5.8,cex=.8)
    mtext('Frozen source-relative RNA pattern; not absolute Tpex abundance. v1 / 2026-09-20',side=3,line=.5,cex=.8)
  })
  rr<-rbind(data.frame(label='Primary: all 12',delta=main$delta_pp,lo=main$CI_low_pp,hi=main$CI_high_pp),data.frame(label=c('S1: original N >= 50','S3: C6 removed from denominator'),delta=s$delta_pp[c(1,14)],lo=s$CI_low_pp[c(1,14)],hi=s$CI_high_pp[c(1,14)]),data.frame(label=paste0('LOO: ',sub('GSE253903::','',s$excluded_patient[s$sensitivity=='S2'])),delta=s$delta_pp[s$sensitivity=='S2'],lo=NA,hi=NA))
  drawpair('figure02_prespecified_sensitivities',13,9,function(){
    par(mar=c(7,16,5,3));y<-nrow(rr):1
    plot(NA,xlim=c(-15,8),ylim=c(.5,15.7),xlab='Mean proportion difference: symptomatic minus asymptomatic (percentage points)',ylab='',yaxt='n',bty='l',main='Primary and frozen sensitivity analyses')
    abline(v=0,lty=2,col='#666666');abline(h=12.5,col='#CCCCCC');axis(2,at=y,labels=rr$label,las=1,tick=FALSE,cex.axis=.9)
    segments(rr$lo[1:3],y[1:3],rr$hi[1:3],y[1:3],lwd=2,col='#315D87');points(rr$delta,y,pch=c(rep(18,3),rep(1,12)),col='#315D87',cex=1.2)
    text(rep(7.7,15),y,sprintf('%+.2f',rr$delta),pos=2,cex=.85)
    mtext('Top three: approximate 95% Welch intervals. LOO: point effects only, not confidence intervals.',side=1,line=4.8,cex=.8)
    mtext('GSE253903 / frozen A+B; unchanged members and scores. v1 / 2026-09-20',side=3,line=.7,cex=.85)
  })
  dec<-readtab(pathin('PhaseB_cluster_decisions_reviewed_v1.csv'))
  cluster_colors<-c('#4477AA','#CCBB44','#228833','#AA3377','#66CCEE','#EE7733','#777777')
  programs<-paste0('score_',c('memory_progenitor_associated','effector_memory','cytotoxic','exhaustion_associated','cycling'))
  prog_labels<-c('Memory-associated','Effector-memory','Cytotoxic','Exhaustion-associated','Cycling')
  matrices<-lapply(c('all_core','fixed_A_plus_B'),function(pop){z<-d[d$grain=='patient_program'&d$population==pop,];m<-matrix(NA,nrow=12,ncol=5);for(i in 1:12)for(j in 1:5)m[i,j]<-z$value[z$patient_unit_id==p$patient_unit_id[i]&z$field==programs[j]];m})
  lim<-max(abs(unlist(matrices)),na.rm=TRUE);palette<-colorRampPalette(c('#315D87','#FAFAF3','#BF882D'))(101)
  heat<-function(m,title){
    par(mar=c(7,6,3,1));plot(NA,xlim=c(.5,5.5),ylim=c(.5,12.5),axes=FALSE,xlab='',ylab='',main=title)
    for(i in 1:12)for(j in 1:5){v<-m[i,j];co<-if(is.na(v))'#E0E0E0'else palette[max(1,min(101,round((v+lim)/(2*lim)*100)+1))];rect(j-.5,12-i+.5,j+.5,12-i+1.5,col=co,border='white');text(j,13-i,if(is.na(v))'NA'else sprintf('%.2f',v),cex=.76,col=if(!is.na(v)&&abs(v)>lim*.65)'white'else'#222222')}
    axis(2,at=12:1,labels=p$short,las=1,tick=FALSE,cex.axis=.8)
    axis(1,at=1:5,labels=FALSE,tick=FALSE);text(1:5,.35,prog_labels,srt=40,adj=1,xpd=NA,cex=.8)
  }
  drawpair('figure03_frozen_states_programs',15,13,function(){
    layout(matrix(c(1,1,2,3,4,4),3,2,byrow=TRUE),heights=c(3.3,5.3,3.3))
    par(mar=c(4,5,4,2));tab<-matrix(0,7,12)
    z<-d[d$grain=='patient_cluster',];for(i in 1:12)for(cl in 0:6)tab[cl+1,i]<-100*z$value[z$patient_unit_id==p$patient_unit_id[i]&z$field==paste0('C',cl)]
    mid<-barplot(tab,col=cluster_colors,border='white',ylim=c(0,108),names.arg=p$short,las=2,cex.names=.85,ylab='Core CD8 composition (%)',main='GSE253903: frozen seven-cluster composition and existing RNA programs')
    for(i in 1:12){cum<-cumsum(tab[,i]);for(j in 1:7)if(tab[j,i]>=7)text(mid[i],cum[j]-tab[j,i]/2,paste0('C',j-1),cex=.7,col=if(j %in% c(1,3,4,7))'white'else'#222222')}
    text(mid,104,labels=paste0('N=',p$N),cex=.75)
    heat(matrices[[1]],'All core: existing program median')
    heat(matrices[[2]],'Fixed A+B: median only when n >= 5')
    par(mar=c(.5,1,.5,1));plot.new();plot.window(xlim=c(0,1),ylim=c(0,1))
    for(j in 1:7){yy<-1-(j-1)*.095;rect(.015,yy-.03,.032,yy+.015,col=cluster_colors[j],border=NA);text(.045,yy-.008,paste0('C',j-1,': ',dec$base_working_state[j]),adj=0,cex=.84)}
    text(.64,.98,'Heatmaps: same mean-z units; no rescaling',adj=0,cex=.8)
    for(j in 1:101)rect(.65+(j-1)*.0025,.83,.65+j*.0025,.89,col=palette[j],border=NA)
    text(c(.65,.775,.9),.8,labels=sprintf('%.2f',c(-lim,0,lim)),cex=.8)
    text(.64,.7,'Blue < 0; white = 0; gold > 0; grey NA',adj=0,cex=.8)
    text(.64,.61,'NA is not zero. Low candidate n does not exclude patients.',adj=0,cex=.78)
    text(.64,.5,'C5 cycling is an overlay; C6 mixed RNA remains HOLD.',adj=0,cex=.8)
    text(.02,.24,'C2/C3/C4 retain source-concentration restrictions; C1 is not a pure naive/Tcm reference.',adj=0,cex=.85)
    text(.02,.13,'Programs are selection-associated same-RNA descriptions, not independent functional evidence or identity certification.',adj=0,cex=.85)
    text(.02,.02,'12 study-declared patients. Frozen Phase B/CD, v1 / 2026-09-20. No state or program P values.',adj=0,cex=.85)
  })
  writeLines(paste('FIGURES RENDERED',Sys.time(),'Visual review pending'),file.path(run,'figures_rendered.txt'))
}
if(mode %in% c('figures','figures_repair01'))figures()
