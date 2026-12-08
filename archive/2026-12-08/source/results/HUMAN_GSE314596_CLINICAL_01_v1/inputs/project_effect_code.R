# Frozen score reuse only. No expression, rescoring, DE, or candidate changes.
args <- commandArgs(TRUE); mode<-args[1]; root<-args[2]; run<-args[3]
options(stringsAsFactors=FALSE,digits=17,warn=1)
stopifnot(Sys.setlocale('LC_CTYPE','English_United States.utf8')!='')
prefix<-'HUMAN-GSE253903-PATIENT-SYMPTOM-PROGRAM-01'
programs<-paste0('score_',c('memory_progenitor_associated','effector_memory','cytotoxic','exhaustion_associated','cycling'))
labels<-c('Memory / progenitor-related','Effector memory','Cytotoxic','Exhaustion / activation-related','Cycling')
q<-data.frame(stage=character(),check=character(),passed=logical(),detail=character())
check<-function(n,ok,d=''){
  q<<-rbind(q,data.frame(stage=mode,check=n,passed=isTRUE(ok),detail=d))
  if(!isTRUE(ok)){write.csv(q,file.path(run,paste0(mode,'_failure_checks.csv')),row.names=FALSE);stop(n)}
}
write_new<-function(x,p){stopifnot(!file.exists(p));write.csv(x,p,row.names=FALSE,na='NA',fileEncoding='UTF-8')}
out<-function(x,n){
  p<-file.path(root,'results/tables',paste0(prefix,'_',n,'_v1.csv'))
  if(n=='score_availability' && file.exists(p)){
    stopifnot(isTRUE(all.equal(readtab(p),x,check.attributes=FALSE)))
    cat('Existing identical input-score-availability receipt retained.\n')
  }else write_new(x,p)
}
readtab<-function(p)read.csv(p,check.names=FALSE,na.strings=c('','NA'),fileEncoding='UTF-8-BOM')
keycheck<-function(x){stopifnot(!anyNA(x),!any(x==''),!anyDuplicated(x));TRUE}
student<-function(x,y){
  stopifnot(length(x)>=2,length(y)>=2,all(is.finite(c(x,y))))
  d<-mean(x)-mean(y);v<-var(x)/length(x)+var(y)/length(y)
  if(v==0){if(d==0)0 else sign(d)*Inf}else d/sqrt(v)
}
welch<-function(x,y){
  d<-mean(x)-mean(y);a<-var(x)/length(x);b<-var(y)/length(y);se<-sqrt(a+b)
  if(se==0)return(c(delta=d,lo=NA,hi=NA,se=0,df=NA))
  df<-(a+b)^2/(a*a/(length(x)-1)+b*b/(length(y)-1));w<-qt(.975,df)*se
  c(delta=d,lo=d-w,hi=d+w,se=se,df=df)
}
permute<-function(v,g,ids){
  stopifnot(keycheck(ids),length(v)==length(g),length(v)==length(ids),!anyNA(g))
  obs<-student(v[g],v[!g]);a<-combn(length(v),sum(g))
  ts<-apply(a,2,function(i)student(v[i],v[-i]))
  extreme<-if(is.infinite(obs))is.infinite(ts)else abs(ts)>=abs(obs)-1e-12*max(1,abs(obs))
  list(T=obs,p=mean(extreme),extreme=sum(extreme),n=ncol(a),table=data.frame(allocation=seq_along(ts),symptomatic_patient_keys=apply(a,2,function(i)paste(ids[i],collapse=';')),T=ts,extreme=extreme))
}
delta<-function(z)mean(z$value[z$symptom=='Symptomatic'])-mean(z$value[z$symptom=='Asymptomatic'])
rho<-function(x,y){if(any(!is.finite(c(x,y)))||length(unique(x))<2||length(unique(y))<2)NA_real_ else cor(x,y,method='spearman')}

if(mode=='environment'){
  check('R_4.6.1',as.character(getRversion())=='4.6.1',R.version.string)
  for(pkg in c('stats','utils','graphics','grDevices'))library(pkg,character.only=TRUE)
  writeLines(capture.output(sessionInfo()),file.path(run,'sessionInfo.txt'))
  v<-c(-2,-1,.2,3,-.7,.3,1,2,4);g<-seq_along(v)<=4
  a<-permute(v,g,as.character(1:9));b<-permute(v,!g,as.character(1:9))
  check('126_complete_allocations',a$n==126 && nrow(a$table)==126)
  check('negative_and_above_one_allowed',is.finite(a$T))
  check('group_reversal',abs(a$T+b$T)<1e-12 && a$p==b$p)
  check('effect_original_units_not_times100',abs(welch(v[g],v[!g])['delta']-(mean(v[g])-mean(v[!g])))<1e-12)
  check('Welch_matches_stats_ttest',max(abs(welch(v[g],v[!g])[c('lo','hi')]-t.test(v[g],v[!g])$conf.int))<1e-12)
  check('identical_all_zero',permute(rep(0,9),g,as.character(1:9))$p==1)
  check('infinite_T_not_dropped',permute(c(rep(2,4),rep(-1,5)),g,as.character(1:9))$p==1/126)
  check('zero_SE_CI_NA',all(is.na(welch(rep(0,4),rep(0,5))[c('lo','hi')])))
  check('NA_rejected',inherits(try(student(c(NA,1),c(2,3)),silent=TRUE),'try-error'))
  check('duplicate_keys_rejected',inherits(try(keycheck(c('x','x')),silent=TRUE),'try-error'))
  check('missing_keys_rejected',inherits(try(keycheck(c('x',NA)),silent=TRUE),'try-error'))
  check('median_even_odd',median(c(-1,2,5,8))==3.5 && median(c(-1,2,8))==2)
  check('BH_family5',max(abs(p.adjust(c(.01,.03,.2,.4,.9),'BH',n=5)-c(.05,.075,1/3,.5,.9)))<1e-12)
  check('BH_NA_fixed_family',is.na(p.adjust(c(.01,NA,.2,.4,.9),'BH',n=5)[2]) && p.adjust(c(.01,NA,.2,.4,.9),'BH',n=5)[1]==.05)
  x<-data.frame(symptom=c('Symptomatic','Symptomatic','Asymptomatic','Asymptomatic'),value=c(0,2,0,0),n=c(100,1,1,1))
  check('patient_equal_not_cell_weighted',delta(x)==1)
  con<-gzfile(file.path(run,'environment_toy.csv.gz'),'wt');write.csv(data.frame(key=c('a','b'),value=c(0,NA)),con,row.names=FALSE,na='NA');close(con)
  con<-gzfile(file.path(run,'environment_toy.csv.gz'),'rt');z<-read.csv(con);close(con)
  check('gz_zero_NA_preserved',z$value[1]==0 && is.na(z$value[2]))
  png(file.path(run,'environment_toy.png'),width=600,height=400);plot(v,main='Synthetic environment check');dev.off()
  check('plot_renderer',file.info(file.path(run,'environment_toy.png'))$size>1000)
  write_new(q,file.path(run,'environment_checks.csv'))
  writeLines('ENVIRONMENT_PASS_SYNTHETIC_ONLY',file.path(run,'M0_environment_PASS.txt'))
  cat('Environment PASS:',nrow(q),'checks\n')
}

if(mode=='adapter'){
  toy<-file.path(run,'UTF8_BOM_toy.csv')
  writeBin(c(as.raw(c(239,187,191)),charToRaw(enc2utf8('key,value\n\u6d4b\u8bd5,-2\nzero,0\nmissing,NA\n'))),toy)
  zz<-readtab(toy)
  check('UTF8_BOM_and_nonASCII_text',identical(names(zz),c('key','value')) && zz$key[1]=='\u6d4b\u8bd5' && zz$value[1]==-2 && zz$value[2]==0 && is.na(zz$value[3]))
  check('UTF8_actual_locale',isTRUE(l10n_info()[['UTF-8']]))
  write_new(q,file.path(run,'adapter_checks.csv'))
  cat('Input adapter PASS; prior 18 numerical/environment checks retained.\n')
}

if(mode=='analysis'){
  stopifnot(file.exists(file.path(run,'M0_environment_PASS.txt')),file.exists(file.path(run,'input_pre_integrity.csv')))
  pfx<-'HUMAN-GSE253903-CD8-ENTRY-STATE-01_'
  inp<-function(s)file.path(root,'results/tables',paste0(pfx,s))
  core<-readtab(inp('CD8_core_reviewed_v1.csv'));ann<-readtab(inp('PhaseB_cell_annotations_reviewed_v1.csv'))
  con<-gzfile(inp('PhaseCD_core_cell_scores_and_layers.csv.gz'),'rt')
  cells<-read.csv(con,check.names=FALSE,na.strings=c('','NA'));close(con)
  cells<-cells[c('cell_key','gsm','cluster','base_working_state','exploratory_layer','nCount','nFeature',programs)]
  pat<-readtab(file.path(root,'results/tables','HUMAN-GSE253903-PATIENT-METADATA-REVIEW-01_patient_mapping_reviewed_v1.csv'))
  prior<-readtab(file.path(root,'results/tables','HUMAN-GSE253903-PATIENT-SYMPTOM-ASSOCIATION-01_patient_endpoint_table_v2.csv'))
  oldscore<-readtab(file.path(root,'results/tables','HUMAN-GSE253903-PATIENT-SYMPTOM-ASSOCIATION-01_patient_cluster_program_description_v1.csv'))
  eligible<-readtab(file.path(root,'results/tables',paste0(prefix,'_design_eligibility_v1.csv')))
  for(f in c('primary_ge5','sensitivity_ge3')){
    eligible[[f]]<-as.logical(eligible[[f]])
    check(paste0('eligibility_boolean_parse_',f),!anyNA(eligible[[f]]))
  }
  check('2698_unique_core_cell_annotation_keys',nrow(cells)==2698 && keycheck(cells$cell_key) && keycheck(core$cell_key) && keycheck(ann$cell_key) && setequal(cells$cell_key,core$cell_key) && setequal(cells$cell_key,ann$cell_key))
  ai<-match(cells$cell_key,ann$cell_key);ci<-match(cells$cell_key,core$cell_key)
  check('frozen_cluster_gsm_and_state_match',all(cells$gsm==ann$gsm[ai]) && all(cells$gsm==core$gsm[ci]) && all(cells$cluster==ann$cluster[ai]) && all(cells$base_working_state==ann$base_working_state[ai]) && setequal(cells$cluster,0:6))
  layers<-c('A_strong_pattern_candidate','B_intermediate_pattern_candidate','C_effector_like_pattern','U_unresolved_pattern','HOLD_C6_mixed_RNA')
  check('90_222_1114_1252_20',identical(as.integer(table(factor(cells$exploratory_layer,levels=layers))),c(90L,222L,1114L,1252L,20L)))
  check('C6_HOLD_no_AB',all((cells$cluster==6)==(cells$exploratory_layer==layers[5])))
  check('patient_keys_no_join_expansion',nrow(pat)==12 && keycheck(pat$gsm) && keycheck(pat$patient_unit_id) && keycheck(prior$gsm) && setequal(cells$gsm,pat$gsm))
  j<-match(pat$gsm,prior$gsm)
  check('symptom_authority_and_6_6',all(pat$symptom==prior$symptom[j]) && all(pat$patient_unit_id==prior$patient_unit_id[j]) && identical(as.integer(table(pat$symptom)),c(6L,6L)))
  check('27_runs_not_patients',sum(pat$n_sequencing_runs)==27)
  check('depth_finite_nonnegative',all(is.finite(cells$nCount)) && all(is.finite(cells$nFeature)) && all(cells$nCount>=0) && all(cells$nFeature>=0))
  # A deficient axis will remain NA, not silently lose patients or cells.
  axis_ok<-vapply(programs,function(f)all(is.finite(cells[[f]][cells$exploratory_layer %in% layers[1:2]])),TRUE)
  scoreQC<-data.frame(program=programs,status=ifelse(axis_ok,'EVALUABLE','INPUT_SCORABILITY_HOLD'),nonfinite_candidates=vapply(programs,function(f)sum(!is.finite(cells[[f]][cells$exploratory_layer %in% layers[1:2]])),0L))
  out(scoreQC,'score_availability')
  summaries<-list();composition<-list();cov<-list();closure<-list()
  for(i in seq_len(nrow(pat))){
    r<-pat[i,];z<-cells[cells$gsm==r$gsm,];ab<-z[z$exploratory_layer %in% layers[1:2],];n<-nrow(ab)
    pr<-prior[prior$gsm==r$gsm,];en<-eligible[eligible$gsm==r$gsm,]
    check(paste0('counts_',r$author_sample_id),n==pr$n_AB && nrow(z)==pr$n_core && n==en$n_AB && (n>=5)==en$primary_ge5 && (n>=3)==en$sensitivity_ge3)
    cov[[i]]<-data.frame(patient_unit_id=r$patient_unit_id,gsm=r$gsm,patient=r$author_sample_id,symptom=r$symptom,n_core=nrow(z),n_AB=n,n_A=sum(ab$exploratory_layer==layers[1]),n_B=sum(ab$exploratory_layer==layers[2]),primary_ge5=n>=5,sensitivity_ge3=n>=3,candidate_median_nCount=median(ab$nCount),candidate_median_nFeature=median(ab$nFeature),A_fraction=sum(ab$exploratory_layer==layers[1])/n)
    for(k in 0:6)composition[[length(composition)+1]]<-data.frame(patient=r$author_sample_id,symptom=r$symptom,cluster=k,n_candidate=sum(ab$cluster==k),fraction_candidate=sum(ab$cluster==k)/n,n_all_core=sum(z$cluster==k),fraction_all_core=sum(z$cluster==k)/nrow(z))
    for(f in programs)for(pop in c('fixed_A_plus_B','all_core')){
      v<-if(pop=='fixed_A_plus_B')ab[[f]]else z[[f]]; good<-sum(is.finite(v))
      valid<-good==length(v) && (pop=='all_core'||n>=3)
      value<-if(valid)median(v)else NA_real_
      reason<-if(pop=='fixed_A_plus_B'&&n<3)'LT3_NOT_ESTIMATED'else if(good<length(v))'NONFINITE_INPUT'else'AVAILABLE'
      summaries[[length(summaries)+1]]<-data.frame(patient_unit_id=r$patient_unit_id,patient=r$author_sample_id,gsm=r$gsm,symptom=r$symptom,program=f,population=pop,n_cells=length(v),n_finite=good,value=value,reason=reason,primary_ge5=n>=5,sensitivity_ge3=n>=3,unit='existing_core_mean_z_patient_median')
      old<-oldscore[oldscore$patient_unit_id==r$patient_unit_id & oldscore$grain=='patient_program' & oldscore$field==f & oldscore$population==pop,]
      check(paste0('old_summary_key_',i,'_',f,'_',pop),nrow(old)==1)
      should_reconcile<-pop=='all_core'||n>=5
      ok<-if(should_reconcile) (is.na(value)&&is.na(old$value))||(!is.na(value)&&!is.na(old$value)&&abs(value-old$value)<=1e-10)else is.na(old$value)
      closure[[length(closure)+1]]<-data.frame(patient=r$author_sample_id,program=f,population=pop,old_value=old$value,new_value=value,status=if(should_reconcile)'RECONCILE_EXISTING'else'OLD_LT5_NA_PRESERVED_NEW_GE3_ONLY',pass=ok)
    }
  }
  coverage<-do.call(rbind,cov);s<-do.call(rbind,summaries);cl<-do.call(rbind,closure);comp<-do.call(rbind,composition)
  check('all_old_summaries_reconcile',all(cl$pass));check('primary9_4_5_303',sum(coverage$primary_ge5)==9 && sum(coverage$primary_ge5 & coverage$symptom=='Symptomatic')==4 && sum(coverage$n_AB[coverage$primary_ge5])==303)
  check('sensitivity11_5_6_310',sum(coverage$sensitivity_ge3)==11 && sum(coverage$sensitivity_ge3 & coverage$symptom=='Symptomatic')==5 && sum(coverage$n_AB[coverage$sensitivity_ge3])==310)
  out(coverage,'patient_coverage');out(s,'patient_program_summary');out(cl,'prior_summary_closure');out(comp,'patient_cluster_composition')
  results<-list();perms<-list();sens<-list();loo<-list();depth<-list();dep_range<-list();background<-list()
  for(f in programs){
    z<-s[s$program==f & s$population=='fixed_A_plus_B' & s$primary_ge5,];w<-s[s$program==f & s$population=='fixed_A_plus_B' & s$sensitivity_ge3,]
    if(!axis_ok[f]){
      results[[length(results)+1]]<-data.frame(program=f,n_S=4,n_A=5,mean_S=NA,mean_A=NA,median_S=NA,median_A=NA,sd_S=NA,sd_A=NA,delta=NA,ci_lo=NA,ci_hi=NA,SE=NA,df=NA,T=NA,p=NA,n_permutations=NA,n_extreme=NA,status='INPUT_SCORABILITY_HOLD');next
    }
    g<-z$symptom=='Symptomatic';x<-z$value[g];y<-z$value[!g];wr<-welch(x,y);pe<-permute(z$value,g,z$patient_unit_id)
    results[[length(results)+1]]<-data.frame(program=f,n_S=length(x),n_A=length(y),mean_S=mean(x),mean_A=mean(y),median_S=median(x),median_A=median(y),sd_S=sd(x),sd_A=sd(y),delta=wr['delta'],ci_lo=wr['lo'],ci_hi=wr['hi'],SE=wr['se'],df=wr['df'],T=pe$T,p=pe$p,n_permutations=pe$n,n_extreme=pe$extreme,status='EVALUABLE')
    perms[[length(perms)+1]]<-cbind(program=f,pe$table)
    d<-delta(z);d3<-delta(w)
    sens[[length(sens)+1]]<-data.frame(program=f,n_S=5,n_A=6,delta_ge5=d,delta_ge3=d3,change=d3-d,same_nonzero_direction=sign(d)==sign(d3)&&d!=0,relative_magnitude_change=if(d==0)NA else (abs(d3)-abs(d))/abs(d),p_q='NOT_TESTED_EFFECT_SENSITIVITY_ONLY')
    for(id in z$patient){v<-z[z$patient!=id,];dv<-delta(v);loo[[length(loo)+1]]<-data.frame(program=f,omitted_patient=id,n_S=sum(v$symptom=='Symptomatic'),n_A=sum(v$symptom=='Asymptomatic'),delta=dv,change_from_primary=dv-d,same_nonzero_direction=sign(dv)==sign(d)&&d!=0)}
    for(setname in c('primary_ge5','sensitivity_ge3')){
      zz<-if(setname=='primary_ge5')z else w;ii<-match(zz$patient,coverage$patient)
      for(metric in c('candidate_median_nCount','candidate_median_nFeature')){
        vv<-coverage[[metric]][ii];rr<-rho(zz$value,vv)
        depth[[length(depth)+1]]<-data.frame(program=f,analysis_set=setname,n_patients=nrow(zz),depth_metric=metric,rho=rr,reason=if(is.na(rr))'CONSTANT_OR_NONFINITE'else'AVAILABLE_DESCRIPTIVE_NO_P')
      }
    }
    for(setname in c('primary_ge5','sensitivity_ge3','all12_context')){
      bg<-s[s$program==f & s$population=='all_core',];if(setname!='all12_context')bg<-bg[bg[[setname]],]
      background[[length(background)+1]]<-data.frame(program=f,analysis_set=setname,n_S=sum(bg$symptom=='Symptomatic'),n_A=sum(bg$symptom=='Asymptomatic'),mean_S=mean(bg$value[bg$symptom=='Symptomatic']),mean_A=mean(bg$value[bg$symptom=='Asymptomatic']),delta=delta(bg),interpretation='NESTED_ALL_CORE_BACKGROUND_NO_TEST_NO_SPECIFICITY_CLAIM')
    }
  }
  for(setname in c('primary_ge5','sensitivity_ge3'))for(gr in c('Symptomatic','Asymptomatic'))for(metric in c('candidate_median_nCount','candidate_median_nFeature')){
    v<-coverage[[metric]][coverage[[setname]] & coverage$symptom==gr];dep_range[[length(dep_range)+1]]<-data.frame(analysis_set=setname,symptom=gr,depth_metric=metric,n_patients=length(v),min=min(v),median=median(v),max=max(v))
  }
  res<-do.call(rbind,results);res$q_BH5<-p.adjust(res$p,'BH',n=5)
  sn<-do.call(rbind,sens);ll<-do.call(rbind,loo)
  grades<-lapply(programs,function(f){r<-res[res$program==f,];l<-ll[ll$program==f,];ss<-sn[sn$program==f,];valid<-r$status=='EVALUABLE'
    same<-if(valid)sum(l$same_nonzero_direction)else NA_integer_;stable<-valid&&ss$same_nonzero_direction&&same==9
    grade<-if(!valid)'NOT_EVALUABLE_INPUT_HOLD'else if(r$q_BH5>=.05)'NO_CLEAR_STATISTICAL_ASSOCIATION'else if(stable)'EXPLORATORY_ASSOCIATION_DIRECTION_CHECKS_CONSISTENT'else'SENSITIVITY_DEPENDENT_ASSOCIATION'
    data.frame(program=f,grade=grade,LOO_same_direction_n=same,LOO_total=if(valid)9 else NA,LOO_min=if(valid)min(l$delta)else NA,LOO_max=if(valid)max(l$delta)else NA,max_influence_patient=if(valid)l$omitted_patient[which.max(abs(l$change_from_primary))]else NA,ge3_same_direction=if(valid)ss$same_nonzero_direction else NA,definition_overlap=if(f==programs[1])'DIRECT_SELECTION_ASSOCIATED'else if(f==programs[3])'GZMB_FGFBP2_OVERLAP'else'NOT_DIRECT_AB_SCORE_BUT_SAME_RNA_MODALITY',conclusion_ceiling='CROSS_SECTIONAL_SELECTED_RNA_PATTERN_ASSOCIATION_NOT_IDENTITY_CAUSALITY_OR_RISK')})
  out(res,'primary_results');out(do.call(rbind,perms),'permutation_allocations');out(sn,'ge3_sensitivity');out(ll,'leave_one_patient_out');out(do.call(rbind,depth),'depth_diagnostics');out(do.call(rbind,dep_range),'depth_group_ranges');out(do.call(rbind,background),'all_core_context');out(do.call(rbind,grades),'evidence_grades');out(q,'analysis_qc')
  writeLines(if(all(axis_ok))'NUMERIC_COMPLETE'else'PARTIAL_AXIS_HOLD',file.path(run,'numeric_complete.txt'))
  print(res);cat('Analysis complete; no score recalculation.\n')
}

if(mode %in% c('figures','figures_revision')){
  loadout<-function(n)readtab(file.path(root,'results/tables',paste0(prefix,'_',n,'_v1.csv')))
  s<-loadout('patient_program_summary');r<-loadout('primary_results');sn<-loadout('ge3_sensitivity');ll<-loadout('leave_one_patient_out')
  draw1<-function(){
    par(mfrow=c(2,3),mar=c(4.3,4.2,3.6,1),oma=c(3,0,2,0),mgp=c(2.4,.6,0))
    for(k in seq_along(programs)){
      f<-programs[k];z<-s[s$program==f&s$population=='fixed_A_plus_B'&s$primary_ge5,];rr<-r[r$program==f,];x<-ifelse(z$symptom=='Symptomatic',1,2)
      yy<-range(z$value,finite=TRUE);pad<-max(diff(yy)*.15,.02)
      plot(x,z$value,type='n',xlim=c(.6,2.4),ylim=yy+c(-pad,pad),xaxt='n',xlab='',ylab='Patient median (existing mean-z)',main=labels[k],cex.main=.95)
      axis(1,at=1:2,labels=c('Symptomatic\n(n=4)','Asymptomatic\n(n=5)'),cex.axis=.85)
      for(g in 1:2){ii<-which(x==g);off<-seq(-.12,.12,length.out=length(ii));points(x[ii]+off,z$value[ii],pch=if(g==1)16 else 17,col=if(g==1)'#AE4B39'else'#287E8E',cex=1.1);text(x[ii]+off,z$value[ii],labels=sub('carotid_','',z$patient[ii]),pos=3,cex=.58);segments(g-.15,mean(z$value[ii]),g+.15,mean(z$value[ii]),lwd=2)}
      mtext(sprintf('Delta=%+.3f; permutation P=%.3f; BH q=%.3f',rr$delta,rr$p,rr$q_BH5),side=3,line=.25,cex=.68)
    }
    plot.new();text(0,.9,'Reading guide',adj=0,font=2);text(0,.7,'One point = one patient\nNumbers = carotid patient suffix\nHorizontal bar = group mean of medians\nDelta = symptomatic minus asymptomatic\nAll five programs reported; BH family = 5\nNo cell-level tests',adj=0,cex=.85)
    mtext('GSE253903 | Frozen A90/B222 | >=5 candidates per patient | v1',outer=TRUE,side=3,line=.2,font=2)
    mtext('Exploratory RNA association. Memory/cytotoxic scores overlap selection; not Tpex identification.\nSource: frozen PhaseCD scores. C6 remains mixed/unresolved; score units are not activity units.',outer=TRUE,side=1,line=.6,cex=.75)
  }
  draw2<-function(){
    par(mfrow=c(2,3),mar=c(4,4.1,3.2,1),oma=c(5,0,2,0))
    for(k in seq_along(programs)){
      f<-programs[k];rr<-r[r$program==f,];a<-sn[sn$program==f,];l<-ll[ll$program==f,];xx<-range(c(rr$ci_lo,rr$ci_hi,rr$delta,a$delta_ge3,l$delta,0),finite=TRUE);pad<-max(diff(xx)*.08,.01)
      plot(NA,xlim=xx+c(-pad,pad),ylim=c(0,11),yaxt='n',xlab='Delta: symptomatic - asymptomatic',ylab='',main=labels[k],cex.main=.95);abline(v=0,lty=2,col='grey60')
      axis(2,at=c(1:9,10,11),labels=c(sub('carotid_','LOO ',l$omitted_patient),'>=3','>=5'),las=1,cex.axis=.65)
      segments(rr$ci_lo,11,rr$ci_hi,11,lwd=2,col='#287E8E');points(rr$delta,11,pch=16,col='#287E8E',cex=1.1)
      points(a$delta_ge3,10,pch=17,col='#AE4B39',cex=1.1);points(l$delta,1:9,pch=1,col='#555555')
    }
    plot.new();text(0,.9,'Reading guide',adj=0,font=2);text(0,.6,'Filled circle: primary 4 vs 5\nLine: approximate 95% Welch CI\nTriangle: >=3 sensitivity (5 vs 6)\nOpen circles: omit one primary patient\nNo additional sensitivity P values\nConstant medians: CI not estimable\nIntervals are not simultaneous CIs',adj=0,cex=.85)
    mtext('GSE253903 | Patient-level effect and fixed sensitivity checks | v1',outer=TRUE,side=3,line=.2,font=2)
    mtext('Scores reused, candidates unchanged. Patient selection/measurement depth/state composition remain limitations.\nNested sensitivity is not independent validation; a direction check is not proof of clinical relevance.',outer=TRUE,side=1,line=1.8,cex=.72)
  }
  for(k in if(mode=='figures_revision')2 else 1:2){draw<-if(k==1)draw1 else draw2;stem<-file.path(root,'results/figures',paste0(prefix,if(k==1)'_patient_programs_v1'else if(mode=='figures_revision')'_stability_v1a'else'_stability_v1'))
    stopifnot(!file.exists(paste0(stem,'.png')),!file.exists(paste0(stem,'.pdf')))
    png(paste0(stem,'.png'),width=2400,height=1400,res=180);draw();dev.off()
    pdf(paste0(stem,'.pdf'),width=13.33,height=7.78);draw();dev.off()
  }
  cat('Two figures, PNG and PDF, generated from saved tables only.\n')
}
