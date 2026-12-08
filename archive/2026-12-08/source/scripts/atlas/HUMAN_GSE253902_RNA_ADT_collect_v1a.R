# Descriptive aggregation and four fixed static figure groups. No inference tests.
source('scripts/atlas/HUMAN_GSE253902_RNA_ADT_execute_v1a.R')
prefix<-paste0('results/tables/',task,'_')
rd<-function(name,gz=FALSE)do.call(rbind,lapply(seq_along(patients),function(i)read.csv(if(gz)gzfile(file.path(pd(i),name)) else file.path(pd(i),name),check.names=FALSE)))
put<-function(d,n)tab(d,paste0(prefix,n,'_v1a.csv'))
den<-rd('denominators.csv');put(den,'patient_lineage_denominators')
cells<-rd('cell_RNA_ADT_evidence.csv.gz',TRUE)
gztable(cells,paste0(prefix,'cell_RNA_ADT_evidence_v1a.csv.gz'))
lineage<-rd('cell_lineage_overlay.csv.gz',TRUE);gztable(lineage,paste0(prefix,'cell_lineage_overlay_v1a.csv.gz'))
flags<-c('alpha_beta_supported','gd_boundary','innate_boundary','cross_lineage_boundary','innate_T_unresolved')
flagpattern<-apply(lineage[lineage$P_AB,flags],1,function(z)paste(as.integer(z),collapse=''))
fc<-as.data.frame(table(patient=lineage$patient[lineage$P_AB],flag_pattern=flagpattern));fc<-fc[fc$Freq>0,];fc$pattern_order<-paste(flags,collapse=';');put(fc,'lineage_flag_overlap')
for(n in c('feature_route','program_coverage','program_gene_coverage','fixed_P_AB_quantiles','background_diagnostics','patient_reference_coverage','patient_comparison_effects','technical_overlap_balance','continuous_relationships'))put(rd(paste0(n,'.csv')),n)
rel<-rd('continuous_relationships.csv');eff<-rd('patient_comparison_effects.csv')
summarize <- function(data,keycols,eligible,family){
  keys<-apply(data[,keycols,drop=FALSE],1,paste,collapse='|');groups<-split(seq_len(nrow(data)),keys);out<-list();loos<-list();k<-0;l<-0
  for(idx in groups){
    z<-data[idx,,drop=FALSE];zz<-z[eligible[idx]&is.finite(z$effect),,drop=FALSE];stopifnot(!anyDuplicated(zz$patient))
    m<-if(nrow(zz))median(zz$effect) else NA_real_;sg<-sign(m);dirs<-sign(zz$effect);same<-if(is.finite(m)&&sg!=0)mean(dirs==sg) else 0;reverse<-FALSE
    for(p in patients){
      left<-zz[zz$patient!=p,,drop=FALSE];ml<-if(nrow(left))median(left$effect) else NA_real_
      rev<-is.finite(m)&&is.finite(ml)&&sg!=0&&sign(ml)==-sg
      reverse<-reverse||rev;l<-l+1;loos[[l]]<-cbind(family=family,z[1,keycols,drop=FALSE],omitted_patient=p,patient_contributed=p %in% zz$patient,n_remaining=nrow(left),median_effect=ml,direction_reversal=rev)
    }
    k<-k+1;out[[k]]<-cbind(family=family,z[1,keycols,drop=FALSE],n_evaluable_patients=nrow(zz),n_positive=sum(dirs>0),n_negative=sum(dirs<0),n_zero=sum(dirs==0),median_effect=m,same_direction_fraction=same,LOO_any_reversal=reverse,multi_patient_direction_support=nrow(zz)>=3&&same>=2/3&&!reverse&&is.finite(m)&&sg!=0)
  }
  list(summary=do.call(rbind,out),LOO=do.call(rbind,loos))
}
rs<-summarize(rel,c('domain','scale','axis','marker','method'),rel$status=='EVALUABLE','continuous_relationship')
es<-summarize(eff,c('domain','contrast','sensitivity','scale','marker'),eff$status=='PATIENT_DIRECTION_ELIGIBLE','anchor_contrast')
put(rs$summary,'continuous_patient_summary');put(rs$LOO,'continuous_patient_LOO');put(es$summary,'contrast_patient_summary');put(es$LOO,'contrast_patient_LOO')
pairscale<-function(data,cols){
  a<-data[data$scale=='CLR',c(cols,'effect','status')];b<-data[data$scale=='model',c(cols,'effect','status')]
  z<-merge(a,b,by=cols,suffixes=c('_CLR','_model'),all=TRUE)
  z$direction_relation<-ifelse(!is.finite(z$effect_CLR)|!is.finite(z$effect_model),'NOT_EVALUABLE',ifelse(sign(z$effect_CLR)==sign(z$effect_model),'SAME_DIRECTION','TECHNICAL_SENSITIVITY_DEPENDENT'))
  z
}
put(pairscale(rel,c('patient','domain','axis','marker','method')),'relationship_scale_sensitivity')
put(pairscale(eff,c('patient','domain','contrast','sensitivity','marker')),'contrast_scale_sensitivity')
checkrows<-list(
  data.frame(check='all_cells_key_unique',pass=!anyDuplicated(lineage$cell_key)&&nrow(lineage)==26226),
  data.frame(check='CD8_proxy_closure',pass=sum(lineage$P_AB)==1732&&sum(lineage$P_B)==2115),
  data.frame(check='working_domains_are_nested_not_new_candidates',pass=all(!lineage$L_clear_working|lineage$P_AB)&&all(!lineage$P_B_clear|lineage$P_B)),
  data.frame(check='legacy_boundary_reconciled',pass=sum(lineage$P_AB&lineage$gd_legacy)==32&&sum(lineage$P_AB&lineage$innate_boundary)==67),
  data.frame(check='6_patient_126_protein_diagnostics',pass=nrow(rd('background_diagnostics.csv'))==6*21*3),
  data.frame(check='all_prespecified_contrasts_retained_including_NA',pass=nrow(eff)==6*3*3*2*2*21),
  data.frame(check='continuous_relationships_and_partial_complete',pass=nrow(rel)==6*3*2*13),
  data.frame(check='no_new_target_column',pass=!any(grepl('Tpex_positive|new_target|candidate_call',names(cells)))),
  data.frame(check='all_six_LOO_for_every_comparison',pass=nrow(es$LOO)==6*nrow(es$summary)&&nrow(rs$LOO)==6*nrow(rs$summary)))
qc<-do.call(rbind,checkrows);stopifnot(all(qc$pass));put(qc,'computation_QC')

# User-selected static scientific figure deliverables, fixed groups; no new statistics.
figdir<-'results/figures';dir.create(figdir,showWarnings=FALSE)
patientlabels<-sub('carotid_','P',patients)
cols<-c('#277DA8','#D79B36','#A5ACB0')
openfig<-function(n,w=11,h=8){png(file.path(figdir,paste0(task,'_',n,'_v1a.png')),width=w*180,height=h*180,res=180);par(family='sans',col='#20252A',col.axis='#20252A',col.lab='#20252A')}
openfig('01_lineage_coverage',11,7)
par(mfrow=c(1,2),mar=c(5,5,4,1),oma=c(2,0,0,0))
mat<-t(as.matrix(den[match(patients,den$patient),c('P_AB','L_clear','P_B_clear')]))
barplot(mat,beside=TRUE,names.arg=patientlabels,col=cols,ylab='Cells (overlapping domains)',main='Frozen proxies and descriptive domains',ylim=c(0,max(mat)*1.3),las=1)
legend('topright',legend=c('P_AB','L_clear','P_B_clear'),fill=cols,bty='n',cex=.85)
fl<-colSums(lineage[lineage$P_AB,c('gd_boundary','innate_boundary','cross_lineage_boundary','innate_T_unresolved')])
barplot(fl,names.arg=c('gamma-delta','Innate','Mixed RNA','Innate-T'),col='#A5ACB0',ylab='Flagged P_AB cells',main='Boundary flags (may overlap)',ylim=c(0,max(fl)*1.18));text(seq(.7,by=1.2,length.out=4),fl,labels=fl,pos=3)
mtext('GSE253902 | 6 study-reported patients | exploratory lineage overlays; not certified pure CD8 | v1a',outer=TRUE,side=1,cex=.8);dev.off()
openfig('02_protein_background',12,10)
par(mfrow=c(3,3),mar=c(3.5,4,3,1),oma=c(3,0,0,0))
for(sc in c('raw','CLR','model'))for(m in c('PD-1','TIM-3','SLAMF6')){
  dat<-cells[cells$P_AB,];y<-dat[[paste0('ADT_',sc,'_',m)]];if(sc=='raw')y<-log1p(y)
  byp<-lapply(patients,function(p)y[dat$patient==p&is.finite(y)])
  if(!any(lengths(byp))){plot.new();title(paste(m,sc));text(.5,.5,'NA: background model unavailable')} else {
    boxplot(byp,names=patientlabels,col='#D9E6EC',outline=FALSE,main=paste(m,sc),ylab=if(sc=='raw')'log1p observed counts' else sc)
    mtext(paste0('n=',lengths(byp)),side=1,at=1:6,line=2,cex=.68)
  }
}
mtext('Same marker within patient; raw > 0 or model > 0 is not positivity. Zero TIM-3 is not certified negative.',outer=TRUE,side=1,line=1,cex=.8);dev.off()
openfig('03_RNA_protein_relationships',10,15)
par(mfrow=c(6,2),mar=c(3,4,2.6,1),oma=c(3,0,0,0))
for(p in patients)for(pair in list(c('M_memory_maintenance','SLAMF6'),c('X_checkpoint_context','PD-1'))){
  d<-cells[cells$patient==p&cells$L_clear_working,];x<-d[[pair[1]]];y<-d[[paste0('ADT_CLR_',pair[2])]]
  plot(x,y,pch=16,cex=.45,col=adjustcolor('#277DA8',alpha.f=.4),xlim=c(0,1),xlab=sub('_.*','',pair[1]),ylab=paste(pair[2],'CLR'),main=paste(sub('carotid_','P',p),' | n=',nrow(d)))
}
mtext('Fixed patient P_AB RNA ranks; L_clear working domain. No target gate, cell-level P-value or Tpex label.',side=1,outer=TRUE,line=1,cex=.8);dev.off()
openfig('04_patient_competition_sensitivity',12,8)
par(mfrow=c(2,3),mar=c(4.5,4.5,3,1),oma=c(3,0,0,0))
for(pair in list(c('X_checkpoint_context','PD-1'),c('M_memory_maintenance','SLAMF6'),c('A_recent_activation','PD-1'))){
  r<-rel[rel$domain=='L_clear_working'&rel$scale=='CLR'&rel$axis==pair[1]&rel$marker==pair[2],]
  plot(1:6,rep(NA_real_,6),xlim=c(.7,6.3),ylim=c(-1,1),xaxt='n',xlab='',ylab='Within-patient correlation',main=paste(sub('_.*','',pair[1]),'vs',pair[2]));axis(1,at=1:6,labels=patientlabels);abline(h=0,col='#AAAAAA')
  for(j in 1:2){ss<-r[r$method==c('Spearman_descriptive','partial_rank_descriptive')[j],];points(match(ss$patient,patients)+(j-1.5)*.12,ss$effect,pch=c(16,1)[j],col=cols[j])}
  legend('topleft',legend=c('Spearman','Fixed partial-rank'),pch=c(16,1),col=cols[1:2],bty='n',cex=.65)
}
for(ct in unique(eff$contrast)){
  e<-eff[eff$domain=='L_clear_working'&eff$scale=='CLR'&eff$contrast==ct&eff$marker=='PD-1',]
  yr<-range(c(0,e$effect),finite=TRUE);if(diff(yr)==0)yr<-c(-1,1)
  plot(1:6,rep(NA_real_,6),xlim=c(.7,6.3),ylim=yr,xaxt='n',xlab='',ylab='PD-1 CLR median difference',main=gsub('_anchor','',ct));axis(1,1:6,patientlabels);abline(h=0,col='#AAAAAA')
  for(j in 1:2){ss<-e[e$sensitivity==c('original','technical_overlap')[j],];points(match(ss$patient,patients)+(j-1.5)*.12,ss$effect,pch=ifelse(ss$status=='PATIENT_DIRECTION_ELIGIBLE',16,1),col=cols[j])}
  legend('topleft',legend=c('Original','Depth/isotype overlap'),pch=16,col=cols[1:2],bty='n',cex=.65)
}
mtext('Six patients are the reporting units. Open lower-panel symbols: either arm < 5; missing comparisons remain NA.',outer=TRUE,side=1,line=1,cex=.8);dev.off()
writej(list(status='AGGREGATION_COMPLETE',cells_P_B=nrow(cells),lineage_all=nrow(lineage),figures=4,no_p_values=TRUE),file.path(run,'aggregation_receipt.json'))
