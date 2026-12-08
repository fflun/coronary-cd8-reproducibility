args <- commandArgs(trailingOnly=TRUE)
mode<-args[1]; out<-args[2]
options(digits=17)
read.csv<-function(...) utils::read.csv(...,fileEncoding='UTF-8-BOM')
summ<-function(d) {
 stopifnot(length(d)>0,all(is.finite(d)))
 z<-d[d!=0]; rk<-rank(abs(z),ties.method='average');v<-sum(rk[z>0])
 data.frame(n=length(d),n_nonzero=length(z),positive=sum(d>0),zero=sum(d==0),negative=sum(d<0),median_delta=median(d),q25=unname(quantile(d,.25)),q75=unname(quantile(d,.75)),V=v,rank_biserial=if(length(z))sum(sign(z)*rk)/sum(rk) else 0)
}
paired<-function(x,y) {
 stopifnot(length(x)==length(y),all(is.finite(x)),all(is.finite(y)))
 d<-x-y;r<-summ(d)
 r$p<-if(all(d==0))1 else wilcox.test(x,y,paired=TRUE,alternative='two.sided',exact=FALSE,correct=TRUE)$p.value
 r
}
capture.output(sessionInfo(),file=file.path(out,'receipts',paste0('R_',mode,'_sessionInfo.txt')))
if(mode=='preflight') {
 fixtures<-list(c(-3,-2,-1,0,1,2,2,4),rep(0,4),c(1,1,2,3,4),c(-1,-1,-2,-3,-4))
 r<-do.call(rbind,lapply(fixtures,function(d)paired(d,rep(0,length(d)))))
 write.csv(r,file.path(out,'receipts/synthetic_R.csv'),row.names=FALSE)
 stopifnot(inherits(try(paired(c(1,NA),c(0,0)),silent=TRUE),'try-error'))
 stopifnot(capabilities('png'))
 png(file.path(out,'receipts/synthetic_plot.png'),width=500,height=400)
 plot(c(0,1),c(-1,1),xlab='Synthetic',ylab='Synthetic delta');abline(h=0,lty=2);dev.off()
 cat('BASE_R_STATS_AND_GRAPHICS_PREFLIGHT_PASS\n')
} else if(mode %in% c('run','resume_qa','plot_only')) {
 tab<-file.path(out,'tables');rec<-file.path(out,'receipts')
 d<-read.csv(file.path(tab,'donor_memory_comparison.csv'),check.names=FALSE)
 d$eligible5<-toupper(as.character(d$eligible5))=='TRUE';d$eligible3<-toupper(as.character(d$eligible3))=='TRUE'
 p<-d[d$reference==3 & d$eligible5,];stopifnot(nrow(p)==6,length(unique(p$patient))==6)
 if(mode=='run') {
  test<-paired(p$common_score10,p$common_score_ref)
  write.csv(test,file.path(tab,'primary_R_test.csv'),row.names=FALSE)
 } else test<-read.csv(file.path(tab,'primary_R_test.csv'))
 if(mode!='plot_only') {
 # Independent source-side verification. Only authorized columns are parsed.
 path<-'results/CD8_SNN10_EXISTING_CODETECTION_20261021/cell_evidence.csv'
 header<-names(read.csv(path,nrows=0,check.names=FALSE))
 keep<-c('barcode','dataset','working_cluster','sample_id','score_memory_preserving_candidate','nCount_RNA','nFeature_RNA')
 cls<-setNames(rep('NULL',length(header)),header);cls[keep]<-'character'
 x<-read.csv(path,colClasses=cls,check.names=FALSE)
 stopifnot(all(keep %in% names(x)),!anyDuplicated(x$barcode))
 x<-x[x$dataset=='GSE314596' & x$working_cluster %in% paste0('SNN_WORK_',c(10,0,3)),]
 for(k in c('score_memory_preserving_candidate','nCount_RNA','nFeature_RNA'))x[[k]]<-as.numeric(x[[k]])
 cov<-read.csv('results/tables/SNN10_0_3_DEPTH_COVERAGE_20261021/donor_depth_coverage.csv',check.names=FALSE)
 stopifnot('sample' %in% names(cov),'sample' %in% names(d))
 checks<-list()
 ck<-function(n,ok) { checks[[length(checks)+1]]<<-data.frame(check=n,passed=ok);stopifnot(ok) }
 eq<-function(a,b)isTRUE(all.equal(as.numeric(a),as.numeric(b),tolerance=1e-12))
 ck('independent_source_4291',nrow(x)==4291 && !anyDuplicated(x$barcode))
 for(i in seq_len(nrow(cov))) {
  r<-cov[i,]; a<-x[x$sample_id==r$sample & x$working_cluster=='SNN_WORK_10',];b<-x[x$sample_id==r$sample & x$working_cluster==paste0('SNN_WORK_',r$reference),]
  valid<-all(is.finite(unlist(r[c('nCount_RNA_common_low','nCount_RNA_common_high','nFeature_RNA_common_low','nFeature_RNA_common_high')]))) && r$nCount_RNA_common_low<=r$nCount_RNA_common_high && r$nFeature_RNA_common_low<=r$nFeature_RNA_common_high
  mask<-function(v) if(valid) v$nCount_RNA>=r$nCount_RNA_common_low & v$nCount_RNA<=r$nCount_RNA_common_high & v$nFeature_RNA>=r$nFeature_RNA_common_low & v$nFeature_RNA<=r$nFeature_RNA_common_high else rep(FALSE,nrow(v))
  aa<-a[mask(a),];bb<-b[mask(b),]
  ck(paste0('count_',i),nrow(aa)==r$common_n10 && nrow(bb)==r$common_nref)
  outrow<-d[d$sample==r$sample & d$reference==r$reference,];ck(paste0('unique_pair_',i),nrow(outrow)==1)
  if(outrow$eligible3) {
   av<-median(aa$score_memory_preserving_candidate);bv<-median(bb$score_memory_preserving_candidate)
   ck(paste0('median_and_sign_',i),eq(c(av,bv,av-bv),c(outrow$common_score10,outrow$common_score_ref,outrow$common_delta)))
  } else ck(paste0('NA_below3_',i),is.na(outrow$common_delta))
 }
 s<-read.csv(file.path(tab,'summary_three_layers.csv'),check.names=FALSE)
 for(i in seq_len(nrow(s))) {
  r<-s[i,];if(r$layer=='previous_14_donors')next
  a<-d[d$reference==r$reference & d[[paste0('eligible',r$threshold)]],]
  v<-a[[if(r$layer=='common_depth')'common_delta' else 'original_delta']];z<-summ(v)
  ck(paste0('summary_',i),all(vapply(names(z),function(k)eq(z[[k]],r[[k]]),TRUE)))
 }
 loo<-read.csv(file.path(tab,'leave_one_donor_out.csv'))
 for(i in seq_len(nrow(loo))) {
  r<-loo[i,];a<-d[d$reference==r$reference & d$eligible5 & d$sample!=r$removed_sample,];z<-summ(a$common_delta)
  ck(paste0('LOO_',i),all(vapply(names(z),function(k)eq(z[[k]],r[[k]]),TRUE)))
 }
 ck('one_primary_test_only',nrow(test)==1 && nrow(loo)==9)
 write.csv(do.call(rbind,checks),file.path(rec,'R_independent_checks.csv'),row.names=FALSE)
 }
 s<-read.csv(file.path(tab,'summary_three_layers.csv'),check.names=FALSE)
 loo<-read.csv(file.path(tab,'leave_one_donor_out.csv'))
 # Static plots required by the frozen task; no new scores or tests.
 blue<-'#245A81';gold<-'#AD6F26';gray<-'#70777D'
 plot1<-function() {
  par(mfrow=c(1,2),mar=c(4.5,11,3.5,1),oma=c(5,0,4,0),family='sans',cex.lab=.85)
  lim<-range(c(d$original_delta[d$eligible3],d$common_delta[d$eligible3],0),na.rm=TRUE);lim<-lim+c(-.03,.03)
  for(ref in c(3,0)) {
   a<-d[d$reference==ref & d$eligible3,];a<-a[order(a$sample),];y<-rev(seq_len(nrow(a)))
   plot(NA,xlim=lim,ylim=c(.4,nrow(a)+.6),yaxt='n',xlab='Within-donor memory-score difference (10 minus reference)',ylab='',main=paste0('Group 10 minus ',ref,' | >=5: ',sum(a$eligible5),'; >=3: ',nrow(a)),cex.main=1)
   axis(2,at=y,labels=paste0(a$sample,ifelse(a$sample=='sample37',' *',''),ifelse(a$eligible5,'',' (>=3 only)')),las=1,cex.axis=.85);abline(v=0,lty=2,col=gray)
   segments(a$original_delta,y,a$common_delta,y,col='#B5BCC2',lwd=1.5)
   points(a$original_delta,y,pch=1,col=gray,cex=1.1)
   points(a$common_delta,y,pch=ifelse(a$eligible5,16,17),col=blue,cex=1.1)
   j<-which(a$sample=='sample37');points(a$common_delta[j],y[j],pch=1,cex=1.7,lwd=1.6,col=gold)
  }
  mtext('GSE314596 | Fixed memory program: original versus common depth range',outer=TRUE,side=3,line=1,font=2)
  mtext('Open circle: same donor, original full cells; blue circle: common range >=5; triangle: >=3 only. Orange ring: sample37 retained.',outer=TRUE,side=1,line=1,cex=.8)
  mtext('Author-linked donor is the unit; fixed Q10-Q90 overlap on nCount and nFeature. Overlap is not full depth adjustment. Frozen design v1.',outer=TRUE,side=1,line=2.3,cex=.8)
 }
 plot2<-function() {
  par(mfrow=c(1,2),mar=c(4.5,13,3.5,1),oma=c(5,0,4,0),family='sans',cex.lab=.75)
  vals<-c(s$median_delta,loo$median_delta,0);lim<-range(vals,na.rm=TRUE)+c(-.015,.015)
  labels<-c('Previous 14 (cited)','Same >=5 donors: original','Common range >=5','Same >=3 donors: original','Common range >=3','LOO medians (>=5)')
  for(ref in c(3,0)) {
   z<-s[s$reference==ref,];v<-c(z$median_delta[z$layer=='previous_14_donors'],z$median_delta[z$layer=='same_donors_original' & z$threshold==5],z$median_delta[z$layer=='common_depth' & z$threshold==5],z$median_delta[z$layer=='same_donors_original' & z$threshold==3],z$median_delta[z$layer=='common_depth' & z$threshold==3])
   plot(NA,xlim=lim,ylim=c(.5,6.5),yaxt='n',xlab='Median donor difference; LOO shows range, NOT confidence interval',ylab='',main=paste0('Group 10 minus ',ref),cex.main=1)
   axis(2,at=6:1,labels=labels,las=1,cex.axis=.85);abline(v=0,lty=2,col=gray)
   points(v,6:2,pch=c(1,1,16,1,17),col=c(gray,gray,blue,gray,blue),cex=1.2)
   l<-loo[loo$reference==ref,];segments(min(l$median_delta),1,max(l$median_delta),1,col=gray,lwd=2);points(l$median_delta,rep(1,nrow(l)),pch=3,col=gray)
   points(l$median_delta[l$removed_sample=='sample37'],1,pch=1,col=gold,cex=1.7,lwd=1.5)
   text(v,6:2,labels=sprintf('%+.4f',v),pos=3,cex=.75)
   mtext(if(ref==3)sprintf('Only new test: >=5 paired Wilcoxon P=%.4f (nominal)',test$p) else 'Supplementary only; no new P values',side=3,line=.3,cex=.8)
  }
  mtext('GSE314596 | Donor composition, depth-range restriction and prespecified sensitivity',outer=TRUE,side=3,line=1,font=2)
  mtext('Each donor has equal weight. >=5: 6 / 3 donors; >=3: 9 / 4. LOO omits each primary donor once; sample37 omission outlined.',outer=TRUE,side=1,line=1,cex=.8)
  mtext('Prior 14-donor values are cited, not re-tested. No disease comparisons, rescoring or membership changes. Frozen design v1.',outer=TRUE,side=1,line=2.3,cex=.8)
 }
 for(i in 1:2) {
  name<-if(i==1)'01_donor_original_vs_common' else '02_layers_and_sensitivity'
  png(file.path(out,'figures',paste0(name,'.png')),width=2800,height=1200,res=160)
  if(i==1)plot1() else plot2();dev.off()
 }
 cat('ONE_PRIMARY_TEST_AND_INDEPENDENT_QA_COMPLETE\n')
} else stop('Unknown mode')
