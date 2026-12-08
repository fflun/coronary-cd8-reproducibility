Sys.setlocale('LC_CTYPE','English_United States.utf8');w<-normalizePath(commandArgs(TRUE)[1])
dat<-read.csv(file.path(w,'tables/ALL82_PROGRAM_RESULTS.csv'),check.names=FALSE)
draw_ifn<-function(){
 par(mfrow=c(1,2),mar=c(5,7,4,1),oma=c(2,0,0,0),family='sans')
 for(c in c('GSE246315','GSE314596')){
  d<-dat[dat$cohort==c & dat$pathway=='HALLMARK_INTERFERON_GAMMA_RESPONSE',]
  plot(NA,xlim=c(-2.3,0),ylim=c(.5,2.5),xlab='Normalized enrichment score (NES)',ylab='',yaxt='n',main=paste0(c,' | ',if(c=='GSE246315')'8 paired patients' else '16 paired patients'))
  abline(v=0,col='gray75',lty=2);axis(2,at=c(2,1),labels=c('Restricted 853','Full background'),las=1,cex.axis=.85)
  segments(d$old_restricted853_NES,2,d$NES,1,col='gray70',lwd=2)
  points(c(d$old_restricted853_NES,d$NES),c(2,1),pch=19,col=c('gray55','#167D9A'),cex=1.5)
  text(-.04,c(2,1),labels=c(sprintf('NES %.3f\ncoverage %s/200\nall41 q %.4f',d$old_restricted853_NES,d$old_restricted853_size,d$old_restricted853_padj_all),sprintf('NES %.3f\ncoverage %s/200\nall41 q %.4f',d$NES,d$size,d$q_BH_all41)),adj=c(1,.5),cex=.82)
  mtext(paste0('A+B vs C+U; ranking ',d$old_restricted853_input_genes,' -> ',d$input_genes,' genes'),side=3,line=.3,cex=.8)
 }
 mtext('Frozen RNA backgrounds | fgsea 1.36.2, 10,000 permutations | BH within each background/cohort family | 2026-10-19',outer=TRUE,side=1,cex=.72,line=.6)
}
draw_all<-function(){
 par(mfrow=c(1,2),mar=c(4,16,4,1),oma=c(2,0,0,0),family='sans')
 for(c in c('GSE246315','GSE314596')){
  d<-dat[dat$cohort==c,];y<-rev(seq_len(nrow(d)));labels<-gsub('HALLMARK_','HM: ',d$pathway);labels<-gsub('_',' ',labels)
  labels<-gsub('REACTOME ANTIGEN PROCESSING CROSS PRESENTATION','Reactome antigen cross-presentation',labels,fixed=TRUE)
  labels<-gsub('REACTOME RUNX3 REGULATES BCL2L11 BIM TRANSCRIPTION','Reactome RUNX3-BCL2L11 transcription',labels,fixed=TRUE)
  labels<-gsub('REACTOME RESPIRATORY ELECTRON TRANSPORT','Reactome respiratory electron transport',labels,fixed=TRUE)
  plot(NA,xlim=c(-3,3),ylim=c(0,42),xlab='NES',ylab='',yaxt='n',main=paste(c,if(c=='GSE246315')'P8' else 'P16'))
  abline(v=0,col='gray80');abline(h=y,col='gray94');axis(2,at=y,labels=labels,las=1,tick=FALSE,cex.axis=.62)
  segments(d$old_restricted853_NES,y,d$NES,y,col='gray70')
  points(d$old_restricted853_NES,y,pch=1,col='gray45',cex=.8)
  points(d$NES,y,pch=ifelse(d$q_BH_all41<.05,19,1),col='#167D9A',cex=.9)
  text(rep(2.8,sum(!d$eligible)),y[!d$eligible],labels='NA',cex=.55,col='gray50')
  legend('topright',inset=c(0,-.07),xpd=NA,legend=c('old853','full q<.05','full q>=.05'),pch=c(1,19,1),col=c('gray45','#167D9A','#167D9A'),bty='n',cex=.62,horiz=TRUE)
 }
 mtext('Source: full41_with_old_comparison.csv | patient-paired edgeR 4.8.2; fgsea 1.36.2 | all41 eligible-family BH; NA retained',outer=TRUE,side=1,cex=.7,line=.6)
}
for(type in c('png','pdf','svg'))for(n in c('IFNG_background_comparison','all41_background_comparison')){
 f<-file.path(w,'figures',paste0(n,'.',type));wide<-if(n=='IFNG_background_comparison')12 else 18;high<-if(n=='IFNG_background_comparison')5 else 12
 if(type=='png')png(f,width=wide*150,height=high*150,res=150) else if(type=='pdf')pdf(f,width=wide,height=high) else svg(f,width=wide,height=high)
 if(n=='IFNG_background_comparison')draw_ifn() else draw_all()
 dev.off()
}
cat('FIGURES_COMPLETE\n')
