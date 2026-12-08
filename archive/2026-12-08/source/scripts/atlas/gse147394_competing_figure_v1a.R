# Plot existing final tables only. This script never normalizes or scores data.
args<-commandArgs(TRUE);root<-args[1];run<-args[2]
td<-file.path(run,'tables'); rd<-function(n)read.csv(file.path(td,paste0(n,'.csv')),check.names=FALSE)
S<-rd('query_axis_summary');I<-rd('individual_direction');R<-rd('reference_axis_coherence');C<-rd('common3_axis_competition')
axes<-c('TPEX_minus_TCM','TPEX_minus_TSCM','TSCM_minus_TCM','TEM_minus_TCM','TPEX_minus_TEM')
labs<-c('TPEX - TCM (5 donors)','TPEX - TSCM (5)','TSCM - TCM (5)','TEM - TCM (3)','TPEX - TEM (3)')
dest<-file.path(root,'results/figures/HUMAN-GSE253903-GSE147394-NONDEFINITION-COMPETING-COMPARISON-01_summary_v1a')
render<-function(){
 par(mfrow=c(2,2),mar=c(4.8,9.7,3.3,1),oma=c(3,0,2,0),family='sans',cex=.86)
 drawblank<-function(title){plot(NA,xlim=c(-1,1),ylim=c(.5,5.7),xlab='Spearman correlation (no P-value test)',ylab='',yaxt='n',main=title,las=1);axis(2,at=5:1,labels=labs,las=1,cex.axis=.86);abline(v=0,col='grey65',lty=2)}
 drawblank('A  Frozen query vs reference contrasts')
 cols<-c('#0072B2','#D55E00');qs<-c('U','CplusU')
 for(j in 1:2)for(k in 1:2){z<-S[S$query==qs[j]&S$gene_set==c('FULL','NO_RPL_RPS_MT')[k],];z<-z[match(axes,z$axis),];points(z$rho,5:1+(j-1.5)*.18+(k-1.5)*.07,col=cols[j],pch=c(16,1)[k],cex=1.05)}
 legend('topright',c('A+B vs U','A+B vs C+U','838 genes','746: remove RPL/RPS/MT'),col=c(cols,'black','black'),pch=c(16,16,16,1),bty='n',cex=.7)
 drawblank('B  Reference-only donor coherence')
 for(i in 1:5){z<-R[R$axis==axes[i]&R$gene_set=='FULL',];points(z$rho,rep(6-i,nrow(z))+seq(-.12,.12,length.out=nrow(z)),pch=16,col='#009E73')}
 mtext('Each donor vs mean of the other donors',3,line=.25,cex=.72)
 drawblank('C  Six query patients (A+B vs U)')
 pats<-unique(I$unit[I$unit_type=='QUERY_PATIENT_VS_REFERENCE_MEAN']);pc<-c('#999999','#0072B2','#E69F00','#009E73','#CC79A7','#D55E00')
 for(i in 1:5){z<-I[I$query=='U'&I$gene_set=='FULL'&I$axis==axes[i]&I$unit_type=='QUERY_PATIENT_VS_REFERENCE_MEAN',];z<-z[match(pats,z$unit),];points(z$rho,rep(6-i,6)+seq(-.15,.15,length.out=6),pch=16,col=pc)}
 legend('topright',sub('GSE253903::','',pats),col=pc,pch=16,bty='n',cex=.65)
 par(mar=c(4.8,5,3.3,1));z<-C[C$query=='U'&C$unit_type=='FROZEN_FITTED_QUERY',]
 vals<-rbind(z$rho_TPEX3,z$rho_TEM3,z$rho_TPEX_minus_TEM)
 bp<-barplot(vals,beside=TRUE,names.arg=c('838 genes','746 genes'),col=c('#0072B2','#E69F00','#009E73'),ylim=c(-.5,.28),ylab='Spearman correlation',main='D  Same 3 reference donors: HD2/3/5');abline(h=0,col='grey50')
 text(bp,vals,labels=sprintf('%.3f',vals),pos=ifelse(vals>=0,3,1),cex=.75)
 legend('top',c('TPEX - TCM','TEM - TCM','TPEX - TEM'),fill=c('#0072B2','#E69F00','#009E73'),bty='n',cex=.75,horiz=TRUE)
 mtext('GSE253903 frozen C1 contrasts / GSE147394 experimentally sorted bulk CD8 reference',outer=TRUE,side=3,line=.35,cex=1)
 mtext('v1 + v1a | 6 query patients; 5 reference donors (TEM: 3) | Descriptive contrasts, not cell mapping or Tpex identity',outer=TRUE,side=1,line=.6,cex=.76)
}
png(paste0(dest,'.png'),width=3600,height=2500,res=240);render();dev.off()
pdf(paste0(dest,'.pdf'),width=15,height=10.42,useDingbats=FALSE);render();dev.off()
cat(dest,'\n')
