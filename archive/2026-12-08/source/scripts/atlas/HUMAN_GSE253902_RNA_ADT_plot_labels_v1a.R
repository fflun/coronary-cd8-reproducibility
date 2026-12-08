# Display-only repair of existing figures 03/04; reads exported tables only.
# No RDS, model, normalization, scoring, effects, or thresholds are changed.
task <- 'HUMAN-GSE253902-RNA-ADT-COMPETING-PHENOTYPE-01'
run <- 'results/HUMAN_GSE253902_RNA_ADT_COMPETING_PHENOTYPE_01_v1/run01/resume01'
archive <- file.path(run, 'primary_only_continuation01', 'visual_before')
stopifnot(!dir.exists(archive)); dir.create(archive)
figdir <- 'results/figures'
for (n in c('03_RNA_protein_relationships','04_patient_competition_sensitivity')) {
  p <- file.path(figdir,paste0(task,'_',n,'_v1a.png'))
  stopifnot(file.exists(p),file.copy(p,file.path(archive,basename(p)),overwrite=FALSE))
}
prefix <- paste0('results/tables/',task,'_')
cells <- read.csv(gzfile(paste0(prefix,'cell_RNA_ADT_evidence_v1a.csv.gz')),check.names=FALSE)
rel <- read.csv(paste0(prefix,'continuous_relationships_v1a.csv'),check.names=FALSE)
eff <- read.csv(paste0(prefix,'patient_comparison_effects_v1a.csv'),check.names=FALSE)
patients <- paste0('carotid_',c(5,7,8,10,11,12))
patientlabels <- sub('carotid_','P',patients)
cols <- c('#277DA8','#D79B36','#A5ACB0')
openfig <- function(n,w,h) {
  png(file.path(figdir,paste0(task,'_',n,'_v1a.png')),width=w*180,height=h*180,res=180)
  par(family='sans',col='#20252A',col.axis='#20252A',col.lab='#20252A')
}
openfig('03_RNA_protein_relationships',10,15)
par(mfrow=c(6,2),mar=c(4.5,4,2.6,1),oma=c(3,0,0,0))
for(p in patients)for(pair in list(c('M_memory_maintenance','SLAMF6'),c('X_checkpoint_context','PD-1'))) {
  d <- cells[cells$patient==p & cells$L_clear_working,]
  x <- d[[pair[1]]]; y <- d[[paste0('ADT_CLR_',pair[2])]]
  lab <- if(pair[1]=='M_memory_maintenance') 'Memory RNA rank' else 'Checkpoint RNA rank'
  plot(x,y,pch=16,cex=.45,col=adjustcolor('#277DA8',alpha.f=.4),xlim=c(0,1),
       xlab=lab,ylab=paste(pair[2],'CLR'),main=paste(sub('carotid_','P',p),' | n=',nrow(d)))
}
mtext('Fixed patient P_AB RNA ranks; L_clear working domain. No target gate, cell-level P-value or Tpex label.',side=1,outer=TRUE,line=1,cex=.8)
dev.off()
openfig('04_patient_competition_sensitivity',12,8)
par(mfrow=c(2,3),mar=c(4.5,4.5,3,1),oma=c(3,0,0,0))
for(pair in list(c('X_checkpoint_context','PD-1'),c('M_memory_maintenance','SLAMF6'),c('A_recent_activation','PD-1'))) {
  r <- rel[rel$domain=='L_clear_working' & rel$scale=='CLR' & rel$axis==pair[1] & rel$marker==pair[2],]
  plot(1:6,rep(NA_real_,6),xlim=c(.7,6.3),ylim=c(-1,1),xaxt='n',xlab='',ylab='Within-patient correlation',main=paste(sub('_.*','',pair[1]),'vs',pair[2]))
  axis(1,at=1:6,labels=patientlabels);abline(h=0,col='#AAAAAA')
  meth <- c('Spearman_descriptive','partial_rank_descriptive')
  for(j in 1:2) {
    ss <- r[r$method==meth[j],]
    points(match(ss$patient,patients)+(j-1.5)*.12,ss$effect,pch=c(16,1)[j],col=cols[j])
  }
  ii <- which(meth %in% r$method)
  legend('topleft',legend=c('Spearman','Fixed partial-rank')[ii],pch=c(16,1)[ii],col=cols[ii],bty='n',cex=.65)
}
for(ct in unique(eff$contrast)) {
  e <- eff[eff$domain=='L_clear_working' & eff$scale=='CLR' & eff$contrast==ct & eff$marker=='PD-1',]
  yr <- range(c(0,e$effect),finite=TRUE);if(diff(yr)==0)yr<-c(-1,1)
  plot(1:6,rep(NA_real_,6),xlim=c(.7,6.3),ylim=yr,xaxt='n',xlab='',ylab='PD-1 CLR median difference',main=gsub('_anchor','',ct))
  axis(1,1:6,patientlabels);abline(h=0,col='#AAAAAA')
  for(j in 1:2) {
    ss <- e[e$sensitivity==c('original','technical_overlap')[j],]
    points(match(ss$patient,patients)+(j-1.5)*.12,ss$effect,pch=ifelse(ss$status=='PATIENT_DIRECTION_ELIGIBLE',16,1),col=cols[j])
  }
  legend('topleft',legend=c('Original','Depth/isotype overlap'),pch=16,col=cols[1:2],bty='n',cex=.65)
}
mtext('Six patients are the reporting units. Open lower-panel symbols: either arm < 5; missing comparisons remain NA.',outer=TRUE,side=1,line=1,cex=.8)
dev.off()
