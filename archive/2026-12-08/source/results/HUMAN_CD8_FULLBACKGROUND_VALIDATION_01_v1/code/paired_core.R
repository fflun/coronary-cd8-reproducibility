# Unmodified function bodies extracted from results/HUMAN_CD8_PROTEIN_BACKGROUND_01_v1/code/original_edgeR.R
# Source SHA256 ba2eb09b633ebba53a44255cf739e40e85403c71cd29511b7ba01b3f482629f1
fit_base<-function(pb,ds,mask){
 ds$candidate_status<-factor(ds$arm,levels=c('reference','candidate'))
 ds$patient_unit<-factor(ds$patient_unit,levels=unique(ds$patient_unit))
 design<-model.matrix(~patient_unit+candidate_status,ds)
 stopifnot(qr(design)$rank==ncol(design),nrow(design)-ncol(design)>=5)
 estim<-mask&rowSums(pb)>0
 y<-calcNormFactors(DGEList(pb[estim,,drop=FALSE]),method='TMM')
 tp<-chooseLowessSpan(nrow(y)*sqrt(nrow(design)-ncol(design)),small.n=20,min.span=.02)
 list(ds=ds,design=design,estim=estim,y=y,tp=tp)
}
qlfit<-function(z)glmQLFit(z$y,design=z$design,dispersion=NULL,robust=TRUE,legacy=FALSE,abundance.trend=TRUE,winsor.tail.p=c(.05,.10),top.proportion=z$tp)
