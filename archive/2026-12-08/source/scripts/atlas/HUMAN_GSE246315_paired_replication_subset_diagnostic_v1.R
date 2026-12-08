suppressPackageStartupMessages(library(edgeR))
cat('QL TEST SOURCE\n');print(glmQLFTest)
cat('SUBSET SOURCE\n');print(getS3method('[','DGEGLM'))
cat('LRT SOURCE\n');print(glmLRT)
set.seed(20261011)
x<-matrix(rnbinom(3000*16,mu=100,size=10),3000,16);rownames(x)<-paste0('g',1:3000)
ds<-data.frame(patient=rep(1:8,each=2),status=rep(c('R','C'),8));ds$patient<-factor(ds$patient);ds$status<-factor(ds$status,levels=c('R','C'))
x[1,ds$status=='C']<-x[1,ds$status=='C']*8;x[2,]<-0;x[3,]<-0;x[3,1]<-1
k<-filterByExpr(DGEList(x),group=ds$status,min.count=10,min.total.count=15,large.n=10,min.prop=.7)
y<-calcNormFactors(DGEList(x[k,]),method='TMM');d<-model.matrix(~patient+status,ds)
f<-glmQLFit(y,d,dispersion=NULL,robust=TRUE,legacy=FALSE,abundance.trend=TRUE,winsor.tail.p=c(.05,.10),top.proportion=limma::chooseLowessSpan(nrow(y)*sqrt(7),small.n=20,min.span=.02))
tt<-glmQLFTest(f,coef='statusC')$table;ii<-head(rownames(tt),20);ss<-glmQLFTest(f[ii,],coef='statusC')$table
cat('DIFFERENCE\n');print(all.equal(ss,tt[ii,],tolerance=1e-12));print(cbind(tt[ii,],ss));cat('FIT FIELDS\n');print(names(f));print(f$df.prior);print(f[ii,]$df.prior)
