# Same official release2.14.0, listed Bioconductor Posit mirror; no shared update.
options(warn=1,timeout=180)
run<-'/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1/results/MA_S1_v1/run01'
lib<-file.path(run,'report/task_library');.libPaths(c(lib,.libPaths()))
tar<-file.path(run,'report/UCell_2.14.0.tar.gz')
url<-'https://bioconductor.posit.co/packages/3.22/bioc/src/contrib/UCell_2.14.0.tar.gz'
if(file.exists(tar))stop('Existing tar: preserve and inspect before retry')
download.file(url,tar,mode='wb')
cat('source',url,'bytes',file.info(tar)$size,'SHA256',digest::digest(file=tar,algo='sha256'),'\n')
install.packages(tar,repos=NULL,type='source',lib=lib)
stopifnot(requireNamespace('UCell',quietly=TRUE),as.character(packageVersion('UCell'))=='2.14.0')
cat('UCELL',as.character(packageVersion('UCell')),'PATH',find.package('UCell'),'\n')
print(formals(UCell::ScoreSignatures_UCell));print(UCell::ScoreSignatures_UCell)
sessionInfo()
