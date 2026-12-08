options(warn=1)
run<-'/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1/results/MA_S1_v1/run01'
.libPaths(c(file.path(run,'report/task_library'),.libPaths()))
suppressPackageStartupMessages({library(UCell);library(Matrix)})
set.seed(20260907)
m<-matrix(0,2000,4,dimnames=list(paste0('g',1:2000),paste0('fixture',1:4)))
m[1:4,1]<-c(10,8,6,4);m[5:8,2]<-c(10,8,6,4);m[1:4,3]<-c(10,8,6,4);m[1:4,4]<-c(10,8,6,4)
z<-ScoreSignatures_UCell(Matrix(m,sparse=TRUE),features=list(fixture_axis=paste0('g',1:4)),maxRank=1500,ties.method='average',ncores=1,name='_UCell',missing_genes='skip')
stopifnot(identical(rownames(z),colnames(m)),identical(colnames(z),'fixture_axis_UCell'),z[1,1]>z[2,1],z[1,1]==z[3,1])
x<-c(0,1,1,1);q<-quantile(x,.75,type=7);high<-x>0&x>=q&c(0,2,2,2)>=2
stopifnot(sum(high)==3) # ties intentionally allowed, never enforce exactly25percent
stopifnot(ceiling(.6*6)==4,ceiling(.6*7)==5)
parse('/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1/scripts/atlas/ma_s1_v1_run01.R')
cat('FIXTURE PASS official UCell naming/order/direction/ties, Q75type7 ties, coverage arithmetic, R syntax; project expression NOT READ\n')
