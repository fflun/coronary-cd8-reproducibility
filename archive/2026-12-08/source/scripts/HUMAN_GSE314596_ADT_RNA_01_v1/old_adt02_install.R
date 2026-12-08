root <- 'C:/Users/CYZ20/Documents/\u5355\u7ec6\u80de\u6d4b\u5e8f'
run <- 'C:/Users/CYZ20/Documents/Codex/2026-10-15/task-2/ADT_CAI_02_runtime'
for(d in c('R-library','logs','sources'))dir.create(file.path(run,d),recursive=TRUE,showWarnings=FALSE)
.libPaths(c(file.path(run,'R-library'),file.path(root,'results/HUMAN_GSE253902_RNA_ADT_COMPETING_PHENOTYPE_01_v1/run01/R-library'),'C:/Users/CYZ20/AppData/Local/R/win-library/4.6',.libPaths()))
options(timeout=60,repos=c(CRAN='https://cloud.r-project.org'))
options(warn=1)
sink(file.path(run,'logs/dependency_install.log'),split=TRUE)
install.packages(c('mixtools','foreach','AdaptGauss'),lib=.libPaths()[1],type='binary',destdir=file.path(run,'sources'))
for(p in c('mixtools','foreach','AdaptGauss','mclust','ggplot2','Matrix','jsonlite','Seurat','data.table'))cat(p,if(requireNamespace(p,quietly=TRUE))as.character(packageVersion(p))else 'MISSING','\n')
sink()
