.libPaths(c('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_LUO_TARGET_FUNCTION_COMPARISON_01_v1/run01/task_library','/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1/private_R_library',.libPaths()))
suppressPackageStartupMessages({library(clusterProfiler);library(data.table);library(jsonlite);library(digest)})
cat('R_VERSION',as.character(getRversion()),'\n')
for(p in c('clusterProfiler','DOSE','qvalue','data.table','jsonlite','digest'))cat(p,as.character(packageVersion(p)),find.package(p),'\n')
for(n in c('download_KEGG','download.KEGG.Path','prepare_KEGG','append_kegg_category','get_KEGG_Env')){cat('\nFUNCTION',n,'\n');print(get(n,asNamespace('clusterProfiler')))}
cat('\nDOSE_INTERNAL\n');print(get('enricher_internal',asNamespace('DOSE')))
