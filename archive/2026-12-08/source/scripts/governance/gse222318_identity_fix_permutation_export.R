# Pure export correction: keep official saved STARTRAC models/realizations intact.
args<-commandArgs(TRUE);root<-args[1];setwd(root);.libPaths(c(file.path(root,"private_R_library"),.libPaths()))
library(jsonlite);library(plyr);library(data.table);library(doParallel);library(futile.logger)
v1<-file.path(dirname(root),"HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1")
sys.source(file.path(v1,"sources/STARTRAC/R/functions.R"),envir=.GlobalEnv)
sys.source(file.path(v1,"sources/STARTRAC/R/startrac.R"),envir=.GlobalEnv)
source(file.path(v1,"code/gse222318_startrac_interface.R"))
stopifnot(fromJSON("receipts/TCR_COMPLETE.json")$status=="PASS")
stopifnot(!file.exists("receipts/PERMUTATION_EXPORT_CORRECTION.json"))
# Minimal synthetic dimension check: one pair and three pairs, 200 iterations.
to_matrix<-function(values,npairs,nperm)t(matrix(values,nrow=npairs,ncol=nperm))
for(k in c(1L,3L)){
 toy<-vapply(seq_len(200),function(i)seq_len(k)+i,integer(k))
 mm<-to_matrix(toy,k,200);stopifnot(identical(dim(mm),c(200L,k)),all(mm[,1]==seq_len(200)+1))
}
old<-read.csv("tables/SHARING_VS_CLONE_SIZE_NULL.csv",stringsAsFactors=FALSE)
rows<-list();nulls<-list();diagnostics<-list();object_checks<-list()
for(n in unique(old$set)){
 f<-paste0("objects/STARTRAC_",n,".rds");before<-unname(tools::md5sum(f));st<-readRDS(f)
 perm<-st@objects[[1]]@cell.perm.data;stopifnot(length(perm)==200)
 input<-read.csv(paste0("tables/STARTRAC_INPUT_",n,".csv"),stringsAsFactors=FALSE)
 pairs<-combn(sort(unique(input$majorCluster)),2,simplify=FALSE)
 getshare<-function(dat)vapply(pairs,function(ab)length(intersect(unique(dat$clone.id[dat$majorCluster==ab[1]]),unique(dat$clone.id[dat$majorCluster==ab[2]]))),integer(1))
 values<-vapply(perm,function(ob){
  dd<-ob@cell.data
  stopifnot(identical(sort(table(dd$clone.id)),sort(table(input$clone.id))),identical(table(dd$majorCluster),table(input$majorCluster)))
  getshare(dd)
 },integer(length(pairs)))
 ns<-to_matrix(values,length(pairs),length(perm));stopifnot(nrow(ns)==200,ncol(ns)==length(pairs))
 observed<-getshare(input)
 signatures<-vapply(perm,function(ob)digest::digest(ob@cell.data$clone.id,algo="sha256"),character(1))
 stopifnot(length(unique(signatures))==200)
 for(j in seq_along(pairs)){
  ab<-pairs[[j]];ca<-unique(input$clone.id[input$majorCluster==ab[1]]);cb<-unique(input$clone.id[input$majorCluster==ab[2]])
  previous<-old[old$set==n & old$stateA==ab[1] & old$stateB==ab[2],]
  stopifnot(nrow(previous)==1,previous$shared==observed[j])
  if(length(pairs)>1)stopifnot(isTRUE(all.equal(previous$null_mean,mean(ns[,j]),tolerance=1e-12)))
  rows[[paste(n,j)]]<-data.frame(set=n,stateA=ab[1],stateB=ab[2],shared=observed[j],jaccard=observed[j]/length(union(ca,cb)),
   null_mean=mean(ns[,j]),null_q025=quantile(ns[,j],.025),null_q975=quantile(ns[,j],.975),
   observed_to_null=observed[j]/mean(ns[,j]),interpretation="conditional mixing reference; not donor-level inference")
  nulls[[paste(n,j)]]<-data.frame(set=n,stateA=ab[1],stateB=ab[2],iteration=seq_len(200),shared=ns[,j])
 }
 diagnostics[[n]]<-data.frame(set=n,permutations=200,unique_permuted_clone_assignments=length(unique(signatures)),
  pairs=length(pairs),matrix_rows=nrow(ns),matrix_columns=ncol(ns),clone_sizes_preserved=TRUE,state_sizes_preserved=TRUE)
 stopifnot(before==unname(tools::md5sum(f)))
 object_checks[[n]]<-list(file=f,md5_before=before,md5_after=unname(tools::md5sum(f)),unchanged=TRUE)
}
history<-"export_correction_01/original_tables";dir.create(history,recursive=TRUE,showWarnings=FALSE)
for(n in c("SHARING_VS_CLONE_SIZE_NULL.csv","SHARING_PERMUTATIONS.csv")){
 src<-file.path("tables",n);dst<-file.path(history,n);stopifnot(!file.exists(dst),file.copy(src,dst),tools::md5sum(src)==tools::md5sum(dst))
}
write.csv(do.call(rbind,rows),"tables/SHARING_VS_CLONE_SIZE_NULL.csv",row.names=FALSE)
write.csv(do.call(rbind,nulls),"tables/SHARING_PERMUTATIONS.csv",row.names=FALSE)
write.csv(do.call(rbind,diagnostics),"tables/PERMUTATION_EXPORT_DIAGNOSTICS.csv",row.names=FALSE)
write_json(list(status="PASS",reason="t(vapply(...)) collapsed single-pair case to 1x200; explicit matrix dimensions restore 200x1",
 changed_sets=c("strict_all","broad_all"),unchanged_sets=c("original_v1","strict_in_v1"),
 scientific_models_rerun=FALSE,official_algorithm_changed=FALSE,synthetic_one_and_three_pair_test="PASS",
 saved_objects=object_checks,original_tables_preserved=history,time_UTC=format(Sys.time(),tz="UTC",usetz=TRUE)),
 "receipts/PERMUTATION_EXPORT_CORRECTION.json",auto_unbox=TRUE,pretty=TRUE)
