args<-commandArgs(TRUE);root<-args[1];setwd(root);.libPaths(c(file.path(root,"private_R_library"),.libPaths()))
library(jsonlite);library(plyr);library(data.table);library(doParallel);library(futile.logger)
v1<-file.path(dirname(root),"HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1")
r<-fromJSON("receipts/RNA_IDENTITY_COMPLETE.json");stopifnot(r$status=="PASS",unname(tools::md5sum("tables/RNA_IDENTITY_STATE_FROZEN.csv"))==r$RNA_table_md5)
z<-read.csv("tables/RNA_IDENTITY_STATE_FROZEN.csv",stringsAsFactors=FALSE)
stopifnot(digest::digest(file=file.path(v1,"tables/TCR_ALL_RNA_BRIDGE.csv"),algo="sha256")=="a29a1d9bad72b158e1908c3740d4f706eaafaef461e2f38611c6e023aedd4fdf")
b<-read.csv(file.path(v1,"tables/TCR_ALL_RNA_BRIDGE.csv"),stringsAsFactors=FALSE);b<-b[match(z$cell,b$author_cell_key),];stopifnot(identical(z$cell,b$author_cell_key))
z$paired<-tolower(as.character(b$paired_candidate))=="true";z$clone_id<-b$paired_clone_id;z$trb_clone_id<-b$trb_clone_id;z$filtered_vdj<-tolower(as.character(b$filtered_vdj))=="true";z$double_alpha<-tolower(as.character(b$double_alpha))=="true";z$multi_beta<-tolower(as.character(b$multi_beta))=="true"
write.csv(z,"tables/IDENTITY_STATE_TCR_JOIN.csv",row.names=FALSE)
sys.source(file.path(v1,"sources/STARTRAC/R/functions.R"),envir=.GlobalEnv);sys.source(file.path(v1,"sources/STARTRAC/R/startrac.R"),envir=.GlobalEnv);source(file.path(v1,"code/gse222318_startrac_interface.R"))
sets<-list(original_v1=z$in_original_1331,strict_in_v1=z$strict_CD8 & z$in_original_1331,strict_all=z$strict_CD8,broad_all=z$broad_CD8)
if(sum(z$stemlike_operational_candidate)>=30 && sum(z$stemlike_operational_candidate & z$paired)>=20)sets$strict_candidate_states<-z$strict_CD8
z$candidate_state<-ifelse(z$stemlike_operational_candidate,"Operational_candidate","Other_strict_CD8")
summary<-list();coverage<-list();sharing<-list();sampling<-list();nullshare<-list();permdiagnostics<-list()
for(n in names(sets)){
 a<-z[sets[[n]],];key<-if(n%in%c("original_v1","strict_in_v1"))"old_state" else if(n=="strict_candidate_states")"candidate_state" else "reference_state";a$state<-a[[key]]
 p<-a[a$paired,];sizes<-table(p$clone_id);p$clone_size<-as.integer(sizes[p$clone_id]);clones<-do.call(rbind,lapply(names(sizes),function(id){cc<-p[p$clone_id==id,];data.frame(set=n,clone_id=id,n_cells=nrow(cc),n_states=length(unique(cc$state)),states=paste(sort(unique(cc$state)),collapse=";"),candidate_cells=sum(cc$stemlike_operational_candidate))}))
 if(is.null(clones))clones<-data.frame(set=character(),clone_id=character(),n_cells=integer(),n_states=integer(),states=character(),candidate_cells=integer())
 write.csv(clones,paste0("tables/CLONES_",n,".csv"),row.names=FALSE)
 summary[[n]]<-data.frame(set=n,RNA_cells=nrow(a),paired_cells=nrow(p),coverage=if(nrow(a))nrow(p)/nrow(a)else NA,clones=nrow(clones),expanded_clones=sum(sizes>=2),expanded_cells=sum(p$clone_size>=2),cross_state_clones=sum(clones$n_states>=2),largest_clone=if(length(sizes))max(sizes)else 0,candidate_RNA=sum(a$stemlike_operational_candidate),candidate_paired=sum(p$stemlike_operational_candidate))
 cov<-do.call(rbind,lapply(sort(unique(a$state)),function(s){aa<-a[a$state==s,];pp<-p[p$state==s,];data.frame(set=n,state=s,RNA_cells=nrow(aa),paired_cells=nrow(pp),filtered_cells=sum(aa$filtered_vdj),expanded_cells=sum(pp$clone_size>=2),clones=length(unique(pp$clone_id)),eligible=nrow(aa)>=30 & nrow(pp)>=20)}));coverage[[n]]<-cov
 states<-cov$state[cov$eligible];pp<-p[p$state%in%states,];if(length(states)<2){next}
 pairs<-combn(states,2,simplify=FALSE)
 getshare<-function(dat){vapply(pairs,function(ab)length(intersect(unique(dat$clone_id[dat$state==ab[1]]),unique(dat$clone_id[dat$state==ab[2]]))),integer(1))}
 obs<-getshare(pp)
 stinput<-data.frame(Cell_Name=pp$cell,clone.id=pp$clone_id,patient="AZ-AT3",majorCluster=pp$state,loc="Intima-medium")
 write.csv(stinput,paste0("tables/STARTRAC_INPUT_",n,".csv"),row.names=FALSE)
 set.seed(222320);st<-Startrac.run(stinput,proj="AZ-AT3",cores=1,n.perm=200,verbose=1)
 saveRDS(st,paste0("objects/STARTRAC_",n,".rds"))
 write.csv(st@cluster.data,paste0("tables/STARTRAC_CLUSTER_",n,".csv"),row.names=FALSE)
 write.csv(st@cluster.sig.data,paste0("tables/STARTRAC_OFFICIAL_NULL_",n,".csv"),row.names=FALSE)
 write.csv(st@pIndex.tran,paste0("tables/STARTRAC_PAIRWISE_",n,".csv"),row.names=FALSE)
 write.csv(st@pIndex.sig.tran,paste0("tables/STARTRAC_PAIRWISE_OFFICIAL_NULL_",n,".csv"),row.names=FALSE)
 perm<-st@objects[[1]]@cell.perm.data;stopifnot(length(perm)==200)
 ns<-t(vapply(perm,function(ob){dd<-ob@cell.data;stopifnot(identical(sort(table(dd$clone.id)),sort(table(stinput$clone.id))),identical(table(dd$majorCluster),table(stinput$majorCluster)));getshare(data.frame(clone_id=dd$clone.id,state=dd$majorCluster))},integer(length(pairs))))
 for(j in seq_along(pairs)){
 ab<-pairs[[j]];ca<-unique(pp$clone_id[pp$state==ab[1]]);cb<-unique(pp$clone_id[pp$state==ab[2]])
 sharing[[paste(n,j)]]<-data.frame(set=n,stateA=ab[1],stateB=ab[2],shared=obs[j],jaccard=obs[j]/length(union(ca,cb)),null_mean=mean(ns[,j]),null_q025=quantile(ns[,j],.025),null_q975=quantile(ns[,j],.975),observed_to_null=obs[j]/mean(ns[,j]),interpretation="conditional mixing reference; not donor-level inference")
 nullshare[[paste(n,j)]]<-data.frame(set=n,stateA=ab[1],stateB=ab[2],iteration=seq_len(200),shared=ns[,j])
 }
 # Balanced observation sensitivity only; no label or clone redefinition.
 permdiagnostics[[n]]<-data.frame(set=n,permutations=200,clone_sizes_preserved=TRUE,state_sizes_preserved=TRUE)
 set.seed(222320);minn<-min(table(pp$state));for(i in 1:100){ss<-do.call(rbind,lapply(states,function(s){dd<-pp[pp$state==s,];dd[sample(nrow(dd),minn),]}));vv<-getshare(ss);for(j in seq_along(pairs))sampling[[paste(n,i,j)]]<-data.frame(set=n,iteration=i,n_per_state=minn,stateA=pairs[[j]][1],stateB=pairs[[j]][2],shared=vv[j])}
}
write.csv(do.call(rbind,summary),"tables/SET_SUMMARY.csv",row.names=FALSE);write.csv(do.call(rbind,coverage),"tables/STATE_COVERAGE.csv",row.names=FALSE);write.csv(do.call(rbind,sharing),"tables/SHARING_VS_CLONE_SIZE_NULL.csv",row.names=FALSE);write.csv(do.call(rbind,sampling),"tables/BALANCED_SAMPLING.csv",row.names=FALSE);write.csv(do.call(rbind,nullshare),"tables/SHARING_PERMUTATIONS.csv",row.names=FALSE);write.csv(do.call(rbind,permdiagnostics),"tables/PERMUTATION_INVARIANTS.csv",row.names=FALSE)
cand<-sum(z$stemlike_operational_candidate);cp<-sum(z$stemlike_operational_candidate & z$paired)
write_json(list(status="PASS",candidate_RNA=cand,candidate_paired=cp,candidate_group_inference=if(cand>=30 & cp>=20)"ELIGIBLE_DESCRIPTIVE_ONLY"else"STOP_INSUFFICIENT_CANDIDATES",one_donor=TRUE,no_direction=TRUE,RNA_table_unchanged=unname(tools::md5sum("tables/RNA_IDENTITY_STATE_FROZEN.csv"))==r$RNA_table_md5,time=as.character(Sys.time())),"receipts/TCR_COMPLETE.json",pretty=TRUE,auto_unbox=TRUE)
