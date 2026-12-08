# Same authorized run: recover small saved graph, never reopen upstream RDS.
suppressPackageStartupMessages({library(Seurat);library(Matrix);library(jsonlite);library(digest)})
future::plan('sequential');options(mc.cores=1)
utc<-function()format(Sys.time(),'%Y-%m-%dT%H:%M:%SZ',tz='UTC')
jnew<-function(x,p){stopifnot(!file.exists(p));write_json(x,p,auto_unbox=TRUE,pretty=TRUE,na='null',null='null',digits=17)}
cnew<-function(x,p){stopifnot(!file.exists(p));write.csv(x,p,row.names=FALSE,na='NA')}
eqpart<-function(a,b){if(length(a)!=length(b)||anyNA(a)||anyNA(b))return(FALSE);z<-table(a,b);all(rowSums(z>0)==1)&&all(colSums(z>0)==1)}
fhash<-function(p)digest(file=p,algo='sha256')
source_path<-'/home/data/t130627/coronary_Tcell/atlas/objects/atlas_CD8_only_provisional_v1.rds'
expected_hash<-'52cf5371482f82c5d12d9af7dd782252395f3ef00e100611893b40808a134634'
stopifnot(fhash(source_path)==expected_hash)
stopifnot(file.exists('../toy/toy_PASS.json'))
g<-readRDS('../science/saved_NN_graph.rds');orig<-read.csv('../science/original_partition.csv',stringsAsFactors=FALSE);keys<-orig$barcode
part<-read.csv('../partition.csv',stringsAsFactors=FALSE);stopifnot(identical(part$barcode,keys),identical(rownames(g),keys),identical(colnames(g),keys),eqpart(orig$old_cluster,part$cd8_partition_reviewed_v1))
cmd<-read_json('../science/object_commands.json',simplifyVector=TRUE)
ncmd<-cmd[['FindNeighbors.RNA.cd8_harmony']];stopifnot(!is.null(ncmd))
p<-ncmd$params;wanted<-list(reduction='cd8_harmony',dims=1:30,k.param=20,nn.method='annoy',annoy.metric='euclidean',n.trees=50,nn.eps=0,l2.norm=FALSE,return.neighbor=FALSE,graph.name='cd8_snn')
checks<-lapply(names(wanted),function(n){ok<-isTRUE(all.equal(p[[n]],wanted[[n]],check.attributes=FALSE));list(parameter=n,expected=wanted[[n]],observed=p[[n]],pass=ok)})
cp<-cmd[['FindClusters']]$params
for(n in names(list(algorithm=1,random.seed=20260827,modularity.fxn=1,n.start=10,n.iter=10,group.singletons=TRUE,graph.name='cd8_snn'))) {
 v<-list(algorithm=1,random.seed=20260827,modularity.fxn=1,n.start=10,n.iter=10,group.singletons=TRUE,graph.name='cd8_snn')[[n]]
 checks[[length(checks)+1]]<-list(parameter=paste0('FindClusters.',n),expected=v,observed=cp[[n]],pass=isTRUE(all.equal(cp[[n]],v,check.attributes=FALSE)))
}
jnew(checks,'command_checks.json');stopifnot(all(vapply(checks,function(z)z$pass,logical(1))))
stopifnot(cp$resolution==1,cp$cluster.name=='cd8_cluster_res_1_0') # last historic grid iteration, not the selected .6 vector
stopifnot(all(g@x==1),all(rowSums(g)==20))
ss<-summary(as(g,'dgCMatrix'));idx<-do.call(rbind,split(ss$j,factor(ss$i,levels=seq_along(keys))));storage.mode(idx)<-'integer'
back<-sparseMatrix(i=rep(seq_along(keys),each=20),j=as.vector(t(idx)),x=1,dims=dim(g),dimnames=dimnames(g));stopifnot(nnzero(back-g)==0)
saveRDS(idx,'recovered_neighbor_sets.rds')
lock<-list(time=utc(),method_category=3,analysis='NEWLY_PREREGISTERED_SENSITIVITY',R='4.5.3',Seurat='5.5.1',component_pre='../science/components_pre.json',NN_file_sha256=fhash('../science/saved_NN_graph.rds'),NN_serialized_sha256=digest(g,algo='sha256'),neighbor_sets_sha256=digest(idx,algo='sha256'),
 parameters=list(
  historical_explicit=list(reduction='cd8_harmony',dims=1:30,k=20,resolution=.6,algorithm=1,random.seed=20260827,evidence='scripts/atlas/07_cd8_only_atlas.R:264,285,298; object_commands.json'),
  historical_version_defaults=list(modularity.fxn=1,n.start=10,n.iter=10,group.singletons=TRUE,nn.method='annoy',annoy.metric='euclidean',n.trees=50,nn.eps=0,l2.norm=FALSE,distance.matrix=FALSE,return.neighbor=FALSE,evidence='../toy/functions/FindNeighbors.default.R; FindClusters.default.R; exact CD8 command checks'),
  new_sensitivity=list(prune=1/15,implementation='Seurat:::ComputeSNN',graph_name='shadow_snn_v1',evidence='taskbook section3; toy exact recovery equivalence')),Leiden='NOT_USED',neighbor_search='NOT_RUN',last_saved_clustering_command='res1.0 from final historical grid iteration, expected; selected vector .6 exact checked')
jnew(lock,'parameter_lock.json')
cluster<-function(x){set.seed(20260827);z<-FindClusters(x,algorithm=1L,resolution=.6,random.seed=20260827,modularity.fxn=1,n.start=10,n.iter=10,group.singletons=TRUE,verbose=TRUE);setNames(as.character(z[,1]),rownames(z))}
cat('M0_INPUT_PASS',utc(),'\n');baseline<-cluster(g);stopifnot(identical(names(baseline),keys));old<-as.character(orig$old_cluster);pass<-eqpart(old,baseline)
cnew(data.frame(barcode=keys,old_cluster=old,baseline_cluster=baseline),'baseline_cell_comparison.csv')
jnew(list(n=length(keys),zero_loss_gain=TRUE,partition_equivalent=pass,old_groups=length(unique(old)),baseline_groups=length(unique(baseline)),crosswalk=as.data.frame(table(old,baseline))),'baseline_equivalence.json')
if(pass){
 cat('M1_BASELINE_PASS',utc(),'\n');snn<-as(Seurat:::ComputeSNN(idx,prune=1/15),'dgCMatrix');dimnames(snn)<-list(keys,keys);snn<-as.Graph(snn);DefaultAssay(snn)<-'RNA'
 shadow<-cluster(snn);stopifnot(identical(names(shadow),keys));saveRDS(snn,'shadow_snn_v1.rds')
 cnew(data.frame(barcode=keys,old_cluster=old,baseline_cluster=baseline,shadow_cluster=shadow,dataset=part$dataset,sample_batch=part$sample_batch),'cell_correspondence.csv')
 inv<-function(x,n)data.frame(graph=n,n=nrow(x),stored_edges=length(x@x),nonzero=nnzero(x),weight_min=min(x@x),weight_max=max(x@x),n_unique_weights=length(unique(x@x)),diag_min=min(diag(x)),diag_max=max(diag(x)),rows_min=min(rowSums(x!=0)),rows_max=max(rowSums(x!=0)),asymmetric_nonzeros=nnzero(x-t(x)),symmetric=isSymmetric(x))
 cnew(rbind(inv(g,'saved_cd8_snn_actual_NN'),inv(snn,'shadow_snn_v1')),'graph_inventory.csv')
}
post<-fhash(source_path);jnew(list(path=source_path,bytes=file.info(source_path)$size,sha256=post,unchanged=post==expected_hash,NN_checkpoint_unchanged=fhash('../science/saved_NN_graph.rds')==lock$NN_file_sha256,object_read_in_recovery=FALSE,original_RDS_reads_total=1,component_post='Not rehashed in memory after initial process exit; original whole RDS hash unchanged'),'source_post.json');stopifnot(post==expected_hash)
jnew(list(time=utc(),status=if(pass)'M0_M1_M2_COMPLETE_M3_LOCAL_PENDING' else 'RETURN / INPUT_OR_BASELINE_CONFLICT',baseline_pass=pass,shadow_groups=if(pass)length(unique(shadow)) else NULL,M2=if(pass)'COMPLETE' else 'NOT_EXECUTED',M3='NOT_EXECUTED',original_RDS_reads_total=1),'science_status.json')
if(!pass)quit(save='no',status=42L)
