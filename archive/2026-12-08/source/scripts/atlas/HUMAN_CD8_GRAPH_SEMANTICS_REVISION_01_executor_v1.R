# Frozen graph semantics sensitivity. No upstream recalculation or object mutation.
args <- commandArgs(trailingOnly=TRUE); phase <- args[1]
suppressPackageStartupMessages({library(Seurat);library(Matrix);library(jsonlite);library(digest)})
future::plan('sequential');options(mc.cores=1)
utc <- function() format(Sys.time(),'%Y-%m-%dT%H:%M:%SZ',tz='UTC')
jnew <- function(x,p) {stopifnot(!file.exists(p));write_json(x,p,auto_unbox=TRUE,pretty=TRUE,null='null',na='null',digits=17)}
csvnew <- function(x,p) {stopifnot(!file.exists(p));write.csv(x,p,row.names=FALSE,na='NA')}
sha <- function(x) digest(x,algo='sha256')
eqpart <- function(a,b) {if(length(a)!=length(b)||anyNA(a)||anyNA(b)) return(FALSE);z<-table(a,b);all(rowSums(z>0)==1L)&&all(colSums(z>0)==1L)}
nnindex <- function(g,k=20L) {
 stopifnot(all(g@x==1),all(Matrix::rowSums(g)!=0),all(Matrix::rowSums(g)==k))
 ss<-summary(as(g,'dgCMatrix'));sp<-split(ss$j,factor(ss$i,levels=seq_len(nrow(g))))
 stopifnot(all(lengths(sp)==k),all(vapply(sp,function(x)length(unique(x))==k,logical(1))))
 idx<-do.call(rbind,sp);storage.mode(idx)<-'integer'
 back<-sparseMatrix(i=rep(seq_len(nrow(g)),each=k),j=as.vector(t(idx)),x=1,dims=dim(g),dimnames=dimnames(g))
 stopifnot(nnzero(back-g)==0);idx
}
if(phase=='toy') {
 vers<-c(Seurat='5.5.1',SeuratObject='5.4.0',Matrix='1.7.4',RcppAnnoy='0.0.23',igraph='2.3.3')
 stopifnot(as.character(getRversion())=='4.5.3')
 for(p in names(vers))stopifnot(as.character(packageVersion(p))==vers[[p]])
 actual<-lapply(c(names(vers),'jsonlite','digest','future'),function(p)list(package=p,version=as.character(packageVersion(p)),path=find.package(p)))
 dir.create('functions',showWarnings=FALSE)
 for(n in c('FindNeighbors.default','FindNeighbors.Seurat','FindClusters.default','FindClusters.Seurat','ComputeSNN','RunModularityClustering')) {
   fn<-getFromNamespace(n,'Seurat');writeLines(capture.output(print(fn)),file.path('functions',paste0(n,'.R')))
 }
 set.seed(20260827);m<-matrix(rpois(10*60,4),10,60,dimnames=list(paste0('g',1:10),paste0('c',1:60)))
 ob<-CreateSeuratObject(m);em<-matrix(rnorm(60*5),60,5,dimnames=list(colnames(ob),paste0('toy_',1:5)))
 ob[['toy']]<-CreateDimReducObject(em,key='toy_',assay='RNA')
 single<-FindNeighbors(ob,reduction='toy',dims=1:5,k.param=20,graph.name='named_snn',verbose=FALSE)
 both<-FindNeighbors(ob,reduction='toy',dims=1:5,k.param=20,graph.name=c('toy_nn','toy_snn'),verbose=FALSE)
 a<-single[['named_snn']];b<-both[['toy_nn']];true<-both[['toy_snn']]
 idx<-nnindex(a);recovered<-Seurat:::ComputeSNN(idx,prune=1/15)
 tests<-list(single_name_is_NN=nnzero(a-b)==0,single_name_not_SNN=nnzero(a-true)>0,recovered_SNN_equals_official=max(abs(recovered-true))<1e-14,
  label_permutation_accepted=eqpart(c(0,0,1,2),c('b','b','a','c')),split_rejected=!eqpart(c(0,0,1,2),c('b','a','a','c')),NA_rejected=!eqpart(c(0,NA),c(1,2)),duplicate_keys_rejected=anyDuplicated(c('a','a'))>0)
 jnew(list(toy=TRUE),'toy_exclusive.json');tests$overwrite_rejected<-inherits(try(jnew(list(toy=FALSE),'toy_exclusive.json'),silent=TRUE),'try-error')
 cl<-FindClusters(a,algorithm=1,resolution=.6,random.seed=20260827,modularity.fxn=1,n.start=10,n.iter=10,group.singletons=TRUE,verbose=FALSE)
 tests$official_clustering_callable<-nrow(cl)==60&&!anyNA(cl[,1])
 jnew(list(time=utc(),pid=Sys.getpid(),R=R.version.string,packages=actual,tests=tests,all_passed=all(unlist(tests)),RDS_reads=0),'environment_receipt.json')
 stopifnot(all(unlist(tests)));writeLines(capture.output(sessionInfo()),'sessionInfo.txt');jnew(list(status='M0_ENV_TOY_PASS',time=utc()),'toy_PASS.json')
 cat('M0_ENV_TOY_PASS\n')
} else if(phase=='science') {
 stopifnot(file.exists('../toy/toy_PASS.json'))
 source_path<-'/home/data/t130627/coronary_Tcell/atlas/objects/atlas_CD8_only_provisional_v1.rds'
 fhash<-function(p)digest(file=p,algo='sha256')
 expected_hash<-'52cf5371482f82c5d12d9af7dd782252395f3ef00e100611893b40808a134634'
 pre<-list(path=source_path,bytes=file.info(source_path)$size,sha256=fhash(source_path),md5=unname(tools::md5sum(source_path)))
 jnew(pre,'source_pre.json');stopifnot(pre$bytes==212601105,pre$sha256==expected_hash,pre$md5=='43e1d7f3fd37b75de44a2062cea99570')
 cat('READ_RDS_ONCE',utc(),'\n');ob<-readRDS(source_path)
 jnew(list(time=utc(),pid=Sys.getpid(),source_RDS_reads=1),'read_receipt.json')
 expected<-read.csv('../partition.csv',stringsAsFactors=FALSE,check.names=FALSE)
 keys<-colnames(ob);stopifnot(length(keys)==16323,!anyNA(keys),!anyDuplicated(keys),identical(keys,expected$barcode))
 stopifnot(identical(as.character(ob$cd8_cluster_res_0_6),as.character(expected$cd8_partition_reviewed_v1)))
 stopifnot(identical(as.character(ob$dataset),expected$dataset),identical(as.character(ob$sample_batch),expected$sample_batch))
 component<-function(o) {
  ans<-list(barcodes=sha(colnames(o)),metadata=sha(o@meta.data),Idents=sha(Idents(o)),commands=sha(o@commands),graphs=sha(o@graphs),neighbors=sha(o@neighbors))
  for(n in names(o@reductions))ans[[paste0('reduction_',n)]]<-sha(o@reductions[[n]])
  for(n in c('counts','data','scale.data')) {m<-GetAssayData(o,assay='RNA',layer=n);ans[[paste0('RNA_',n)]]<-list(dim=dim(m),sha256=sha(m),rownames_sha256=sha(rownames(m)),colnames_sha256=sha(colnames(m)))}
  ans
 }
 components<-component(ob);jnew(components,'components_pre.json')
 commands<-lapply(ob@commands,function(z)list(name=z@name,call=z@call.string,params=z@params))
 jnew(commands,'object_commands.json');writeLines(capture.output(str(ob@commands)),'object_commands.txt')
 # Independent recovery checkpoint contains graph/metadata/reductions only, not a Seurat copy.
 g<-ob@graphs[['cd8_snn']];stopifnot(!is.null(g),identical(rownames(g),keys),identical(colnames(g),keys))
 saveRDS(g,'saved_NN_graph.rds');write.csv(data.frame(barcode=keys,old_cluster=ob$cd8_cluster_res_0_6), 'original_partition.csv',row.names=FALSE)
 inv<-function(x,n) data.frame(graph=n,n=nrow(x),stored_edges=length(x@x),nonzero=nnzero(x),weight_min=min(x@x),weight_max=max(x@x),n_unique_weights=length(unique(x@x)),diag_min=min(diag(x)),diag_max=max(diag(x)),rows_min=min(Matrix::rowSums(x!=0)),rows_max=max(Matrix::rowSums(x!=0)),asymmetric_nonzeros=nnzero(x-t(x)),symmetric=isSymmetric(x))
 csvnew(inv(g,'saved_cd8_snn_actual_NN'),'graph_inventory_pre.csv')
 # Check represented defaults in command slots; historical cluster command may be last grid point (1.0).
 ncmd<-commands[grepl('FindNeighbors',names(commands))];stopifnot(length(ncmd)==1)
 params<-ncmd[[1]]$params
 wanted<-list(reduction='cd8_harmony',dims=1:30,k.param=20,nn.method='annoy',annoy.metric='euclidean',n.trees=50,nn.eps=0,l2.norm=FALSE,distance.matrix=FALSE,return.neighbor=FALSE)
 checks<-lapply(names(wanted),function(n)list(parameter=n,expected=wanted[[n]],observed=params[[n]],present=n %in% names(params),matches=if(n %in% names(params))isTRUE(all.equal(params[[n]],wanted[[n]],check.attributes=FALSE)) else NA))
 jnew(checks,'command_checks.json')
 stopifnot(all(vapply(checks,function(z)!z$present||isTRUE(z$matches),logical(1))))
 idx<-nnindex(g);saveRDS(idx,'recovered_neighbor_sets.rds')
 lock<-list(method_category=3,analysis='NEW_SENSITIVITY_NOT_HISTORICAL_CONFIRMATORY',graph_sha256=sha(g),neighbor_sets_sha256=sha(idx),components=components,
  historical_explicit=list(reduction='cd8_harmony',dims=1:30,k=20,algorithm=1,resolution=.6,random.seed=20260827,evidence='scripts/atlas/07_cd8_only_atlas.R:264,298; logs/CD8-ATLAS-01.log'),
  version_defaults=list(modularity.fxn=1,n.start=10,n.iter=10,group.singletons=TRUE,neighbor_defaults=wanted,evidence='../toy/functions/FindNeighbors.default.R; FindClusters.default.R; object_commands.json',Seurat='5.5.1'),
  newly_fixed=list(prune=1/15,method='Seurat:::ComputeSNN',evidence='taskbook section3; toy saved-NN reconstruction equivalence'),Leiden='NOT_USED',neighbor_search='NOT_RUN',RNG_history='FindNeighbors independent historical seed NOT_VERIFIED; no re-search')
 jnew(lock,'parameter_lock.json');cat('M0_INPUT_PASS',utc(),'\n')
 cluster_one<-function(graph) {set.seed(20260827);z<-FindClusters(graph,algorithm=1L,resolution=.6,random.seed=20260827,modularity.fxn=1,n.start=10,n.iter=10,group.singletons=TRUE,verbose=TRUE);setNames(as.character(z[,1]),rownames(z))}
 baseline<-cluster_one(g);stopifnot(identical(names(baseline),keys))
 old<-as.character(ob$cd8_cluster_res_0_6);pass<-eqpart(old,baseline)
 csvnew(data.frame(barcode=keys,old_cluster=old,baseline_cluster=baseline),'baseline_cell_comparison.csv')
 jnew(list(time=utc(),n=length(keys),zero_loss_gain=TRUE,partition_equivalent=pass,old_groups=length(unique(old)),baseline_groups=length(unique(baseline)),table=as.data.frame(table(old,baseline))),'baseline_equivalence.json')
 if(!pass) {
   jnew(component(ob),'components_post.json');jnew(list(sha256=fhash(source_path),unchanged=fhash(source_path)==expected_hash),'source_post.json')
   jnew(list(status='RETURN / INPUT_OR_BASELINE_CONFLICT',reason='NN baseline partition not equivalent',M2='NOT_EXECUTED',M3='NOT_EXECUTED'),'science_status.json');quit(save='no',status=42L)
 }
 cat('M1_BASELINE_PASS',utc(),'\n')
 snn<-as(Seurat:::ComputeSNN(idx,prune=1/15),'dgCMatrix');dimnames(snn)<-list(keys,keys);snn<-as.Graph(snn);DefaultAssay(snn)<-'RNA'
 shadow<-cluster_one(snn);stopifnot(identical(names(shadow),keys))
 saveRDS(snn,'shadow_snn_v1.rds');csvnew(rbind(inv(g,'saved_cd8_snn_actual_NN'),inv(snn,'shadow_snn_v1')),'graph_inventory.csv')
 csvnew(data.frame(barcode=keys,old_cluster=old,baseline_cluster=baseline,shadow_cluster=shadow,dataset=ob$dataset,sample_batch=ob$sample_batch),'cell_correspondence.csv')
 um<-Embeddings(ob,'cd8_umap');csvnew(data.frame(barcode=rownames(um),um),'original_umap.csv')
 # Only the already frozen 93-gene panel; existing expression descriptive export.
 genes<-readLines('../genes.txt');stopifnot(length(genes)==93,!anyDuplicated(genes))
 summaries<-list();q<-0L
 grouping<-list(old=old,shadow=shadow,source_shadow=paste(ob$dataset,shadow,sep='||'))
 for(layer in c('counts','data')) {
   m<-GetAssayData(ob,assay='RNA',layer=layer)
   for(grain in names(grouping))for(gr in unique(grouping[[grain]])) {
     ii<-which(grouping[[grain]]==gr)
     for(gene in genes) {
       v<-if(gene %in% rownames(m))as.numeric(m[gene,ii]) else rep(NA_real_,length(ii));ok<-v[is.finite(v)];q<-q+1L
       summaries[[q]]<-data.frame(grain=grain,group=gr,field=gene,layer=layer,n=length(v),n_evaluable=length(ok),n_NA=sum(is.na(v)),median=if(length(ok))median(ok) else NA_real_,q25=if(length(ok))unname(quantile(ok,.25)) else NA_real_,q75=if(length(ok))unname(quantile(ok,.75)) else NA_real_,mean=if(length(ok))mean(ok) else NA_real_,n_detected=if(length(ok))sum(ok>0) else NA_integer_)
     }
   }
 }
 csvnew(do.call(rbind,summaries),'existing_marker_summary.csv')
 post<-component(ob);jnew(post,'components_post.json');stopifnot(identical(components,post))
 posthash<-fhash(source_path);jnew(list(path=source_path,bytes=file.info(source_path)$size,sha256=posthash,unchanged=posthash==expected_hash),'source_post.json');stopifnot(posthash==expected_hash)
 jnew(list(time=utc(),status='M0_M1_M2_COMPLETE_M3_LOCAL_PENDING',RDS_reads=1,baseline_pass=pass,shadow_groups=length(unique(shadow)),object_components_unchanged=TRUE,source_unchanged=TRUE),'science_status.json')
 cat('SCIENCE_COMPLETE',utc(),'\n')
} else stop('Unknown phase')
