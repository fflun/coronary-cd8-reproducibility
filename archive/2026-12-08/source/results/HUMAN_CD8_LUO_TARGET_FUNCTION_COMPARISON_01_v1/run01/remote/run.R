args<-commandArgs(TRUE);phase<-args[1];out<-normalizePath(args[2]);setwd(out)
options(warn=1,timeout=90);Sys.setenv(OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,MKL_NUM_THREADS=1)
.libPaths(c(file.path(out,'task_library'),'/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1/private_R_library',.libPaths()))
suppressPackageStartupMessages({library(Seurat);library(Matrix);library(data.table);library(jsonlite);library(digest);library(clusterProfiler);library(org.Hs.eg.db);library(GO.db)})
data.table::setDTthreads(1);set.seed(20261021)
check<-function(x,label){if(!isTRUE(x))stop(paste('CHECK_FAIL',label));cat('PASS',label,'\n')}
writecsv<-function(x,p)fwrite(x,p,na='NA')
fm<-function(a,c1,c2)FindMarkers(object=a,cells.1=c1,cells.2=c2,slot='data',fc.slot='data',test.use='wilcox',pseudocount.use=1,base=2,only.pos=FALSE,min.pct=0.1,min.diff.pct=-Inf,logfc.threshold=0,max.cells.per.ident=Inf,min.cells.feature=3,min.cells.group=3,densify=FALSE,latent.vars=NULL,random.seed=20261021,verbose=FALSE)
if(phase=='preflight'){
 check(file.exists('environment_receipt.json'),'environment_receipt')
 check(fromJSON('environment_receipt.json')$status=='ENVIRONMENT_LOAD_PASS','environment_load_pass')
 m<-matrix(rep(c(1,2,3,4),40),nrow=20,ncol=8,dimnames=list(paste0('g',1:20),paste0('c',1:8)))
 m[1,1:4]<-c(10,12,14,16);m[1,5:8]<-c(1,2,1,2);m[2,]<-rev(m[1,]);m[3,]<-1;m[4,]<-0
 a<-CreateAssayObject(counts=Matrix(m,sparse=TRUE));a<-SetAssayData(a,layer='data',new.data=log1p(a@counts))
 z<-fm(a,colnames(m)[1:4],colnames(m)[5:8])
 check(z['g1','avg_log2FC']>0 && z['g2','avg_log2FC']<0,'synthetic_direction')
 check(abs(z['g1','p_val']-wilcox.test(log1p(m[1,1:4]),log1p(m[1,5:8]),exact=FALSE)$p.value)<1e-10,'synthetic_Wilcoxon_reference')
 check(abs(z['g1','avg_log2FC']-(log2((sum(m[1,1:4])+1)/4)-log2((sum(m[1,5:8])+1)/4)))<1e-10,'synthetic_FC')
 check(all(abs(z$p_val_adj-pmin(1,z$p_val*20))<1e-10,na.rm=TRUE),'Bonferroni_full_features')
 check(isTRUE(z['g3','avg_log2FC']==0),'no_difference_not_enrichment')
 term<-data.frame(term=rep(c('t1','t2'),each=10),gene=as.character(c(1:10,11:20)))
 er<-enricher(gene=as.character(1:5),universe=as.character(1:30),TERM2GENE=term,pvalueCutoff=1,qvalueCutoff=1,minGSSize=10,maxGSSize=500)
 check(!is.null(er)&&nrow(er@result)>0,'ORA_interface')
 rr<-er@result[1,];check(abs(rr$pvalue-phyper(4,10,10,5,lower.tail=FALSE))<1e-10,'ORA_independent_hypergeometric')
 map<-AnnotationDbi::select(org.Hs.eg.db,keys=c('TCF7','NKG7'),columns='ENTREZID',keytype='SYMBOL')
 check(all(c('TCF7','NKG7')%in%map$SYMBOL)&&!anyNA(map$ENTREZID),'human_ID_mapping')
 synGenes<-c('6932','4818','3553','3576','1956','7124','5290','207','208','3265','3845','5594')
 go<-enrichGO(gene=synGenes,OrgDb=org.Hs.eg.db,keyType='ENTREZID',ont='BP',universe=AnnotationDbi::keys(org.Hs.eg.db,keytype='ENTREZID'),pvalueCutoff=1,qvalueCutoff=1,minGSSize=10,maxGSSize=500,pAdjustMethod='BH')
 check(!is.null(go),'GO_interface_public_example_only')
 if(!file.exists('KEGG_cache.rds')){
   kk<-NULL
   for(attempt in 1:2){
     cat('KEGG_DOWNLOAD_ATTEMPT',attempt,as.character(Sys.time()),'\n')
     kk<-tryCatch(download_KEGG('hsa',keggType='KEGG',keyType='kegg'),error=function(e){cat('KEGG_DOWNLOAD_ERROR',conditionMessage(e),'\n');NULL})
     if(!is.null(kk))break
     if(attempt==1)Sys.sleep(60)
   }
   check(!is.null(kk),'KEGG_download_bounded')
   env<-get('get_KEGG_Env',asNamespace('clusterProfiler'))()
   saveRDS(as.list(env,all.names=TRUE),'KEGG_cache.rds')
 }
 env<-get('get_KEGG_Env',asNamespace('clusterProfiler'))();list2env(readRDS('KEGG_cache.rds'),envir=env)
 kg<-enrichKEGG(synGenes,organism='hsa',keyType='kegg',universe=AnnotationDbi::keys(org.Hs.eg.db,keytype='ENTREZID'),pvalueCutoff=1,qvalueCutoff=1,minGSSize=10,maxGSSize=500)
 check(!is.null(kg),'KEGG_interface_public_example_only')
 dbs<-c(system.file('extdata','org.Hs.eg.sqlite',package='org.Hs.eg.db'),system.file('extdata','GO.sqlite',package='GO.db'),file.path(out,'KEGG_cache.rds'))
 check(all(file.exists(dbs)),'annotation_files')
 manifest<-data.frame(path=dbs,bytes=file.info(dbs)$size,sha256=vapply(dbs,function(p)digest(file=p,algo='sha256'),character(1)))
 writecsv(manifest,'annotation_manifest.csv');writecsv(AnnotationDbi::metadata(org.Hs.eg.db),'org_Hs_metadata.csv');writecsv(AnnotationDbi::metadata(GO.db),'GO_metadata.csv')
 kk<-readRDS('KEGG_cache.rds');writecsv(kk$KEGGPATHID2NAME,'KEGG_pathway_names.csv');writecsv(kk$KEGGPATHID2EXTID,'KEGG_pathway_genes.csv')
 capture.output(get('FindMarkers.Assay',asNamespace('Seurat')),get('WilcoxDETest',asNamespace('Seurat')),clusterProfiler::enrichKEGG,clusterProfiler::download_KEGG,file='actual_method_source.txt')
 capture.output(sessionInfo(),file='scientific_sessionInfo.txt')
 write_json(list(status='PREFLIGHT_PASS',science_input_read=FALSE,time=as.character(Sys.time()),Seurat=as.character(packageVersion('Seurat')),clusterProfiler=as.character(packageVersion('clusterProfiler')),orgHs=as.character(packageVersion('org.Hs.eg.db')),GOdb=as.character(packageVersion('GO.db')),presto_available=requireNamespace('presto',quietly=TRUE),KEGG_snapshot_sha256=digest(file='KEGG_cache.rds',algo='sha256'),KEGG_pathways=nrow(kk$KEGGPATHID2NAME),workers=2,inner_threads=1,seed=20261021), 'preflight.json',pretty=TRUE,auto_unbox=TRUE)
 quit(status=0)
}
check(phase=='compute' && file.exists('preflight.json'),'preflight_required')
check(!file.exists('science_started.json')&&!file.exists('numeric_complete.json'),'no_duplicate_science')
source<-'/home/data/t130627/coronary_Tcell/atlas/objects/atlas_CD8_only_provisional_v1.rds'
sourcehash<-digest(file=source,algo='sha256');check(sourcehash=='52cf5371482f82c5d12d9af7dd782252395f3ef00e100611893b40808a134634','source_hash')
dbmanifest<-fread('annotation_manifest.csv');check(all(vapply(dbmanifest$path,function(p)digest(file=p,algo='sha256'),character(1))==dbmanifest$sha256),'annotation_frozen')
write_json(list(time=as.character(Sys.time()),pid=Sys.getpid(),source_sha256=sourcehash),'science_started.json',pretty=TRUE,auto_unbox=TRUE)
obj<-readRDS(source);check(validObject(obj),'valid_object');meta<-fread('metadata.csv')
check(nrow(meta)==16323 && !anyDuplicated(meta$barcode)&&setequal(meta$barcode,colnames(obj)),'barcode_set')
meta<-meta[match(colnames(obj),barcode)];check(identical(meta$barcode,colnames(obj)),'barcode_order')
check(sum(meta$in_candidate127)==127&&sum(meta$in_supporting473)==473&&!any(meta$in_candidate127&meta$in_supporting473),'historical_sets')
d<-LayerData(obj,assay='RNA',layer='data');cnt<-LayerData(obj,assay='RNA',layer='counts');check(identical(dim(d),c(13777L,16323L))&&identical(dim(cnt),dim(d)),'layer_dimensions')
check(identical(dimnames(d),dimnames(cnt)),'layer_keys');rm(cnt);gc()
md<-meta[dataset=='GSE314596'];check(nrow(md)==13330,'cohort_closure')
target<-md[working_cluster=='SNN_WORK_10',barcode]
refs<-list(rest=md[working_cluster!='SNN_WORK_10',barcode],g6=md[working_cluster=='SNN_WORK_6',barcode],g0_3=md[working_cluster%in%c('SNN_WORK_0','SNN_WORK_3'),barcode],g8=md[working_cluster=='SNN_WORK_8',barcode])
check(length(target)==240&&identical(as.integer(lengths(refs)),c(13090L,1233L,4051L,401L)),'fixed_comparisons')
check(md[working_cluster=='SNN_WORK_10'&sample_id=='sample37',.N]==107,'sample37_retained')
writecsv(md[,.(n=.N,nCount_median=median(nCount_RNA),nFeature_median=median(nFeature_RNA)),by=.(sample_id,working_cluster)],'sample_group_depth.csv')
parent<-fromJSON('parent_config.json');annot<-c('TCF7','SELL','CCR7','IL7R','CD44','NKG7','GZMK','GZMB','CCL5');prior<-unique(unlist(parent$programs));lineage<-c('PTPRC','CD3D','CD3E','CD3G','CD8A','CD8B')
roles<-data.table(gene=rownames(d),annotation_related=rownames(d)%in%annot,previously_scored=rownames(d)%in%prior,lineage_related=rownames(d)%in%lineage);writecsv(roles,'gene_roles.csv')
runcontrast<-function(nm){
 ref<-refs[[nm]];label<-paste0('10_vs_',nm);cat('DE_START',label,as.character(Sys.time()),'\n')
 p1<-round(Matrix::rowMeans(d[,target,drop=FALSE]>0),3);p2<-round(Matrix::rowMeans(d[,ref,drop=FALSE]>0),3)
 eligible<-pmax(p1,p2)>=0.1
 res<-fm(obj[['RNA']],target,ref);dt<-as.data.table(res,keep.rownames='gene');setnames(dt,'rn','gene',skip_absent=TRUE)
 check(!anyDuplicated(dt$gene),paste(label,'unique_genes'))
 check(all(abs(dt$p_val_adj-pmin(1,dt$p_val*nrow(d)))<1e-9,na.rm=TRUE),paste(label,'Bonferroni'))
 elig<-data.table(gene=rownames(d),pct_target=p1,pct_reference=p2,min_pct_eligible=eligible)
 elig[,test_status:=ifelse(!min_pct_eligible,'FILTERED_MIN_PCT',ifelse(gene%in%dt$gene,'RETURNED','NOT_RETURNED'))]
 dt<-merge(dt,roles,by='gene',all.x=TRUE,sort=FALSE);dt[,`:=`(contrast=label,n_target=length(target),n_reference=length(ref),DE_selected=is.finite(p_val_adj)&p_val_adj<0.05&abs(avg_log2FC)>=0.25)]
 dt[,direction:=ifelse(avg_log2FC>0,'up',ifelse(avg_log2FC<0,'down','zero'))]
 writecsv(dt,paste0('DE_',label,'.csv'));writecsv(elig,paste0('eligibility_',label,'.csv'))
 # Fixed lexical five-gene spot checks; not selected for interesting effects.
 gs<-head(sort(dt[is.finite(p_val),gene]),5)
 qa<-rbindlist(lapply(gs,function(g){x<-as.numeric(d[g,target]);y<-as.numeric(d[g,ref]);row<-dt[gene==g];fc<-log2((sum(expm1(x))+1)/length(x))-log2((sum(expm1(y))+1)/length(y));pv<-wilcox.test(x,y,exact=FALSE)$p.value;data.table(contrast=label,gene=g,FC_official=row$avg_log2FC,FC_manual=fc,P_official=row$p_val,P_manual=pv,fc_error=abs(fc-row$avg_log2FC),p_error=abs(pv-row$p_val))}))
 check(all(qa$fc_error<1e-9)&&all(qa$p_error<1e-8),paste(label,'independent_spotcheck'));writecsv(qa,paste0('QA_',label,'.csv'))
 cat('DE_COMPLETE',label,nrow(dt),sum(dt$DE_selected),'\n');TRUE
}
res<-parallel::mclapply(names(refs),runcontrast,mc.cores=2,mc.preschedule=TRUE,mc.set.seed=TRUE)
check(all(vapply(res,isTRUE,logical(1))),'all_four_DE_complete')
main<-fread('DE_10_vs_rest.csv');tested<-main[is.finite(p_val),gene]
mapping<-as.data.table(AnnotationDbi::select(org.Hs.eg.db,keys=tested,keytype='SYMBOL',columns='ENTREZID'))
mapping<-unique(mapping);mapping[,n_mapping:=sum(!is.na(ENTREZID)),by=SYMBOL];mapping[,mapping_status:=ifelse(n_mapping==0,'UNMAPPED',ifelse(n_mapping==1,'UNIQUE','ONE_TO_MANY'))]
writecsv(mapping,'main_ID_mapping.csv');um<-mapping[mapping_status=='UNIQUE'&!is.na(ENTREZID)]
ug<-unique(um$ENTREZID);sel<-merge(main[DE_selected==TRUE],um,by.x='gene',by.y='SYMBOL',allow.cartesian=TRUE)
conflict<-sel[,.(n_directions=uniqueN(direction)),by=ENTREZID][n_directions>1,ENTREZID]
sel[,direction_conflict:=ENTREZID%in%conflict];writecsv(sel,'main_DE_ID_selection.csv')
# Same-working-unit mean log-normalized expression differences, descriptive only.
genes<-main[DE_selected==TRUE,gene];units<-unique(md$sample_id)
unitout<-rbindlist(lapply(units,function(u){t<-md[sample_id==u&working_cluster=='SNN_WORK_10',barcode];r<-md[sample_id==u&working_cluster!='SNN_WORK_10',barcode];data.table(sample_id=u,gene=genes,n_target=length(t),n_reference=length(r),mean_logdata_target=if(length(t))Matrix::rowMeans(d[genes,t,drop=FALSE])else NA_real_,mean_logdata_reference=if(length(r))Matrix::rowMeans(d[genes,r,drop=FALSE])else NA_real_)}))
unitout[,delta_mean_logdata:=mean_logdata_target-mean_logdata_reference];writecsv(unitout,'main_DE_working_unit_descriptive.csv')
kegg_available<-file.exists('KEGG_cache.rds') && !isFALSE(fromJSON('preflight.json')$KEGG_available)
if(kegg_available){env<-get('get_KEGG_Env',asNamespace('clusterProfiler'))();list2env(readRDS('KEGG_cache.rds'),envir=env)}
families<-list();hits<-list();allresults<-list()
for(direction0 in c('up','down'))for(db in c('BP','CC','MF','KEGG')){
 input<-unique(sel[direction==direction0 & !direction_conflict,ENTREZID]);family<-paste(direction0,db,sep='_');cat('ORA_START',family,'\n')
 e<-if(!length(input)||(db=='KEGG'&&!kegg_available))NULL else if(db=='KEGG')enrichKEGG(gene=input,organism='hsa',keyType='kegg',universe=ug,pvalueCutoff=1,qvalueCutoff=1,pAdjustMethod='BH',minGSSize=10,maxGSSize=500,use_internal_data=FALSE)else enrichGO(gene=input,OrgDb=org.Hs.eg.db,keyType='ENTREZID',ont=db,universe=ug,pvalueCutoff=1,qvalueCutoff=1,pAdjustMethod='BH',minGSSize=10,maxGSSize=500,readable=FALSE,pool=FALSE)
 ans<-if(is.null(e))data.table(ID=character(),Description=character(),pvalue=numeric(),p.adjust=numeric(),geneID=character(),Count=integer())else as.data.table(e@result)
 ans[,`:=`(direction=direction0,database=db,family=family)]
 if(nrow(ans)){
   check(all(abs(ans$p.adjust-p.adjust(ans$pvalue,method='BH'))<1e-10,na.rm=TRUE),paste(family,'BH'))
   h<-rbindlist(lapply(seq_len(nrow(ans)),function(i)data.table(family=family,ID=ans$ID[i],Description=ans$Description[i],ENTREZID=strsplit(ans$geneID[i],'/')[[1]])))
   h<-merge(h,um[,.(gene=SYMBOL,ENTREZID)],by='ENTREZID',allow.cartesian=TRUE);h<-merge(h,main[,.(gene,avg_log2FC,p_val_adj,annotation_related,previously_scored,lineage_related)],by='gene',allow.cartesian=TRUE);hits[[family]]<-h
 }
 families[[family]]<-data.table(family=family,direction=direction0,database=db,tested_RNA_genes=length(tested),unique_mapped_background=length(ug),database_background=if(is.null(e))NA_integer_ else length(e@universe),input_DE_ids=length(input),mapped_input_ids=if(is.null(e))NA_integer_ else length(e@gene),tested_terms=if(db=='KEGG'&&!kegg_available)NA_integer_ else nrow(ans),BH_lt_0_05=if(db=='KEGG'&&!kegg_available)NA_integer_ else if(nrow(ans))sum(ans$p.adjust<0.05,na.rm=TRUE)else 0L,status=if(db=='KEGG'&&!kegg_available)'NOT_EVALUATED_RESOURCE_UNAVAILABLE_TWO_TIMEOUTS'else if(nrow(ans))'EVALUATED' else 'NO_TESTABLE_TERM')
 writecsv(ans,paste0('ORA_',family,'.csv'));allresults[[family]]<-ans
 if(!is.null(e))saveRDS(e,paste0('ORA_',family,'.rds'))
 cat('ORA_COMPLETE',family,nrow(ans),'\n')
}
writecsv(rbindlist(families,fill=TRUE),'ORA_family_summary.csv');writecsv(rbindlist(allresults,fill=TRUE),'ORA_all_results.csv');writecsv(rbindlist(hits,fill=TRUE),'ORA_hit_genes.csv')
post<-digest(file=source,algo='sha256');check(post==sourcehash,'source_unchanged')
if(kegg_available)check(digest(file='KEGG_cache.rds',algo='sha256')==fromJSON('preflight.json')$KEGG_snapshot_sha256,'KEGG_snapshot_unchanged')
write_json(list(status=if(kegg_available)'NUMERIC_COMPLETE'else'NUMERIC_COMPLETE_AVAILABLE_RESOURCES_KEGG_NOT_EVALUATED',time=as.character(Sys.time()),source_pre=sourcehash,source_post=post,cells=16323,cohort_cells=13330,target=240,contrasts=length(refs),KEGG_available=kegg_available,source_limitation='sample37 retained; work units not donor inference',depth_adjusted=FALSE,disease_test=FALSE,scientific_scoring=FALSE),'numeric_complete.json',pretty=TRUE,auto_unbox=TRUE)
cat('ALL_NUMERIC_STAGES_COMPLETE\n')
