# Synthetic interface tests only. Official algorithms remain unchanged.
args <- commandArgs(trailingOnly=TRUE); root <- normalizePath(args[1])
setwd(root)
options(stringsAsFactors=FALSE)
Sys.setenv(OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,MKL_NUM_THREADS=1)
dir.create("preflight",showWarnings=FALSE)
library(jsonlite)
result <- list(start=as.character(Sys.time()),status="STARTED",research_objects_read=FALSE)
tryCatch({
  deps <- c("Seurat","SeuratObject","Matrix","DoubletFinder","ggplot2","patchwork",
            "data.table","plyr","RhpcBLASctl","jsonlite")
  available <- vapply(deps,requireNamespace,logical(1),quietly=TRUE)
  stopifnot(all(available))
  result$packages <- lapply(deps,function(p) {
    d<-packageDescription(p)
    list(package=p,version=as.character(packageVersion(p)),library=find.package(p),license=d$License)
  })
  library(Seurat);library(Matrix);library(DoubletFinder)
  env<-new.env()
  for(f in list.files("sources/DoubletFinder/R",pattern="\\.R$",full.names=TRUE))sys.source(f,env)
  fn<-c("paramSweep","doubletFinder","parallel_paramSweep","summarizeSweep","find.pK","modelHomotypic")
  equal<-vapply(fn,function(n)identical(paste(deparse(body(env[[n]])),collapse="\n"),
                 paste(deparse(body(get(n,asNamespace("DoubletFinder")))),collapse="\n")),logical(1))
  result$installed_DoubletFinder_matches_locked_source<-as.list(equal)
  stopifnot(all(equal))
  set.seed(222318)
  x<-matrix(rpois(1000*180,0.3),nrow=1000)
  for(g in 1:3){i<-((g-1)*60+1):(g*60);j<-((g-1)*150+1):(g*150);x[j,i]<-x[j,i]+matrix(rpois(length(j)*length(i),3),length(j))}
  rownames(x)<-paste0("GENE",seq_len(nrow(x)));colnames(x)<-paste0("SYN",seq_len(ncol(x)))
  obj<-CreateSeuratObject(as(x,"dgCMatrix"),min.cells=0,min.features=0)
  obj<-NormalizeData(obj,verbose=FALSE)
  obj<-FindVariableFeatures(obj,nfeatures=500,verbose=FALSE)
  obj<-ScaleData(obj,verbose=FALSE)
  obj<-RunPCA(obj,npcs=10,seed.use=222318,verbose=FALSE)
  obj<-FindNeighbors(obj,dims=1:10,verbose=FALSE)
  obj<-FindClusters(obj,resolution=.4,random.seed=222318,verbose=FALSE)
  obj<-RunUMAP(obj,dims=1:10,seed.use=222318,n.neighbors=15,verbose=FALSE)
  obj<-doubletFinder(obj,PCs=1:10,pN=.25,pK=.1,nExp=5,sct=FALSE)
  stopifnot(any(grepl("^pANN",names(obj[[]]))),any(grepl("^DF.classifications",names(obj[[]]))))
  sw<-paramSweep(obj,PCs=1:10,sct=FALSE,num.cores=1)
  bc<-find.pK(summarizeSweep(sw,GT=FALSE))
  stopifnot(nrow(bc)>0)
  write.csv(bc,"preflight/synthetic_DF_pK.csv",row.names=FALSE)
  pdf("preflight/synthetic_umap.pdf");print(DimPlot(obj));dev.off()
  result$Seurat_DoubletFinder_interface<-"PASS"
  library(plyr);library(data.table)
  # Source the unmodified official core files: no optional package plotting dependencies.
  sys.source("sources/STARTRAC/R/functions.R",envir=.GlobalEnv)
  sys.source("sources/STARTRAC/R/startrac.R",envir=.GlobalEnv)
  syn<-data.frame(Cell_Name=paste0("C",1:12),
        clone.id=c("a","a","a","b","c","d","a","a","e","f","g","h"),
        patient="synthetic",majorCluster=rep(c("stateA","stateB"),each=6),loc="one_tissue")
  st<-Startrac.run(syn,proj="synthetic",cores=1,n.perm=NULL,verbose=1)
  stopifnot(nrow(st@cluster.data)==2,all(st@cluster.data$NCells==6),nrow(st@pIndex.migr)==0)
  write.csv(st@cluster.data,"preflight/synthetic_STARTRAC_cluster.csv",row.names=FALSE)
  write.csv(st@pIndex.tran,"preflight/synthetic_STARTRAC_shared.csv",row.names=FALSE)
  result$STARTRAC_single_tissue_interface<-"PASS"
  result$STARTRAC_mode<-"Exact source functions; no package algorithm edits; no migration output interpreted"
  result$status<-"PASS"
},error=function(e){result$status<<-"FAILED";result$error<<-conditionMessage(e)})
result$end<-as.character(Sys.time())
write_json(result,"preflight/RESULT.json",auto_unbox=TRUE,pretty=TRUE)
writeLines(capture.output(sessionInfo()),"preflight/sessionInfo.txt")
if(result$status!="PASS")quit(status=1)
