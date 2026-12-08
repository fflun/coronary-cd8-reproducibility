args <- commandArgs(TRUE); mode <- args[1]; out <- args[2]
dir.create(out, recursive=TRUE, showWarnings=FALSE)
options(warn=1)
suppressPackageStartupMessages(library(SeuratObject))
suppressPackageStartupMessages(library(Matrix))
suppressPackageStartupMessages(library(jsonlite))
js <- function(x,n) write_json(x,file.path(out,n),auto_unbox=TRUE,pretty=TRUE,na="null",null="null")
csv <- function(x,n) write.csv(x,file.path(out,n),row.names=FALSE,na="NA")
layers <- function(a) {
  if(inherits(a,"Assay5")) return(Layers(a))
  if(inherits(a,"Assay")) return(intersect(c("counts","data","scale.data"),slotNames(a)))
  stop("Unsupported assay class: ",paste(class(a),collapse=","))
}
getmat <- function(a,l) {
  if(inherits(a,"Assay5")) LayerData(a,layer=l) else slot(a,l)
}
tryCatch({
  writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
  if(mode=="toy") {
    m <- Matrix(matrix(c(0,1,2,3,0,2),nrow=3,dimnames=list(c("G1","G2","G3"),c("C1","C2"))),sparse=TRUE)
    aa <- list(Assay=CreateAssayObject(counts=m),Assay5=CreateAssay5Object(counts=m))
    rr <- lapply(names(aa),function(n) {
      a<-aa[[n]]; z<-getmat(a,"counts")
      stopifnot(identical(dim(z),dim(m)),all(z==m),"counts" %in% layers(a))
      data.frame(class=n,dim_ok=TRUE,value_ok=TRUE,feature_ok=identical(rownames(z),rownames(m)))
    })
    intentional <- tryCatch(getmat(structure(list(),class="Unsupported"),"counts"),error=function(e)conditionMessage(e))
    # Explicit unsupported class guard and exception receipt tested without any file/object read.
    failure <- tryCatch(layers(structure(list(),class="Unsupported")),error=function(e)conditionMessage(e))
    stopifnot(is.character(failure),grepl("Unsupported assay",failure))
    csv(do.call(rbind,rr),"toy_checks.csv")
    js(list(status="PASS",failure_export_verified=TRUE,expected_error=failure,reference_reads=0,project_reads=0),"toy_receipt.json")
  } else {
    stopifnot(mode=="body",length(args)==3)
    js(list(pid=Sys.getpid(),started=as.character(Sys.time()),reference_reads_attempted=1,project_reads=0),"read_start.json")
    ref <- readRDS(args[3])
    stopifnot(inherits(ref,"Seurat"))
    validity <- tryCatch(validObject(ref,test=TRUE),error=function(e)conditionMessage(e))
    md <- slot(ref,"meta.data")
    csv(data.frame(field=names(md),class=vapply(md,function(x)paste(class(x),collapse=";"),""),n_missing=vapply(md,function(x)sum(is.na(x)),0L),n_unique=vapply(md,function(x)length(unique(x)),0L)),"metadata_inventory.csv")
    selected <- names(md)[grepl("orig.ident|study|dataset|source|sample|patient|donor|condition|cancer|tissue|celltype|cell.type|cell_type|label|annotation|cluster|func|batch|tech|disease|organ|title|doi|pmid|geo|gsm|sra|accession|reference|library|publication|studylink|author|article",names(md),ignore.case=TRUE)]
    selected <- selected[vapply(md[selected],function(x)is.atomic(x)||is.factor(x),TRUE)]
    csv(data.frame(reference_cell=rownames(md),md[selected],check.names=FALSE),"reference_public_metadata.csv")
    assays <- slot(ref,"assays"); allrows <- list(); features <- list(); hvgs <- list()
    for(an in names(assays)) {
      a <- assays[[an]]
      features[[an]] <- data.frame(assay=an,feature=rownames(a))
      v <- VariableFeatures(a); hvgs[[an]]<-data.frame(assay=rep(an,length(v)),feature=v)
      for(l in layers(a)) {
        mat<-getmat(a,l); iscount<-grepl("^counts($|\\.)",l)
        vals<-if(iscount) {if(inherits(mat,"sparseMatrix")) mat@x else as.vector(mat)} else numeric()
        allrows[[length(allrows)+1]]<-data.frame(assay=an,assay_class=paste(class(a),collapse=";"),layer=l,n_features=nrow(mat),n_cells=ncol(mat),matrix_class=paste(class(mat),collapse=";"),stored_values_checked=if(iscount)length(vals) else NA,counts_finite=if(iscount)all(is.finite(vals)) else NA,counts_nonnegative=if(iscount)all(vals>=0) else NA,counts_integer=if(iscount)all(vals==floor(vals)) else NA)
      }
    }
    csv(do.call(rbind,allrows),"assay_layers.csv");csv(do.call(rbind,features),"reference_features.csv");csv(do.call(rbind,hvgs),"reference_variable_features.csv")
    red <- slot(ref,"reductions")
    csv(do.call(rbind,lapply(names(red),function(n) {
      r<-red[[n]]; emb<-slot(r,"cell.embeddings")
      data.frame(reduction=n,cells=nrow(emb),dimensions=ncol(emb),misc_keys=paste(names(slot(r,"misc")),collapse=";"))
    })),"reductions.csv")
    writeLines(capture.output(dput(slot(ref,"commands"))),file.path(out,"reference_commands_dput.txt"))
    writeLines(capture.output(str(slot(ref,"misc"),max.level=3,give.attr=FALSE)),file.path(out,"reference_misc_structure.txt"))
    js(list(status="COMPLETE",class=class(ref),object_version=as.character(slot(ref,"version")),validity=validity,n_cells=nrow(md),duplicate_barcodes=sum(duplicated(rownames(md))),missing_barcodes=sum(is.na(rownames(md))|rownames(md)==""),default_assay=slot(ref,"active.assay"),metadata_fields=names(md),exported_fields=selected,reference_reads=1,project_reads=0,object_updated=FALSE,object_resaved=FALSE,query_projection=FALSE),"body_receipt.json")
  }
},error=function(e){js(list(status="ERROR",mode=mode,message=conditionMessage(e),calls=capture.output(sys.calls())),"error.json");quit(status=1)})
