# Frozen exact ADT input extraction only. One readRDS; no normalization or comparisons.
Sys.setenv(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
suppressPackageStartupMessages({library(SeuratObject);library(data.table);library(jsonlite);library(digest)})
setDTthreads(1L)
run<-'/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_ADT_EXACT127_INPUT_01_v1/run02'
src<-'/home/data/t130627/coronary_Tcell/GSE314596_CD8_purified.rds'
tab<-file.path(run,'tables');logs<-file.path(run,'logs');inp<-file.path(run,'inputs')
QC<-list();check<-function(ok,n){QC[[length(QC)+1L]]<<-data.table(check=n,passed=isTRUE(ok));if(!isTRUE(ok))stop(n)}
write<-function(x,n){p<-file.path(tab,paste0(n,'.csv'));check(!file.exists(p),paste('no overwrite',n));fwrite(x,p,na='NA')}
receipt<-function(n,x){p<-file.path(logs,paste0(n,'.json'));stopifnot(!file.exists(p));write_json(x,p,auto_unbox=TRUE,pretty=TRUE)}
main<-function(){
 q<-fread(file.path(inp,'query_membership_prelock.csv'),na.strings=c('','NA'))
 expected<-fromJSON(file.path(inp,'source_live_pre.json'))
 check(nrow(q)==11265&&!anyDuplicated(q$barcode),'query keys11265')
 check(sum(q$candidate_full127)==127&&sum(q$primary126)==126&&sum(q$fixed_reference630)==630,'query frozen populations')
 check(sum(q$dataset=='GSE314596')==8735,'source query8735')
 check(file.info(src)$size==619846545&&digest(file=src,algo='md5')==expected$md5&&digest(file=src,algo='sha256')==expected$sha256,'live source version immediately before read')
 receipt('read_started',list(pid=Sys.getpid(),time=as.character(Sys.time()),source=src,readRDS_calls=1,threads=getDTthreads()))
 obj<-readRDS(src)
 receipt('read_finished',list(pid=Sys.getpid(),time=as.character(Sys.time()),readRDS_calls=1))
 check(inherits(obj,'Seurat'),'Seurat object');check(isTRUE(validObject(obj,test=TRUE)),'Seurat validity')
 ids<-colnames(obj);check(!anyDuplicated(ids)&&all(nzchar(ids)),'source object unique keys')
 check(all(c('RNA','ADT') %in% Assays(obj)),'RNA ADT assays')
 md<-obj[[]];check(setequal(rownames(md),ids)&&!anyDuplicated(rownames(md)),'object metadata keys')
 units<-if('sampleID' %in% names(md))as.character(md[ids,'sampleID']) else rep(NA_character_,length(ids))
 units[units=='']<-NA_character_
 inventory<-data.table(source_barcode=ids,source_unit=units)
 for(n in intersect(c('nCount_RNA','nFeature_RNA','nCount_ADT','nFeature_ADT'),names(md)))inventory[,(n):=md[ids,n]]
 namescatalog<-list();layercatalog<-list();matrices<-list();ii<-0L
 for(assay in c('RNA','ADT')){
  for(lay in Layers(obj[[assay]])){
   # RNA values are never extracted or transformed: structure/names only.
   m<-LayerData(obj[[assay]],layer=lay);cc<-colnames(m);rr<-rownames(m)
   check(!anyDuplicated(cc)&&!anyDuplicated(rr),paste('unique layer names',assay,lay))
   check(all(cc %in% ids),paste('layer keys within object',assay,lay))
   ii<-ii+1L;flagcol<-paste(assay,lay,'present',sep='__')
   inventory[,(flagcol):=ids %in% cc]
   namescatalog[[ii]]<-data.table(assay=assay,layer=lay,source_barcode=cc,layer_column_index=seq_along(cc))
   layercatalog[[ii]]<-data.table(assay=assay,layer=lay,n_features=nrow(m),n_cells=ncol(m),matrix_class=class(m)[1],complete_object_cell_set=setequal(ids,cc),same_object_order=identical(ids,cc))
   if(assay=='ADT' && grepl('^(counts|data)(\\.|$)',lay) && nrow(m)>0 && ncol(m)>0)matrices[[lay]]<-m
  }
 }
 write(inventory,'source_cell_inventory');write(rbindlist(namescatalog),'source_layer_cell_inventory');write(rbindlist(layercatalog),'source_layer_structure')
 features<-rownames(obj[['ADT']]);write(data.table(source_feature=features),'source_ADT_feature_names')
 panel<-fread(file.path(inp,'prior_panel_scope.csv'),na.strings=c('','NA'))
 check(nrow(panel)==20&&!anyDuplicated(panel$prior_marker),'frozen20 marker inventory')
 check(!'NCR1' %in% features&&! 'NCR1.1' %in% features,'NCR1 remains not measured')
 wanted<-panel[prior_marker!='NCR1'];check(nrow(wanted)==19&&all(wanted$documented_feature %in% features),'exact19 source feature names')
 # Counts/data layers may be disjoint; overlapping cell keys within a kind are never averaged/joined.
 kindlayers<-lapply(c('counts','data'),function(kind)names(matrices)[grepl(paste0('^',kind,'(\\.|$)'),names(matrices))]);names(kindlayers)<-c('counts','data')
 for(kind in names(kindlayers)){
  cc<-unlist(lapply(matrices[kindlayers[[kind]]],colnames),use.names=FALSE)
  check(!anyDuplicated(cc),paste('no overlapping',kind,'layer keys'))
 }
 q[,`:=`(source_barcode=source_query_barcode,source_unit=NA_character_,unit_check='NOT_APPLICABLE_NO_ROUTE',source_cell_hit=FALSE)]
 route<-which(q$dataset=='GSE314596');check(all(sub('^atlas_GSE314596_','',q$barcode[route])==q$source_query_barcode[route]),'exact one-prefix query')
 hit<-route[q$source_query_barcode[route] %in% ids]
 q[route,mapping_status:='NOT_MAPPED_SOURCE_CELL'];q[hit,`:=`(mapping_status='EXACT_SOURCE_CELL',source_cell_hit=TRUE)]
 q[hit,source_unit:=units[match(source_barcode,ids)]]
 q[route,unit_check:='NOT_MAPPED_SOURCE_CELL'];q[hit,unit_check:=ifelse(is.na(source_unit),'UNIT_NOT_VERIFIED',ifelse(source_unit==unit_id,'EXACT_UNIT_MATCH','UNIT_CONFLICT'))]
 write(q,'mapping_checkpoint');check(!any(q$unit_check=='UNIT_CONFLICT'),'exact source sampleID matches frozen unit')
 for(kind in names(kindlayers))q[,(paste0('ADT_',kind,'_cell_present')):=source_barcode %in% unlist(lapply(matrices[kindlayers[[kind]]],colnames)) & dataset=='GSE314596']
 rnakeys<-unique(unlist(lapply(Layers(obj[['RNA']]),function(l)colnames(LayerData(obj[['RNA']],layer=l)))))
 q[,RNA_cell_present:=source_barcode %in% rnakeys & dataset=='GSE314596']
 write(q,'exact_cell_crosswalk')
 pan<-list();outs<-list();probes<-list();pi<-0L
 for(kind in c('counts','data')){
  lays<-kindlayers[[kind]]
  for(j in seq_len(nrow(panel))){
   f<-panel$documented_feature[j];marker<-panel$prior_marker[j]
   pan[[length(pan)+1L]]<-data.table(requested_marker=marker,source_feature=f,layer_kind=kind,actual_layers=paste(lays,collapse=';'),feature_in_assay=marker!='NCR1'&&f %in% features,status=if(marker=='NCR1')'NOT_MEASURED_FEATURE' else if(!length(lays))'LAYER_NOT_AVAILABLE' else if(!any(vapply(matrices[lays],function(m)f %in% rownames(m),TRUE)))'NOT_MEASURED_FEATURE' else 'FEATURE_AVAILABLE')
  }
  zz<-lapply(seq_len(nrow(wanted)),function(j){
   f<-wanted$documented_feature[j];marker<-wanted$prior_marker[j]
   z<-q[,.(barcode,source_barcode,source_unit,dataset,unit_id,cluster)]
   z[,`:=`(requested_marker=marker,source_feature=f,layer_kind=kind,layer=NA_character_,value=NA_real_,availability_status='NO_ADT_ROUTE_IN_AUTHORIZED_SOURCE')]
   z[route,availability_status:='NOT_MAPPED_SOURCE_CELL']
   z[hit,availability_status:=if(!length(lays))'LAYER_NOT_AVAILABLE' else 'NOT_IN_ADT_LAYER']
   for(lay in lays){
    m<-matrices[[lay]];ix<-hit[q$source_barcode[hit] %in% colnames(m)]
    if(!length(ix))next
    z[ix,layer:=lay]
    if(!f %in% rownames(m)){z[ix,availability_status:='NOT_MEASURED_FEATURE'];next}
    vv<-as.numeric(m[f,match(q$source_barcode[ix],colnames(m)),drop=FALSE])
    finite<-is.finite(vv);z[ix,value:=ifelse(finite,vv,NA_real_)]
    z[ix,availability_status:=ifelse(!finite,'TECHNICAL_NA/NONFINITE',ifelse(vv==0,'OBSERVED_ZERO','OBSERVED_NONZERO'))]
    # Predetermined index probes plus first observed zero/nonzero, all within requested values.
    choose<-unique(c(1L,length(ix),seq.int(1L,length(ix),by=257L),which(finite & vv==0)[1],which(finite & vv!=0)[1]))
    choose<-choose[!is.na(choose)&choose>=1L&choose<=length(ix)]
    for(k in choose){
     direct<-as.numeric(m[f,q$source_barcode[ix[k]]]);exported<-z$value[ix[k]]
     ok<-if(is.finite(direct))identical(direct,exported) else is.na(exported)
     pi<<-pi+1L;probes[[pi]]<<-data.table(barcode=q$barcode[ix[k]],source_barcode=q$source_barcode[ix[k]],source_feature=f,layer=lay,layer_kind=kind,source_value=if(is.finite(direct))direct else NA_real_,exported_value=exported,exact_equal=ok)
     check(ok,'direct authorized value probe')
    }
   }
   z
  })
  z<-rbindlist(zz);check(nrow(z)==11265L*19L&&!anyDuplicated(z[,.(barcode,source_feature,layer_kind)]),paste('full unique long keys',kind))
  measured<-z$availability_status %in% c('OBSERVED_ZERO','OBSERVED_NONZERO')
  check(all(is.finite(z$value[measured]))&&all(is.na(z$value[!measured])),paste('NA finite semantics',kind))
  scale<-if(kind=='counts'&&any(z$value[measured]<0|z$value[measured]!=floor(z$value[measured])))'COUNT_SCALE_UNRESOLVED' else if(kind=='counts')'NONNEGATIVE_INTEGER_VALUES_SOURCE_COUNTS_LAYER' else 'EXISTING_DATA_LAYER_NO_TRANSFORM'
  z[,scale_status:=scale];write(z,paste0('protein_',kind,'_long'));outs[[kind]]<-z
 }
 write(rbindlist(pan),'panel_and_layer_inventory');write(rbindlist(probes),'authorized_value_probes')
 # Record only documented ADT command parameters, not expressions or arbitrary object labels.
 prov<-list(data.table(item='background_antibody_QC',method='NOT_DOCUMENTED',source='no authorized standalone background/QC record supplied',assay='ADT',normalization_method=NA_character_,margin=NA_character_,scale_factor=NA_character_))
 for(n in names(obj@commands)){
  command<-obj@commands[[n]];params<-slot(command,'params');assay<-if('assay' %in% names(params))as.character(params$assay) else if('assay.used' %in% slotNames(command))as.character(slot(command,'assay.used')) else character()
  if(grepl('ADT',n)||'ADT' %in% assay){
   get<-function(k)if(k %in% names(params))paste(params[[k]],collapse=';') else NA_character_
   prov[[length(prov)+1L]]<-data.table(item=n,method='DOCUMENTED_OBJECT_COMMAND',source=paste0('authorized_source@commands$',n),assay=paste(assay,collapse=';'),normalization_method=get('normalization.method'),margin=get('margin'),scale_factor=get('scale.factor'))
  }
 }
 if(length(prov)==1L)prov[[2]]<-data.table(item='ADT_normalization',method='NOT_DOCUMENTED',source='no ADT command found in authorized source',assay='ADT',normalization_method=NA_character_,margin=NA_character_,scale_factor=NA_character_)
 write(rbindlist(prov),'normalization_and_QC_provenance')
 write(rbindlist(QC),'technical_QC_remote')
 capture.output(sessionInfo(),file=file.path(logs,'R_sessionInfo.txt'))
 receipt('extraction_complete',list(status='EXTRACTION_COMPLETE_LOCAL_QA_PENDING',pid=Sys.getpid(),readRDS_calls=1,source_cells=length(ids),source_features=length(features),query=nrow(q),exact_hits=length(hit),candidate_hits=sum(q$candidate_full127&q$source_cell_hit),reference_hits=sum(q$fixed_reference630&q$source_cell_hit),counts_rows=nrow(outs$counts),data_rows=nrow(outs$data),protein_comparisons=0))
 cat('EXTRACTION_COMPLETE_LOCAL_QA_PENDING\n')
}
tryCatch(main(),error=function(e){receipt('R_error',list(status='RETURN',error=conditionMessage(e),pid=Sys.getpid()));if(length(QC))fwrite(rbindlist(QC),file.path(logs,'failed_QC.csv'));stop(e)})
