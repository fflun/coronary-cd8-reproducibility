args<-commandArgs(TRUE);setwd(args[1]);options(warn=1,mc.cores=1)
suppressPackageStartupMessages({library(Matrix);library(jsonlite);library(data.table);library(digest)})
setDTthreads(2);root<-normalizePath('../../..',winslash='/');tab<-file.path(root,'results/tables/GSE253902_C2_CD127_20261208_v1')
stopifnot(fromJSON('r_preflight.json')$pass,!file.exists('prepared.json'))
old<-file.path(root,'results/HUMAN_GSE253902_TPEX_ORTHOGONAL_INPUT_FEASIBILITY_01_v1');evbase<-file.path(root,'results/HUMAN_GSE253902_RNA_ADT_COMPETING_PHENOTYPE_01_v1/run01/resume01/patients')
smap<-fromJSON(file.path(old,'sample_mapping.json'));rg<-fread(file.path(root,'results/COSMX_REFERENCE_20261207_v1/run01/inputs/reference_all_genes.csv'))$gene
frozen<-fromJSON(file.path(root,'results/HUMAN_CD8_ADT_CAI_02_v1/input_manifest_pre.json'));frozen$basename<-basename(frozen$path)
readgz<-function(p)read.delim(gzfile(p),header=FALSE,quote='',comment.char='',check.names=FALSE)
wb<-function(x,p){con<-gzfile(p,'wt');write.csv(x,con,row.names=FALSE);close(con)}
keys<-list();mat<-list();prot<-list();audit<-list();manifest<-list();markers<-list();flow<-list();coverage<-list()
for(i in seq_len(nrow(smap))){
 pat<-smap$patient[i];cat('PREPARING',pat,'\n');paths<-file.path(old,'input',basename(smap$urls[[i]]))
 for(p in paths){h<-digest(file=p,algo='sha256');f<-frozen$sha256[frozen$basename==basename(p)];stopifnot(length(unique(f))==1,h==f[1]);manifest[[length(manifest)+1]]<-data.frame(path=p,sha256=h)}
 ft<-readgz(paths[grepl('features',paths)]);bc<-readgz(paths[grepl('barcodes',paths)])[[1]];stopifnot(!anyDuplicated(ft[[2]]),!anyDuplicated(bc))
 evp<-file.path(evbase,pat,'cell_RNA_ADT_evidence.csv.gz');ev<-read.csv(gzfile(evp),check.names=FALSE)
 manifest[[length(manifest)+1]]<-data.frame(path=evp,sha256=digest(file=evp,algo='sha256'))
 ev<-ev[ev$L_clear_working %in% TRUE,];stopifnot(nrow(ev)>0,!anyDuplicated(ev$barcode),all(ev$barcode%in%bc))
 con<-gzfile(paths[grepl('matrix',paths)],'rt');x<-as(readMM(con),'CsparseMatrix');close(con);stopifnot(nrow(x)==nrow(ft),ncol(x)==length(bc),all(x@x>=0),all(x@x==round(x@x)))
 ix<-match(ev$barcode,bc);x<-x[,ix,drop=FALSE];rownames(x)<-ft[[2]];colnames(x)<-paste(pat,ev$barcode,sep='|')
 rr<-ft[[3]]=='Gene Expression';total<-colSums(x[rr,,drop=FALSE]);stopifnot(all(total==ev$RNA_UMI))
 present<-rg%in%ft[[2]][rr];coverage[[i]]<-data.frame(patient=pat,gene=rg,measured_exact=present)
 # All common genes must be present in each patient; no zero imputation for unmeasured rows.
 common<-rg[present];if(i==1)genes<-common else stopifnot(identical(common,genes))
 r<-x[genes,,drop=FALSE];mat[[i]]<-r
 ap<-read.csv(file.path(evbase,pat,'ADT_panel.csv'));at<-x[ap$symbol[!ap$isotype],,drop=FALSE];stopifnot(nrow(at)==274)
 clr<-log1p(sweep(as.matrix(at),2,exp(colMeans(log1p(as.matrix(at)))),'/'))
 stopifnot(max(abs(clr['CD127_IL-7Ralpha_ADT',]-ev$ADT_CLR_IL7R))<1e-5)
 target<-c(CD127='CD127_IL-7Ralpha_ADT',CD3='CD3_ADT',CD8='CD8_ADT',CD4='CD4_ADT',CCR7='CD197_CCR7_ADT',CD62L='CD62L_ADT',CD45RA='CD45RA_ADT',CD45RO='CD45RO_ADT',CD69='CD69_ADT',CD95='CD95_Fas_ADT',PD1='CD279_PD-1_ADT')
 pr<-data.frame(cell_key=colnames(r),patient=pat)
 for(n in names(target)){pr[[paste0('ADT_',n)]]<-clr[target[n],];pr[[paste0('raw_ADT_',n)]]<-as.numeric(at[target[n],])}
 pr$CD127_frozen_background<-if('ADT_model_IL7R'%in%names(ev))ev$ADT_model_IL7R else NA_real_
 prot[[i]]<-pr
 # Existing CD4 gate only; CD127 is not provided in identity metadata.
 k<-data.frame(cell_key=colnames(r),barcode=ev$barcode,patient=pat,RNA_UMI_original=total,RNA_UMI_common=colSums(r),RNA_nFeature_common=colSums(r>0),frozen_L_clear=TRUE,frozen_CD4neg=clr['CD4_ADT',]<1.5)
 keys[[i]]<-k
 panel<-c('CD3D','CD3E','CD3G','TRAC','CD8A','CD8B','CD4','TCF7','CCR7','SELL','CD44','LEF1','IL7R','GZMK','GZMB','PRF1','NKG7','GNLY','PDCD1','TOX','SLAMF6','FOXP3','TRDC','TRGC1','TRGC2','KLRB1','ZBTB16','MS4A1','CD79A','LYZ','LST1','ACTA2','TAGLN','COL1A1')
 stopifnot(all(panel%in%rownames(x)[rr]))
 mk<-data.frame(cell_key=colnames(r),t(as.matrix(x[panel,,drop=FALSE])),check.names=FALSE);markers[[i]]<-mk
 flow[[i]]<-data.frame(patient=pat,published_cells=length(bc),L_clear=nrow(ev),frozen_CD4neg=sum(k$frozen_CD4neg),median_common_gene_UMI=median(k$RNA_UMI_common),median_fraction_UMI_retained=median(k$RNA_UMI_common/k$RNA_UMI_original))
 audit[[i]]<-data.frame(patient=pat,pairing_exact=TRUE,genes=length(genes),RNA_library_matches_old=TRUE,CD127_CLR_maxdiff=max(abs(clr['CD127_IL-7Ralpha_ADT',]-ev$ADT_CLR_IL7R)))
 rm(x,r,at,clr,ev);gc()
}
q<-do.call(cbind,mat);md<-do.call(rbind,keys);stopifnot(ncol(q)==1326,identical(colnames(q),md$cell_key),!anyDuplicated(md$cell_key))
saveRDS(q,'inputs/query_counts.rds');fwrite(md,'inputs/query_blind_metadata.csv');fwrite(data.frame(gene=genes),'inputs/shared_genes.csv')
wb(do.call(rbind,prot),'inputs/protein_locked.csv.gz');wb(do.call(rbind,markers),'inputs/observed_RNA_markers.csv.gz')
fwrite(do.call(rbind,flow),file.path(tab,'T01_query_cell_flow.csv'));fwrite(do.call(rbind,audit),file.path(tab,'T02_input_pairing_and_CLR_parity.csv'));fwrite(do.call(rbind,coverage),file.path(tab,'T03_exact_gene_coverage.csv'))
fwrite(do.call(rbind,manifest),'input_manifest.csv');write_json(list(pass=TRUE,cells=ncol(q),genes=nrow(q),frozen_CD4neg=sum(md$frozen_CD4neg),CD127_used_for_identity=FALSE,patients=nrow(smap)),'prepared.json',auto_unbox=TRUE,pretty=TRUE)
cat('QUERY PREPARATION COMPLETE\n')
