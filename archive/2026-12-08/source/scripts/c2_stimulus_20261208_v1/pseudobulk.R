Sys.setlocale('LC_CTYPE','English_United States.utf8')
.libPaths(c('results/HUMAN_CD8_MYC_VALIDATION_01_v1/R-library',.libPaths()))
options(warn=1,mc.cores=1);Sys.setenv(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
suppressPackageStartupMessages({library(Matrix);library(edgeR);library(data.table);library(jsonlite)})
setDTthreads(1)
run<-'results/C2_STIMULUS_REFERENCE_20261208_v1/run01';tab<-'results/tables/C2_STIMULUS_REFERENCE_20261208_v1'
stopifnot(fromJSON(file.path(run,'r_preflight.json'))$status=='PASS',fromJSON(file.path(run,'python_preflight.json'))$status=='PASS',file.exists(file.path(run,'plan.json')),!file.exists(file.path(run,'pseudobulk_done.json')))
meta<-read.csv('results/tables/C2_CD127_RNA_COUPLING_20261208_v1/T05_patient_joint_table_all26.csv',check.names=FALSE,fileEncoding='UTF-8-BOM')
cells<-read.csv(gzfile('results/tables/LUO_DISCOVERY_REFINEMENT_v1/M1_pure_cells_6state_DPT_and_FACS.csv.gz'),check.names=FALSE)
c2<-cells[cells$new_cluster=='LUO_V1_C2',];stopifnot(nrow(c2)==2153,nrow(meta)==26,!anyDuplicated(c2$barcode),!anyDuplicated(meta$sample_batch))
frozen<-readRDS('results/C2_CD127_RNA_COUPLING_20261208_v1/run01/inputs/frozen_C2_RNA14275.rds')
counts<-frozen$counts[,c2$barcode,drop=FALSE];rm(frozen);gc()
stopifnot(nrow(counts)==14275,ncol(counts)==2153,all(counts@x==round(counts@x)))
allpat<-meta$sample_batch
pb<-sapply(allpat,function(s)Matrix::rowSums(counts[,c2$sample_batch==s,drop=FALSE]));stopifnot(sum(pb)==sum(counts))
meta$aggregated_C2_cells<-as.integer(table(c2$sample_batch)[meta$sample_batch]);stopifnot(all(meta$aggregated_C2_cells==meta$pure_C2_cells))
meta$C2_pseudobulk_library<-colSums(pb)
use<-tolower(as.character(meta$primary_eligible))=='true';stopifnot(sum(use)==25,sum(meta$aggregated_C2_cells[use])==2148)
m<-meta[use,];stopifnot(sum(m$HF==0)==5,sum(m$HF==1)==20)
m$protein_z<-as.numeric(scale(m$C2_CD127_mean));m$HF<-as.integer(m$HF)
d0<-DGEList(pb[,use,drop=FALSE]);keep<-filterByExpr(d0,group=m$HF)
d<-calcNormFactors(d0[keep,,keep.lib.sizes=FALSE],method='TMM')
fwrite(data.frame(gene=rownames(pb),pb,check.names=FALSE),file.path(tab,'T02_C2_pseudobulk_counts_all26.csv.gz'),compress='gzip')
fwrite(data.frame(gene=rownames(pb),kept_for_model=keep),file.path(tab,'T03_expressed_gene_universe.csv'))
fwrite(data.frame(gene=rownames(d),cpm(d,log=TRUE,prior.count=2),check.names=FALSE),file.path(tab,'T04_TMM_logCPM_primary25.csv'))
m$TMM_norm_factor<-d$samples$norm.factors;m$effective_library_size<-d$samples$lib.size*d$samples$norm.factors
fwrite(m,file.path(tab,'T05_patient_design_primary25.csv'));fwrite(meta,file.path(tab,'T06_all26_input_accounting.csv'))
de_model<-function(dd,design,coef){
 stopifnot(qr(design)$rank==ncol(design));dd<-estimateDisp(dd,design);fit<-glmQLFit(dd,design)
 z<-glmQLFTest(fit,coef=coef)$table
 z$gene<-rownames(z);z$rank<-sign(z$logFC)*sqrt(z$F);z$FDR<-p.adjust(z$PValue,'BH');z
}
models<-list(HF_vs_Donor=list(design=model.matrix(~HF,m),coef=2),CD127_continuous=list(design=model.matrix(~protein_z,m),coef=2),CD127_HF_adjusted=list(design=model.matrix(~HF+protein_z,m),coef=3))
for(n in names(models)){
 z<-de_model(d,models[[n]]$design,models[[n]]$coef)
 fwrite(z,file.path(tab,paste0('T07_edgeR_',n,'.csv')))
 cat('DONE MODEL',n,'genes',nrow(z),'\n');flush.console()
}
# Patient leave-one-out effect direction, not 25 extra independent validations.
loo<-matrix(NA_real_,nrow(d),ncol(d),dimnames=list(rownames(d),m$sample_batch))
for(i in seq_len(ncol(d))){
 dx<-calcNormFactors(d[,-i,keep.lib.sizes=FALSE]);mi<-m[-i,]
 z<-de_model(dx,model.matrix(~HF,mi),2);loo[,i]<-z$rank[match(rownames(d),z$gene)]
 cat('LOO',i,'/',ncol(d),'\n');flush.console()
}
fwrite(data.frame(gene=rownames(loo),loo,check.names=FALSE),file.path(tab,'T08_HF_leave_one_out_gene_ranks.csv.gz'),compress='gzip')
saveRDS(list(counts=pb,keep=keep,primary_metadata=m),file.path(run,'inputs/C2_patient_counts_and_design.rds'))
write_json(list(status='PASS',C2=2153,primary_C2=2148,patients_all=26,patients_primary=25,genes=nrow(pb),expressed_genes=sum(keep),sum_integer_counts=sum(pb),aggregation_parity=TRUE,models=names(models),LOO_models=25),file.path(run,'pseudobulk_done.json'),pretty=TRUE,auto_unbox=TRUE)
cat('PSEUDOBULK COMPLETE\n')
