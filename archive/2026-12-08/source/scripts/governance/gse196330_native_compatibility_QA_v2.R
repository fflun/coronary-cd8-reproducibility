Sys.setlocale('LC_ALL','.UTF-8')
out<-'results/HUMAN_FIXED19_INDEPENDENT_ANCHOR_RESOURCE_FIT_01_supplement_v2';run<-file.path(out,'run01')
.libPaths(c(file.path(out,'R_library'),.libPaths()))
library(jsonlite)
pp<-read.csv(file.path(run,'Fig3d_plot_data.csv'));inp<-readRDS(file.path(run,'selected_work_input.rds'))
checks<-list();k<-1
add<-function(test,ok,detail=''){checks[[k]]<<-data.frame(check=test,PASS=ok,detail=detail);k<<-k+1}
for(name in c('Fig3d_all_comparisons_classical_v2a.csv','fixed19_pooled_cell_benchmark_classical_v2a.csv')){
 tab<-read.csv(file.path(out,name),check.names=FALSE)
 for(i in seq_len(nrow(tab))){
  r<-tab[i,]
  if('marker'%in%names(r)){
   a<-pp$value[pp$marker==r$marker&pp$modality==r$modality&pp$label==r$label1]
   b<-pp$value[pp$marker==r$marker&pp$modality==r$modality&pp$label==r$label2]
  }else{
   a<-inp$yy[r$gene,which(inp$md$label==r$label1)];b<-inp$yy[r$gene,which(inp$md$label==r$label2)]
  }
  native<-suppressWarnings(wilcox.test(a,b,exact=FALSE,correct=0))
  ranks<-rank(c(a,b));W<-sum(ranks[seq_along(a)])-length(a)*(length(a)+1)/2
  tt<-table(c(a,b));N<-length(a)+length(b);sdW<-sqrt(length(a)*length(b)/12*((N+1)-sum(tt^3-tt)/(N*(N-1))))
  z<-W-length(a)*length(b)/2;z<-(z-sign(z)*.5)/sdW
  stable<-2*pnorm(-abs(z))
  add(paste(name,i,'U'),abs(unname(native$statistic)-r$U_classical)<1e-9)
  add(paste(name,i,'stable_tail'),isTRUE(all.equal(stable,r$p_classical_stable,tolerance=1e-9)))
 }
}
mast<-read.csv(file.path(run,'fixed19_MAST_batch_one_vs_rest.csv'));xx<-inp$xx;md<-inp$md
for(i in seq_len(nrow(mast))){
 r<-mast[i,];a<-which(!is.na(md$label)&md$label==r$label);b<-which(!is.na(md$label)&md$label!=r$label)
 fc<-log2((sum(expm1(xx[r$gene,a]))+1)/length(a))-log2((sum(expm1(xx[r$gene,b]))+1)/length(b))
 pass<-max(mean(xx[r$gene,a]>0),mean(xx[r$gene,b]>0))>=.1&&abs(fc)>=.3
 if(r$status=='TESTED')add(paste('MAST_FC',r$label,r$gene),abs(fc-r$avg_log2FC)<1e-9)
 add(paste('MAST_filter',r$label,r$gene),pass==(r$status=='TESTED'))
}
res<-do.call(rbind,checks);write.csv(res,file.path(out,'native_compatibility_QA.csv'),row.names=FALSE)
write_json(list(checks=nrow(res),PASS=sum(res$PASS),FAIL=sum(!res$PASS),model_rerun=FALSE),file.path(out,'native_compatibility_QA_receipt.json'),auto_unbox=TRUE,pretty=TRUE)
stopifnot(all(res$PASS));cat('NATIVE_COMPATIBILITY_QA_PASS',nrow(res),'\n')
