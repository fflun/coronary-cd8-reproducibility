Sys.setlocale('LC_CTYPE','English_United States.utf8')
Sys.setenv(OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,MKL_NUM_THREADS=1)
root<-'C:/Users/CYZ20/Documents/\u5355\u7ec6\u80de\u6d4b\u5e8f'
run<-normalizePath(commandArgs(TRUE)[2])
.libPaths(c('C:/Users/CYZ20/Documents/Codex/2026-10-15/task-2/ADT_CAI_02_runtime/R-library',file.path(root,'results/HUMAN_GSE253902_RNA_ADT_COMPETING_PHENOTYPE_01_v1/run01/R-library'),'C:/Users/CYZ20/AppData/Local/R/win-library/4.6',.libPaths()))
library(Matrix);library(jsonlite)
cfg<-fromJSON(file.path(run,'config.json'));i<-as.integer(commandArgs(TRUE)[1]);pat<-cfg$patients[i]
out<-file.path(run,'patients',pat);dir.create(out,recursive=TRUE,showWarnings=FALSE)
stopifnot(!file.exists(file.path(out,'complete.json')),fromJSON(file.path(run,'preflight.json'))$status=='PREFLIGHT_PASS')
sink(file.path(out,'execution.log'),split=TRUE)
wj<-function(x,n)write_json(x,file.path(out,n),pretty=TRUE,auto_unbox=TRUE,na='null')
tab<-function(x,n)write.csv(x,file.path(out,n),row.names=FALSE,na='NA')
gz<-function(x,n){co<-gzfile(file.path(out,n),'wt',encoding='UTF-8');write.csv(x,co,row.names=FALSE,na='NA');close(co)}
wj(list(status='READING_REAL_EXPRESSION',patient=pat,time=format(Sys.time(),tz='UTC'),pid=Sys.getpid()),'started.json')
for(f in list.files(file.path(run,'sources'),pattern='^ThresholdR_R_.*R$',full.names=TRUE))source(f,encoding='UTF-8')
cells<-read.csv(gzfile(file.path(out,'cell_values_scores.csv.gz')),check.names=FALSE)
fd<-read.csv(gzfile(file.path(out,'fit_population_CLR.csv.gz')),check.names=FALSE)
fitdata<-fd[,names(c(cfg$core_ADT,cfg$reference_ADT)),drop=FALSE]
stopifnot(nrow(cells)==cfg$expected[i])
bic<-calculateBIC(fitdata,3);kl<-tryCatch(get_k_list(bic,names(cfg$reference_ADT)),error=function(e){cat('K_LIST_ERROR',conditionMessage(e),'\n');list()})
bt<-do.call(rbind,lapply(names(bic),function(m){v<-bic[[m]];if(length(v)!=3)v<-rep(NA,3);data.frame(patient=pat,marker=m,BIC1=v[1],BIC2=v[2],BIC3=v[3],BIC2_gt_1=v[2]>v[1],eligible2=2%in%kl[[m]],eligible3=3%in%kl[[m]])}));tab(bt,'BIC.csv')
cutroots<-function(mu,sd,w){
 o<-order(mu);mu<-mu[o];sd<-sd[o];w<-w[o]
 aa<-1/(2*sd[2]^2)-1/(2*sd[1]^2);bb<-mu[1]/sd[1]^2-mu[2]/sd[2]^2;cc<-log(w[1]/sd[1])-log(w[2]/sd[2])-mu[1]^2/(2*sd[1]^2)+mu[2]^2/(2*sd[2]^2)
 roots<-if(abs(aa)<1e-12){if(abs(bb)>1e-12)-cc/bb else numeric()}else if(bb^2-4*aa*cc>=0)(-bb+c(-1,1)*sqrt(bb^2-4*aa*cc))/(2*aa) else numeric()
 roots<-roots[is.finite(roots)&roots>mu[1]&roots<mu[2]];if(length(roots)==1)roots else NA_real_
}
rows<-list();fits<-list();nr<-0
add<-function(m,method,k,kind,t,eligible,fit,scale='CLR_ln',native=NA_real_){
 vv<-fitdata[[m]];if(scale=='CLR_log2')vv<-vv/log(2)
 valid<-length(t)==1&&is.finite(t)&&t>min(vv)&&t<max(vv)
 nr<<-nr+1;rows[[nr]]<<-data.frame(patient=pat,marker=m,method=method,k=k,kind=kind,threshold=if(length(t)==1)t else NA_real_,scale=scale,threshold_CLR_ln=if(length(t)==1)t*ifelse(scale=='CLR_log2',log(2),1)else NA_real_,native_value=native,native_BIC_eligible=eligible,within_observed_range=valid,n_fit=length(vv),status=if(is.null(fit))'FIT_FAILED' else if(valid)'MODEL_GATE_NOT_VALIDATED_NEGATIVE'else'NO_VALID_INTERIOR_GATE')
}
for(m in names(cfg$core_ADT)){
 for(k in 2:3){
  key<-paste(m,k,sep='_');ff<-tryCatch(fit_k(fitdata,setNames(list(k),m),epsilon=.01,maxit=1000,maxrestarts=10,seed=42),error=function(e){cat('FIT_ERROR',key,conditionMessage(e),'\n');NULL})
  fit<-if(!is.null(ff)&&length(ff[[m]]))ff[[m]][[1]]else NULL;fits[[paste0('TR_',key)]]<-fit
  native<-tryCatch(get_thresholds(ff,setNames(list(k),m)),error=function(e)NULL)
  if(!is.null(fit)&&length(fit$mu)==k){
   o<-order(fit$mu);mu<-fit$mu[o];sd<-fit$sigma[o];w<-fit$lambda[o]
   add(m,'ThresholdR',k,'2SD',mu[1]+2*sd[1],k%in%kl[[m]],fit)
   add(m,'ThresholdR',k,'3SD',mu[1]+3*sd[1],k%in%kl[[m]],fit,native=if(!is.null(native))native[[if(k==2)'bi_thr'else'tri_thr1']]else NA)
   add(m,'ThresholdR',k,'intersection',cutroots(mu[1:2],sd[1:2],w[1:2]),k%in%kl[[m]],fit,native=if(!is.null(native))native[[if(k==2)'bi_cut'else'tri_cut1']]else NA)
   if(k==3){add(m,'ThresholdR',k,'upper_intersection',cutroots(mu[2:3],sd[2:3],w[2:3]),k%in%kl[[m]],fit,native=if(!is.null(native))native$tri_cut2 else NA);add(m,'ThresholdR',k,'middle_3SD',mu[2]+3*sd[2],k%in%kl[[m]],fit)}
  }else for(kind in c('2SD','3SD','intersection'))add(m,'ThresholdR',k,kind,NA_real_,k%in%kl[[m]],NULL)
 }
 set.seed(42);vm<-tryCatch(mixtools::normalmixEM(fitdata[[m]]/log(2),k=2,epsilon=1e-8,maxit=1000,maxrestarts=10,verb=FALSE),error=function(e){cat('VALLEJO_ERROR',m,conditionMessage(e),'\n');NULL})
 fits[[paste0('Vallejo_',m)]]<-vm
 add(m,'Vallejo',2,'intersection',if(!is.null(vm))cutroots(vm$mu,vm$sigma,vm$lambda)else NA_real_,NA,vm,'CLR_log2')
}
tt<-do.call(rbind,rows);tab(tt,'thresholds.csv');saveRDS(fits,file.path(out,'all_fits.rds'));saveRDS(bic,file.path(out,'BIC_native.rds'))
params<-list();for(n in names(fits)){ff<-fits[[n]];if(!is.null(ff))params[[n]]<-data.frame(patient=pat,fit=n,component=seq_along(ff$mu),mu=ff$mu,sd=ff$sigma,lambda=ff$lambda,loglik_original=ff$loglik,iterations=length(ff$all.loglik)-1,convergence_delta_original=if(length(ff$all.loglik)>1)abs(tail(diff(ff$all.loglik),1))else NA)}
tab(do.call(rbind,params),'mixture_parameters.csv')
wj(list(status='PATIENT_COMPLETE',patient=pat,target=nrow(cells),fit_population=nrow(fitdata),raw_ADT_exact=TRUE,raw_RNA_total_exact=TRUE,CLR_exact=TRUE,barcode_exact=TRUE,programs=length(cfg$old_programs)+length(cfg$discovery_programs),threshold_rows=nrow(tt),time=format(Sys.time(),tz='UTC')),'complete.json')
cat('PATIENT_COMPLETE',pat,'\n');sink()
