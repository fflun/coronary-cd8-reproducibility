# Scheduling only. Every rank job contains all cells in one frozen cohort.
.worker_trace<-list()
trace_apply<-function(X,FUN,stage,keys=as.character(X),workers=4L) {
  stopifnot(workers %in% c(1L,4L),length(X)==length(keys))
  ans<-parallel::mclapply(seq_along(X),function(j){
    data.table::setDTthreads(1L)
    start<-as.numeric(Sys.time());value<-FUN(X[[j]]);end<-as.numeric(Sys.time())
    workload<-if(is.data.frame(value)||is.matrix(value))nrow(value) else if(is.list(value))sum(vapply(value,length,0L)) else length(value)
    list(value=value,trace=data.table::data.table(stage=stage,job=j,job_key=keys[j],pid=Sys.getpid(),start_epoch=start,end_epoch=end,output_workload=workload,internal_threads=data.table::getDTthreads(),scheduled_workers=workers))
  },mc.cores=workers,mc.preschedule=TRUE,mc.set.seed=FALSE)
  stopifnot(!any(vapply(ans,inherits,TRUE,'try-error')))
  .worker_trace[[length(.worker_trace)+1L]]<<-data.table::rbindlist(lapply(ans,`[[`,'trace'))
  lapply(ans,`[[`,'value')
}
parallel_trace<-function()data.table::rbindlist(.worker_trace)
parallel_overlap<-function() {
  t<-parallel_trace()[output_workload>0&scheduled_workers==4L]
  if(nrow(t)<2L)return(FALSE)
  any(vapply(seq_len(nrow(t)),function(i)any(t$pid!=t$pid[i]&t$start_epoch<t$end_epoch[i]&t$end_epoch>t$start_epoch[i]),TRUE))
}
parallel_rank<-function(small,dataset,workers=4L,block_size=32L) {
  ds<-sort(unique(dataset));ordered<-sort(rownames(small));blocks<-split(ordered,ceiling(seq_along(ordered)/block_size))
  jobs<-list()
  for(d in ds)for(b in seq_along(blocks))jobs[[length(jobs)+1L]]<-list(dataset=d,genes=blocks[[b]],block=b)
  parts<-trace_apply(seq_along(jobs),function(j){
    z<-jobs[[j]];ix<-which(dataset==z$dataset)
    t(apply(small[z$genes,ix,drop=FALSE],1,function(v)(rank(v,ties.method='average')-.5)/length(v)))
  },stage='rank_complete_cohort_gene_blocks',keys=vapply(jobs,function(z)paste(z$dataset,z$block,sep='::'),''),workers=workers)
  setNames(lapply(ds,function(d){
    ids<-which(vapply(jobs,function(z)z$dataset==d,TRUE));m<-do.call(rbind,parts[ids]);m[rownames(small),,drop=FALSE]
  }),ds)
}
