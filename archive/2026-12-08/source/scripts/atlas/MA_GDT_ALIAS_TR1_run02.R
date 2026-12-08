options(stringsAsFactors=FALSE,warn=1)
Sys.setenv(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
B<-'/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1'
O<-file.path(B,'results/MA_GDT_ALIAS_TR1_v1/run02');C<-file.path(O,'control');D<-file.path(O,'tables')
.libPaths(c(file.path(B,'results/MA_S1_v1/run01/report/task_library'),.libPaths()))
suppressPackageStartupMessages({library(SeuratObject);library(Matrix);library(UCell);library(digest)})
data.table::setDTthreads(1);set.seed(20260907)
stopifnot(!dir.exists(D));dir.create(D)
wr<-function(x,n)write.csv(x,file.path(D,paste0(n,'.csv')),row.names=FALSE,na='NA')
sha<-function(p)digest::digest(file=p,algo='sha256',serialize=FALSE)
rd<-function(n)read.csv(file.path(C,n),check.names=FALSE)
im<-rd('input_manifest.csv');im$pre_sha256<-vapply(im$remote_path,sha,'');stopifnot(all(im$pre_sha256==im$sha256))
stopifnot(as.character(packageVersion('UCell'))=='2.14.0')
d<-rd('all_cell_membership.csv');wf<-rd('thresholds_and_working_flags.csv')
stopifnot(nrow(d)==15593,nrow(wf)==1757,!anyDuplicated(d$cell_key),!anyDuplicated(wf$cell_key))
cohorts<-c('Wang2023','Lavillegrand2024','Slenders2022','Cochain2018','Winkels2018')
files<-c('wang2023','lavillegrand2024','slenders2022','cochain2018','winkels2018')
names(files)<-cohorts
aliases<-list(Trdc='Trdc',Trgc1=c('Trgc1','Tcrg-C1'),Trgc2=c('Trgc2','Tcrg-C2'))
resolve<-function(m,co){
 vals<-matrix(NA_real_,3,ncol(m),dimnames=list(names(aliases),colnames(m)));meta<-list();selected<-character()
 for(g in names(aliases)){
  hit<-intersect(aliases[[g]],rownames(m));old<-g%in%rownames(m)
  if(length(hit)==2)stopifnot(identical(as.numeric(m[hit[1],]),as.numeric(m[hit[2],])))
  if(length(hit)){sel<-hit[1];vals[g,]<-as.numeric(m[sel,]);selected<-c(selected,sel)}else sel<-'NA'
  meta[[g]]<-data.frame(cohort=co,canonical=g,requested_alias=paste(aliases[[g]],collapse='|'),old_present=old,
    actual_feature=sel,present=length(hit)>0,n_detected=if(length(hit))sum(vals[g,]>0) else NA_integer_,
    n_cells=ncol(m),alias_action=if(!length(hit))'NOT_MEASURED' else if(sel==g)'CANONICAL' else 'EXACT_VERIFIED_ALIAS',duplicate_equivalent=length(hit)==2)
 }
 list(values=vals,meta=do.call(rbind,meta),selected=selected)
}
extract<-function(co){
 p<-file.path(B,'results/objects',paste0('cohort_',files[co],'_qc.rds'));obj<-readRDS(p)
 m<-LayerData(obj,assay='RNA',layer='counts');stopifnot(!anyDuplicated(rownames(m)))
 v<-resolve(m,co);keys<-paste(co,colnames(m),sep='::');old<-intersect(names(aliases),rownames(m))
 r<-data.frame(cell_key=keys,cohort=co,Trdc=v$values[1,],Trgc1=v$values[2,],Trgc2=v$values[3,],
   old_available=length(old),old_detect=if(length(old))Matrix::colSums(m[old,,drop=FALSE]>0) else NA_real_,
   corrected_available=length(v$selected),corrected_detect=if(length(v$selected))colSums(v$values>0,na.rm=TRUE) else NA_real_)
 list(rows=r,availability=v$meta)
}
cat('GDT_ONLY_START; cohort_workers=2 inner=1 no clustering or RNA program rerun\n')
z<-parallel::mclapply(cohorts,extract,mc.cores=2,mc.preschedule=FALSE)
stopifnot(!any(vapply(z,inherits,FALSE,'try-error')))
raw<-do.call(rbind,lapply(z,`[[`,'rows'));av<-do.call(rbind,lapply(z,`[[`,'availability'))
stopifnot(setequal(raw$cell_key,d$cell_key),nrow(raw)==15593)
raw<-raw[match(d$cell_key,raw$cell_key),];stopifnot(isTRUE(all.equal(as.numeric(raw$old_detect),as.numeric(d$gdt_detect_n))),all(raw$old_available==d$gdt_available_n))
newg<-raw$corrected_available>0 & raw$corrected_detect>=1
stopifnot(all(d$gdt_flag_ir1==(raw$old_available>0 & raw$old_detect>=1)))
decide<-function(g){
 nonT<-d$b_strong_ir1|d$myeloid_coherent_cell_ir1|d$stromal_strong_ir1
 t<-rep('DROP',nrow(d));t[(d$strong_t_evidence_ir1|d$borderline_t_evidence_ir1)&(nonT|!d$reliable_T_context_ir2)]<-'HOLD'
 t[d$strong_t_evidence_ir1 & d$reliable_T_context_ir2 & !nonT]<-'KEEP'
 competing<-d$cd4_flag_ir1|d$treg_strong_ir1|g|d$nk_coherent_cell_ir1|nonT
 c8<-rep('DROP',nrow(d));c8[t=='HOLD']<-'HOLD';c8[t=='KEEP'&(competing|!d$reliable_CD8_context_ir2)]<-'HOLD'
 c8[t=='KEEP'&!competing&d$reliable_CD8_context_ir2&d$cd8_detect_n>=1]<-'KEEP'
 c8[t=='KEEP'&!competing&d$reliable_CD8_context_ir2&d$cd8_detect_n==0&d$t_lineage_detect_n>=3]<-'HOLD'
 data.frame(T=t,CD8=c8)
}
old<-decide(d$gdt_flag_ir1);stopifnot(identical(old$T,d$T_status),identical(old$CD8,d$CD8_status))
new<-decide(newg)
shadow<-data.frame(cell_key=d$cell_key,cohort=d$dataset,unit=d$biological_unit,old_gdt_flag=d$gdt_flag_ir1,
 new_gdt_flag=newg,old_T=d$T_status,shadow_T=new$T,old_CD8=d$CD8_status,shadow_CD8=new$CD8,
 gdt_changed=d$gdt_flag_ir1!=newg,T_changed=d$T_status!=new$T,CD8_changed=d$CD8_status!=new$CD8,
 official_membership_modified=FALSE)
wr(raw,'gamma_counts_15593');wr(av,'gene_alias_availability');wr(shadow,'upstream_membership_shadow')
# One affected UCell axis only. Each cohort has at most 566 cells; sequential avoids nested workers.
op<-file.path(B,'results/A1_TR1_IR2_v2_run03/objects/IR2_v2_CD8.rds');ob<-readRDS(op)
stopifnot(ncol(ob)==1757,setequal(colnames(ob),wf$cell_key))
gscore<-list();s_av<-list()
for(co in cohorts){
 m<-LayerData(ob[['native_RNA']],layer=paste0('counts.',co));v<-resolve(m,co)
 ri<-match(colnames(m),raw$cell_key);stopifnot(!anyNA(ri),identical(unname(v$values),unname(t(as.matrix(raw[ri,c('Trdc','Trgc1','Trgc2')])))))
 det<-colSums(v$values>0,na.rm=TRUE);valid<-length(v$selected)==3
 if(valid){u<-ScoreSignatures_UCell(matrix=m,features=list(gdT_boundary=v$selected),maxRank=1500,ties.method='average',ncores=1,force.gc=TRUE,missing_genes='skip');score<-u[colnames(m),1];q<-as.numeric(quantile(score,.75,type=7));hi<-score>0&score>=q&det>=2}
 else {score<-rep(NA_real_,ncol(m));q<-NA_real_;hi<-rep(NA,ncol(m))}
 gscore[[co]]<-data.frame(cell_key=colnames(m),cohort=co,gdT_score_corrected=score,gdT_detect_corrected=det,
   gdT_Q75_corrected=q,gdT_high_corrected=hi,features_present=length(v$selected))
 s_av[[co]]<-v$meta
}
gs<-do.call(rbind,gscore);gs<-gs[match(wf$cell_key,gs$cell_key),];stopifnot(identical(gs$cell_key,wf$cell_key))
bp<-c('NK_boundary_high','myeloid_boundary_high','gdT_boundary_high','innate_like_boundary_high','CD4_Treg_boundary_high','IFN_response_high','IEG_stress_high','cycling_high')
oldb<-apply(wf[,bp],1,function(x)if(any(x,na.rm=TRUE))TRUE else if(anyNA(x))NA else FALSE)|wf$original_mixed|wf$Wang70
stopifnot(identical(as.logical(oldb),as.logical(wf$boundary_high)))
nh<-wf[,bp];nh$gdT_boundary_high<-gs$gdT_high_corrected
nb<-apply(nh,1,function(x)if(any(x,na.rm=TRUE))TRUE else if(anyNA(x))NA else FALSE)|wf$original_mixed|wf$Wang70
cl<-rep('NO_JOINT_WORKING_FLAG',nrow(wf));cl[is.na(wf$joint_flag)]<-'UNRESOLVED'
cl[which(wf$joint_flag & !nb)]<-'cleaner_joint_evidence';cl[which(wf$joint_flag & nb)]<-'joint_evidence_with_boundary';cl[which(wf$joint_flag & is.na(nb))]<-'UNRESOLVED'
ix<-match(wf$cell_key,shadow$cell_key)
ov<-cbind(wf[,c('cell_key','cohort','cluster','registered_unit','tissue','joint_flag','joint_class','gdT_boundary_high','boundary_high')],gs[,3:ncol(gs)],
 data.frame(boundary_high_corrected=nb,joint_class_shadow=cl,upstream_shadow_CD8=shadow$shadow_CD8[ix],
   upstream_gdt_conflict=newg[ix],shadow_entry_changed=shadow$CD8_changed[ix]))
wr(gs,'gdT_single_program_scores');wr(do.call(rbind,s_av),'CD8_alias_availability');wr(ov,'CD8_boundary_shadow')
paths<-im$remote_path;im$post_sha256<-vapply(paths,sha,'');im$pre_post_same<-im$pre_sha256==im$post_sha256
stopifnot(all(im$pre_post_same));wr(im,'input_pre_post')
wr(data.frame(check=c('15593 source closure','legacy gamma detection exact','original IR2 decision exact','1757 native source values equal','one gdT program only','old S1 boundary exact','frozen inputs unchanged'),status='PASS'),'qc_checks')
wr(data.frame(cohort=cohorts,old_gdt=vapply(cohorts,function(co)sum(shadow$old_gdt_flag[shadow$cohort==co]),0L),new_gdt=vapply(cohorts,function(co)sum(shadow$new_gdt_flag[shadow$cohort==co]),0L),
 CD8_entry_changes=vapply(cohorts,function(co)sum(shadow$CD8_changed[shadow$cohort==co]),0L),T_entry_changes=vapply(cohorts,function(co)sum(shadow$T_changed[shadow$cohort==co]),0L)),'impact_summary')
cat('SHADOW_COMPLETE; CD8 changes=',sum(shadow$CD8_changed),' T changes=',sum(shadow$T_changed),' joint flag fixed=',sum(wf$joint_flag),'\n')
capture.output(sessionInfo(),file=file.path(O,'sessionInfo.txt'))
