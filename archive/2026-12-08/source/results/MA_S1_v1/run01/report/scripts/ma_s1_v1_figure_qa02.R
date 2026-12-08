# Presentation-only clarification; no rescoring/relabeling or expression input.
suppressPackageStartupMessages(library(ggplot2))
r<-'/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1/results/MA_S1_v1/run01'
get<-function(n)read.csv(file.path(r,'tables',paste0(n,'.csv')))
f<-get('thresholds_and_working_flags');sc<-get('cell_program_scores');ss<-get('prespecified_sensitivity');ch<-get('sensitivity_cell_changes');ll<-get('leave_one_unit_out')
theme_set(theme_bw(base_size=11))
save<-function(g,n,w=14,h=8)ggsave(file.path(r,'figures',paste0(n,'_qa02.png')),g,width=w,height=h,dpi=300)
u<-get('unit_state_description');u<-u[u$program=='memory_preservation',]
u$boundary_unresolved<-vapply(u$registered_unit,function(x)sum(f$registered_unit==x&f$joint_flag&f$joint_class=='UNRESOLVED'),integer(1))
save(ggplot(u,aes(reorder(registered_unit,joint_n),joint_n))+geom_col(fill='#426B91')+geom_text(aes(label=paste0('n=',n_CD8,'; joint=',joint_n,'; boundary unresolved=',boundary_unresolved)),hjust=0,size=3)+scale_y_continuous(expand=expansion(mult=c(0,1.6)))+coord_flip()+labs(title='MA-S1 | Q75 joint flags by registered unit',subtitle='1757 frozen CD8; registered units are not independent mice; all 13 joint flags lack cleaner evidence',x='Registered unit',y='Joint flag count'),'05_registered_unit',16,12)
getix<-function(v){switch(v,PRIMARY1757=seq_len(nrow(f)),EXCLUDE70_FIXED_Q75=which(!f$Wang70),NON_WANG_FIXED_Q75=which(f$cohort!='Wang2023'),Wang_ATLO_FIXED_Q75=which(f$cohort=='Wang2023'&f$tissue=='ATLO'),Wang_PLAQUE_FIXED_Q75=which(f$cohort=='Wang2023'&f$tissue=='PLAQUE'))}
ss$boundary_unresolved<-vapply(ss$view,function(v){if(v%in%c('Q75','Q67','Q80')){z<-ch[ch$sensitivity==v,];sum(z$view_joint&z$view_class=='UNRESOLVED')}else{ix<-getix(v);sum(f$joint_flag[ix]&f$joint_class[ix]=='UNRESOLVED')}},integer(1))
save(ggplot(ss,aes(view,joint_n))+geom_col(fill='#426B91')+geom_text(aes(label=paste0('joint=',joint_n,'\nboundary unresolved=',boundary_unresolved,'\nn=',n_CD8)),vjust=-.2,size=3)+scale_y_continuous(expand=expansion(mult=c(0,.35)))+theme(axis.text.x=element_text(angle=35,hjust=1))+labs(title='MA-S1 | predeclared sensitivity views',subtitle='Q75 primary unchanged; core-rule unknown n=0 is distinct from unresolved boundary classification',x=NULL,y='Joint flag count'),'07_sensitivity',15,8)
ll$boundary_unresolved<-vapply(seq_len(nrow(ll)),function(i){ix<-which(f$cohort==ll$cohort[i]&f$registered_unit!=ll$removed_unit[i]);sum(f$joint_flag[ix]&f$joint_class[ix]=='UNRESOLVED')},integer(1))
save(ggplot(ll,aes(cohort,joint_n))+geom_col(fill='#426B91')+geom_text(aes(label=ifelse(status=='NOT_APPLICABLE_NO_JOINT_FLAG','N/A: no primary joint',paste0('joint=',joint_n,'; n=',n_CD8,'\nboundary unresolved=',boundary_unresolved))),vjust=-.3,size=3)+scale_y_continuous(expand=expansion(mult=c(0,.3)))+labs(title='MA-S1 | leave-top-joint-unit-out',subtitle='Fixed thresholds; no refit; registered-unit description, not independent replication',x=NULL,y='Remaining joint flag count'),'07_leave_one_unit_out',14,7)
m<-get('marker_detection_expression');genes<-unique(m$gene)
for(co in unique(m$cohort)){
 z<-m[m$cohort==co,];z$gene<-factor(z$gene,levels=genes);ns<-unique(z[,c('cluster','n_CD8')]);labs<-setNames(paste0(ns$cluster,' (n=',ns$n_CD8,')'),ns$cluster)
 save(ggplot(z,aes(gene,factor(cluster)))+geom_point(data=z[z$n_measured>0,],aes(size=detection_fraction,color=mean_display_expression))+geom_point(data=z[z$n_measured==0,],shape=4,size=1.5,color='grey50')+scale_y_discrete(labels=labs)+scale_color_viridis_c()+scale_size(range=c(0,5),limits=c(0,1))+theme(axis.text.x=element_text(angle=90,hjust=1,vjust=.5,size=8))+labs(title=paste('MA-S1 | native marker DotPlot |',co),subtitle='Cross = NOT_MEASURED; measured zero = zero-size dot. Size = detected fraction; color = full-native log1p normalized mean.',x='Frozen mouse markers',y='Inherited cluster (cell n)'),paste0('03_DotPlot_',co),22,6)
}
write.csv(u,file.path(r,'tables/unit_boundary_disposition.csv'),row.names=FALSE)
write.csv(ss,file.path(r,'tables/sensitivity_boundary_disposition.csv'),row.names=FALSE)
cat('PRESENTATION QA02 COMPLETE: no scores, thresholds, membership or original figures overwritten\n')
