# Descriptive RNA/TCR join and official STARTRAC; no patient-level hypothesis tests.
finalize_cd8<-function(state_labels,state_notes){
 library(Seurat);library(jsonlite);library(ggplot2);library(patchwork)
 o<-readRDS("objects/CD8_SUBSET.rds")
 cl<-as.character(o$seurat_clusters)
 stopifnot(setequal(unique(cl),names(state_labels)))
 o$CD8_state<-unname(state_labels[cl])
 notes<-data.frame(cluster=names(state_labels),state=unname(state_labels),reason=unname(state_notes[names(state_labels)]))
 write.csv(notes,"tables/CD8_STATE_REVIEW.csv",row.names=FALSE)
 b<-read.csv("tables/TCR_ALL_RNA_BRIDGE.csv",stringsAsFactors=FALSE)
 b<-b[match(colnames(o),b$author_cell_key),];stopifnot(!anyNA(b$author_cell_key),identical(b$author_cell_key,colnames(o)))
 eligible<-tolower(as.character(b$paired_candidate))=="true"
 filtered<-tolower(as.character(b$filtered_vdj))=="true"
 z<-cbind(data.frame(cell=colnames(o),CD8_cluster=cl,CD8_state=o$CD8_state,
                    nCount_RNA=o$nCount_RNA,nFeature_RNA=o$nFeature_RNA,percent_mt=o$computed_percent_mt),b)
 z$paired_primary<-eligible
 sizes<-table(z$paired_clone_id[eligible]);beta_sizes<-table(z$trb_clone_id[eligible])
 z$paired_clone_size<-0L;z$trb_clone_size<-0L
 z$paired_clone_size[eligible]<-as.integer(sizes[z$paired_clone_id[eligible]])
 z$trb_clone_size[eligible]<-as.integer(beta_sizes[z$trb_clone_id[eligible]])
 z$expanded<-eligible & z$paired_clone_size>=2
 z$clone_category<-ifelse(!eligible,"No reliable paired TCR",ifelse(z$paired_clone_size==1,"Singleton",
                           ifelse(z$paired_clone_size<5,"2-4 cells","5+ cells")))
 # Co-detection is descriptive evidence, never a single-gene CD8/Tpex inclusion gate.
 panel<-intersect(c("CD3D","CD3E","TRAC","CD8A","CD8B","CD4","TCF7","LEF1","CCR7","SELL","IL7R",
                    "PDCD1","TOX","TIGIT","LAG3","HAVCR2","CXCL13","ENTPD1","CCL5","NKG7","GZMK","PRF1",
                    "MKI67","LST1","FCER1G","TRDC"),rownames(o))
 ex<-as.data.frame(t(as.matrix(GetAssayData(o,layer="counts")[panel,,drop=FALSE])))
 ex<-cbind(cell=rownames(ex),CD8_state=o$CD8_state,ex)
 stopifnot(all(c("TCF7","PDCD1","TOX","LEF1","CCR7") %in% names(ex)))
 write.csv(ex,"tables/CD8_MARKER_RAW_COUNTS.csv",row.names=FALSE)
 codet<-do.call(rbind,lapply(sort(unique(o$CD8_state)),function(s){
   a<-ex[ex$CD8_state==s,]
   data.frame(state=s,RNA_cells=nrow(a),TCF7_detected=sum(a$TCF7>0),
              TCF7_PDCD1_codetected=sum(a$TCF7>0 & a$PDCD1>0),
              TCF7_TOX_codetected=sum(a$TCF7>0 & a$TOX>0),
              TCF7_PDCD1_TOX_codetected=sum(a$TCF7>0 & a$PDCD1>0 & a$TOX>0),
              TCF7_LEF1_CCR7_codetected=sum(a$TCF7>0 & a$LEF1>0 & a$CCR7>0))
 }))
 write.csv(codet,"tables/CD8_TCF7_CHECKPOINT_CODETECTION.csv",row.names=FALSE)
 for(n in c("paired_primary","paired_clone_id","trb_clone_id","paired_clone_size","expanded","clone_category"))o[[n]]<-z[[n]]
 saveRDS(o,"objects/CD8_ANNOTATED_TCR.rds")
 write.csv(z,"tables/CD8_RNA_TCR_METADATA.csv",row.names=FALSE)
 states<-sort(unique(z$CD8_state))
 coverage<-do.call(rbind,lapply(states,function(s){
   i<-z$CD8_state==s;j<-i & eligible;n<-sum(i);p<-sum(j);e<-sum(z$expanded[i])
   data.frame(state=s,RNA_CD8=n,filtered_VDJ=sum(filtered[i]),paired_CD8=p,
              coverage_percent=100*p/n,expanded_cells=e,expanded_percent_paired=if(p)100*e/p else NA_real_,
              unique_paired_clones=length(unique(z$paired_clone_id[j])),
              double_alpha_paired=sum(tolower(as.character(z$double_alpha[j]))=="true"),
              multi_beta_RNA=sum(tolower(as.character(z$multi_beta[i]))=="true"),small_paired_denominator=p<20)
 }))
 write.csv(coverage,"tables/CD8_STATE_TCR_COVERAGE.csv",row.names=FALSE)
 clone_table<-function(key,size_col){
   ids<-unique(z[[key]][eligible])
   do.call(rbind,lapply(ids,function(id){
     a<-z[eligible & z[[key]]==id,]
     data.frame(clone_id=id,n_cells=nrow(a),n_states=length(unique(a$CD8_state)),
                states=paste(sort(unique(a$CD8_state)),collapse=";"),
                state_counts=paste(names(table(a$CD8_state)),as.integer(table(a$CD8_state)),sep=":",collapse=";"),
                cells=paste(a$cell,collapse=";"))
   }))
 }
 ct<-clone_table("paired_clone_id","paired_clone_size")
 bt<-clone_table("trb_clone_id","trb_clone_size")
 write.csv(ct,"tables/PAIRED_CD8_CLONES.csv",row.names=FALSE)
 write.csv(bt,"tables/TRB_SENSITIVITY_CD8_CLONES.csv",row.names=FALSE)
 shared<-do.call(rbind,lapply(states,function(a)do.call(rbind,lapply(states,function(b){
   ca<-unique(z$paired_clone_id[eligible & z$CD8_state==a]);cb<-unique(z$paired_clone_id[eligible & z$CD8_state==b])
   n<-length(intersect(ca,cb));den<-length(union(ca,cb))
   data.frame(stateA=a,stateB=b,shared_clones=n,jaccard=if(den)n/den else NA_real_)
 }))))
 write.csv(shared,"tables/PAIRED_STATE_SHARING.csv",row.names=FALSE)
 # Full denominator ledger: missing TCR does not remove RNA CD8 cells.
 ledger<-read.csv("tables/RNA_COUNT_QC_RECONCILIATION.csv",stringsAsFactors=FALSE)
 df<-read.csv("tables/QC_PASS_DOUBLET_LABELS.csv",row.names=1)
 ac<-read.csv("tables/ALLCELL_ANNOTATED_METADATA.csv",row.names=1)
 tc<-read.csv("tables/T_SUBSET_ANNOTATED_METADATA.csv",row.names=1)
 key<-ledger$author_cell_key
 ledger$DF_primary<-df$DF_primary[match(key,rownames(df))]
 ledger$allcell_type<-ac$allcell_type[match(key,rownames(ac))]
 ledger$T_lineage_annotation<-tc$T_annotation[match(key,rownames(tc))]
 ledger$CD8_state<-z$CD8_state[match(key,z$cell)]
 ledger$final_stage<-ifelse(!(ledger$computed_nFeature>800 & ledger$computed_nFeature<6000 & ledger$computed_percent_mt<10),
                           "QC_fail",ifelse(ledger$DF_primary=="Doublet","DoubletFinder",
                           ifelse(!is.na(ledger$CD8_state),"CD8_RNA",
                           ifelse(!is.na(ledger$T_lineage_annotation),"Non_CD8_or_ambiguous_T","Non_T_lineage"))))
 write.csv(ledger,"tables/ALL_RNA_EXCLUSION_LEDGER.csv",row.names=FALSE)
 stopifnot(nrow(z)==sum(ledger$final_stage=="CD8_RNA"),sum(coverage$RNA_CD8)==nrow(z),
           sum(coverage$paired_CD8)==sum(eligible),sum(ct$n_cells)==sum(eligible),
           !anyDuplicated(z$cell))
 write_json(list(status="PASS",RNA_rows=nrow(ledger),CD8_rows=nrow(z),paired_CD8=sum(eligible),
                 ledger=as.list(table(ledger$final_stage))),"receipts/DENOMINATOR_QA.json",auto_unbox=TRUE,pretty=TRUE,digits=NA)
 # Keep unmodified official core sources and independent compatibility adapter.
 library(methods);library(plyr);library(data.table)
 sys.source("sources/STARTRAC/R/functions.R",envir=.GlobalEnv)
 sys.source("sources/STARTRAC/R/startrac.R",envir=.GlobalEnv)
 source("code/gse222318_startrac_interface.R")
 stinput<-data.frame(Cell_Name=z$cell[eligible],clone.id=z$paired_clone_id[eligible],
                     patient="AZ-AT3",majorCluster=z$CD8_state[eligible],loc="Intima-medium")
 write.csv(stinput,"tables/STARTRAC_INPUT.csv",row.names=FALSE)
 st<-Startrac.run(stinput,proj="AZ-AT3",cores=1,n.perm=NULL,verbose=1)
 write.csv(st@cluster.data,"tables/STARTRAC_CLUSTER_RAW.csv",row.names=FALSE)
 write.csv(st@pIndex.tran,"tables/STARTRAC_PAIRWISE_SHARING_RAW.csv")
 write.csv(st@objects[[1]]@clonotype.data,"tables/STARTRAC_CLONE_RAW.csv",row.names=FALSE)
 saveRDS(st,"objects/STARTRAC.rds")
 # Raw package tables retain migration output for audit; report it as not applicable.
 caption<-"GSE222318 AZ-AT3; one donor; unit=cells/clones. Seurat5.5.1, DoubletFinder2.0.6. Descriptive, no group test."
 p<-DimPlot(o,group.by="CD8_state",label=TRUE,repel=TRUE)+ggtitle("CD8 RNA states")+labs(caption=caption)
 for(ext in c("png","pdf"))ggsave(paste0("figures/04_CD8_states.",ext),p,width=10,height=7,dpi=220)
 p<-DimPlot(o,group.by="clone_category",cols=c("2-4 cells"="#3182bd","5+ cells"="#de2d26",
             "No reliable paired TCR"="#c7c7c7","Singleton"="#74c476"))+ggtitle("Observed paired TCR clone sizes within CD8")+labs(caption=caption)
 for(ext in c("png","pdf"))ggsave(paste0("figures/05_CD8_clone_size.",ext),p,width=10,height=7,dpi=220)
 p1<-ggplot(coverage,aes(x=state,y=coverage_percent))+geom_col(fill="#3182bd")+
   geom_text(aes(label=paste0(paired_CD8,"/",RNA_CD8)),vjust=-.4,size=3)+ylim(0,110)+coord_flip()+
   labs(x=NULL,y="Paired TCR / RNA CD8 (%)",title="TCR coverage")
 p2<-ggplot(coverage,aes(x=state,y=expanded_percent_paired))+geom_col(fill="#de2d26")+
   geom_text(aes(label=paste0(expanded_cells,"/",paired_CD8)),vjust=-.4,size=3)+ylim(0,110)+coord_flip()+
   labs(x=NULL,y="Expanded / paired CD8 (%)",title="Observed expansion (clone size >=2)")
 p<-(p1/p2)+plot_annotation(caption=caption)
 for(ext in c("png","pdf"))ggsave(paste0("figures/06_coverage_expansion.",ext),p,width=11,height=10,dpi=220)
 p<-ggplot(shared,aes(x=stateA,y=stateB,fill=shared_clones))+geom_tile(color="white")+
   geom_text(aes(label=shared_clones),size=3)+scale_fill_gradient(low="white",high="#08519c")+
   theme_minimal()+theme(axis.text.x=element_text(angle=35,hjust=1))+
   labs(x=NULL,y=NULL,fill="Clones",title="Paired clone overlap across CD8 states",
        caption=paste(caption,"Diagonal = within-state unique clones. Sharing does not establish direction."))
 for(ext in c("png","pdf"))ggsave(paste0("figures/07_state_sharing.",ext),p,width=11,height=9,dpi=220)
 top<-head(ct[order(-ct$n_cells,ct$clone_id),],15)
 p<-ggplot(top,aes(x=reorder(substr(clone_id,nchar(clone_id)-7,nchar(clone_id)),n_cells),y=n_cells,fill=n_states>1))+
   geom_col()+coord_flip()+theme_minimal()+labs(x="Paired clone ID suffix",y="CD8 cells",fill="Shared states",
                                              title="Largest observed paired CD8 clones",caption=caption)
 for(ext in c("png","pdf"))ggsave(paste0("figures/08_top_clones.",ext),p,width=9,height=7,dpi=220)
 sd<-st@cluster.data
 sdlong<-rbind(data.frame(state=sd$majorCluster,metric="STARTRAC-expa",value=sd$expa),
               data.frame(state=sd$majorCluster,metric="STARTRAC-tran (shared-state entropy)",value=sd$tran))
 p<-ggplot(sdlong,aes(x=state,y=value))+geom_col(fill="#756bb1")+coord_flip()+
   facet_wrap(~metric,scales="free_x")+theme_minimal()+
   labs(x=NULL,y="Index",title="Official STARTRAC descriptive indices",
        caption="AZ-AT3 paired CD8; Startrac0.1.0 commit97ca769. One donor/location; no permutation P; no direction inference.")
 for(ext in c("png","pdf"))ggsave(paste0("figures/09_STARTRAC_indices.",ext),p,width=13,height=6,dpi=220)
 writeLines(capture.output(sessionInfo()),"reports/FINAL_SESSIONINFO.txt")
 summary<-list(status="PASS",sample="AZ-AT3",RNA_initial=nrow(ledger),RNA_QC=nrow(df),
               primary_singlets=nrow(ac),T_subset=nrow(tc),RNA_CD8=nrow(z),paired_CD8=sum(eligible),
               expanded_paired_cells=sum(z$expanded),paired_clones=nrow(ct),
               expanded_paired_clones=sum(ct$n_cells>=2),cross_state_paired_clones=sum(ct$n_states>=2),
               largest_paired_clone=max(ct$n_cells),TRB_sensitivity_clones=nrow(bt),
               TRB_sensitivity_expanded_cells=sum(z$trb_clone_size>=2),
               states=as.list(table(z$CD8_state)),time=as.character(Sys.time()),
               scientific_scope="Single-donor descriptive RNA state and TCR association; no direction or antigen claim")
 write_json(summary,"receipts/FINAL_COMPLETE.json",auto_unbox=TRUE,pretty=TRUE,digits=NA)
}
