# Single SYNTHETIC end-to-end run of the candidate's exact scoring/effect block.
# Never source candidate/main, never read a human expression matrix or RDS.
suppressPackageStartupMessages({library(data.table);library(jsonlite)})
setDTthreads(1L)
out<-'results/HUMAN_CD8_BIOLOGY_01_v1/e2e_ir1_preflight01'
source('scripts/atlas/HUMAN_CD8_BIOLOGY_01_e2e_core_v1.R',encoding='UTF-8')
ast<-parse('scripts/atlas/HUMAN_CD8_BIOLOGY_01_executor_e2e_candidate_v1.R',encoding='UTF-8')
assignment<-function(x,n)is.call(x)&&identical(x[[1]],as.name('<-'))&&identical(x[[2]],as.name(n))
fun<-function(a,n)Filter(function(x)assignment(x,n),as.list(a))[[1]][[3]]
exprs<-as.list(fun(ast,'main')[[3]])[-1]
capture<-list();tests<-list()
write<-function(x,n){capture[[n]]<<-copy(x);fwrite(x,file.path(out,'tables',paste0(n,'.csv')),na='NA')}
check<-function(x,n){tests[[length(tests)+1L]]<<-data.table(test=n,expected='TRUE',observed=paste(as.character(x),collapse=';'),passed=isTRUE(x));if(!isTRUE(x))stop(n)}
# Assert p_join byte-level AST unchanged; old 13 true fixtures are reused, not rerun.
prior<-parse('scripts/atlas/HUMAN_CD8_BIOLOGY_01_executor_run04_v1.R',encoding='UTF-8')
check(identical(fun(ast,'p_join'),fun(prior,'p_join')),'PKEY function AST unchanged')
oldfixtures<-fread('results/HUMAN_CD8_BIOLOGY_01_v1/run04/logs/PKEY_fixture_results.csv')
check(nrow(oldfixtures)==13&&all(oldfixtures$pass),'reuse 13 protected PKEY passes')
unitnames<-c('sample20','sample22',paste0('w',3:8),'fragment','missing_ref','missing_target','lib1','lib2','lib3','pool1')
cells<-rbindlist(lapply(seq_along(unitnames),function(k){
 ds<-if(k<=11)'GSE314596' else if(k<=14)'GSE198750' else 'GSE184073'
 nt<-if(k==11)0L else 3L;nr<-if(k==10)0L else 5L;n<-nt+nr
 cl<-rep('0',n);if(k==9)cl<-c('0','1','1','0','2','2','2','2')
 data.table(barcode=paste0('SYNTHETIC_',k,'_',seq_len(n)),dataset=ds,unit_id=unitnames[k],unit_level=if(k<=11)'working_unit' else if(k<=14)'library' else 'pool',cluster=cl,
 primary=seq_len(n)<=nt,eligible=seq_len(n)>nt,N=seq_len(n)>nt,M=seq_len(n)>nt,A=seq_len(n)>nt,
 scrublet_score=if(k<=11)if(k==8)rep(.3,n) else rep(.1,n) else rep(NA_real_,n),
 donor_id=if(k %in% 12:14)'SYNTHETIC_D1' else NA_character_,donor_status=if(k %in% 12:14)'RESOLVED' else 'UNKNOWN',
 condition_analysis=if(k==14)'SYNTHETIC_SECOND_CONDITION' else 'SYNTHETIC_CONDITION',
 nCount_RNA=100+seq_len(n),nFeature_RNA=50+seq_len(n))
}))
cells[,stratum_id:=paste(dataset,unit_id,cluster,sep='||')]
cells[,`:=`(candidate_full127=primary,supporting473=FALSE)]
pairs<-cells[eligible==TRUE,.(barcode)]
failing<-cells[unit_id=='w3',unique(stratum_id)]
axes<-list(definition_depleted_HALLMARK_APOPTOSIS=paste0('SYN_MISSING_',1:10),definition_depleted_HALLMARK_GLYCOLYSIS=paste0('SYN_G_',1:10),definition_depleted_HALLMARK_OXIDATIVE_PHOSPHORYLATION=paste0('SYN_O_',1:10),tissue_retention_associated=c('ITGA1','ITGAE','CXCR6'))
genes<-c('CCR7','SELL','KLF2','S1PR1','ITGA1','ITGAE','CXCR6')
found<-c(paste0('SYN_G_',1:10),paste0('SYN_O_',1:10),genes)
small<-matrix(0,length(found),nrow(cells),dimnames=list(found,cells$barcode))
for(g in found){
 small[g,]<-if(startsWith(g,'SYN_G'))ifelse(cells$primary,3,1) else if(startsWith(g,'SYN_O'))ifelse(cells$primary,1,3) else if(g %in% c('CCR7','SELL','KLF2'))ifelse(cells$primary,2,1) else 0
}
# One unit deliberately opposed: fixed sensitivity must disclose reversal/mix, not optimize.
small[grep('SYN_O',found),cells$unit_id=='sample20']<-ifelse(cells$primary[cells$unit_id=='sample20'],10,0)
axiscoverage<-rbindlist(lapply(unique(cells$dataset),function(ds)rbindlist(lapply(names(axes),function(n){a<-axes[[n]];m<-sum(a %in% found);minimum<-if(n=='tissue_retention_associated')3 else 10;fraction<-if(n=='tissue_retention_associated')1 else .6;data.table(dataset=ds,axis=n,requested=length(a),measured=m,coverage_pass=m>=minimum&&m/length(a)>=fraction)}))))
oldprograms<-'SYNTHETIC_REUSED';old<-data.table(barcode=cells$barcode,score_SYNTHETIC_REUSED=seq_len(nrow(cells))/nrow(cells))
read<-function(n){stopifnot(n=='atlas_CD8_state01_cell_program_scores.csv');copy(old)}
newnames<-c(names(axes),genes)
ledger<-CJ(contrast=c('B1_fixed_1to5','N','M','A'),feature=c(newnames,oldprograms))
ledger[,`:=`(evidence=ifelse(feature %in% c('CCR7','SELL','KLF2','SYNTHETIC_REUSED'),'DEFINITION_ASSOCIATED','SAME_RNA_SUPPLEMENTARY'),value_source=ifelse(feature=='SYNTHETIC_REUSED','REUSED_B1_RESULT','NEW_FROZEN_RANK_DESCRIPTION'),target_dependency='SYNTHETIC_DEFINITION_BARRIER',reference_dependency='SYNTHETIC_DEFINITION_BARRIER',shared_genes=ifelse(feature %in% c('CCR7','SELL','KLF2'),feature,NA_character_),independent_evidence=FALSE)]
write(cells,'synthetic_cells');write(as.data.table(small,keep.rownames='gene'),'synthetic_expression');write(axiscoverage,'synthetic_axis_coverage')
# Exact candidate AST region; main/RDS and real read helper cannot execute.
start<-which(vapply(exprs,function(x)assignment(x,'newnames'),TRUE))
end<-which(vapply(exprs,function(x)is.call(x)&&identical(x[[1]],as.name('write'))&&length(x)>=3&&identical(x[[3]],'depth_and_concentration_context'),TRUE))
check(length(start)==1&&length(end)==1&&start<end,'exact contiguous score through claim chain located')
check(!grepl('readRDS|NormalizeData|FindClusters',paste(vapply(exprs[start:end],function(x)paste(deparse(x),collapse=' '),''),collapse=' ')),'synthetic chain excludes forbidden readers')
for(i in start:end)eval(exprs[[i]],envir=globalenv())
check(all(newscore[,'S1PR1']==.5),'measured zeros participate in constant ties rank 0.5')
check(all(is.na(newscore[,names(axes)[1]])),'missing fixed axis remains NA')
check(identical(as.numeric(values[,'SYNTHETIC_REUSED']),old$score_SYNTHETIC_REUSED),'old axis not rescored')
frag<-allunit[view=='same_cluster'&unit_id=='fragment'&contrast=='N'&feature==names(axes)[2]]
check(nrow(frag)==1&&frag$n_candidate==3&&frag$n_reference==5&&frag$n_candidate_contributing==1&&frag$n_reference_contributing==1&&frag$n_evaluable_parts==1,'paired nominal3/5 vs contributing1/1 retained')
check(direction_summary(frag)$n_qualified==0,'1/1 paired contribution cannot qualify via3/5 margins')
check(all(is.na(sem[n_candidate==0|n_reference==0,effect])),'missing side stays NA')
ns<-summary[view=='GSE314596_scrublet_le_0_2'&dataset!='GSE314596']
check(nrow(ns)>0&&all(!ns$applicable)&&all(ns$coverage_status=='NOT_APPLICABLE'),'out of scope scrublet not applicable')
check(allunit[unit_id=='w8'&view=='GSE314596_scrublet_le_0_2',all(is.na(effect))],'applicable scrublet loss remains NA')
check(claims[feature=='CCR7',all(permitted_claim=='SELECTION_ASSOCIATED_DESCRIPTION_ONLY')],'selection gene claim ledger attached')
check(claims[grepl('^depth_',feature),all(permitted_claim=='TECHNICAL_CONTEXT_NO_FUNCTIONAL_CLAIM')],'depth no functional claim')
check(claims[feature=='S1PR1',all(permitted_claim=='UNINFORMATIVE_OR_UNMEASURED_NO_STABLE_CLAIM')],'constant feature no stable claim')
check(!any(grepl('pool',donorfx$samples_all))&&uniqueN(donorfx$donor_id)==1&&uniqueN(donorfx$condition_analysis)==2,'pool excluded and same donor cross condition retained')
check(donorfx[dataset=='GSE198750'&condition_analysis=='SYNTHETIC_CONDITION'&view=='primary'&contrast=='N'&feature==names(axes)[2],n_evaluable_samples]==2,'same donor two samples median coverage')
check(lou[dataset=='GSE184073',all(n_remaining==0&is.na(median_effect))],'single pool LOO insufficient')
check(claims[dataset=='GSE198750'&feature==names(axes)[2],all(n_not_applicable_sensitivity>0&n_sensitivity_coverage_loss==0)],'inapplicable views neither failed nor successful sensitivity')
# Direct sign fixtures use the exact direction/claim helpers after the contiguous chain.
q<-copy(frag[rep(1,6)]);q[,`:=`(unit_id=paste0('q',1:6),effect=c(1,1,1,1,1,0),n_candidate_qualifying=3L,n_reference_qualifying=5L,applicable=TRUE)]
check(abs(direction_summary(q)$qualified_agreement-5/6)<1e-12,'zero direction included in qualified denominator')
q[,effect:=0];check(is.na(direction_summary(q)$qualified_agreement),'zero median no consistency claim')
reverse_summary<-copy(summary);reverse_summary[view=='exclude_sample20'&dataset=='GSE314596'&feature==names(axes)[2],median_effect:=-1]
reversal<-make_claims(reverse_summary,lou,ledger,cells,information,newfeatures)
check(reversal[dataset=='GSE314596'&feature==names(axes)[2],all(robustness_status=='COVERAGE_LOSS_OR_DIRECTION_SENSITIVITY')],'fixed sensitivity reversal blocks robustness')
# Fixed-baseline verification against all cohort ranks, never re-rank subsets.
ix<-which(cells$dataset=='GSE198750');expected<-colMeans(t(apply(small[axes[[2]],ix,drop=FALSE],1,function(v)(rank(v,ties.method='average')-.5)/length(v))))
check(max(abs(newscore[ix,names(axes)[2]]-expected))<1e-12,'cohort rank formula verified')
sp<-cells[,.(candidate_n=sum(primary),CD8_n=.N,unit_type=unique(unit_level)),by=.(dataset,unit_id)]
sp<-rbind(sp,data.table(dataset='GSE198750',unit_id='SYNTHETIC_ZERO_REGISTERED',candidate_n=0L,CD8_n=0L,unit_type='library'))
sp[,proportion:=ifelse(CD8_n>0,candidate_n/CD8_n,NA_real_)];write(sp,'synthetic_proportions')
write(rbindlist(tests),'synthetic_tests')
write_json(list(status='SYNTHETIC_NUMERICAL_COMPLETE',human_expression_read=FALSE,RDS_reads=0,server_science_launches=0,main_invoked=FALSE,statements=length(start:end),tests=length(tests),evidence_package_complete=FALSE),file.path(out,'logs/numerical_receipt.json'),pretty=TRUE,auto_unbox=TRUE)
cat('SYNTHETIC_NUMERICAL_CHAIN_COMPLETE',length(tests),'checks\n')
