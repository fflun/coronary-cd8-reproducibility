# Base-R synthetic masks and parse only; no Seurat, network, RDS, or author rerun.
args<-commandArgs(TRUE);stopifnot(length(args)==2L);root<-args[1];out<-args[2]
prefix<-'MOUSE_CD8_REFERENCE_MAP_01_M0_toy_mask_completion01_'
dir<-file.path(root,'scripts/governance');source(file.path(dir,paste0(prefix,'mask.R')),encoding='UTF-8')
k<-c('Q1','Q2','Q3');a<-c(TRUE,FALSE,TRUE);named<-setNames(a,k)
cases<-list(
 same_unnamed=list(a,a,k,k,TRUE),
 valid_names_vs_no_names=list(named,a,k,k,TRUE),
 no_names_vs_valid_names=list(a,named,k,k,TRUE),
 changed_value=list(c(FALSE,FALSE,TRUE),a,k,k,FALSE),
 reordered_keys=list(a,a,rev(k),k,FALSE),
 changed_length=list(a[-1],a,k,k,FALSE),
 numeric_mask=list(c(1,0,1),a,k,k,FALSE),
 character_mask=list(c('TRUE','FALSE','TRUE'),a,k,k,FALSE),
 NA_mask=list(c(TRUE,NA,TRUE),a,k,k,FALSE),
 duplicated_names=list(setNames(a,c('Q1','Q1','Q3')),a,k,k,FALSE),
 mismatched_names=list(setNames(a,c('Q1','other','Q3')),a,k,k,FALSE),
 reordered_names=list(setNames(a,rev(k)),a,k,k,FALSE),
 matrix_not_vector=list(matrix(a,ncol=1),a,k,k,FALSE),
 unexpected_attributes=list(structure(a,extra='not names'),a,k,k,FALSE))
rows<-list()
for(n in names(cases)){
 c<-cases[[n]];actual<-mask_equal(c[[1]],c[[2]],c[[3]],c[[4]],k)
 stopifnot(identical(actual,c[[5]]));rows[[n]]<-data.frame(case=n,expected=c[[5]],actual=actual,pass=TRUE)
}
write.csv(do.call(rbind,rows),file.path(out,'typed_mask_fixtures.csv'),row.names=FALSE)
mask_evidence(named,a,k,k,k,c('A','B'),c('A','B'),file.path(out,'synthetic_mask_attributes.dput'))
recovered<-dget(file.path(out,'synthetic_mask_attributes.dput'));stopifnot(identical(recovered$actual$values,named),identical(recovered$expected$values,a))
files<-list.files(dir,pattern=paste0('^',prefix,'.*\\.R$'),full.names=TRUE)
syntax<-lapply(files,function(f){p<-parse(f,encoding='UTF-8');data.frame(file=f,expressions=length(p),parsed=TRUE)})
write.csv(do.call(rbind,syntax),file.path(out,'R_syntax.csv'),row.names=FALSE)
# Execute the actual export expressions from new env, using the frozen author function definitions.
env_expr<-as.list(parse(file.path(dir,paste0(prefix,'env.R')),encoding='UTF-8'))
tc<-Filter(function(x)is.call(x)&&identical(x[[1]],as.name('tryCatch')),env_expr)
stopifnot(length(tc)==1L);bodyparts<-as.list(tc[[1]][[2]])[-1]
loops<-Filter(function(x)is.call(x)&&identical(x[[1]],as.name('for'))&&identical(x[[2]],as.name('n')),bodyparts)
stopifnot(length(loops)==2L)
exportparts<-as.list(loops[[1]][[4]])[-1]
export_assign<-Filter(function(x)is.call(x)&&identical(x[[1]],as.name('<-'))&&identical(x[[2]],as.name('export_name')),exportparts)
export_write<-Filter(function(x)is.call(x)&&identical(x[[1]],as.name('writeLines')),exportparts)
stopifnot(length(export_assign)==1L,length(export_write)==1L)
src<-file.path(root,'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/sources/ProjecTILs_source/ProjecTILs-1159e1778820180fd0233bbfc0d7f296e35bd25f/R/main.R')
author_expr<-as.list(parse(src,encoding='UTF-8'));producer<-new.env(parent=globalenv());producer$run<-file.path(out,'producer_fixture')
dir.create(file.path(producer$run,'preflight'),recursive=TRUE,showWarnings=FALSE);produced<-list()
for(n in c('make.projection','cellstate.predict')){
 ex<-Filter(function(x)is.call(x)&&identical(x[[1]],as.name('<-'))&&identical(x[[2]],as.name(n)),author_expr);stopifnot(length(ex)==1L)
 eval(ex[[1]],producer);producer$f<-producer[[n]];producer$n<-n
 eval(export_assign[[1]],producer);eval(export_write[[1]],producer)
 fpath<-file.path(producer$run,'preflight',producer$export_name)
 stopifnot(identical(readLines(fpath),deparse(producer$f)))
 produced[[n]]<-data.frame(function_name=n,actual_producer_file=paste0('preflight/',producer$export_name),body_unchanged=TRUE)
}
write.csv(do.call(rbind,produced),file.path(out,'actual_producer_exports.csv'),row.names=FALSE)
stopifnot(file.exists(file.path(producer$run,'preflight/author_cellstate_predict.R')),!file.exists(file.path(producer$run,'preflight/author_cellstate.predict.R')))
writeLines(c(paste('Local R',getRversion()),'Base-R typed fixtures only; remote environment NOT_EXECUTED','RDS_reads=0; network_calls=0; author_toys_not_rerun'),file.path(out,'local_R_receipt.txt'))
