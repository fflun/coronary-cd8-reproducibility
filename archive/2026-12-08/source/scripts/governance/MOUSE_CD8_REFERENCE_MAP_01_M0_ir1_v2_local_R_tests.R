# Local base-R syntax and synthetic I/O only; not the remote environment gate.
args<-commandArgs(TRUE);root<-args[1];out<-args[2];old<-file.path(root,'scripts/governance/MOUSE_CD8_REFERENCE_MAP_01_M0_ir1_env.R')
files<-c(old,list.files(file.path(root,'scripts/governance'),pattern='^MOUSE_CD8_REFERENCE_MAP_01_M0_ir1_v2_.*\\.R$',full.names=TRUE))
syntax<-lapply(files,function(f){x<-parse(f,encoding='UTF-8');data.frame(file=f,expressions=length(x),parsed=TRUE)})
write.csv(do.call(rbind,syntax),file.path(out,'R_syntax_checks.csv'),row.names=FALSE)
expr<-as.list(parse(old,encoding='UTF-8'));tc<-Filter(function(x)is.call(x)&&identical(x[[1]],as.name('tryCatch')),expr);stopifnot(length(tc)==1)
parts<-as.list(tc[[1]][[2]])[-1]
lhs<-function(x,n)is.call(x)&&identical(x[[1]],as.name('<-'))&&identical(x[[2]],as.name(n))
e<-new.env(parent=globalenv());e$csv<-function(x,n)write.csv(x,file.path(out,n),row.names=FALSE,na='NA');e$sj<-function(x,n)dput(x,file=file.path(out,paste0(n,'.Rtxt')))
e$run<-out
for(n in c('version_ok','fixture')){hit<-Filter(function(x)lhs(x,n),parts);stopifnot(length(hit)==1);eval(hit[[1]],e)}
actual<-mapply(e$version_ok,e$fixture$description,e$fixture$numeric,e$fixture$locked,USE.NAMES=FALSE)
stopifnot(identical(actual,e$fixture$expected));e$fixture$actual<-actual;e$csv(e$fixture,'local_version_fixtures.csv')
# Evaluate the original serializer block with explicit path adaptation only.
start<-which(vapply(parts,function(x)lhs(x,'schema'),logical(1)));end<-which(vapply(parts,function(x)lhs(x,'d'),logical(1)))
stopifnot(length(start)==1,length(end)==1,start<end)
# Original writes run/preflight; create only a synthetic subdirectory.
dir.create(file.path(out,'preflight'),showWarnings=FALSE)
e$csv<-function(x,n)write.csv(x,file.path(out,'preflight',n),row.names=FALSE,na='NA')
for(i in seq.int(start,end+1L))eval(parts[[i]],e)
stopifnot(all(e$tests))
writeLines(c(paste('Local R:',getRversion()),'Remote R4.5.3/packages NOT_EXECUTED','RDS_reads=0','network_calls=0'),file.path(out,'local_R_receipt.txt'))
