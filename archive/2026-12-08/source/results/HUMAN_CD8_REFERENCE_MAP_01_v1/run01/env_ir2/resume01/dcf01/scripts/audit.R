args<-commandArgs(TRUE);run<-args[1];d<-file.path(run,'env_ir2/resume01/dcf01');lib<-file.path(run,'environment/R-library');.libPaths(c(lib,.libPaths()))
Sys.setenv(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
library(jsonlite)
m<-fromJSON(file.path(run,'env_ir2/sources/package_manifest.json'),simplifyVector=FALSE)
source(file.path(d,'scripts/parse.R'),local=TRUE)
ip<-installed.packages(noCache=TRUE);ip<-ip[!duplicated(ip[,'Package']),,drop=FALSE]
write.csv(ip,file.path(d,'preflight/installed_packages.csv'),row.names=FALSE)
pkgs<-vapply(m,function(x)x$package,'');names(m)<-pkgs
seen<-character();edges<-list();nodes<-list();issues<-list();i<-0
check<-function(pkg){
 if(pkg %in% seen)return(invisible(NULL));seen<<-c(seen,pkg)
 if(pkg=='R'){nodes[[pkg]]<<-list(version=as.character(getRversion()),source='runtime');return(invisible(NULL))}
 avail<-requireNamespace(pkg,quietly=TRUE);installed<-pkg %in% ip[,'Package']
 if(avail){desc<-as.list(packageDescription(pkg));version<-desc$Version;source<-find.package(pkg)}
 else if(pkg %in% pkgs){desc<-m[[pkg]]$description;version<-m[[pkg]]$version;source<-'cached_tar'}
 else {issues[[length(issues)+1]]<<-list(package=pkg,error='MISSING_UNCACHED_REQUIRED_DEPENDENCY',installed=installed);return(invisible(NULL))}
 nodes[[pkg]]<<-list(version=version,source=source,loadable=avail,install_needed=!avail)
 if(pkg %in% pkgs && avail && version!=m[[pkg]]$version)issues[[length(issues)+1]]<<-list(package=pkg,error='CACHED_RESOLVED_VERSION_CONFLICT',actual=version,expected=m[[pkg]]$version)
 for(field in c('Depends','Imports','LinkingTo')){
  s<-desc[[field]];if(is.null(s)||is.na(s))next
  for(tok in strsplit(s,',')[[1]]){
   tok<-trimws(tok);dep<-trimws(sub('\\s*\\(.*','',tok));if(!nzchar(dep))next
   check(dep);i<<-i+1;edge<-list(from=pkg,to=dep,field=field,requirement=tok)
   if(grepl('\\(',tok)&& !is.null(nodes[[dep]])){
    constraint<-trimws(sub('.*\\((.*)\\).*','\\1',tok));bits<-strsplit(constraint,'\\s+')[[1]]
    cmp<-compareVersion(nodes[[dep]]$version,bits[2]);ok<-switch(bits[1],'>='=cmp>=0,'>'=cmp>0,'<='=cmp<=0,'<'=cmp<0,'=='=cmp==0,'='=cmp==0,FALSE)
    edge$satisfied<-ok;if(!ok)issues[[length(issues)+1]]<<-list(package=dep,error='VERSION_REQUIREMENT_CONFLICT',edge=edge,actual=nodes[[dep]]$version)
   };edges[[i]]<<-edge
  }
 }
}
for(pkg in c(pkgs,'Seurat','SeuratObject','Matrix','BiocNeighbors','uwot','jsonlite','digest'))check(pkg)
write_json(list(nodes=nodes,edges=edges,issues=issues,status=if(length(issues))'BLOCKED' else 'DAG_CLOSED',RDS_reads=0),file.path(d,'preflight/dependency_dag_audit.json'),pretty=TRUE,auto_unbox=TRUE,null='null')
writeLines(capture.output(sessionInfo()),file.path(d,'preflight/audit_sessionInfo.txt'))
if(length(issues))stop('DEPENDENCY_DAG_NOT_CLOSED: see dependency_dag_audit.json')
