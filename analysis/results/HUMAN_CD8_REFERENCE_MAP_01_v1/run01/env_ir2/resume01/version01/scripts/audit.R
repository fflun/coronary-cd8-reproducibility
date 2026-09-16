args<-commandArgs(TRUE);run<-args[1];d<-file.path(run,'env_ir2/resume01/version01');lib<-file.path(run,'environment/R-library');.libPaths(c(lib,.libPaths()));library(jsonlite)
version_ok<-function(actual_description,actual_numeric,locked){identical(actual_description,locked)&&compareVersion(actual_numeric,locked)==0}
stopifnot(version_ok('2.1-3','2.1.3','2.1-3'),!version_ok('2.1-4','2.1.4','2.1-3'),!version_ok('2.1.3','2.1.3','2.1-3'),!version_ok('2.1-3','2.2.0','2.1-3'))
write_json(list(status='PASS',hyphen_dot_equivalence=TRUE,true_version_change_rejected=TRUE,literal_DESCRIPTION_change_rejected=TRUE,RDS_reads=0),file.path(d,'preflight/version_fixture_pass.json'),auto_unbox=TRUE,pretty=TRUE)
m<-fromJSON(file.path(run,'env_ir2/resume01/dcf01/preflight/native_package_manifest.json'),simplifyVector=FALSE)
old_dag<-fromJSON(file.path(run,'env_ir2/resume01/dcf01/preflight/dependency_dag_audit.json'),simplifyVector=FALSE)
stopifnot(old_dag$status=='DAG_CLOSED',length(old_dag$issues)==0)
nodes<-old_dag$nodes;edges<-old_dag$edges;records<-list()
for(pkg in names(nodes)){
 if(pkg=='R')next
 avail<-requireNamespace(pkg,quietly=TRUE)
 if(avail){
  actual<-packageDescription(pkg);locked<-if(pkg %in% names(m))m[[pkg]]$version else nodes[[pkg]]$version
  stopifnot(actual$Package==pkg,version_ok(actual$Version,as.character(packageVersion(pkg)),locked))
  if(pkg %in% names(m))stopifnot(startsWith(find.package(pkg),lib))
  records[[pkg]]<-list(DESCRIPTION_version=actual$Version,R_version=as.character(packageVersion(pkg)),libPath=find.package(pkg),action='REUSE')
 }else{
  stopifnot(pkg %in% names(m));records[[pkg]]<-list(action='INSTALL_PENDING',locked_version=m[[pkg]]$version)
 }
 nodes[[pkg]]$install_needed<-!avail
}
write_json(list(reused_DCF_DAG=TRUE,records=records,RDS_reads=0),file.path(d,'preflight/current_environment_delta.json'),auto_unbox=TRUE,pretty=TRUE)
