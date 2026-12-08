# Native DCF parser: all cache fields are re-derived from immutable DESCRIPTION bytes.
fixed_fields<-c('Package','Version','Depends','Imports','LinkingTo','Suggests','Enhances')
parse_native<-function(lines){con<-textConnection(lines);on.exit(close(con));x<-read.dcf(con);stopifnot(nrow(x)==1);as.list(x[1,])}
fixture_lines<-c('Package: Fixture','Version: 1.0','Depends: R (>= 4.0.0)','Imports:','    Seurat(>= 5.0.0),','    digest','Suggests:','    fastICA,','    EnhancedVolcano,','    plotly,','LinkingTo:','Enhances:')
f<-parse_native(fixture_lines)
stopifnot(f$Depends=='R (>= 4.0.0)',grepl('Seurat',f$Imports),!grepl('fastICA|EnhancedVolcano',f$Imports),grepl('fastICA',f$Suggests))
f2<-parse_native(c('Package: Empty','Version: 1.0','Imports: digest','Suggests:'))
f3<-parse_native(c('Package: Missing','Version: 1.0','Imports: digest'))
stopifnot(f2$Imports=='digest',is.null(f3$Suggests),f3$Imports=='digest')
jsonlite::write_json(list(status='PASS',cases=list(empty_headers=f,empty_suggests=f2,absent_suggests=f3),RDS_reads=0),file.path(d,'preflight/dcf_fixture_pass.json'),auto_unbox=TRUE,pretty=TRUE,na='null')
new_m<-list();compare<-list()
for(entry in m){
 tar<-file.path(run,'env_ir2/sources',paste0(entry$package,'_',entry$version,'.tar.gz'))
 stopifnot(digest::digest(file=tar,algo='sha256')==entry$sha256)
 names<-utils::untar(tar,list=TRUE);desc_name<-grep('^[^/]+/DESCRIPTION$',names,value=TRUE);stopifnot(length(desc_name)==1,!grepl('(^|/)\\.\\.(/|$)',desc_name))
 ex<-file.path(d,'descriptions',entry$package);dir.create(ex,recursive=TRUE,showWarnings=FALSE);utils::untar(tar,files=desc_name,exdir=ex)
 path<-file.path(ex,desc_name);raw<-readLines(path,warn=FALSE);parsed<-as.list(read.dcf(path)[1,])
 stopifnot(parsed$Package==entry$package,parsed$Version==entry$version)
 compare[[entry$package]]<-list(raw_description=raw,old_fields=entry$description[fixed_fields],native_fields=parsed[intersect(fixed_fields,names(parsed))])
 entry$description<-parsed;entry$edges<-NULL;new_m[[entry$package]]<-entry
}
stopifnot(new_m$STACAS$description$Depends=='R (>= 4.0.0)',grepl('Seurat',new_m$STACAS$description$Imports),!grepl('fastICA|EnhancedVolcano|plotly',new_m$ProjecTILs$description$Imports))
jsonlite::write_json(compare,file.path(d,'preflight/dcf_parse_comparison.json'),auto_unbox=TRUE,pretty=TRUE,na='null')
jsonlite::write_json(new_m,file.path(d,'preflight/native_package_manifest.json'),auto_unbox=TRUE,pretty=TRUE,na='null')
m<-new_m
