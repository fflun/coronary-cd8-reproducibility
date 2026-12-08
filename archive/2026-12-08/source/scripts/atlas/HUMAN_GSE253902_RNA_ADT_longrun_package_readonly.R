# Package/function introspection only. No research object read, no model fitted.
options(stringsAsFactors=FALSE)
Sys.setlocale('LC_CTYPE','English_United States.utf8')
root <- 'results/HUMAN_GSE253902_RNA_ADT_COMPETING_PHENOTYPE_01_v1/run01'
.libPaths(c(file.path(root,'R-library'),.libPaths()))
out <- file.path(root,'resume01','diagnostics','longrun01')
stopifnot(dir.exists(out))
destination <- file.path(out,'installed_mclust_function_introspection.txt')
stopifnot(!file.exists(destination))
pkg <- asNamespace('mclust')
lines <- c('READ_ONLY_PACKAGE_INTROSPECTION_NO_REAL_MATRIX_NO_MODEL_FIT',
           paste('R',getRversion()),paste('mclust',packageVersion('mclust')),
           paste('package_path',find.package('mclust')),
           '--- emControl defaults ---',capture.output(print(mclust::emControl())),
           '--- mclust options ---',capture.output(print(mclust::mclust.options())))
for(n in c('Mclust','mclustBIC','emControl','mclust.options','me','meE','meV','unmap','qclass')) {
 if(exists(n,envir=pkg,inherits=FALSE)) lines <- c(lines,paste('---',n,'---'),deparse(get(n,envir=pkg)))
}
writeLines(lines,destination,useBytes=TRUE)
cat('Package introspection complete; no real matrix or fitting call.\n')
