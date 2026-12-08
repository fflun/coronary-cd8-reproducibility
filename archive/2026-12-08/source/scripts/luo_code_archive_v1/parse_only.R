# Parse only; never source/eval supplied expressions or load their packages.
args <- commandArgs(TRUE)
stopifnot(length(parse(text='x <- 1 + 2')) == 1L)
paths <- list.files(args[1], pattern='\\.R$', full.names=TRUE, recursive=TRUE)
stopifnot(length(paths)==5L)
rows <- lapply(paths, function(p) {
  result <- tryCatch({ n <- length(parse(file=p, encoding='UTF-8')); list(ok=TRUE,n=n,error='') }, error=function(e) list(ok=FALSE,n=NA_integer_,error=conditionMessage(e)))
  data.frame(file=basename(p),parse_pass=result$ok,expressions=result$n,error=result$error,executed=FALSE)
})
write.csv(do.call(rbind,rows),args[2],row.names=FALSE,fileEncoding='UTF-8')
cat('Syntax parse only:',length(paths),'files. No source/eval, packages, RDS or network.\n')
cat(R.version.string,'\n')
stopifnot(all(vapply(rows,function(r)r$parse_pass,logical(1))))
