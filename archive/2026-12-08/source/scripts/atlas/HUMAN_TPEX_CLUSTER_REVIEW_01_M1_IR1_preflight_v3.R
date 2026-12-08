# Authorized I0 lifecycle revision: dedicated function frame; one open/one close.
code <- readLines('../preflight_base.R')
needle <- "  back <- read.csv(gzfile(file.path(paste0('NA_',kind),'canonical_cell_values.csv.gz')))"
stopifnot(sum(code==needle)==1L)
code[code==needle] <- "  back <- (function() { con <- gzfile(file.path(paste0('NA_',kind),'canonical_cell_values.csv.gz'),'rt'); on.exit(close(con),add=TRUE); read.csv(con) })()"
needle2 <- "for(kind in c('Assay','Assay5')) {"
stopifnot(sum(code==needle2)==1L)
code[code==needle2] <- paste("baseline_connections <- showConnections(all=TRUE)",needle2,sep='\n')
needle3 <- "for(kind in c('getter','writer')) {"
stopifnot(sum(code==needle3)==1L)
code[code==needle3] <- paste("test('positive_and_NA_no_connection_leak',identical(rownames(showConnections(all=TRUE)),rownames(baseline_connections)))",needle3,sep='\n')
needle4 <- "write.csv(checks,'preflight_checks.csv',row.names=FALSE)"
stopifnot(sum(code==needle4)==1L)
code[code==needle4] <- paste(
 "partial_lines <- (function() { con <- gzfile('expected_negative_writer/canonical_cell_values.csv.gz.partial','rt'); on.exit(close(con),add=TRUE); readLines(con) })()",
 "test('negative_writer_partial_closed_readable',length(partial_lines)==5L && partial_lines[1]=='barcode,gene,counts,data')",
 "test('all_paths_connection_closure',identical(rownames(showConnections(all=TRUE)),rownames(baseline_connections)))",
 needle4,sep='\n')
eval(parse(text=code),envir=.GlobalEnv)
