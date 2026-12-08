# Reuse the full original synthetic suite; exact mechanical connection-close adaptation only.
code <- readLines('../preflight_base.R')
needle <- "  back <- read.csv(gzfile(file.path(paste0('NA_',kind),'canonical_cell_values.csv.gz')))"
stopifnot(sum(code==needle)==1L)
code[code==needle] <- "  back <- local({ con <- gzfile(file.path(paste0('NA_',kind),'canonical_cell_values.csv.gz')); on.exit(close(con)); read.csv(con) })"
# adapter.R is now the closed-connection v2 adapter, which reads preserved adapter_base.R.
eval(parse(text=code),envir=.GlobalEnv)
