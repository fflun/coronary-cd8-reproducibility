# Compatibility adapter only: modern data.table no longer dispatches data.frame.
# Official STARTRAC source files remain unchanged and are sourced separately.
dcast <- function(data, ...) data.table::dcast(data.table::as.data.table(data), ...)
melt <- function(data, ...) data.table::melt(data.table::as.data.table(data), ...)
