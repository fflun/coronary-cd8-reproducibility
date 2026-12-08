source("paths_server.R")
cat("DoubletFinder:", as.character(packageVersion("DoubletFinder")), "\n")
ns <- asNamespace("DoubletFinder")
print(ls(ns))
for (fn in c("paramSweep_v3", "paramSweep_v4", "summarizeSweep", "find.pK", "doubletFinder_v3", "doubletFinder_v4")) {
  if (exists(fn, envir = ns, inherits = FALSE)) {
    cat(fn, "formals:\n")
    print(formals(get(fn, envir = ns)))
  }
}
cat("paramSweep formals:\n")
print(formals(get("paramSweep", envir = ns)))
cat("doubletFinder formals:\n")
print(formals(get("doubletFinder", envir = ns)))
cat("SCDblFinder installed:", requireNamespace("scDblFinder", quietly = TRUE), "\n")
