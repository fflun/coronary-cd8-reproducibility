suppressPackageStartupMessages(library(DoubletFinder))
ns <- asNamespace("DoubletFinder")
for (nm in c("paramSweep", "doubletFinder", "parallel_paramSweep")) {
  f <- get(nm, ns)
  cat("======", nm, "======\n")
  cat(deparse(body(f)), sep = "\n")
  cat("\n")
}
