options(repos = c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))
lib <- "/home/data/t130627/R_libs"
if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes", lib = lib)
}
remotes::install_github(
  "chris-mcginnis-ucsf/DoubletFinder",
  upgrade = "never",
  dependencies = FALSE,
  lib = lib
)
cat("DOUBLET_FINDER_INSTALL_DONE\n")
