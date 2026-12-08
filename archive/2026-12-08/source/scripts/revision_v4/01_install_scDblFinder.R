options(repos = c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))
lib <- "/home/data/t130627/R_libs"
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", lib = lib)
}
BiocManager::install("scDblFinder", update = FALSE, ask = FALSE, lib = lib)
cat("SCDblFinder_INSTALL_DONE\n")
