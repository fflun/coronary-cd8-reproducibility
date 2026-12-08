options(repos=c(CRAN="https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))
lib <- "/home/data/t130627/R_libs"
install.packages(c("Seurat", "harmony"), lib=lib, quiet=TRUE)
cat("DONE_INSTALL\n")
