# 统一路径配置（本地 C 盘 / 服务器自适应）
# 用法：source("config/paths.R") 后使用 paths$xxx
# 服务器（Linux）下运行时，把 run_on_server 设为 TRUE，或检测环境自动切换。

paths <- list()

# ---- 自动检测：当前是否为服务器（Linux + 存在 /home/data/t130627） ----
paths$on_server <- (.Platform$OS.type == "unix" && dir.exists("/home/data/t130627"))

if (paths$on_server) {
  # 服务器路径
  paths$root      <- "/home/data/t130627/coronary_Tcell"
  paths$raw       <- file.path(paths$root, "raw")
  paths$objects   <- paths$root          # 服务器对象直接放 coronary_Tcell 顶层
  paths$tables    <- file.path(paths$root, "tables")
  paths$figures   <- file.path(paths$root, "figures")
} else {
  # 本地 C 盘项目（脚本应在项目根目录运行）
  paths$root      <- getwd()
  paths$raw       <- file.path(paths$root, "data/raw")
  paths$objects   <- file.path(paths$root, "data/objects")
  paths$tables    <- file.path(paths$root, "results/tables")
  paths$figures   <- file.path(paths$root, "results/figures")
}

# ---- 常用对象/输入文件名 ----
paths$GSE314596_author    <- "GSE314596_integrated_annotated.rds"
paths$GSE314596_TCells    <- "GSE314596_TCells_subset.rds"
paths$GSE314596_TCells_ann<- "GSE314596_TCells_annotated.rds"
paths$GSE314596_CD8       <- "GSE314596_CD8_purified.rds"
paths$GSE218166_merged    <- "GSE218166_merged_raw.rds"
paths$GSE218166_TCells    <- "GSE218166_TCells.rds"
paths$GSE218166_TCells_ann<- "GSE218166_TCells_annotated.rds"
paths$four_integrated     <- "four_dataset_integrated.rds"
paths$four_annotated      <- "four_dataset_annotated.rds"
paths$four_TCells_ann     <- "four_ds_TCells_annotated.rds"
paths$GSE317680_author    <- "GSE317680_scobjectpub.rds"

# 便捷函数：对象路径
paths$obj <- function(name) file.path(paths$objects, name)
paths$tab <- function(name) file.path(paths$tables, name)
paths$fig <- function(name) file.path(paths$figures, name)

# 确保输出目录存在
dir.create(paths$tables,  showWarnings = FALSE, recursive = TRUE)
dir.create(paths$figures, showWarnings = FALSE, recursive = TRUE)
if (!paths$on_server) dir.create(paths$objects, showWarnings = FALSE, recursive = TRUE)

cat("paths loaded: on_server =", paths$on_server, "| root =", paths$root, "\n")
