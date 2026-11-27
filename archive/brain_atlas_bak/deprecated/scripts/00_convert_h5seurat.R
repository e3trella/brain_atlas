#!/usr/bin/env Rscript
# =============================================================================
# 批量将 .h5seurat 转换为 .rds
#
# 流程:
#   1. 读取一个单列、无表头的 .csv 文件列表
#   2. 检查所有路径对应的文件是否存在(有缺失则汇总并停止)
#   3. 用 SeuratDisk::LoadH5Seurat 读取,saveRDS 存到同目录下的 rna.rds
#
# 用法:
#   # 测试(dry-run,只打印不转换):
#   Rscript convert_h5seurat_to_rds.R files.csv
#
#   # 全量运行:把下面的 TEST_MODE 改成 FALSE,或加 --run 参数:
#   Rscript convert_h5seurat_to_rds.R files.csv --run
# =============================================================================

# ----------------------------- 配置区 ---------------------------------------
TEST_MODE  <- TRUE   # TRUE = dry-run(只打印路径,不转换);FALSE = 真正转换
N_WORKERS  <- 4      # 并行 worker 数,按机器内存/核数调整
CSV_PATH   <- NULL   # 留空则从命令行第一个参数读取

# ---- 命令行参数:第一个非 flag 参数当作 CSV 路径;--run 关闭测试模式 ----
args <- commandArgs(trailingOnly = TRUE)
if ("--run" %in% args) {
  TEST_MODE <- FALSE
  args <- args[args != "--run"]
}
if (is.null(CSV_PATH) && length(args) >= 1) {
  CSV_PATH <- args[[1]]
}
if (is.null(CSV_PATH)) {
  stop("请提供 csv 文件路径,例如:Rscript convert_h5seurat_to_rds.R files.csv")
}

# ----------------------------- 依赖 ------------------------------------------
suppressPackageStartupMessages({
  library(SeuratDisk)
  library(furrr)
  library(future)
})

# --------------------- 1. 读取并解析 CSV(单列无表头)------------------------
if (!file.exists(CSV_PATH)) {
  stop(sprintf("找不到 csv 文件:%s", CSV_PATH))
}

raw <- read.csv(CSV_PATH, header = FALSE, stringsAsFactors = FALSE)
paths <- trimws(raw[[1]])
paths <- paths[nzchar(paths)]          # 去掉空行
paths <- unique(paths)                 # 去重

cat(sprintf("从 %s 解析到 %d 个文件路径。\n", CSV_PATH, length(paths)))
if (length(paths) == 0) {
  stop("csv 中没有解析到任何有效路径。")
}

# --------------------- 2. 检查文件是否存在(有缺失则停止)---------------------
exists_flag <- file.exists(paths)
missing <- paths[!exists_flag]

if (length(missing) > 0) {
  cat(sprintf("\n[错误] 以下 %d 个文件不存在,已停止,未进行任何转换:\n",
              length(missing)))
  for (m in missing) cat("  - ", m, "\n", sep = "")
  stop("请修正 csv 中的缺失路径后重试。")
}
cat("所有文件均存在,检查通过。\n")

# --------------------- 输出路径:同目录、同名换成 .rds ------------------------
# rna.h5seurat -> rna.rds(放在同一文件夹,不改动目录结构)
out_path_of <- function(p) {
  sub("\\.h5seurat$", ".rds", p, ignore.case = TRUE)
}
out_paths <- vapply(paths, out_path_of, character(1))

# 防御:若扩展名不是 .h5seurat,换名后路径会和输入相同,这里拦截
same_as_input <- out_paths == paths
if (any(same_as_input)) {
  cat("\n[错误] 以下文件扩展名不是 .h5seurat,无法推断输出路径:\n")
  for (p in paths[same_as_input]) cat("  - ", p, "\n", sep = "")
  stop("请检查这些文件的命名。")
}

# --------------------- 3. 测试模式:只打印,不转换 ----------------------------
if (TEST_MODE) {
  cat("\n===== 测试模式(dry-run):以下为将要执行的转换,但不会真正运行 =====\n")
  for (i in seq_along(paths)) {
    cat(sprintf("[%d/%d]\n  读取: %s\n  写出: %s\n",
                i, length(paths), paths[[i]], out_paths[[i]]))
  }
  cat(sprintf("\n并行 worker 数将为: %d\n", N_WORKERS))
  cat("确认无误后,把脚本顶部 TEST_MODE 改为 FALSE,或加 --run 参数全量运行。\n")
  quit(save = "no", status = 0)
}

# --------------------- 4. 全量并行转换 ---------------------------------------
plan(multisession, workers = N_WORKERS)

convert_one <- function(in_path, out_path) {
  tryCatch({
    obj <- SeuratDisk::LoadH5Seurat(in_path, verbose = FALSE)
    saveRDS(obj, file = out_path)   # 覆盖:saveRDS 默认覆盖同名文件
    list(input = in_path, output = out_path, status = "ok", message = NA_character_)
  }, error = function(e) {
    list(input = in_path, output = out_path, status = "fail",
         message = conditionMessage(e))
  })
}

cat(sprintf("\n开始转换,共 %d 个文件,%d 个并行 worker...\n",
            length(paths), N_WORKERS))

results <- future_map2(
  paths, out_paths, convert_one,
  .options  = furrr_options(seed = TRUE),
  .progress = TRUE
)

# --------------------- 汇总 --------------------------------------------------
status   <- vapply(results, function(x) x$status, character(1))
n_ok     <- sum(status == "ok")
n_fail   <- sum(status == "fail")

cat(sprintf("\n===== 完成:成功 %d,失败 %d =====\n", n_ok, n_fail))
if (n_fail > 0) {
  cat("失败列表:\n")
  for (r in results[status == "fail"]) {
    cat("  - ", r$input, "\n    原因: ", r$message, "\n", sep = "")
  }
}

plan(sequential)  # 收尾,释放 worker
