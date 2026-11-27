# 00a_imm_meta_extract.R: meta.data of the microglia + T object, saved to this task's results so that
# 00b_cell_meta_sidecar_imm.R does not have to load the object
source("src/io.R")
suppressPackageStartupMessages({ library(Seurat); library(data.table) })
cfg <- read_config(); td <- task_dir(); setDTthreads(cfg$threads)
obj <- readRDS(cfg$imm_obj)
md <- as.data.table(obj@meta.data, keep.rownames = "cell")
stopifnot(identical(md$cell, colnames(obj)))
saveRDS(md, file.path(td, "results", "imm_meta_raw.rds"))
cat(nrow(md), "cells,", ncol(md), "columns\n"); str(md, vec.len = 2, list.len = 200)
cat("assays:", paste(Assays(obj), collapse = ", "), "; reductions:", paste(Reductions(obj), collapse = ", "), "\n")
