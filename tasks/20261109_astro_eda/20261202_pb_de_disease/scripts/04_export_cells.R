# 04_export_cells.R: astrocyte cells with sample and level1, for reading the measured RNA h5ad in Python
source("src/io.R")
suppressPackageStartupMessages(library(data.table))
cfg <- read_config(); td <- task_dir()
cm <- as.data.table(qs2::qs_read(cfg$cell_meta), keep.rownames = "cell")
fwrite(cm[, .(cell, batch, pop = as.character(get(cfg$pop_col)), nCount_RNA)], file.path(td, "results", "astro_cells.csv.gz"))
cat("cells written:", nrow(cm), "\n")
