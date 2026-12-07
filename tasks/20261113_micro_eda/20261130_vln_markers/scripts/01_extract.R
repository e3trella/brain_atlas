# 01_extract.R: replace obj@meta.data with the corrected metadata, remove excluded cells, and save the RNA expression
# (`data` layer) of the requested genes in the requested subtypes as a small table for 02_plot.R.
source("src/io.R")
suppressPackageStartupMessages({ library(Seurat); library(data.table) })
cfg <- read_config(); td <- task_dir()
res <- file.path(td, "results")
dir.create(res, recursive = TRUE, showWarnings = FALSE)

obj <- readRDS(cfg$obj)
md <- as.data.table(readRDS(cfg$meta))
stopifnot(identical(md$cell, colnames(obj)))
obj@meta.data <- data.frame(md, row.names = md$cell, check.names = FALSE)

subtypes <- unique(unlist(lapply(cfg$violins, `[[`, "subtypes")))
genes <- unique(unlist(lapply(cfg$violins, `[[`, "genes")))
miss <- setdiff(genes, rownames(obj[["RNA"]]))
if (length(miss)) stop("genes not in the RNA assay: ", paste(miss, collapse = ", "))
stopifnot(all(subtypes %in% md[[cfg$subtype_col]]))

keep <- md[!DISEASE %in% cfg$exclude_diseases & !get(cfg$subtype_col) %in% cfg$exclude_subtypes &
             get(cfg$subtype_col) %in% subtypes]
cat("cells kept:", nrow(keep), "\n")
print(keep[, .N, by = c(cfg$subtype_col, "DATA_MODALITY")][order(get(cfg$subtype_col))])

X <- LayerData(obj, assay = "RNA", layer = "data")[genes, keep$cell, drop = FALSE]
ex <- data.table(cell = keep$cell, subtype = as.character(keep[[cfg$subtype_col]]),
                 DATA_MODALITY = keep$DATA_MODALITY, DATASET = keep$DATASET, DISEASE = as.character(keep$DISEASE),
                 as.matrix(t(X)), check.names = FALSE)
saveRDS(ex, file.path(res, "expr.rds"))
cat("saved", nrow(ex), "cells x", length(genes), "genes\n")
