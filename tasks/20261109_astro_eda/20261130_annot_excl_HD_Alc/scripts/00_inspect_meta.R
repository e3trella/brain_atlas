# 00_inspect_meta.R: summary of the corrected cell metadata (sidecar of the candidate object); does not load the object
suppressPackageStartupMessages(library(data.table))
f <- "data/processed/Atlas_20260721/output/wnn/pure_astro/candidate_pure_astro_wnn_seurat.cell_meta_20261113.rds"
cm <- readRDS(f)
cat(class(cm), dim(cm), "\n"); print(sapply(cm, function(x) class(x)[1]))
cm <- as.data.table(cm)
print(cm[, .(cells = .N, samples = uniqueN(batch)), by = DISEASE][order(-cells)])
print(cm[, .(cells = .N, samples = uniqueN(batch)), by = REGION_L1])
print(cm[DISEASE %in% c("Huntington", "Alcohol"), .(cells = .N, samples = uniqueN(batch)), by = .(DATASET, DISEASE, REGION_L1)])
print(cm[DATASET %in% cm[DISEASE %in% c("Huntington", "Alcohol"), unique(DATASET)], .(cells = .N, samples = uniqueN(batch)), by = .(DATASET, DISEASE)])
pc <- readRDS("tasks/20261109_astro_eda/results/cell_meta.rds")
cat("same cells and order as parent cell_meta.rds:", identical(cm$cell, pc$cell), "\n")
