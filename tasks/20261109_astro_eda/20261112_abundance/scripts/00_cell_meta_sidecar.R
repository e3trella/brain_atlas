# 00_cell_meta_sidecar.R [overwrite]: complete corrected meta.data of the candidate object, saved next to it
# (Mike allowed writing this file into data/ on 2026-11-13). Cell-level columns come from the object's meta.data
# (as saved in the parent task's cell_meta.rds), sample-level columns from the sample sheet. Cell labels are not
# included; they stay in ../20261109_annot_by_region/results/final/cell_labels.rds until they are final.
source("src/io.R")
suppressPackageStartupMessages(library(data.table))
cfg <- read_config(); setDTthreads(cfg$threads)
if (file.exists(cfg$cell_meta_sidecar) && !identical(commandArgs(TRUE)[1], "overwrite")) stop("already exists; pass 'overwrite' to replace: ", cfg$cell_meta_sidecar)

cell_cols <- c("cell", "orig.ident", "batch", "_index", "nCount_RNA", "nFeature_RNA", "nCount_ATAC", "nFeature_ATAC", "RNA.weight", "ATAC.weight",
               "midas_leiden", "wsnn_res.0.5", "seurat_clusters", unlist(cfg$module_cols))
sample_cols <- c("DATASET", "PUBLICATION", "DATA_MODALITY", "CELL_SORTING", "CELL_COUNT", "Enrollment", "DISEASE", "AGE", "Gender", "WG_TYPE",
                 "REGION_L1", "REGION_L2", "REGION_L3", "REGION_L4")
# Dropped (Mike, 2026-11-13): RL_4, RL3_2, RL3_1, RL_3, RL_2, SUB_REGION_PRECISE, PATH, TITLE

xs <- as.data.table(readxl::read_excel(cfg$sample_sheet, sheet = 1, guess_max = 5000))[Enrollment == "Y"]
stopifnot(!anyDuplicated(xs$DONOR_ID))
xs[, AGE := as.numeric(AGE)]
cm <- readRDS(cfg$cell_meta)                              # cells in the order of the object
stopifnot(all(cell_cols %in% names(cm)), !anyDuplicated(cm$cell), all(cm$batch %in% xs$DONOR_ID))
out <- cbind(cm[, ..cell_cols], xs[match(cm$batch, DONOR_ID), ..sample_cols])
stopifnot(!anyNA(out[, ..sample_cols]))
saveRDS(out, cfg$cell_meta_sidecar)
cat(nrow(out), "cells,", uniqueN(out$batch), "samples,", ncol(out), "columns ->", cfg$cell_meta_sidecar, "\n"); str(out, vec.len = 2)
