# 08_pseudobulk.R <resolution>: per (sample x branch cluster) sums of RNA counts, of normalised expression (expm1 of the data
# layer) and of the number of expressing cells, for all genes; Tel and Mid together, excluded datasets removed.
# Everything later (Tel vs Mid genes, marker checks, dot plots) is computed from this file without loading the object.
source("src/io.R")
suppressPackageStartupMessages({ library(Seurat); library(data.table); library(Matrix) })
cfg <- read_config(); td <- task_dir()
res <- commandArgs(trailingOnly = TRUE)[1]; ccol <- paste0("wsnn_res.", res)
out <- file.path(td, "results", "joint"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(OMP_NUM_THREADS = cfg$threads_wnn); setDTthreads(cfg$threads_wnn)

cm <- as.data.table(readRDS(cfg$cell_meta))[!DATASET %in% cfg$exclude_dataset]
br <- rbind(readRDS(file.path(td, "results", "Tel", "cell_meta.rds"))[, .(cell, astro_region = "Tel", cl = as.character(get(ccol)))],
            as.data.table(readRDS(cfg$mid_cell_meta))[, .(cell, astro_region = "Mid", cl = as.character(get(ccol)))])
cm <- merge(cm, br, by = "cell")
stopifnot(nrow(cm) == nrow(br))
cm[, group := paste(batch, astro_region, cl, sep = "|")]

obj <- readRDS(cfg$obj)
stopifnot(all(cm$cell %in% colnames(obj)))
C <- LayerData(obj, assay = "RNA", layer = "counts")[, cm$cell]
D <- LayerData(obj, assay = "RNA", layer = "data")[, cm$cell]
rm(obj); invisible(gc())
cat("counts: integer-valued =", all(C@x == round(C@x)), "; range", range(C@x), "\n")

g <- factor(cm$group); G <- sparseMatrix(i = seq_along(g), j = as.integer(g), x = 1, dimnames = list(NULL, levels(g)))
E <- D; E@x <- expm1(E@x)
B <- D; B@x <- as.numeric(B@x > 0)
gm <- cm[, .(n_cells = .N, sum_nCount_RNA = sum(as.numeric(nCount_RNA))),
         by = .(group, sample = batch, astro_region, cluster = cl, DATASET, DISEASE, DATA_MODALITY, REGION_L1, REGION_L2, REGION_L3)]
gm <- gm[match(levels(g), group)]
pb <- list(counts = C %*% G, expm1_sum = E %*% G, n_expr = B %*% G, groups = gm,
           note = "columns = sample|branch|cluster; Mid clusters from ../20261109_annot_by_region, Tel clusters from this task; same resolution")
saveRDS(pb, file.path(out, sprintf("pb_sample_cluster_res%s.rds", res)))
cat("groups:", ncol(pb$counts), "genes:", nrow(pb$counts), "cells:", sum(gm$n_cells), "\n")
