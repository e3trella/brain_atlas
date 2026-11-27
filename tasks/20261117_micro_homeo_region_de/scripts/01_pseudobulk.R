# 01_pseudobulk.R: sum the RNA counts of the selected Homeostatic cells per sample.
# This is the only script that loads the full object.
source("src/io.R")
suppressPackageStartupMessages({
  library(Seurat); library(data.table); library(Matrix)
})
cfg <- read_config(); td <- task_dir()
out <- file.path(td, "results"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(OMP_NUM_THREADS = cfg$threads); setDTthreads(cfg$threads)

md <- as.data.table(readRDS(cfg$meta))
md[, i := .I]
cells <- md[get(cfg$subtype_col) == cfg$subtype &
            get(cfg$disease_col) %in% cfg$disease_keep &
            !get(cfg$wg_col) %in% cfg$wg_exclude &
            !get(cfg$modality_col) %in% cfg$modality_exclude &
            get(cfg$region_col) %in% cfg$regions]
cat("selected cells:", nrow(cells), "\n")

samples <- cells[, .(n_cells = .N, med_nCount_RNA = median(nCount_RNA)),
                 by = c(sample = cfg$sample_col, dataset = cfg$dataset_col, region = cfg$region_col,
                        modality = cfg$modality_col, wg_type = cfg$wg_col, sex = "Gender", age = "AGE")]
stopifnot(!anyDuplicated(samples$sample))   # one region, dataset, sex and age per sample

obj <- readRDS(cfg$obj)
stopifnot(identical(md$cell, colnames(obj)))
C <- GetAssayData(obj, assay = "RNA", layer = "counts")
x <- C@x[seq_len(min(length(C@x), 1e6))]
cat("RNA counts:", nrow(C), "genes x", ncol(C), "cells | integer values:", all(x == round(x)), "\n")

# Genes x samples: summed counts
f <- factor(cells[[cfg$sample_col]], levels = samples$sample)
G <- sparseMatrix(i = cells$i, j = as.integer(f), x = 1, dims = c(ncol(C), nlevels(f)), dimnames = list(NULL, levels(f)))
pb <- as.matrix(C %*% G)
stopifnot(all.equal(unname(colSums(pb)), cells[, sum(nCount_RNA), by = f][match(levels(f), f), V1]))
samples[, lib_size := colSums(pb)]
saveRDS(list(counts = pb, samples = samples), file.path(out, "pseudobulk.rds"))
fwrite(samples, file.path(out, "samples.csv"))
print(samples[, .(samples = .N, samples_used = sum(n_cells >= cfg$min_cells), cells = sum(n_cells)), by = .(region, dataset)])
