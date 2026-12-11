# 07_pseudobulk_measured.R: the same pseudobulk as 01_pseudobulk.R, but from the measured snRNA counts in the h5ad
# (cfg$h5ad, incl. the RNA of Multiome samples) instead of the Seurat RNA counts layer. Cells, their subtype and
# sample annotation come from the corrected metadata. The per-sample gene masks in the h5ad (uns/mask_<batch>) are
# ignored: a count of 0 is taken as 0 (Mike, 2026-12-09). Output: results/<measured_dir>/pseudobulk.rds.
source("src/io.R")
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(rhdf5) })
cfg <- read_config(); td <- task_dir()
res <- file.path(td, "results", cfg$measured_dir)
dir.create(res, recursive = TRUE, showWarnings = FALSE)

md <- as.data.table(readRDS(cfg$meta))
md[, DISEASE := as.character(DISEASE)]
keep <- md[!get(cfg$group_col) %in% cfg$exclude_diseases & !get(cfg$subtype_col) %in% cfg$exclude_subtypes &
             !DATA_MODALITY %in% cfg$exclude_modalities & get(cfg$subtype_col) == cfg$subtype]
cat("C3 cells kept:", nrow(keep), "\n")

h5 <- cfg$h5ad
obs <- as.character(h5read(h5, "obs/_index"))
genes <- as.character(h5read(h5, "var/_index"))
ip <- as.numeric(h5read(h5, "X/indptr", bit64conversion = "double"))
row <- match(keep$cell, obs)
if (anyNA(row)) stop(sum(is.na(row)), " C3 cells are not in the h5ad")
o <- order(row); keep <- keep[o]; row <- row[o]
n <- ip[row + 1] - ip[row]                      # stored values of each cell
pos <- unlist(lapply(seq_along(row), function(k) seq.int(ip[row[k]] + 1, length.out = n[k])))
cat(format(Sys.time()), "reading", length(pos), "stored values of", length(row), "cells\n")
x <- as.numeric(h5read(h5, "X/data", index = list(pos)))
ix <- as.integer(h5read(h5, "X/indices", index = list(pos)))
h5closeAll()
cat(format(Sys.time()), "done\n")
stopifnot(all(x == round(x)))
counts <- sparseMatrix(i = ix + 1L, j = rep.int(seq_along(n), n), x = x,
                       dims = c(length(genes), length(n)), dimnames = list(genes, keep$cell))
cat("genes:", nrow(counts), "; median counts per cell:", median(colSums(counts)), "\n")

# One row per sample; a sample must belong to one dataset and one group
samples <- keep[, .(n_cells = .N, median_nCount_RNA = median(nCount_RNA)),
                by = .(sample = get(cfg$sample_col), DATASET = get(cfg$dataset_col), group = get(cfg$group_col),
                       Gender, AGE, REGION_L3, DATA_MODALITY)]
stopifnot(!anyDuplicated(samples$sample))
samples[, median_measured_counts := as.numeric(tapply(colSums(counts), keep[[cfg$sample_col]], median)[sample])]

f <- factor(keep[[cfg$sample_col]], levels = samples$sample)
M <- sparse.model.matrix(~ 0 + f); colnames(M) <- levels(f)
bin <- counts; bin@x[] <- 1
pb <- list(counts = as.matrix(counts %*% M), detected = as.matrix(bin %*% M), samples = samples)
saveRDS(pb, file.path(res, "pseudobulk.rds"))
cat("saved pseudobulk:", nrow(pb$counts), "genes x", ncol(pb$counts), "samples\n")
writeLines(capture.output(sessionInfo()), file.path(res, "session_info_07.txt"))
