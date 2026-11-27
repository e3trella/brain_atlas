# 01_group_counts.R: for every DATASET x DISEASE x cell set, count the cells in which each ATAC peak is open.
# Cell sets are "All" (all cells) and each level of cfg$set_col. This is the only script that loads the full object.
source("src/io.R")
suppressPackageStartupMessages({
  library(Seurat); library(Signac); library(data.table); library(Matrix)
})
cfg <- read_config(); td <- task_dir()
out <- file.path(td, "results"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(OMP_NUM_THREADS = cfg$threads); setDTthreads(cfg$threads)

obj <- readRDS(cfg$obj)
md <- as.data.table(readRDS(cfg$meta))
stopifnot(identical(md$cell, colnames(obj)))
A <- LayerData(obj, assay = "ATAC", layer = "counts")
stopifnot(all(A@x == 1))   # binary peak matrix
cat("ATAC:", nrow(A), "peaks x", ncol(A), "cells\n")

cells <- md[, .(i = .I, sample = get(cfg$sample_col), DATASET = get(cfg$dataset_col),
                DISEASE = as.character(get(cfg$disease_col)), nCount_ATAC, set = as.character(get(cfg$set_col)))]
extra <- rbindlist(lapply(cfg$extra_sets, function(e) cells[md[[e$col]] == e$value][, set := e$value]))
cells <- rbind(copy(cells)[, set := "All"], cells, extra)
cells[, group := paste(DATASET, DISEASE, set, sep = "|")]
groups <- cells[, .(n_cells = .N, n_samples = uniqueN(sample), med_nCount_ATAC = median(nCount_ATAC)),
                by = .(group, DATASET, DISEASE, set)]

# Peaks x groups: number of cells with the peak open
f <- factor(cells$group, levels = groups$group)
G <- sparseMatrix(i = cells$i, j = as.integer(f), x = 1, dims = c(ncol(A), nlevels(f)), dimnames = list(NULL, levels(f)))
open <- as.matrix(A %*% G)
stopifnot(all(open <= rep(groups$n_cells, each = nrow(open))))
saveRDS(list(open = open, groups = groups), file.path(out, "group_open_counts.rds"))
cat("groups:", nrow(groups), "\n")

# Closest gene of every peak
cf <- as.data.table(ClosestFeature(obj[["ATAC"]], regions = rownames(A), annotation = Annotation(obj[["ATAC"]])))
fwrite(cf[, .(peak = query_region, closest_gene = gene_name, gene_biotype, distance)], file.path(out, "peak_annot.csv"))
cat("annotated peaks:", nrow(cf), "of", nrow(A), "\n")
