# 02_pseudobulk_measured.R: the same pseudobulk as 01_pseudobulk.R, but from the measured snRNA counts in the h5ad
# (cfg$h5ad, incl. the RNA of Multiome samples) instead of the Seurat RNA counts layer. Cells, their subtype and
# sample annotation come from the corrected metadata. The per-sample gene masks in the h5ad (uns/mask_<batch>) are
# ignored: a count of 0 is taken as 0. Cells are read in chunks of cfg$h5_chunk_cells.
# Output: results/<measured_dir>/pseudobulk.rds.
source("src/io.R")
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(rhdf5) })
cfg <- read_config(); td <- task_dir()
res <- file.path(td, "results", cfg$measured_dir)
dir.create(res, recursive = TRUE, showWarnings = FALSE)

md <- as.data.table(readRDS(cfg$meta))
md[, DISEASE := as.character(DISEASE)]
keep <- md[!get(cfg$group_col) %in% cfg$exclude_diseases & !get(cfg$subtype_col) %in% cfg$exclude_subtypes &
             !DATA_MODALITY %in% cfg$exclude_modalities]
cat("microglia kept:", nrow(keep), "\n")

h5 <- cfg$h5ad
obs <- as.character(h5read(h5, "obs/_index"))
genes <- as.character(h5read(h5, "var/_index"))
ip <- as.numeric(h5read(h5, "X/indptr", bit64conversion = "double"))
row <- match(keep$cell, obs)
if (anyNA(row)) stop(sum(is.na(row)), " microglia are not in the h5ad")
o <- order(row); keep <- keep[o]; row <- row[o]

# One row per sample; a sample must belong to one dataset and one group
samples <- keep[, .(n_cells = .N, median_nCount_RNA = median(nCount_RNA)),
                by = .(sample = get(cfg$sample_col), DATASET = get(cfg$dataset_col), group = get(cfg$group_col),
                       Gender, AGE, REGION_L3, DATA_MODALITY)]
stopifnot(!anyDuplicated(samples$sample))
f <- factor(keep[[cfg$sample_col]], levels = samples$sample)
M <- sparse.model.matrix(~ 0 + f); colnames(M) <- levels(f)

pb_counts <- matrix(0, length(genes), nlevels(f), dimnames = list(genes, levels(f)))
pb_det <- pb_counts
cell_tot <- numeric(length(row))
chunks <- split(seq_along(row), ceiling(seq_along(row) / cfg$h5_chunk_cells))
for (ci in seq_along(chunks)) {
  k <- chunks[[ci]]; r <- row[k]
  n <- ip[r + 1] - ip[r]                      # stored values of each cell
  pos <- unlist(lapply(seq_along(r), function(j) seq.int(ip[r[j]] + 1, length.out = n[j])))
  x <- as.numeric(h5read(h5, "X/data", index = list(pos)))
  ix <- as.integer(h5read(h5, "X/indices", index = list(pos)))
  stopifnot(all(x == round(x)))
  cnt <- sparseMatrix(i = ix + 1L, j = rep.int(seq_along(n), n), x = x, dims = c(length(genes), length(n)))
  bin <- cnt; bin@x[] <- 1
  pb_counts <- pb_counts + as.matrix(cnt %*% M[k, , drop = FALSE])
  pb_det <- pb_det + as.matrix(bin %*% M[k, , drop = FALSE])
  cell_tot[k] <- colSums(cnt)
  cat(format(Sys.time()), "chunk", ci, "of", length(chunks), ":", length(pos), "values of", length(r), "cells\n")
}
h5closeAll()
cat("genes:", length(genes), "; median counts per cell:", median(cell_tot), "\n")
samples[, median_measured_counts := as.numeric(tapply(cell_tot, f, median)[sample])]

pb <- list(counts = pb_counts, detected = pb_det, samples = samples,
           subtypes = unclass(table(f, droplevels(factor(keep[[cfg$subtype_col]])))))
saveRDS(pb, file.path(res, "pseudobulk.rds"))
cat("saved pseudobulk:", nrow(pb$counts), "genes x", ncol(pb$counts), "samples\n")
writeLines(capture.output(sessionInfo()), file.path(res, "session_info_02.txt"))
