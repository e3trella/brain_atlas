# Replace obj@meta.data by the corrected metadata, remove excluded cells, sample up to n_per_subtype cells per subtype,
# and write their RNA counts and ATAC counts as sparse matrices (HDF5, CSC layout) for the SCENIC+ Python scripts.
# Output: results/export/{cells.csv, rna_counts.h5, atac_counts.h5}, results/export/export_summary.txt
suppressPackageStartupMessages({
  library(Seurat)
  library(Signac)
  library(Matrix)
  library(rhdf5)
})
source("src/io.R")
cfg <- read_config()
out <- file.path(task_dir(), "results", "export")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
lab <- cfg$label_col

obj <- readRDS(cfg$obj)
meta <- as.data.frame(readRDS(cfg$meta))
stopifnot(identical(meta$cell, colnames(obj)))
rownames(meta) <- meta$cell
obj@meta.data <- meta

md <- obj@meta.data
md <- md[!(md$DISEASE %in% cfg$exclude_diseases) & !(md[[lab]] %in% cfg$exclude_subtypes), ]
n_kept <- nrow(md)
set.seed(cfg$seed)
sampled <- unlist(lapply(split(md$cell, as.character(md[[lab]])), function(x)
  if (length(x) > cfg$n_per_subtype) sample(x, cfg$n_per_subtype) else x))
cells <- md$cell[md$cell %in% sampled]           # object order
md <- md[cells, c("cell", cfg$meta_cols)]
md[] <- lapply(md, function(x) if (is.factor(x)) as.character(x) else x)

write_sparse <- function(m, path) {
  m <- as(m, "CsparseMatrix")
  if (file.exists(path)) file.remove(path)
  h5createFile(path)
  h5write(as.numeric(m@x), path, "x")
  h5write(m@i, path, "i")
  h5write(m@p, path, "p")
  h5write(dim(m), path, "shape")
  h5write(rownames(m), path, "rownames")
  h5write(colnames(m), path, "colnames")
}

rna <- GetAssayData(obj, assay = "RNA", layer = "counts")[, cells]
atac <- GetAssayData(obj, assay = "ATAC", layer = "counts")[, cells]
write_sparse(rna, file.path(out, "rna_counts.h5"))
write_sparse(atac, file.path(out, "atac_counts.h5"))
md$n_open_peaks <- diff(atac@p)
write.csv(md, file.path(out, "cells.csv"), row.names = FALSE)

sink(file.path(out, "export_summary.txt"))
cat("cells kept after exclusions:", n_kept, "\n")
cat("cells sampled:", length(cells), "\n\n")
print(table(md[[lab]], md$DATA_MODALITY))
cat("\n")
print(table(md$DISEASE))
cat("\nRNA:", dim(rna), "| ATAC:", dim(atac), "\n")
mod <- md$DATA_MODALITY
for (m in sort(unique(mod))) {
  r <- rna[, mod == m, drop = FALSE]
  a <- atac[, mod == m, drop = FALSE]
  cat(sprintf("%-13s RNA non-integer values %.4f, median counts/cell %.0f | ATAC values %s, median open peaks/cell %.0f\n",
              m, mean(r@x != round(r@x)), median(colSums(r)), paste(head(sort(unique(a@x)), 5), collapse = ","),
              median(diff(a@p))))
}
cat("\nPeak chromosomes:\n")
print(table(sub("-.*", "", rownames(atac))))
sink()
cat(readLines(file.path(out, "export_summary.txt")), sep = "\n")
