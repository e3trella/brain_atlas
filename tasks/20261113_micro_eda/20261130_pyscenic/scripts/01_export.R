# Replace obj@meta.data by the corrected metadata, remove excluded cells, flag the GRN cells (n_per_subtype sampled
# from each of grn_subtypes) and write the RNA counts of all kept cells as a sparse matrix (HDF5, CSC, genes x cells).
# Output: results/export/{cells.csv, rna_counts.h5, export_summary.txt}
suppressPackageStartupMessages({
  library(Seurat)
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
md <- md[!(md$DISEASE %in% cfg$exclude_diseases) & !(md[[lab]] %in% cfg$exclude_subtypes), c("cell", cfg$meta_cols)]
md[] <- lapply(md, function(x) if (is.factor(x)) as.character(x) else x)

set.seed(cfg$seed)
pool <- md[md[[lab]] %in% cfg$grn_subtypes, ]
grn <- unlist(lapply(split(pool$cell, pool[[lab]]), function(x)
  if (length(x) > cfg$n_per_subtype) sample(x, cfg$n_per_subtype) else x))
md$grn <- md$cell %in% grn

rna <- as(GetAssayData(obj, assay = "RNA", layer = "counts")[, md$cell], "CsparseMatrix")
path <- file.path(out, "rna_counts.h5")
if (file.exists(path)) file.remove(path)
h5createFile(path)
h5write(as.numeric(rna@x), path, "x")
h5write(rna@i, path, "i")
h5write(rna@p, path, "p")
h5write(dim(rna), path, "shape")
h5write(rownames(rna), path, "rownames")
h5write(colnames(rna), path, "colnames")
write.csv(md, file.path(out, "cells.csv"), row.names = FALSE)

sink(file.path(out, "export_summary.txt"))
cat("cells kept after exclusions:", nrow(md), "| GRN cells:", sum(md$grn), "\n\n")
print(table(md[[lab]], md$grn))
cat("\nGRN cells by modality and disease:\n")
print(table(md[[lab]][md$grn], md$DATA_MODALITY[md$grn]))
print(table(md$DISEASE[md$grn]))
cat("\nRNA:", dim(rna), "| non-integer values:", mean(rna@x != round(rna@x)), "\n")
sink()
cat(readLines(file.path(out, "export_summary.txt")), sep = "\n")
